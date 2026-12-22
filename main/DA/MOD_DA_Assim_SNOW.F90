#include <define.h>

#ifdef DataAssimilation
MODULE MOD_DA_Assim_SNOW
!-----------------------------------------------------------------------------
! DESCRIPTION:
!   Snow data assimilation using observations.
!
! WORKFLOW:
!   1. Init: Select snow observation streams from the namelist and initialize
!      Data_SNOW with their configurations.
!   2. Run: Prepare observations and forecast H(x), then save diagnostics. For
!      assimilation, select nearby observations for each supported patch and
!      apply LETKF to update snow depth. Reconstruct snow layers and adjust
!      aquifer storage for the change in snow water equivalent. Recompute H(x)
!      and save analysis diagnostics.
!   3. End: Release observation data and stream configurations.
!
! HISTORY:
!   Lu Li, Zhuo Wang, 11/2026: DA v1.0
!-----------------------------------------------------------------------------
   USE MOD_Precision
   USE MOD_Vars_TimeInvariants
   USE MOD_Vars_Global
   USE MOD_LandPatch
   USE MOD_Namelist
   USE MOD_SPMD_Task
   USE MOD_Const_Physical, ONLY: tfrz
   USE MOD_Vars_1DForcing, ONLY: forc_us, forc_vs
   USE MOD_RainSnowTemp, ONLY: NewSnowBulkDensity
   USE MOD_DA_Data_SNOW
   USE MOD_DA_EnKF
   USE MOD_DA_Vars_TimeVars
   USE MOD_SnowLayersCombineDivide
   IMPLICIT NONE

   type(SNOW_type)                        :: snow

!-----------------------------------------------------------------------------

CONTAINS

!-----------------------------------------------------------------------------

   SUBROUTINE init_DA_SNOW()

!-----------------------------------------------------------------------------
      integer                             :: is, i, nsensor
      type(Snow_config_type), allocatable :: configs(:)
!-----------------------------------------------------------------------------
      nsensor = count(DEF_DA_OBS_TARGET == 'SNOW')
      IF (nsensor == 0) RETURN

      allocate(configs(nsensor))
      is = 0
      DO i = 1, size(DEF_DA_OBS_TARGET)
         IF (trim(DEF_DA_OBS_TARGET(i)) == 'SNOW') THEN
            is = is + 1
            configs(is)%source_name = DEF_DA_OBS_SOURCE(i)
            configs(is)%sensor_name = DEF_DA_OBS_SENSOR(i)
            configs(is)%var_name    = DEF_DA_OBS_VAR(i)
            configs(is)%istream     = i
         ENDIF
      ENDDO

      CALL snow%init(configs)

      deallocate(configs)

   END SUBROUTINE init_DA_SNOW

!-----------------------------------------------------------------------------

   SUBROUTINE run_DA_SNOW(idate, deltim)

!-----------------------------------------------------------------------------
      integer,  intent(in)                :: idate(3)
      real(r8), intent(in)                :: deltim

      integer, parameter                  :: lb = maxsnl + 1
      integer                             :: np, iens, snl
      integer                             :: nobs_p                                 ! Number of observations selected for the target patch
      real(r8), allocatable               :: y_p(:)                                 ! Selected observation values
      real(r8), allocatable               :: hx_p(:,:)                              ! Forecast ensemble H(x) at selected observation locations
      real(r8), allocatable               :: r_p(:)                                 ! Localized observation error variances
      real(r8)                            :: trans(DEF_DA_ENS_NUM, DEF_DA_ENS_NUM)  ! LETKF ensemble transform matrix
      real(r8)                            :: state_f(DEF_DA_ENS_NUM)                ! Forecast snow depth [m]
      real(r8)                            :: state_a(DEF_DA_ENS_NUM)                ! Analysis snow depth [m]
      real(r8)                            :: scv_a                                  ! Analysis snow water equivalent [kg/m2]
      real(r8)                            :: rho_snow                               ! Fresh snow density [kg/m3]
      real(r8)                            :: z_snow(lb:1)
      real(r8)                            :: dz_snow(lb:1)            
      real(r8)                            :: zi_snow(lb-1:1)                        ! Interface depths [m]
!-----------------------------------------------------------------------------
      ! Prepare observations and forecast H(x).
      CALL snow%forward(idate, deltim)
      CALL snow%save(.false.)

      IF (.not. DEF_DA) RETURN

      ! Apply the localized LETKF update to each supported patch.
      IF (p_is_worker) THEN
         DO np = 1, numpatch
            ! Save open-loop and forecast states before analysis.
            snowdp_ol(np) = snowdp_ens(0,np)
            snowdp_f (np) = sum(snowdp_ens(1:DEF_DA_ENS_NUM,np)) / DEF_DA_ENS_NUM

            IF (patchtype(np) >= 1) CYCLE

            ! Select observations and localize their error variances.
            CALL snow%prepare(np, nobs_p, y_p, hx_p, r_p)
            IF (nobs_p == 0) CYCLE

            ! Compute the ensemble transform.
            CALL letkf(DEF_DA_ENS_NUM, nobs_p, hx_p, y_p, r_p, snow%infl, trans)
            state_f = snowdp_ens(1:DEF_DA_ENS_NUM,np)
            state_a = max(0.0_r8, matmul(state_f, trans))

            ! Update SWE and snow layers for each ensemble member.
            DO iens = 1, DEF_DA_ENS_NUM
               ! The number of active snow layers.
               snl = -count(wice_soisno_ens(lb:0,iens,np)+wliq_soisno_ens(lb:0,iens,np) > 0.0_r8)

               IF (snl == 0) THEN
                  ! Use the forecast density for thin snow and fresh snow density otherwise.
                  IF (state_a(iens) == 0.0_r8) THEN
                     scv_a = 0.0_r8
                  ELSEIF (state_f(iens) > 0.0_r8) THEN
                     scv_a = scv_ens(iens,np)*(state_a(iens)/state_f(iens))
                  ELSE
                     CALL NewSnowBulkDensity(forc_t_ens(iens,np), forc_us(np), forc_vs(np), rho_snow)
                     scv_a = state_a(iens)*rho_snow
                  ENDIF

                  ! Initialize the first layer as dry snow at a depth of 1 cm or more.
                  ! NOTE: Without explicit layers, scv stores the SWE and snow-layer ice 
                  !       and liquid water remain zero.
                  IF (state_a(iens) >= 0.01_r8) THEN
                     snl = -1
                     dz_snow        (0)         = state_a(iens)
                     wice_soisno_ens(0,iens,np) = scv_a
                     wliq_soisno_ens(0,iens,np) = 0.0_r8
                     t_soisno_ens   (0,iens,np) = min(tfrz, forc_t_ens(iens,np))
                  ENDIF
               ELSE
                  ! Rescale thickness, ice and liquid water by the same depth ratio.
                  dz_snow        (snl+1:0)         = dz_sno_ens     (snl+1:0,iens,np) * state_a(iens)/state_f(iens)
                  wice_soisno_ens(snl+1:0,iens,np) = wice_soisno_ens(snl+1:0,iens,np) * state_a(iens)/state_f(iens)
                  wliq_soisno_ens(snl+1:0,iens,np) = wliq_soisno_ens(snl+1:0,iens,np) * state_a(iens)/state_f(iens)
                  scv_a = sum(wice_soisno_ens(snl+1:0,iens,np) + wliq_soisno_ens(snl+1:0,iens,np))
               ENDIF

               ! Offset the SWE increment before any snow-to-soil water transfer.
               wa_ens(iens,np) = wa_ens(iens,np) - (scv_a-scv_ens(iens,np))

               IF (snl < 0) THEN
                  dz_snow(1) = dz_soi(1)
                  CALL snowlayerscombine(lb, snl, z_snow, dz_snow, zi_snow, wliq_soisno_ens(lb:1,iens,np), &
                     wice_soisno_ens(lb:1,iens,np), t_soisno_ens(lb:1,iens,np), scv_a, state_a(iens))

                  IF (snl < 0) THEN
                     dz_sno_ens(snl+1:0,iens,np) = dz_snow(snl+1:0)
                     CALL snowlayersdivide(lb, snl, z_sno_ens(lb:0,iens,np), dz_sno_ens(lb:0,iens,np), zi_snow(lb-1:0), &
                        wliq_soisno_ens(lb:0,iens,np), wice_soisno_ens(lb:0,iens,np), t_soisno_ens(lb:0,iens,np))
                  ENDIF
               ENDIF

               ! Clear unused snow layers.
               z_sno_ens      (lb:snl,iens,np) = 0.0_r8
               dz_sno_ens     (lb:snl,iens,np) = 0.0_r8
               wice_soisno_ens(lb:snl,iens,np) = 0.0_r8
               wliq_soisno_ens(lb:snl,iens,np) = 0.0_r8
               t_soisno_ens   (lb:snl,iens,np) = 0.0_r8

               scv_ens   (iens,np) = scv_a
               snowdp_ens(iens,np) = state_a(iens)
            ENDDO

            deallocate(y_p, r_p, hx_p)
         ENDDO
      ENDIF

      ! Recompute model- and observation-space H(x), then save analysis diagnostics.
      IF (p_is_worker .and. numpatch > 0) THEN
         snowdp_a(:) = sum(snowdp_ens(1:DEF_DA_ENS_NUM,:), dim=1) / DEF_DA_ENS_NUM
      ENDIF
      CALL snow%forward(idate, deltim)
      CALL snow%save(.true.)
      CALL snow%clear()

   END SUBROUTINE run_DA_SNOW

!-----------------------------------------------------------------------------

   SUBROUTINE end_DA_SNOW()

!-----------------------------------------------------------------------------
      CALL snow%clear()
      IF (allocated(snow%cfgs       )) deallocate(snow%cfgs       )
      IF (allocated(snow%opt%sensors)) deallocate(snow%opt%sensors)
      IF (allocated(snow%opt%cfgs   )) deallocate(snow%opt%cfgs   )
      snow%insitu = INSITU_set_type()

      snow%opt%nsensor = 0
      snow%use_opt = .false.

   END SUBROUTINE end_DA_SNOW

!-----------------------------------------------------------------------------
END MODULE MOD_DA_Assim_SNOW
#endif
