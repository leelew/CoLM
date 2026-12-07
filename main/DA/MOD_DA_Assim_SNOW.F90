#include <define.h>

#ifdef DataAssimilation
MODULE MOD_DA_Assim_SNOW
!-----------------------------------------------------------------------------
! DESCRIPTION:
!   Snow-depth data assimilation using MODIS fractional snow cover observations.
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
   USE MOD_Vars_1DForcing, ONLY: forc_t, forc_us, forc_vs
   USE MOD_DA_Data_SNOW
   USE MOD_DA_EnKF
   USE MOD_DA_Vars_TimeVars
   USE MOD_SnowLayersCombineDivide
   IMPLICIT NONE

   type(SNOW_type)                        :: snow
   integer, parameter                     :: lb = maxsnl + 1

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
      integer,  intent(in)              :: idate(3)
      real(r8), intent(in)              :: deltim

      integer                           :: np, iens, kk, snl_local
      integer                           :: nobs_p                                 ! Number of observations selected for the target patch
      real(r8), allocatable             :: y_p(:)                                 ! Selected observation values
      real(r8), allocatable             :: hx_p(:,:)                              ! Forecast ensemble H(x)
      real(r8), allocatable             :: r_p(:)                                 ! Localized observation error variances
      real(r8)                          :: trans(DEF_DA_ENS_NUM, DEF_DA_ENS_NUM)  ! LETKF ensemble transform matrix
      real(r8)                          :: state_f(1, DEF_DA_ENS_NUM)             ! Forecast snow depth [m]
      real(r8)                          :: state_a(1, DEF_DA_ENS_NUM)             ! Transformed snow depth [m]
      real(r8)                          :: old_scv_ens(DEF_DA_ENS_NUM)            ! Forecast SWE [mm]
      real(r8)                          :: current_rho                            ! Existing bulk snow density [kg/m3]
      real(r8)                          :: bifall                                 ! Fresh snow density [kg/m3]
      real(r8)                          :: patch_tair                             ! Patch air temperature [K]
      real(r8)                          :: t_for_bifall_degC                      ! Limited air temperature for fresh snow density [degC]
      real(r8)                          :: depth_before                           ! Total snow-layer thickness before analysis [m]
      real(r8)                          :: mass_before                            ! Total snow-layer ice and liquid water mass before analysis [kg/m2]
      real(r8)                          :: depth_scale                            ! Scaling factor for snow-layer thickness [-]
      real(r8)                          :: mass_scale                             ! Scaling factor for snow-layer ice and liquid water mass [-]
      real(r8), parameter               :: thin_snow = 0.01_r8
      real(r8), parameter               :: snow_eps = 1.0e-5_r8
      real(r8)                          :: zi_snow_local(lb-1:0)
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

            ! Transform snow depth and enforce nonnegative values.
            state_f(1,:) = snowdp_ens(1:DEF_DA_ENS_NUM,np)
            old_scv_ens = scv_ens(1:DEF_DA_ENS_NUM,np)
            CALL dgemm('N', 'N', 1, DEF_DA_ENS_NUM, DEF_DA_ENS_NUM, &
               1.0_r8, state_f, 1, trans, DEF_DA_ENS_NUM,           &
               0.0_r8, state_a, 1)
            state_a = max(0.0_r8, state_a)

            ! Estimate new snow density as in CoLM.
            patch_tair = forc_t(np)
            IF (patch_tair > tfrz + 2.0_r8) THEN
               bifall = 50.0_r8 + 1.7_r8*(17.0_r8)**1.5_r8
            ELSEIF (patch_tair > tfrz - 15.0_r8) THEN
               bifall = 50.0_r8 + 1.7_r8*(patch_tair - tfrz + 15.0_r8)**1.5_r8
            ELSE
               t_for_bifall_degC = max(patch_tair - tfrz, -57.55_r8)
               bifall = -(50.0_r8/15.0_r8 + 0.0333_r8*15.0_r8)*t_for_bifall_degC &
                        - 0.0333_r8*t_for_bifall_degC**2
            ENDIF

            ! Update snow depth, SWE and snow-layer states.
            DO iens = 1, DEF_DA_ENS_NUM
               snowdp_ens(iens,np) = state_a(1,iens)

               ! Update SWE using the existing or new snow density.
               IF (snowdp_ens(iens,np) > snow_eps) THEN
                  IF (state_f(1,iens) > snow_eps .and. old_scv_ens(iens) > 0.0_r8) THEN
                     current_rho = old_scv_ens(iens) / state_f(1,iens)
                     current_rho = max(50.0_r8, min(900.0_r8, current_rho))
                     scv_ens(iens,np) = snowdp_ens(iens,np) * current_rho
                  ELSE
                     scv_ens(iens,np) = snowdp_ens(iens,np) * bifall
                  ENDIF
               ELSE
                  snowdp_ens(iens,np) = 0.0_r8
                  scv_ens(iens,np) = 0.0_r8
               ENDIF

               ! Diagnose existing snow nodes.
               snl_local = -count(wice_soisno_ens(lb:0,iens,np) + &
                                  wliq_soisno_ens(lb:0,iens,np) > 0.0_r8)

               IF (snowdp_ens(iens,np) < thin_snow) THEN
                  ! Retain bulk snow storage without explicit snow nodes.
                  snl_local = 0
               ELSEIF (snl_local < 0) THEN
                  ! Scale existing snow layers.
                  depth_before = sum(dz_sno_ens(snl_local+1:0,iens,np))
                  mass_before = sum(wice_soisno_ens(snl_local+1:0,iens,np) + &
                                    wliq_soisno_ens(snl_local+1:0,iens,np))
                  IF (depth_before <= 0.0_r8 .or. mass_before <= 0.0_r8) THEN
                     snowdp_ens(iens,np) = state_f(1,iens)
                     scv_ens(iens,np) = old_scv_ens(iens)
                     CYCLE
                  ENDIF
                  depth_scale = snowdp_ens(iens,np) / depth_before
                  mass_scale = scv_ens(iens,np) / mass_before
                  dz_sno_ens(snl_local+1:0,iens,np) = dz_sno_ens(snl_local+1:0,iens,np) * depth_scale
                  wice_soisno_ens(snl_local+1:0,iens,np) = wice_soisno_ens(snl_local+1:0,iens,np) * mass_scale
                  wliq_soisno_ens(snl_local+1:0,iens,np) = wliq_soisno_ens(snl_local+1:0,iens,np) * mass_scale
               ELSE
                  ! Initialize a new snow node.
                  snl_local = -1
                  dz_sno_ens(0,iens,np) = snowdp_ens(iens,np)
                  wice_soisno_ens(0,iens,np) = scv_ens(iens,np)
                  wliq_soisno_ens(0,iens,np) = 0.0_r8
                  t_soisno_ens(0,iens,np) = min(tfrz, forc_t(np))
               ENDIF

               ! Clear unused snow nodes.
               IF (snl_local > maxsnl) THEN
                  dz_sno_ens(lb:snl_local,iens,np) = 0.0_r8
                  wice_soisno_ens(lb:snl_local,iens,np) = 0.0_r8
                  wliq_soisno_ens(lb:snl_local,iens,np) = 0.0_r8
                  t_soisno_ens(lb:snl_local,iens,np) = 0.0_r8
               ENDIF

               ! Reconstruct snow-layer geometry and divide snow layers.
               zi_snow_local = 0.0_r8
               z_sno_ens(lb:0,iens,np) = 0.0_r8
               IF (snl_local < 0) THEN
                  DO kk = 0, snl_local+1, -1
                     zi_snow_local(kk-1) = zi_snow_local(kk) - dz_sno_ens(kk,iens,np)
                     z_sno_ens(kk,iens,np) = 0.5_r8*(zi_snow_local(kk-1) + zi_snow_local(kk))
                  ENDDO
                  CALL snowlayersdivide(lb, snl_local, &
                     z_sno_ens(lb:0,iens,np), &
                     dz_sno_ens(lb:0,iens,np), &
                     zi_snow_local, &
                     wliq_soisno_ens(lb:0,iens,np), &
                     wice_soisno_ens(lb:0,iens,np), &
                     t_soisno_ens(lb:0,iens,np))
               ENDIF
            ENDDO

            ! Offset the SWE increment with aquifer storage.
            wa_ens(1:DEF_DA_ENS_NUM,np) = wa_ens(1:DEF_DA_ENS_NUM,np) - &
               (scv_ens(1:DEF_DA_ENS_NUM,np) - old_scv_ens)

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
      IF (allocated(snow%cfgs      )) deallocate(snow%cfgs      )
      IF (allocated(snow%mr%sensors)) deallocate(snow%mr%sensors)
      IF (allocated(snow%mr%cfgs   )) deallocate(snow%mr%cfgs   )

      snow%mr%nsensor = 0
      snow%use_mr = .false.

   END SUBROUTINE end_DA_SNOW

!-----------------------------------------------------------------------------
END MODULE MOD_DA_Assim_SNOW
#endif

