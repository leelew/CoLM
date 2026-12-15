#include <define.h>

#ifdef DataAssimilation
MODULE MOD_DA_Assim_SCREEN
!-----------------------------------------------------------------------------
! DESCRIPTION:
!   Screen-level temperature and humidity data assimilation using observations
!
! WORKFLOW:
!   1. Init: Select temperature and humidity observation streams from the
!      namelist and initialize a Data_SCREEN collection for each analysis target.
!   2. Run: Analyze temperature first, then relative humidity. Update
!      specific humidity and retain forecast and analysis fields for ANATQ.
!   3. End: Release station data and screen-level analysis products.
!
! HISTORY:
!   Lu Li, 05/2026: Initial implementation
!   Lu Li, Zhilong Fan, 11/2026: DA v1.0
!-----------------------------------------------------------------------------
   USE MOD_Precision
   USE MOD_LandPatch
   USE MOD_Namelist
   USE MOD_SPMD_Task
   USE MOD_Vars_Global
   USE MOD_Vars_1DForcing
   USE MOD_DA_Data_SCREEN
   USE MOD_DA_EnKF
   USE MOD_DA_Vars_TimeVars
   IMPLICIT NONE

   type(SCREEN_type), private          :: t2m, q2m
   logical                             :: use_t2m, use_q2m
   real(r8), allocatable               :: tref_ens_f(:,:),  tref_ens_a(:,:)
   real(r8), allocatable               :: rhref_ens_f(:,:), rhref_ens_a(:,:)

!-----------------------------------------------------------------------------

CONTAINS

!-----------------------------------------------------------------------------

   SUBROUTINE init_DA_SCREEN()

!-----------------------------------------------------------------------------
      integer                               :: i
      type(SCREEN_config_type), allocatable :: configs(:)
!-----------------------------------------------------------------------------
      allocate(configs(size(DEF_DA_OBS_TARGET)))
      DO i = 1, size(configs)
         configs(i)%source_name = DEF_DA_OBS_SOURCE(i)
         configs(i)%sensor_name = DEF_DA_OBS_SENSOR(i)
         configs(i)%var_name    = DEF_DA_OBS_VAR(i)
         configs(i)%istream     = i
      ENDDO

      CALL t2m%init(pack(configs, DEF_DA_OBS_TARGET == 'T2M'))
      CALL q2m%init(pack(configs, DEF_DA_OBS_TARGET == 'Q2M'))
      use_t2m = t2m%insitu%nsensor > 0
      use_q2m = q2m%insitu%nsensor > 0

   END SUBROUTINE init_DA_SCREEN

!-----------------------------------------------------------------------------

   SUBROUTINE run_DA_SCREEN(idate, deltim)

!-----------------------------------------------------------------------------
      integer,  intent(in)                :: idate(3)
      real(r8), intent(in)                :: deltim

      integer                             :: np, iens, nobs_p
      real(r8)                            :: tc, e, es
      real(r8), allocatable               :: y_p(:), hx_p(:,:), r_p(:)
      real(r8)                            :: trans(DEF_DA_ENS_NUM, DEF_DA_ENS_NUM)
      real(r8)                            :: state_a(DEF_DA_ENS_NUM)
!-----------------------------------------------------------------------------
      ! Analyze temperature at fixed specific humidity.
      CALL t2m%forward(idate, deltim)
      CALL t2m%save(.false.)

      IF (DEF_DA .and. p_is_worker .and. use_t2m) THEN
         IF (.not. allocated(tref_ens_f)) THEN
            allocate(tref_ens_f(0:DEF_DA_ENS_NUM,numpatch), tref_ens_a(0:DEF_DA_ENS_NUM,numpatch))
         ENDIF

         DO np = 1, numpatch
            tref_ens_f(:,np) = tref_ens(:,np)
            IF (patchtype(np) /= 0) CYCLE

            CALL t2m%prepare(np, nobs_p, y_p, hx_p, r_p)
            IF (nobs_p == 0 .or. any(tref_ens_f(1:,np) == spval)) CYCLE

            ! Limit temperature increments to +/-20 K.
            CALL letkf(DEF_DA_ENS_NUM, nobs_p, hx_p, y_p, r_p, t2m%infl, trans)
            state_a = matmul(tref_ens_f(1:,np), trans)
            tref_ens(1:,np) = tref_ens_f(1:,np) + max(-20.0_r8, min(20.0_r8, state_a-tref_ens_f(1:,np)))
         ENDDO
         IF (numpatch > 0) tref_ens_a = tref_ens
      ENDIF

      IF (DEF_DA) THEN
         CALL t2m%forward(idate, deltim)
         CALL t2m%save(.true.)
      ENDIF
      CALL t2m%clear()

      ! Use the updated temperature to establish the RH background.
      IF (p_is_worker .and. numpatch > 0 .and. use_q2m) rhref_ens = spval
      CALL q2m%forward(idate, deltim)
      CALL q2m%save(.false.)

      IF (DEF_DA .and. p_is_worker .and. use_q2m) THEN
         IF (.not. allocated(rhref_ens_f)) THEN
            allocate(rhref_ens_f(0:DEF_DA_ENS_NUM,numpatch), rhref_ens_a(0:DEF_DA_ENS_NUM,numpatch))
         ENDIF

         DO np = 1, numpatch
            rhref_ens_f(:,np) = rhref_ens(:,np)
            IF (patchtype(np) /= 0) CYCLE

            CALL q2m%prepare(np, nobs_p, y_p, hx_p, r_p)
            IF (nobs_p == 0 .or. any(rhref_ens_f(1:,np) == spval)) CYCLE

            ! Limit relative humidity to [0, 1].
            CALL letkf(DEF_DA_ENS_NUM, nobs_p, hx_p, y_p, r_p, q2m%infl, trans)
            state_a = matmul(rhref_ens_f(1:,np), trans)
            rhref_ens(1:,np) = max(0.0_r8, min(1.0_r8, state_a))

            ! Update specific humidity only after a humidity analysis.
            DO iens = 1, DEF_DA_ENS_NUM
               tc = tref_ens(iens,np) - 273.15_r8
               es = 6.112_r8 * exp(17.67_r8*tc/(tc+243.5_r8))
               e = rhref_ens(iens,np)*es
               qref_ens(iens,np) = 0.622_r8*e / (forc_psrf(np)/100.0_r8-0.378_r8*e)
            ENDDO
         ENDDO
         IF (numpatch > 0) rhref_ens_a = rhref_ens
      ENDIF

      IF (DEF_DA) THEN
         CALL q2m%forward(idate, deltim)
         CALL q2m%save(.true.)
      ENDIF
      CALL q2m%clear()

   END SUBROUTINE run_DA_SCREEN

!-----------------------------------------------------------------------------

   SUBROUTINE end_DA_SCREEN()

!-----------------------------------------------------------------------------
      IF (allocated(t2m%cfgs)) deallocate(t2m%cfgs)
      IF (allocated(q2m%cfgs)) deallocate(q2m%cfgs)
      t2m%insitu = INSITU_set_type()
      q2m%insitu = INSITU_set_type()
      IF (allocated(tref_ens_f)) deallocate(tref_ens_f, tref_ens_a)
      IF (allocated(rhref_ens_f)) deallocate(rhref_ens_f, rhref_ens_a)

   END SUBROUTINE end_DA_SCREEN

!-----------------------------------------------------------------------------
END MODULE MOD_DA_Assim_SCREEN
#endif
