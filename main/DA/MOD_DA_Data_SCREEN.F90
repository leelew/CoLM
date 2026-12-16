#include <define.h>

#ifdef DataAssimilation
MODULE MOD_DA_Data_SCREEN
!-----------------------------------------------------------------------------
! DESCRIPTION:
!   Observation handling for 2 m temperature and humidity data assimilation.
!
! WORKFLOW:
!   1. Init: Configure INSITU observation streams and initialize the source
!      module. Store observation search and localization parameters.
!   2. Forward: Call INSITU to read observations and compute matching H(x).
!      For assimilation, INSITU combines records from all configured streams.
!   3. Prepare: Select nearby valid observations for each target patch and
!      convert error standard deviations to localized variances for LETKF.
!   4. Save: Copy INSITU model-space H(x) into the shared diagnostic arrays.
!   5. Clear: Release current observations, local mappings, and H(x), retaining
!      source configurations for subsequent forward calls.
!
! SUPPORTED:
!   INSITU:
!      SYNOP observations of 2 m temperature (T2M) and relative humidity
!      (RH2M) for the T2M and Q2M analysis targets, respectively.
!
! HISTORY:
!   Lu Li, 11/2026: DA v1.0
!-----------------------------------------------------------------------------
   USE MOD_Precision
   USE MOD_LandPatch
   USE MOD_Namelist
   USE MOD_SPMD_Task
   USE MOD_Vars_Global
   USE MOD_Vars_TimeInvariants
   USE MOD_DA_Data_INSITU
   USE MOD_DA_Vars_TimeVars
   IMPLICIT NONE

!-----------------------------------------------------------------------------
! Observation collection for one 2 m analysis target
!-----------------------------------------------------------------------------
   type :: SCREEN_type

      type(SCREEN_config_type), allocatable :: cfgs(:)                           ! Observation stream configurations

      real(r8)                              :: dres                              ! Observation search half-width [degrees]
      real(r8)                              :: locr                              ! Gaussian localization length scale [km]
      real(r8)                              :: infl                              ! Ensemble covariance inflation factor [-]

      type(INSITU_set_type)                 :: insitu                            ! Station observations and ensemble H(x)

   CONTAINS

      procedure                             :: init       => SCREEN_type_init    ! Configure sources and assimilation parameters
      procedure                             :: forward    => SCREEN_type_forward ! Compute model- and observation-space H(x) from enabled sources
      procedure                             :: save       => SCREEN_type_save    ! Copy model-space H(x) into shared diagnostics
      procedure                             :: clear      => SCREEN_type_clear   ! Clear time-step data while retaining configurations
      procedure                             :: prepare    => SCREEN_type_prepare ! Select nearby observations and localize error variances

   END type SCREEN_type

   type :: SCREEN_config_type

      character(len=16)                     :: source_name
      character(len=32)                     :: sensor_name
      character(len=16)                     :: var_name
      integer                               :: istream

   END type SCREEN_config_type

!-----------------------------------------------------------------------------

CONTAINS

!-----------------------------------------------------------------------------

   SUBROUTINE SCREEN_type_init(this, configs)

!-----------------------------------------------------------------------------
      class(SCREEN_type), intent(inout)     :: this
      type(SCREEN_config_type), intent(in)  :: configs(:)

      type(INSITU_config_type), allocatable :: insitu_configs(:)
!-----------------------------------------------------------------------------
      this%cfgs = pack(configs, configs%source_name == 'SITE')
      this%dres = DEF_DA_ASSIM_TQ_DRES
      this%locr = DEF_DA_ASSIM_TQ_LOCR
      this%infl = DEF_DA_ASSIM_TQ_INFL

      ! Configure the station source for site streams.
      allocate(insitu_configs(size(this%cfgs)))
      insitu_configs%source_name = this%cfgs%source_name
      insitu_configs%sensor_name = this%cfgs%sensor_name
      insitu_configs%var_name    = this%cfgs%var_name
      CALL this%insitu%init(insitu_configs)

   END SUBROUTINE SCREEN_type_init

!-----------------------------------------------------------------------------

   SUBROUTINE SCREEN_type_forward(this, idate, deltim)

!-----------------------------------------------------------------------------
      class(SCREEN_type), intent(inout)     :: this
      integer, intent(in)                   :: idate(3)
      real(r8), intent(in)                  :: deltim
!-----------------------------------------------------------------------------
      CALL this%insitu%forward(idate, deltim)

   END SUBROUTINE SCREEN_type_forward

!-----------------------------------------------------------------------------

   SUBROUTINE SCREEN_type_clear(this)

!-----------------------------------------------------------------------------
      class(SCREEN_type), intent(inout)     :: this
!-----------------------------------------------------------------------------
      CALL this%insitu%clear()

   END SUBROUTINE SCREEN_type_clear

!-----------------------------------------------------------------------------

   SUBROUTINE SCREEN_type_save(this, is_analysis)

!-----------------------------------------------------------------------------
      class(SCREEN_type), intent(in)        :: this
      logical, intent(in)                   :: is_analysis

      integer                               :: i
      integer                               :: is
      integer                               :: np
      logical                               :: valid_hx
!-----------------------------------------------------------------------------
      IF (.not. p_is_worker .or. numpatch == 0) RETURN

      DO i = 1, this%insitu%nsensor
         is = this%cfgs(i)%istream
         IF (is_analysis) THEN
            hx_a_ens(is,:,:) = spval
            hx_a(is,:) = spval
         ELSE
            hx_ol(is,:) = spval
            hx_f_ens(is,:,:) = spval
            hx_f(is,:) = spval
         ENDIF

         IF (this%insitu%sensors(i)%y%nobs == 0) CYCLE

         DO np = 1, numpatch
            IF (.not. DEF_DA) THEN
               hx_ol(is,np) = this%insitu%sensors(i)%hx_model(0,np)
               CYCLE
            ENDIF
            valid_hx = all(this%insitu%sensors(i)%hx_model(1:DEF_DA_ENS_NUM,np) /= spval)
            IF (is_analysis) THEN
               hx_a_ens(is,1:DEF_DA_ENS_NUM,np) = this%insitu%sensors(i)%hx_model(1:DEF_DA_ENS_NUM,np)
               IF (valid_hx) hx_a(is,np) = &
                  sum(this%insitu%sensors(i)%hx_model(1:DEF_DA_ENS_NUM,np)) / DEF_DA_ENS_NUM
            ELSE
               hx_ol(is,np) = this%insitu%sensors(i)%hx_model(0,np)
               hx_f_ens(is,1:DEF_DA_ENS_NUM,np) = this%insitu%sensors(i)%hx_model(1:DEF_DA_ENS_NUM,np)
               IF (valid_hx) hx_f(is,np) = &
                  sum(this%insitu%sensors(i)%hx_model(1:DEF_DA_ENS_NUM,np)) / DEF_DA_ENS_NUM
            ENDIF
         ENDDO
      ENDDO

   END SUBROUTINE SCREEN_type_save

!-----------------------------------------------------------------------------

   SUBROUTINE SCREEN_type_prepare(this, np, nobs_p, y_p, hx_p, r_p)

!-----------------------------------------------------------------------------
      class(SCREEN_type),     intent(in)    :: this
      integer,                intent(in)    :: np
      integer,                intent(out)   :: nobs_p
      real(r8), allocatable,  intent(out)   :: y_p(:)
      real(r8), allocatable,  intent(out)   :: hx_p(:,:)
      real(r8), allocatable,  intent(out)   :: r_p(:)

      integer                               :: iens, iobs
      real(r8)                              :: lat_p, lon_p, dlat, dlon
      logical,  allocatable                 :: valid(:)
      real(r8), allocatable                 :: lat(:), lon(:), dist(:), hav(:)
!-----------------------------------------------------------------------------
      nobs_p = 0
      IF (this%insitu%nobs == 0) RETURN
      lat_p = patchlatr(np)*180.0_r8/pi
      lon_p = patchlonr(np)*180.0_r8/pi

      ! All source records are globally available before this local search.
      allocate(valid(this%insitu%nobs))
      DO iobs = 1, this%insitu%nobs
         dlat = abs(this%insitu%lat(iobs) - lat_p)
         dlon = modulo(abs(this%insitu%lon(iobs) - lon_p), 360.0_r8)
         IF (dlon > 180.0_r8) dlon = 360.0_r8 - dlon
         valid(iobs) = dlat < this%dres .and. dlon < this%dres .and. &
            this%insitu%y(iobs) /= spval .and. all(this%insitu%hx_obs(iobs,:) /= spval)
      ENDDO
      nobs_p = count(valid)
      IF (nobs_p == 0) RETURN

      allocate(y_p(nobs_p), hx_p(nobs_p,DEF_DA_ENS_NUM), r_p(nobs_p))
      allocate(lat(nobs_p), lon(nobs_p), dist(nobs_p), hav(nobs_p))
      y_p = pack(this%insitu%y, valid)
      DO iens = 1, DEF_DA_ENS_NUM
         hx_p(:,iens) = pack(this%insitu%hx_obs(:,iens), valid)
      ENDDO
      r_p = pack(this%insitu%sigma, valid)
      lat = pack(this%insitu%lat, valid)
      lon = pack(this%insitu%lon, valid)

      ! Convert the error standard deviation to variance, then inflate R.
      hav = sin((lat*pi/180.0_r8 - patchlatr(np))/2.0_r8)**2 + &
         cos(lat*pi/180.0_r8)*cos(patchlatr(np))* &
         sin((lon*pi/180.0_r8 - patchlonr(np))/2.0_r8)**2
      dist = 2.0_r8*6378.1_r8*asin(sqrt(max(0.0_r8,min(1.0_r8,hav))))
      r_p = r_p**2 / max(exp(-(dist**2)/(2.0_r8*this%locr**2)), 1.0e-6_r8)

   END SUBROUTINE SCREEN_type_prepare

!-----------------------------------------------------------------------------
END MODULE MOD_DA_Data_SCREEN
#endif
