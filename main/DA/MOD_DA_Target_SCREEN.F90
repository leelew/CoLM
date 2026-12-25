#include <define.h>

#ifdef DataAssimilation
MODULE MOD_DA_Target_SCREEN
!-----------------------------------------------------------------------------
! DESCRIPTION:
!   Observation handling for 2 m temperature and humidity data assimilation.
!
! WORKFLOW:
!   1. Init: Group stream configurations by source and initialize the source
!      module. Store observation search and localization parameters.
!   2. Forward: Call enabled sources to prepare observations and H(x), then
!      concatenate observations, error standard deviations, locations, and
!      matching ensemble H(x) in a consistent record order.
!   3. Prepare: Select nearby valid observations for each target patch and
!      convert error standard deviations to localized variances for LETKF.
!   4. Save: Copy SITE model-space H(x) into the shared diagnostic arrays.
!   5. Clear: Release current observations and H(x), retaining source
!      configurations for subsequent forward calls.
!
! SUPPORTED:
!   SITE:
!      Station observations of 2 m temperature (T2M) and relative humidity
!      (RH2M), such as SYNOP records.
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
   USE MOD_DA_Source_SITE
   USE MOD_DA_Vars_TimeVars
   IMPLICIT NONE

!-----------------------------------------------------------------------------
! Observation collection for one 2 m analysis target
!-----------------------------------------------------------------------------
   type :: SCREEN_type

      type(SCREEN_config_type), allocatable :: cfgs(:)                           ! Observation stream configurations

      logical                               :: use_site = .false.                 ! Include site observations

      real(r8)                              :: dres                              ! Observation search half-width [degrees]
      real(r8)                              :: locr                              ! Gaussian localization length scale [km]
      real(r8)                              :: infl                              ! Ensemble covariance inflation factor [-]

      type(SITE_set_type)                   :: site                              ! Station observations and ensemble H(x)

      integer                               :: nobs = 0                          ! Total number of observations
      real(r8), allocatable                 :: lat(:)                            ! Observation latitudes [deg]
      real(r8), allocatable                 :: lon(:)                            ! Observation longitudes [deg]
      real(r8), allocatable                 :: y(:)                              ! Observed values
      real(r8), allocatable                 :: hx_obs(:,:)                       ! Observation-space ensemble H(x)
      real(r8), allocatable                 :: sigma(:)                          ! Observation error standard deviations

   CONTAINS

      procedure                             :: init       => SCREEN_init
      procedure                             :: forward    => SCREEN_forward
      procedure                             :: save       => SCREEN_save
      procedure                             :: clear      => SCREEN_clear
      procedure                             :: concat     => SCREEN_concat
      procedure                             :: prepare    => SCREEN_prepare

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

   SUBROUTINE SCREEN_init(this, configs)

!-----------------------------------------------------------------------------
      class(SCREEN_type), intent(inout)     :: this
      type(SCREEN_config_type), intent(in)  :: configs(:)

      integer                               :: nsite
      type(SITE_config_type), allocatable   :: site_configs(:)
      logical, allocatable                  :: site_mask(:)
!-----------------------------------------------------------------------------
      CALL this%clear()
      this%cfgs = configs
      this%dres = DEF_DA_ASSIM_SCREEN_DRES
      this%locr = DEF_DA_ASSIM_SCREEN_LOCR
      this%infl = DEF_DA_ASSIM_SCREEN_INFL

      site_mask = configs%source_name == 'SITE'
      nsite = count(site_mask)
      this%use_site = nsite > 0

      allocate(site_configs(nsite))
      site_configs%source_name = pack(configs%source_name, site_mask)
      site_configs%sensor_name = pack(configs%sensor_name, site_mask)
      site_configs%var_name    = pack(configs%var_name, site_mask)
      site_configs%istream     = pack(configs%istream, site_mask)
      CALL this%site%init(site_configs)
      deallocate(site_configs)

   END SUBROUTINE SCREEN_init

!-----------------------------------------------------------------------------

   SUBROUTINE SCREEN_clear(this)

!-----------------------------------------------------------------------------
      class(SCREEN_type), intent(inout)     :: this
!-----------------------------------------------------------------------------
      this%nobs = 0
      IF (allocated(this%lat   )) deallocate(this%lat   )
      IF (allocated(this%lon   )) deallocate(this%lon   )
      IF (allocated(this%y     )) deallocate(this%y     )
      IF (allocated(this%hx_obs)) deallocate(this%hx_obs)
      IF (allocated(this%sigma )) deallocate(this%sigma )

      CALL this%site%clear()

   END SUBROUTINE SCREEN_clear

!-----------------------------------------------------------------------------

   SUBROUTINE SCREEN_concat(this)

!-----------------------------------------------------------------------------
      class(SCREEN_type), intent(inout)     :: this
!-----------------------------------------------------------------------------
      IF (allocated(this%lat   )) deallocate(this%lat   )
      IF (allocated(this%lon   )) deallocate(this%lon   )
      IF (allocated(this%y     )) deallocate(this%y     )
      IF (allocated(this%hx_obs)) deallocate(this%hx_obs)
      IF (allocated(this%sigma )) deallocate(this%sigma )

      this%nobs = this%site%nobs
      IF (this%nobs == 0) RETURN

      allocate(this%lat(this%nobs))
      allocate(this%lon(this%nobs))
      allocate(this%y(this%nobs))
      allocate(this%hx_obs(this%nobs, DEF_DA_ENS_NUM))
      allocate(this%sigma(this%nobs))

      this%lat(:) = this%site%lat
      this%lon(:) = this%site%lon
      this%y(:) = this%site%y
      this%hx_obs(:,:) = this%site%hx_obs
      this%sigma(:) = this%site%sigma

   END SUBROUTINE SCREEN_concat

!-----------------------------------------------------------------------------

   SUBROUTINE SCREEN_forward(this, idate, deltim)

!-----------------------------------------------------------------------------
      class(SCREEN_type), intent(inout)     :: this
      integer, intent(in)                   :: idate(3)
      real(r8), intent(in)                  :: deltim
!-----------------------------------------------------------------------------
      IF (this%use_site) CALL this%site%forward(idate, deltim)
      CALL this%concat()

   END SUBROUTINE SCREEN_forward

!-----------------------------------------------------------------------------

   SUBROUTINE SCREEN_save(this, is_analysis)

!-----------------------------------------------------------------------------
      class(SCREEN_type), intent(in)        :: this
      logical,            intent(in)        :: is_analysis

      integer                               :: istream, is, isite
!-----------------------------------------------------------------------------
      IF (.not. p_is_worker .or. numpatch == 0) RETURN

      DO istream = 1, size(this%cfgs)
         is = this%cfgs(istream)%istream
         IF (is_analysis) THEN
            hx_a_ens(is,:,:) = spval
            hx_a(is,:) = spval
         ELSE
            hx_ol(is,:) = spval
            hx_f_ens(is,:,:) = spval
            hx_f(is,:) = spval
         ENDIF
      ENDDO

      DO isite = 1, this%site%nsensor
         is = this%site%cfgs(isite)%istream
         IF (this%site%sensors(isite)%y%nobs == 0) CYCLE

         ASSOCIATE (hx => this%site%sensors(isite)%hx_model)
            hx_ol(is,:) = hx(0,:)
            IF (is_analysis) THEN
               hx_a_ens(is,:,:) = hx(1:DEF_DA_ENS_NUM,:)
               WHERE (all(hx(1:DEF_DA_ENS_NUM,:) /= spval, dim=1))
                  hx_a(is,:) = sum(hx(1:DEF_DA_ENS_NUM,:), dim=1) / DEF_DA_ENS_NUM
               ENDWHERE
            ELSEIF (DEF_DA) THEN
               hx_f_ens(is,:,:) = hx(1:DEF_DA_ENS_NUM,:)
               WHERE (all(hx(1:DEF_DA_ENS_NUM,:) /= spval, dim=1))
                  hx_f(is,:) = sum(hx(1:DEF_DA_ENS_NUM,:), dim=1) / DEF_DA_ENS_NUM
               ENDWHERE
            ENDIF
         END ASSOCIATE
      ENDDO

   END SUBROUTINE SCREEN_save

!-----------------------------------------------------------------------------

   SUBROUTINE SCREEN_prepare(this, np, nobs_p, y_p, hx_p, r_p)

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
      lat_p = patchlatr(np)*180.0_r8/pi
      lon_p = patchlonr(np)*180.0_r8/pi

      allocate(valid(this%nobs))
      DO iobs = 1, this%nobs
         dlat = abs(this%lat(iobs) - lat_p)
         dlon = modulo(abs(this%lon(iobs) - lon_p), 360.0_r8)
         IF (dlon > 180.0_r8) dlon = 360.0_r8 - dlon
         valid(iobs) = dlat < this%dres .and. dlon < this%dres .and. &
            this%y(iobs) /= spval .and. all(this%hx_obs(iobs,:) /= spval)
      ENDDO
      nobs_p = count(valid)
      IF (nobs_p == 0) RETURN

      allocate(y_p(nobs_p), hx_p(nobs_p,DEF_DA_ENS_NUM), r_p(nobs_p))
      allocate(lat(nobs_p), lon(nobs_p), dist(nobs_p), hav(nobs_p))
      y_p = pack(this%y, valid)
      DO iens = 1, DEF_DA_ENS_NUM
         hx_p(:,iens) = pack(this%hx_obs(:,iens), valid)
      ENDDO
      r_p = pack(this%sigma, valid)
      lat = pack(this%lat, valid)
      lon = pack(this%lon, valid)

      hav = sin((lat*pi/180.0_r8 - patchlatr(np))/2.0_r8)**2 + &
         cos(lat*pi/180.0_r8)*cos(patchlatr(np))* &
         sin((lon*pi/180.0_r8 - patchlonr(np))/2.0_r8)**2
      dist = 2.0_r8*6378.1_r8*asin(sqrt(max(0.0_r8,min(1.0_r8,hav))))
      r_p = r_p**2 / max(exp(-(dist**2)/(2.0_r8*this%locr**2)), 1.0e-6_r8)

   END SUBROUTINE SCREEN_prepare

!-----------------------------------------------------------------------------
END MODULE MOD_DA_Target_SCREEN
#endif
