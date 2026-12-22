#include <define.h>

#ifdef DataAssimilation
MODULE MOD_DA_Target_SNOW
!-----------------------------------------------------------------------------
! DESCRIPTION:
!   Observation handling for snow data assimilation.
!
! WORKFLOW:
!   1. Init: Group stream configurations by source and initialize the source
!      module. Store observation search and localization parameters.
!   2. Forward: Prepare optical observations and H(x), then concatenate the
!      observations, error standard deviations, and matching ensemble H(x).
!   3. Prepare: Select nearby valid observations for each target patch and
!      convert error standard deviations to localized variances for LETKF.
!   4. Save: Copy optical model-space H(x) into the shared diagnostic arrays.
!   5. Clear: Release current observations and H(x), retaining configurations
!      and spatial mappings for subsequent forward calls.
!
! SUPPORTED:
!   OPT_fSCA:
!      Fractional snow-covered area (fSCA) retrieved from 
!      optical satellite observations.
!   SITE_SD:
!      Snow depth (SD) and its error standard deviation [m].
!
! HISTORY:
!   Zhuo Wang, 11/2026: DA v1.0
!-----------------------------------------------------------------------------
   USE MOD_Precision
   USE MOD_Namelist
   USE MOD_Pixelset
   USE MOD_Vars_Global
   USE MOD_Vars_TimeInvariants
   USE MOD_DA_Source_OPT
   USE MOD_DA_Source_SITE
   USE MOD_DA_Vars_TimeVars
   IMPLICIT NONE

!-----------------------------------------------------------------------------
! Observation collection for snow-depth assimilation.
!-----------------------------------------------------------------------------
   type :: SNOW_type

      type(SNOW_config_type), allocatable  :: cfgs(:)                         ! Configuration for each observation stream
      logical                              :: use_opt = .false.               ! Include optical observations

      real(r8)                             :: dres                            ! Observation search radius in latitude and longitude [deg]
      real(r8)                             :: locr                            ! Gaussian localization length scale [km]
      real(r8)                             :: infl                            ! Background error covariance inflation factor

      type(SITE_set_type)                :: site                          ! Station snow depth and ensemble H(x)
      type(OPT_set_type)                   :: opt                             ! Optical observations and ensemble H(x)

      integer                              :: nobs = 0                        ! Total number of observations across enabled sources
      real(r8), allocatable                :: lat(:)                          ! Observation latitudes [deg]
      real(r8), allocatable                :: lon(:)                          ! Observation longitudes [deg]
      real(r8), allocatable                :: y(:)                            ! Fractional snow cover [0-1] or depth [m]
      real(r8), allocatable                :: hx_obs(:,:)                     ! Observation-space ensemble H(x)
      real(r8), allocatable                :: sigma(:)                        ! Observation error standard deviations

   CONTAINS

      procedure                            :: init       => Target_SNOW_init    ! Configure enabled sources and assimilation parameters
      procedure                            :: forward    => Target_SNOW_forward ! Compute model- and observation-space H(x)
      procedure                            :: save       => Target_SNOW_save    ! Save forecast or analysis H(x) for optical streams
      procedure                            :: clear      => Target_SNOW_clear   ! Clear current observations and H(x)
      procedure                            :: concat     => Target_SNOW_concat  ! Combine observations and matching ensemble H(x)
      procedure                            :: prepare    => Target_SNOW_prepare ! Prepare the local observation package for LETKF
   END type SNOW_type

   type :: SNOW_config_type

      character(len=16)                    :: source_name
      character(len=32)                    :: sensor_name
      character(len=16)                    :: var_name
      integer                              :: istream

   END type SNOW_config_type

!-----------------------------------------------------------------------------

CONTAINS

!-----------------------------------------------------------------------------

   SUBROUTINE Target_SNOW_init(this, configs)

!-----------------------------------------------------------------------------
      class(SNOW_type),      intent(inout)  :: this
      type(SNOW_config_type), intent(in)    :: configs(:)

      integer                               :: i, iopt, nopt
      type(SITE_config_type), allocatable :: sites(:)
      type(OPT_config_type), allocatable    :: opt_configs(:)
!-----------------------------------------------------------------------------
      CALL this%clear()
      IF (allocated(this%cfgs)) deallocate(this%cfgs)

      this%use_opt = .false.
      this%dres = DEF_DA_ASSIM_SNOW_DRES
      this%locr = DEF_DA_ASSIM_SNOW_LOCR
      this%infl = DEF_DA_ASSIM_SNOW_INFL

      allocate(this%cfgs(size(configs)))
      this%cfgs = configs

      ! Initialize optical satellite observation streams.
      nopt = count(configs%source_name == 'OPT')
      IF (nopt > 0) THEN
         this%use_opt = .true.
         allocate(opt_configs(nopt))
         iopt = 0
         DO i = 1, size(configs)
            IF (configs(i)%source_name /= 'OPT') CYCLE
            iopt = iopt + 1
            opt_configs(iopt)%source_name = configs(i)%source_name
            opt_configs(iopt)%sensor_name = configs(i)%sensor_name
            opt_configs(iopt)%var_name    = configs(i)%var_name
            opt_configs(iopt)%istream     = configs(i)%istream
         ENDDO
         CALL this%opt%init(opt_configs)
         deallocate(opt_configs)
      ENDIF

      ! Preserve station order within the SNOW streams.
      allocate(sites(size(configs)))
      sites%source_name = configs%source_name
      sites%sensor_name = configs%sensor_name
      sites%var_name    = configs%var_name
      CALL this%site%init(pack(sites, (sites%source_name == 'SITE' .or. &
         sites%source_name == 'site') .and. sites%var_name == 'SD'))

   END SUBROUTINE Target_SNOW_init

!-----------------------------------------------------------------------------

   SUBROUTINE Target_SNOW_clear(this)
!-----------------------------------------------------------------------------
      class(SNOW_type), intent(inout)      :: this
!-----------------------------------------------------------------------------
      this%nobs = 0
      IF (allocated(this%lat   )) deallocate(this%lat   )
      IF (allocated(this%lon   )) deallocate(this%lon   )
      IF (allocated(this%y     )) deallocate(this%y     )
      IF (allocated(this%hx_obs)) deallocate(this%hx_obs)
      IF (allocated(this%sigma )) deallocate(this%sigma )

      CALL this%opt%clear()
      CALL this%site%clear()

   END SUBROUTINE Target_SNOW_clear

!-----------------------------------------------------------------------------

   SUBROUTINE Target_SNOW_concat(this)
!-----------------------------------------------------------------------------
      class(SNOW_type), intent(inout)      :: this

      integer                              :: n
      integer                              :: offset
!-----------------------------------------------------------------------------
      this%nobs = 0
      IF (allocated(this%lat   )) deallocate(this%lat   )
      IF (allocated(this%lon   )) deallocate(this%lon   )
      IF (allocated(this%y     )) deallocate(this%y     )
      IF (allocated(this%hx_obs)) deallocate(this%hx_obs)
      IF (allocated(this%sigma )) deallocate(this%sigma )

      ! Count observations from all enabled sources.
      IF (this%use_opt) this%nobs = this%nobs + this%opt%nobs
      IF (this%site%nobs > 0) this%nobs = this%nobs + this%site%nobs
      IF (this%nobs == 0) RETURN

      allocate(this%lat   (this%nobs))
      allocate(this%lon   (this%nobs))
      allocate(this%y     (this%nobs))
      allocate(this%hx_obs(this%nobs, DEF_DA_ENS_NUM))
      allocate(this%sigma (this%nobs))

      ! Concatenate observations from all enabled sources.
      offset = 0
      IF (this%use_opt) THEN
         n = this%opt%nobs
         IF (n > 0) THEN
            this%lat   (offset+1:offset+n)   = this%opt%lat
            this%lon   (offset+1:offset+n)   = this%opt%lon
            this%y     (offset+1:offset+n)   = this%opt%y
            this%hx_obs(offset+1:offset+n,:) = this%opt%hx_obs
            this%sigma (offset+1:offset+n)   = this%opt%sigma
            offset = offset + n
         ENDIF
      ENDIF
      IF (this%site%nobs > 0) THEN
         n = this%site%nobs
         this%lat   (offset+1:offset+n)   = this%site%lat
         this%lon   (offset+1:offset+n)   = this%site%lon
         this%y     (offset+1:offset+n)   = this%site%y
         this%hx_obs(offset+1:offset+n,:) = this%site%hx_obs
         this%sigma (offset+1:offset+n)   = this%site%sigma
         offset = offset + n
      ENDIF

   END SUBROUTINE Target_SNOW_concat

!-----------------------------------------------------------------------------

   SUBROUTINE Target_SNOW_forward(this, idate, deltim)
!-----------------------------------------------------------------------------
      class(SNOW_type), intent(inout)      :: this
      integer,          intent(in)         :: idate(3)
      real(r8),         intent(in)         :: deltim
!-----------------------------------------------------------------------------
      IF (this%use_opt) CALL this%opt%forward(idate, deltim)
      IF (this%site%nsensor > 0) CALL this%site%forward(idate, deltim)
      CALL this%concat()

   END SUBROUTINE Target_SNOW_forward

!-----------------------------------------------------------------------------

   SUBROUTINE Target_SNOW_save(this, is_analysis)
!-----------------------------------------------------------------------------
      class(SNOW_type), target, intent(in) :: this
      logical,                 intent(in)  :: is_analysis

      integer                              :: istream, is, iopt, isite, np
      real(r8), pointer                    :: hx(:,:)
      logical                              :: valid_hx
!-----------------------------------------------------------------------------
      IF (.not. p_is_worker .or. numpatch == 0) RETURN

      DO istream = 1, size(this%cfgs)
         is = this%cfgs(istream)%istream
         IF (is_analysis) THEN
            hx_a_ens(is,:,:) = spval
            hx_a    (is,:)   = spval
         ELSE
            hx_ol   (is,:)   = spval
            hx_f_ens(is,:,:) = spval
            hx_f    (is,:)   = spval
         ENDIF
      ENDDO

      iopt = 0
      isite = 0
      DO istream = 1, size(this%cfgs)
         is = this%cfgs(istream)%istream
         SELECT CASE (trim(this%cfgs(istream)%source_name))
         CASE ('OPT')
            iopt = iopt + 1
            IF (this%opt%sensors(iopt)%y%nobs == 0) CYCLE
            IF (.not. allocated(this%opt%sensors(iopt)%hx_model)) CYCLE
            hx => this%opt%sensors(iopt)%hx_model
         CASE ('SITE', 'site')
            IF (trim(this%cfgs(istream)%var_name) /= 'SD') CYCLE
            isite = isite + 1
            IF (this%site%sensors(isite)%y%nobs == 0) CYCLE
            IF (.not. allocated(this%site%sensors(isite)%hx_model)) CYCLE
            hx => this%site%sensors(isite)%hx_model
         CASE DEFAULT
            CYCLE
         END SELECT

         IF (.not. is_analysis) hx_ol(is,:) = hx(0,:)
         IF (.not. DEF_DA) CYCLE

         DO np = 1, numpatch
            valid_hx = all(hx(1:DEF_DA_ENS_NUM,np) /= spval)
            IF (is_analysis) THEN
               hx_a_ens(is,:,np) = hx(1:DEF_DA_ENS_NUM,np)
               IF (valid_hx) hx_a(is,np) = &
                  sum(hx(1:DEF_DA_ENS_NUM,np)) / DEF_DA_ENS_NUM
            ELSE
               hx_f_ens(is,:,np) = hx(1:DEF_DA_ENS_NUM,np)
               IF (valid_hx) hx_f(is,np) = &
                  sum(hx(1:DEF_DA_ENS_NUM,np)) / DEF_DA_ENS_NUM
            ENDIF
         ENDDO
      ENDDO

   END SUBROUTINE Target_SNOW_save

!-----------------------------------------------------------------------------

   SUBROUTINE Target_SNOW_prepare(this, np, nobs_p, y_p, hx_p, r_p)
!-----------------------------------------------------------------------------
      class(SNOW_type),       intent(in)  :: this
      integer,                intent(in)  :: np
      integer,                intent(out) :: nobs_p
      real(r8), allocatable,  intent(out) :: y_p(:)
      real(r8), allocatable,  intent(out) :: hx_p(:,:)
      real(r8), allocatable,  intent(out) :: r_p(:)

      integer                             :: iens, iobs
      real(r8)                            :: lat_p, lon_p, dlat, dlon
      logical, allocatable                :: valid(:)
      real(r8), allocatable               :: lat(:), lon(:), dist(:), hav(:)
!-----------------------------------------------------------------------------
      nobs_p = 0
      lat_p = patchlatr(np)*180.0_r8/pi
      lon_p = patchlonr(np)*180.0_r8/pi

      ! All source records are globally available before this local search.
      allocate(valid(this%nobs))
      valid = .false.
      DO iobs = 1, this%nobs
         dlat = abs(this%lat(iobs) - lat_p)
         dlon = modulo(abs(this%lon(iobs) - lon_p), 360.0_r8)
         IF (dlon > 180.0_r8) dlon = 360.0_r8 - dlon
         valid(iobs) = dlat < this%dres .and. dlon < this%dres .and. &
            this%y(iobs) /= spval .and. &
            this%y(iobs) >= 0.0_r8 .and. &
            (iobs > this%opt%nobs .or. this%y(iobs) <= 1.0_r8) .and. &
            this%sigma(iobs) /= spval .and. this%sigma(iobs) > 0.0_r8 .and. &
            all(this%hx_obs(iobs,:) /= spval)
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

      ! Convert the error standard deviation to variance, then inflate R.
      hav = sin((lat*pi/180.0_r8 - patchlatr(np))/2.0_r8)**2 + &
         cos(lat*pi/180.0_r8)*cos(patchlatr(np))* &
         sin((lon*pi/180.0_r8 - patchlonr(np))/2.0_r8)**2
      dist = 2.0_r8*6378.1_r8*asin(sqrt(max(0.0_r8,min(1.0_r8,hav))))
      r_p = r_p**2 / max(exp(-(dist**2)/(2.0_r8*this%locr**2)), 1.0e-6_r8)

   END SUBROUTINE Target_SNOW_prepare

!-----------------------------------------------------------------------------
END MODULE MOD_DA_Target_SNOW
#endif
