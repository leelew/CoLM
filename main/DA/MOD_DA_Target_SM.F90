#include <define.h>

#ifdef DataAssimilation
MODULE MOD_DA_Target_SM
!-----------------------------------------------------------------------------
! DESCRIPTION:
!   Observation handling for soil moisture data assimilation.
!
! WORKFLOW:
!   1. Init: Group stream configurations by source and initialize the source
!      modules. Store observation search and localization parameters.
!   2. Forward: Call enabled sources to prepare observations and H(x). For
!      assimilation, concatenate observations, error standard deviations,
!      locations, and matching ensemble H(x) in a consistent record order.
!   3. Prepare: Select nearby valid observations for each target patch and
!      convert error standard deviations to localized variances for LETKF.
!   4. Save: Copy PM model-space H(x) into the shared diagnostic arrays.
!   5. Clear: Release current observations and H(x), retaining source
!      configurations and spatial mappings for subsequent forward calls.
!
! SUPPORTED:
!   PM_TB:
!      Passive microwave brightness temperatures (TB_H / TB_V).
!   PM_SM:
!      Passive microwave retrieved soil moisture products (SM).
!   ANATQ:
!      Patch-based pseudo-observations derived from 2 m temperature and
!      relative humidity analyses (T2M / RH2M).
!
! HISTORY:
!   Lu Li, 05/2026: First implementation
!   Lu Li, Zhilong Fan, 10/2026: DA v1.0
!-----------------------------------------------------------------------------
   USE MOD_Precision
   USE MOD_Namelist
   USE MOD_SPMD_Task
   USE MOD_Vars_Global
   USE MOD_Vars_TimeInvariants
   USE MOD_DA_Source_PM
   USE MOD_DA_Source_ANATQ
   USE MOD_DA_Vars_TimeVars
   IMPLICIT NONE

!-----------------------------------------------------------------------------
! Observation collection for soil moisture assimilation.
!-----------------------------------------------------------------------------
   type :: SM_type

      type(SM_config_type), allocatable   :: cfgs(:)                        ! Configuration for each observation stream

      logical                             :: use_pm = .false.               ! Include passive microwave observations
      logical                             :: use_anatq = .false.            ! Include temperature and relative humidity pseudo-observations

      real(r8)                            :: dres                           ! Observation search radius in latitude and longitude [deg]
      real(r8)                            :: locr                           ! Gaussian localization length scale [km]
      real(r8)                            :: infl                           ! Background error covariance inflation factor

      type(PM_set_type)                   :: pm                             ! Passive microwave observations and ensemble H(x)
      type(ANATQ_set_type)                :: anatq                          ! Temperature and relative humidity pseudo-observations and ensemble H(x)

      integer                             :: nobs = 0                       ! Total number of observations across enabled sources
      real(r8), allocatable               :: lat(:)                         ! Observation latitudes [deg]
      real(r8), allocatable               :: lon(:)                         ! Observation longitudes [deg]
      real(r8), allocatable               :: y(:)                           ! Observed values or analysis ensemble means
      real(r8), allocatable               :: hx_obs(:,:)                    ! Observation-space ensemble H(x)
      real(r8), allocatable               :: sigma(:)                       ! Observation error standard deviations

   CONTAINS

      procedure                           :: init       => Target_SM_init     ! Configure enabled sources and assimilation parameters
      procedure                           :: forward    => Target_SM_forward  ! Compute model- and observation-space H(x) from enabled sources
      procedure                           :: save       => Target_SM_save     ! Copy PM patch H(x) into forecast or analysis diagnostics
      procedure                           :: clear      => Target_SM_clear    ! Deallocate combined records and clear source observations
      procedure                           :: concat     => Target_SM_concat   ! Combine enabled sources in matching y, hx_obs and sigma order
      procedure                           :: prepare    => Target_SM_prepare  ! Prepare 'data package' used for data assimilation at each patch

   END type SM_type

   type :: SM_config_type

      character(len=16)                   :: source_name
      character(len=32)                   :: sensor_name
      character(len=16)                   :: var_name
      real(r8)                            :: fghz
      integer                             :: istream

   END type SM_config_type

!-----------------------------------------------------------------------------

CONTAINS

!-----------------------------------------------------------------------------

   SUBROUTINE Target_SM_init(this, configs)

!-----------------------------------------------------------------------------
      class(SM_type),       intent(inout) :: this
      type(SM_config_type), intent(in)    :: configs(:)

      integer                             :: i, ipm, npm
      type(PM_config_type), allocatable   :: pm_configs(:)
!-----------------------------------------------------------------------------
      CALL this%clear()
      this%use_pm = .false.
      this%use_anatq = .false.

      allocate(this%cfgs(size(configs)))
      this%cfgs = configs
      this%dres = DEF_DA_ASSIM_SM_DRES
      this%locr = DEF_DA_ASSIM_SM_LOCR
      this%infl = DEF_DA_ASSIM_SM_INFL

      ! Initialize passive microwave observation streams.
      npm = count(configs%source_name == 'PM')
      IF (npm > 0) THEN
         this%use_pm = .true.
         allocate(pm_configs(npm))

         ipm = 0
         DO i = 1, size(configs)
            IF (trim(configs(i)%source_name) == 'PM') THEN
               ipm = ipm + 1
               pm_configs(ipm)%source_name = configs(i)%source_name
               pm_configs(ipm)%sensor_name = configs(i)%sensor_name
               pm_configs(ipm)%var_name    = configs(i)%var_name
               pm_configs(ipm)%fghz        = configs(i)%fghz
               pm_configs(ipm)%istream     = configs(i)%istream
            ENDIF
         ENDDO

         CALL this%pm%init(pm_configs)

         deallocate(pm_configs)
      ENDIF

      ! Enable temperature and humidity analysis pseudo-observations.
      this%use_anatq = any(configs%source_name == 'ANATQ')

   END SUBROUTINE Target_SM_init

!-----------------------------------------------------------------------------

   SUBROUTINE Target_SM_clear(this)

!-----------------------------------------------------------------------------
      class(SM_type), intent(inout)       :: this
!-----------------------------------------------------------------------------
      this%nobs = 0
      IF (allocated(this%lat   )) deallocate(this%lat   )
      IF (allocated(this%lon   )) deallocate(this%lon   )
      IF (allocated(this%y     )) deallocate(this%y     )
      IF (allocated(this%hx_obs)) deallocate(this%hx_obs)
      IF (allocated(this%sigma )) deallocate(this%sigma )

      CALL this%pm%clear()
      CALL this%anatq%clear()

   END SUBROUTINE Target_SM_clear

!-----------------------------------------------------------------------------

   SUBROUTINE Target_SM_concat(this)

!-----------------------------------------------------------------------------
      class(SM_type), intent(inout)       :: this

      integer                             :: n
      integer                             :: offset
!-----------------------------------------------------------------------------
      this%nobs = 0
      IF (allocated(this%lat   )) deallocate(this%lat   )
      IF (allocated(this%lon   )) deallocate(this%lon   )
      IF (allocated(this%y     )) deallocate(this%y     )
      IF (allocated(this%hx_obs)) deallocate(this%hx_obs)
      IF (allocated(this%sigma )) deallocate(this%sigma )

      IF (this%use_pm) this%nobs = this%nobs + this%pm%nobs
      IF (this%use_anatq) this%nobs = this%nobs + this%anatq%nobs
      IF (this%nobs == 0) RETURN

      allocate(this%lat(this%nobs))
      allocate(this%lon(this%nobs))
      allocate(this%y(this%nobs))
      allocate(this%hx_obs(this%nobs, DEF_DA_ENS_NUM))
      allocate(this%sigma(this%nobs))

      offset = 0

      IF (this%use_pm) THEN
         n = this%pm%nobs
         IF (n > 0) THEN
            this%lat(offset+1:offset+n) = this%pm%lat
            this%lon(offset+1:offset+n) = this%pm%lon
            this%y(offset+1:offset+n) = this%pm%y
            this%hx_obs(offset+1:offset+n,:) = this%pm%hx_obs
            this%sigma(offset+1:offset+n) = this%pm%sigma
            offset = offset + n
         ENDIF
      ENDIF

      IF (this%use_anatq) THEN
         n = this%anatq%nobs
         IF (n > 0) THEN
            this%lat(offset+1:offset+n) = this%anatq%lat
            this%lon(offset+1:offset+n) = this%anatq%lon
            this%y(offset+1:offset+n) = this%anatq%y
            this%hx_obs(offset+1:offset+n,:) = this%anatq%hx_obs
            this%sigma(offset+1:offset+n) = this%anatq%sigma
            offset = offset + n
         ENDIF
      ENDIF

   END SUBROUTINE Target_SM_concat

!-----------------------------------------------------------------------------

   SUBROUTINE Target_SM_forward(this, idate, deltim)

!-----------------------------------------------------------------------------
      class(SM_type),     intent(inout)   :: this
      integer,            intent(in)      :: idate(3)
      real(r8),           intent(in)      :: deltim
!-----------------------------------------------------------------------------
      IF (this%use_pm) CALL this%pm%forward(idate, deltim)
      IF (this%use_anatq) CALL this%anatq%forward()
      CALL this%concat()

   END SUBROUTINE Target_SM_forward

!-----------------------------------------------------------------------------

   SUBROUTINE Target_SM_save(this, is_analysis)

!-----------------------------------------------------------------------------
      class(SM_type), intent(in)          :: this
      logical,        intent(in)          :: is_analysis

      integer                             :: istream, is, ipm, np, iens
      logical                             :: valid_hx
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

      ipm = 0
      DO istream = 1, size(this%cfgs)
         IF (trim(this%cfgs(istream)%source_name) == 'PM') THEN
            ipm = ipm + 1
            is = this%cfgs(istream)%istream
            IF (this%pm%sensors(ipm)%y%nobs == 0) CYCLE

            IF (is_analysis) THEN
               DO np = 1, numpatch
                  valid_hx = all(this%pm%sensors(ipm)%hx_model(1:DEF_DA_ENS_NUM,np) /= spval)
                  DO iens = 1, DEF_DA_ENS_NUM
                     hx_a_ens(is,iens,np) = this%pm%sensors(ipm)%hx_model(iens,np)
                  ENDDO
                  IF (valid_hx) hx_a(is,np) = &
                     sum(this%pm%sensors(ipm)%hx_model(1:DEF_DA_ENS_NUM,np)) / DEF_DA_ENS_NUM
               ENDDO
            ELSE
               DO np = 1, numpatch
                  hx_ol(is,np) = this%pm%sensors(ipm)%hx_model(0,np)
                  IF (.not. DEF_DA) CYCLE
                  valid_hx = all(this%pm%sensors(ipm)%hx_model(1:DEF_DA_ENS_NUM,np) /= spval)
                  DO iens = 1, DEF_DA_ENS_NUM
                     hx_f_ens(is,iens,np) = this%pm%sensors(ipm)%hx_model(iens,np)
                  ENDDO
                  IF (valid_hx) hx_f(is,np) = &
                     sum(this%pm%sensors(ipm)%hx_model(1:DEF_DA_ENS_NUM,np)) / DEF_DA_ENS_NUM
               ENDDO
            ENDIF

         ENDIF
      ENDDO

   END SUBROUTINE Target_SM_save

!-----------------------------------------------------------------------------

   SUBROUTINE Target_SM_prepare(this, np, nobs_p, y_p, hx_p, r_p)

!-----------------------------------------------------------------------------
      class(SM_type),         intent(in)  :: this
      integer,                intent(in)  :: np
      integer,                intent(out) :: nobs_p
      real(r8), allocatable,  intent(out) :: y_p(:)
      real(r8), allocatable,  intent(out) :: hx_p(:,:)
      real(r8), allocatable,  intent(out) :: r_p(:)

      integer                             :: iens, iobs
      real(r8)                            :: lat_p, lon_p, dlat, dlon
      logical,  allocatable               :: valid(:)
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

      ! Convert the error standard deviation to variance, then inflate R.
      hav = sin((lat*pi/180.0_r8 - patchlatr(np))/2.0_r8)**2 + &
         cos(lat*pi/180.0_r8)*cos(patchlatr(np))* &
         sin((lon*pi/180.0_r8 - patchlonr(np))/2.0_r8)**2
      dist = 2.0_r8*6378.1_r8*asin(sqrt(max(0.0_r8,min(1.0_r8,hav))))
      r_p = r_p**2 / max(exp(-(dist**2)/(2.0_r8*this%locr**2)), 1.0e-6_r8)

   END SUBROUTINE Target_SM_prepare

!-----------------------------------------------------------------------------
END MODULE MOD_DA_Target_SM
#endif
