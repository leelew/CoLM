#include <define.h>

#ifdef DataAssimilation
MODULE MOD_DA_Type_Grid
!-----------------------------------------------------------------------------
! DESCRIPTION:
!   Grid observation derived type for data assimilation.
!
!   A grid_obs_type stores a fixed global aggregation grid, its area-weighted
!   mapping to land patches, and per-timestep aggregated observation vectors.
!
!   Source-specific modules for passive microwave (PM), GNSS reflectometry
!   (GNSS-R), and moderate-resolution optical/thermal remote sensing (MR)
!   build on this type to share storage and search logic.
!
! WORKFLOW:
!   1. Init: Define a regular global grid from longitude/latitude intervals
!      in degrees and build its area-weighted mapping to landpatch once.
!   2. Read: Read and broadcast observation vectors, then select valid records
!      within the current time step and model domain.
!   3. Map: Locate records on the grid, sort occupied cell indices, and
!      average each group into one observation. Empty cells remain absent.
!   4. Clear: Release current vectors while retaining the grid and mapping.
!
! FILE CONVENTIONS:
!   Files are located under <DEF_DA_OBS_DIR>/<sensor>/.
!
!   <var_name>_YYYY_MM_DD_HH.nc contains 'latitude', 'longitude', 'time',
!   <var_name>, 'sigma', and 'theta' vectors. Coordinates are in degrees;
!   time is seconds since the beginning of the UTC day, and theta is radians.
!   Grid indices ii/jj are calculated internally; no grid.nc is required.
!
! SUPPORTED:
!   +--------+----------+----------------------+----------------------------+
!   | Source | Variable | Assimilated state    | Example datasets           |
!   +--------+----------+----------------------+----------------------------+
!   | PM     | TB_H     | Soil moisture, soil  | SMAP L1C, FY3D MWRI,       |
!   |        | TB_V     | temperature, snow    | AMSR-E.                    |
!   |        |          | variables            |                            |
!   +--------+----------+----------------------+----------------------------+
!   | PM     | SM       | Soil moisture        | SMAP L2 SM, SMOS L2 SM,    |
!   |        |          |                      | AMSR2 SM                   |
!   +--------+----------+----------------------+----------------------------+
!   | GNSS   | DDM      | Soil moisture        | FY3E, CYGNSS               |
!   +--------+----------+----------------------+----------------------------+
!   | MR     | LST      | Land surface         | MODIS LST, VIIRS LST, FY3F |
!   |        |          | temperature, soil    |                            |
!   |        |          | temperature          |                            |
!   +--------+----------+----------------------+----------------------------+
!   | MR     | fSCA     | Snow variables       | MODIS, VIIRS, FY3F         |
!   +--------+----------+----------------------+----------------------------+
!
! HISTORY:
!   Lu Li, 05/2026: Initial version
!   Lu Li, Zhilong Fan, 11/2026: DA v1.0
!-----------------------------------------------------------------------------
   USE MOD_Precision
   USE MOD_SPMD_Task
   USE MOD_Grid
   USE MOD_Namelist
   USE MOD_NetCDFSerial
   USE MOD_LandPatch, only: landpatch
   USE MOD_SpatialMapping
   USE MOD_TimeManager
   USE MOD_Utils
   IMPLICIT NONE

!-----------------------------------------------------------------------------
! Grid observation derived type
!-----------------------------------------------------------------------------
   type :: grid_obs_type

      character(len=16)                     :: source_name = ''         ! E.g., "PM"
      character(len=32)                     :: sensor_name = ''         ! E.g., "SMAP_L1C_D"
      character(len=16)                     :: var_name    = ''         ! E.g., "TB_H"

      type(grid_type)                       :: grid                     ! Grid info for obs
      type(spatial_mapping_type)            :: mg2p                     ! Mapping from obs grid to patch

      integer                               :: nobs                     ! Number of occupied cells in the current time window
      real(r8), allocatable                 :: lat(:)                   ! Latitude of each occupied cell center [deg]
      real(r8), allocatable                 :: lon(:)                   ! Longitude of each occupied cell center [deg]
      real(r8), allocatable                 :: time(:)                  ! Mean observation time [s since begin of UTC day]
      real(r8), allocatable                 :: y(:)                     ! Observed value
      real(r8), allocatable                 :: sigma(:)                 ! Observation error standard deviation
      real(r8), allocatable                 :: theta(:)                 ! Incidence angle for each obs point [rad]
      integer,  allocatable                 :: ii(:)                    ! Internal latitude index of each occupied cell
      integer,  allocatable                 :: jj(:)                    ! Internal longitude index of each occupied cell

   CONTAINS

      procedure, PUBLIC                     :: init  => Type_Grid_init   ! Initialize the obs type (grid info, mapping, etc.)
      procedure, PUBLIC                     :: read  => Type_Grid_read   ! Read obs data for this time step (from file)
      procedure, PRIVATE                    :: map   => Type_Grid_map    ! Locate and combine observations on the grid
      procedure, PUBLIC                     :: clear => Type_Grid_clear  ! Clear obs data for this time step (keep init info)

   END type grid_obs_type

!-----------------------------------------------------------------------------

CONTAINS

!-----------------------------------------------------------------------------

   SUBROUTINE Type_Grid_init(this, source_name, sensor_name, var_name, res)

!-----------------------------------------------------------------------------
      class(grid_obs_type),  intent(inout)  :: this
      character(len=*),      intent(in)     :: source_name
      character(len=*),      intent(in)     :: sensor_name
      character(len=*),      intent(in)     :: var_name

      real(r8),             intent(in)      :: res                      
!-----------------------------------------------------------------------------
      this%source_name = source_name
      this%sensor_name = sensor_name
      this%var_name = var_name
      this%nobs = 0

      CALL this%grid%define_by_res(res, res)
      CALL this%mg2p%build_arealweighted(this%grid, landpatch)

   END SUBROUTINE Type_Grid_init

!-----------------------------------------------------------------------------

   SUBROUTINE Type_Grid_clear(this)

!-----------------------------------------------------------------------------
      class(grid_obs_type),   intent(inout) :: this
!-----------------------------------------------------------------------------
      IF (allocated(this%lat  )) deallocate(this%lat  )
      IF (allocated(this%lon  )) deallocate(this%lon  )
      IF (allocated(this%time )) deallocate(this%time )
      IF (allocated(this%y    )) deallocate(this%y    )
      IF (allocated(this%sigma)) deallocate(this%sigma)
      IF (allocated(this%theta)) deallocate(this%theta)
      IF (allocated(this%ii   )) deallocate(this%ii   )
      IF (allocated(this%jj   )) deallocate(this%jj   )
      this%nobs = 0

   END SUBROUTINE Type_Grid_clear

!-----------------------------------------------------------------------------

   SUBROUTINE Type_Grid_read(this, idate, deltim)

!-----------------------------------------------------------------------------
      class(grid_obs_type), intent(inout)   :: this
      integer,              intent(in)      :: idate(3)
      real(r8),             intent(in)      :: deltim

      integer                               :: sdate(3)                 ! Timestep start time adjusted to the beginning of step
      integer                               :: i                        ! Observation index
      integer                               :: month, mday, hour        ! Calendar month, day of month, and UTC hour
      character(len=4)                      :: yearstr                  ! YYYY string for file name
      character(len=2)                      :: monthstr                 ! MM string for file name
      character(len=2)                      :: daystr                   ! DD string for file name
      character(len=2)                      :: hourstr                  ! HH string for file name
      character(len=256)                    :: obs_file_name            ! Full path of current timestep obs file
      logical                               :: exists_file              ! Whether the expected obs file exists
      real(r8), allocatable                 :: lat(:)                   ! Raw obs latitudes
      real(r8), allocatable                 :: lon(:)                   ! Raw obs longitudes
      real(r8), allocatable                 :: time(:)                  ! Raw obs times [s since current UTC day]
      real(r8), allocatable                 :: y(:)                     ! Raw obs values
      real(r8), allocatable                 :: sigma(:)                 ! Raw obs error standard deviation
      real(r8), allocatable                 :: theta(:)                 ! Raw incidence angles [rad]
      logical,  allocatable                 :: valid(:)                 ! Full-length mask for obs inside time window and domain
!-----------------------------------------------------------------------------
      CALL this%clear()

      ! UTC begin time of the current DA window
      sdate = idate
      CALL backtime(deltim, sdate)
      CALL adj2begin(sdate)
      CALL julian2monthday(sdate(1), sdate(2), month, mday)
      hour = int(sdate(3)/3600)
      write (yearstr,  '(I4.4)') sdate(1)
      write (monthstr, '(I2.2)') month
      write (daystr,   '(I2.2)') mday
      write (hourstr,  '(I2.2)') hour

      ! Use the observation file for the current DA window
      obs_file_name = trim(DEF_DA_OBS_DIR)//'/'//trim(this%sensor_name)//'/'// &
         trim(this%var_name)//'_'//trim(yearstr)//'_'//trim(monthstr)//'_'// &
         trim(daystr)//'_'//trim(hourstr)//'.nc'
      inquire (file=trim(obs_file_name), exist=exists_file)

      IF (exists_file) THEN
         CALL ncio_read_bcast_serial(obs_file_name, 'latitude',          lat  )
         CALL ncio_read_bcast_serial(obs_file_name, 'longitude',         lon  )
         CALL ncio_read_bcast_serial(obs_file_name, 'time',              time )
         CALL ncio_read_bcast_serial(obs_file_name, trim(this%var_name), y    )
         CALL ncio_read_bcast_serial(obs_file_name, 'sigma',             sigma)
         CALL ncio_read_bcast_serial(obs_file_name, 'theta',             theta)

         lon = modulo(lon+180.0_r8,360.0_r8) - 180.0_r8
         allocate(valid(size(time)))
         valid = time >= sdate(3)          .and.  &
            time <  sdate(3) + deltim      .and.  &
            lat  >= DEF_domain%edges      .and.  &
            lat  <= DEF_domain%edgen
         DO i = 1, size(lon)
            valid(i) = valid(i) .and. lon_between_floor(lon(i),DEF_domain%edgew,DEF_domain%edgee)
         ENDDO
         this%nobs = count(valid)

         IF (this%nobs > 0) THEN
            allocate(this%lat   (this%nobs))
            allocate(this%lon   (this%nobs))
            allocate(this%time  (this%nobs))
            allocate(this%y     (this%nobs))
            allocate(this%sigma (this%nobs))
            allocate(this%theta (this%nobs))

            this%lat    = pack(lat,   valid)
            this%lon    = pack(lon,   valid)
            this%time   = pack(time,  valid)
            this%y      = pack(y,     valid)
            this%sigma  = pack(sigma, valid)
            this%theta  = pack(theta, valid)

            CALL this%map()
         ENDIF

         IF (allocated(valid)) deallocate(valid)
         IF (allocated(lat  )) deallocate(lat  )
         IF (allocated(lon  )) deallocate(lon  )
         IF (allocated(time )) deallocate(time )
         IF (allocated(y    )) deallocate(y    )
         IF (allocated(sigma)) deallocate(sigma)
         IF (allocated(theta)) deallocate(theta)
      ENDIF

      IF (p_is_master) THEN
         IF (exists_file) THEN
            WRITE (*,'(A,I0,2A)') '[DA] Selected ', this%nobs, ' grid observations from ', trim(obs_file_name)
         ELSE
            WRITE (*,'(2A)') '[DA] Observation file not found: ', trim(obs_file_name)
         ENDIF
      ENDIF

   END SUBROUTINE Type_Grid_read

!-----------------------------------------------------------------------------

   SUBROUTINE Type_Grid_map(this)

!-----------------------------------------------------------------------------
      class(grid_obs_type), intent(inout)   :: this

      integer                               :: i                        ! Observation index
      integer                               :: nobs                     ! Number of occupied cells
      integer                               :: first, last, n           ! Group bounds and sample count
      integer                               :: ilat, ilon               ! Target grid latitude and longitude indices
      integer, allocatable                  :: order(:)                 ! Source record indices in sorted cell order
      integer, allocatable                  :: ii(:), jj(:)             ! Occupied cell indices
      integer(i8), allocatable              :: grid_id(:)               ! Unique grid IDs for grouping observations
      real(r8), allocatable                 :: data(:,:)                ! Aggregated lat, lon, time, value, sigma, theta
      real(r8)                              :: dlat, dlon               ! Actual regular grid intervals [deg]
!-----------------------------------------------------------------------------
      allocate(grid_id(this%nobs), order(this%nobs))
      dlat = this%grid%lat_n(1) - this%grid%lat_s(1)
      dlon = this%grid%lon_e(1) - this%grid%lon_w(1)

      ! Compute and sort observation grid IDs.
      DO i = 1, this%nobs
         grid_id(i) = int(ceiling((this%grid%lat_n(1)-this%lat(i))/dlat)-1,i8)*this%grid%nlon + &
            floor((this%lon(i)-this%grid%lon_w(1))/dlon) + 1
         order(i) = i
      ENDDO
      CALL quicksort(this%nobs, grid_id, order)

      ! Count grid cells containing observations.
      nobs = 1
      DO i = 2, this%nobs
         IF (grid_id(i) /= grid_id(i-1)) nobs = nobs + 1
      ENDDO
      allocate(ii(nobs), jj(nobs), data(6,nobs))

      ! Combine observations within each target grid cell.
      first = 1
      DO i = 1, nobs
         last = first
         DO WHILE (last < this%nobs)
            IF (grid_id(last+1) /= grid_id(first)) EXIT
            last = last + 1
         ENDDO
         n = last - first + 1
         ilat = int((grid_id(first)-1_i8)/this%grid%nlon) + 1
         ilon = int(modulo(grid_id(first)-1_i8,int(this%grid%nlon,i8))) + 1
         ii(i) = ilat
         jj(i) = ilon

         ! Use grid centers, mean values, and RMS error standard deviations.
         data(1,i) = 0.5_r8 * (this%grid%lat_s(ilat)+this%grid%lat_n(ilat))
         data(2,i) = modulo(this%grid%lon_w(ilon)+0.5_r8*dlon+180.0_r8,360.0_r8) - 180.0_r8
         data(3,i) = sum(this%time(order(first:last))) / n
         data(4,i) = sum(this%y(order(first:last))) / n
         data(5,i) = sqrt(sum(this%sigma(order(first:last))**2)/n)
         data(6,i) = sum(this%theta(order(first:last))) / n
         first = last + 1
      ENDDO

      ! Replace raw vectors with one record per occupied cell.
      CALL this%clear()
      allocate(this%lat   (nobs))
      allocate(this%lon   (nobs))
      allocate(this%time  (nobs))
      allocate(this%y     (nobs))
      allocate(this%sigma (nobs))
      allocate(this%theta (nobs))

      CALL move_alloc(ii, this%ii)
      CALL move_alloc(jj, this%jj)
      this%nobs  = nobs
      this%lat   = data(1,:)
      this%lon   = data(2,:)
      this%time  = data(3,:)
      this%y     = data(4,:)
      this%sigma = data(5,:)
      this%theta = data(6,:)

      deallocate(grid_id, order, data)


   END SUBROUTINE Type_Grid_map

!-----------------------------------------------------------------------------
END MODULE MOD_DA_Type_Grid
#endif
