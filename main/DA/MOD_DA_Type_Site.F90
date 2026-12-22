#include <define.h>

#ifdef DataAssimilation
MODULE MOD_DA_Type_Site
!-----------------------------------------------------------------------------
! DESCRIPTION:
!   Site observation derived type for data assimilation.
!
!   A site_obs_type represents one in-situ observation stream. It stores
!   per-timestep observation vectors and their local patch indices.
!
!   Source-specific modules for SYNOP, ISMN, SNOTEL, etc build on this type to
!   share storage and search logic. Observation variables include screen-level
!   temperature and humidity, soil moisture, soil temperature, and snow depth.
!
! WORKFLOW:
!   1. Init: Store the observation source, sensor, and variable names.
!   2. Read: Read and broadcast observation vectors, select records within the
!      current time step and model domain, then map their coordinates to
!      local patches. All ranks retain the same observation order.
!   3. Map: Locate each observation in the model pixel grid and retain the
!      first local patch containing that pixel; use -1 when not found.
!   4. Clear: Release current observations and their local patch mapping.
!
! FILE CONVENTIONS:
!   Files are located under <DEF_DA_OBS_DIR>/<sensor>/.
!
!   <var_name>_YYYY_MM_DD_HH.nc stores observation vectors with 'latitude',
!   'longitude', 'time', <var_name>, and 'sigma'. Coordinates are in degrees;
!   'time' is seconds since the beginning of the current UTC day, and 'sigma'
!   is the observation error standard deviation in the observed units.
!
! SUPPORTED:
!   +--------+----------+----------------------+--------------------------+
!   | Source | Variable | Assimilated state    | Example datasets         |
!   +--------+----------+----------------------+--------------------------+
!   | site   | tref     | 2 m air temperature  | SYNOP                    |
!   +--------+----------+----------------------+--------------------------+
!   | site   | qref     | 2 m specific humidity| SYNOP                    |
!   +--------+----------+----------------------+--------------------------+
!   | site   | SM       | Soil moisture        | ISMN                     |
!   +--------+----------+----------------------+--------------------------+
!   | site   | SD       | snow depth           | ISMN                     |
!   +--------+----------+----------------------+--------------------------+
!
! HISTORY:
!   Lu Li, 05/2026: Initial version
!   Lu Li, Zhilong Fan, 11/2026: DA v1.0
!-----------------------------------------------------------------------------
   USE MOD_Precision
   USE MOD_SPMD_Task
   USE MOD_Namelist
   USE MOD_NetCDFSerial
   USE MOD_LandPatch, only: landpatch
   USE MOD_Pixel
   USE MOD_Mesh
   USE MOD_Vars_Global
   USE MOD_TimeManager
   USE MOD_Utils
   IMPLICIT NONE

!-----------------------------------------------------------------------------
! Site observation derived type
!-----------------------------------------------------------------------------
   type :: site_obs_type

      character(len=16)                   :: source_name = ''          ! "site"
      character(len=32)                   :: sensor_name = ''          ! E.g., "SYNOP", "SNOTEL"
      character(len=16)                   :: var_name    = ''          ! NetCDF variable name, e.g., "tref", "qref"

      integer                             :: nobs                      ! Number of selected observations
      integer,  allocatable               :: ipatch(:)                 ! Local patch for each observation; -1 if not found
      real(r8), allocatable               :: lat(:)                    ! Latitude of each observation 
      real(r8), allocatable               :: lon(:)                    ! Longitude of each observation 
      real(r8), allocatable               :: time(:)                   ! UTC time of each observation [s since begin of current day]
      real(r8), allocatable               :: y(:)                      ! Observed value
      real(r8), allocatable               :: sigma(:)                  ! Observation error standard deviation

   CONTAINS

      procedure, PUBLIC                   :: init   => Type_Site_init   ! Store observation stream configuration
      procedure, PUBLIC                   :: read   => Type_Site_read   ! Read and map current observations
      procedure, PRIVATE                  :: map    => Type_Site_map    ! Locate observations on local patches
      procedure, PUBLIC                   :: clear  => Type_Site_clear  ! Clear current observations and mapping

   END type site_obs_type

!-----------------------------------------------------------------------------

CONTAINS

!-----------------------------------------------------------------------------

   SUBROUTINE Type_Site_init(this, source_name, sensor_name, var_name)

!-----------------------------------------------------------------------------
      class(site_obs_type), intent(inout) :: this                      ! Site observation collection
      character(len=*),     intent(in)    :: source_name               ! Observation source name
      character(len=*),     intent(in)    :: sensor_name               ! Sensor or station network name
      character(len=*),     intent(in)    :: var_name                  ! Observation variable name
!-----------------------------------------------------------------------------
      CALL this%clear()
      this%source_name = source_name
      this%sensor_name = sensor_name
      this%var_name = var_name

   END SUBROUTINE Type_Site_init

!-----------------------------------------------------------------------------

   SUBROUTINE Type_Site_clear(this)

!-----------------------------------------------------------------------------
      class(site_obs_type), intent(inout) :: this
!-----------------------------------------------------------------------------
      IF (allocated(this%ipatch)) deallocate(this%ipatch)
      IF (allocated(this%lat   )) deallocate(this%lat   )
      IF (allocated(this%lon   )) deallocate(this%lon   )
      IF (allocated(this%time  )) deallocate(this%time  )
      IF (allocated(this%y     )) deallocate(this%y     )
      IF (allocated(this%sigma )) deallocate(this%sigma )
      this%nobs = 0

   END SUBROUTINE Type_Site_clear

!-----------------------------------------------------------------------------

   SUBROUTINE Type_Site_read(this, idate, deltim)

!-----------------------------------------------------------------------------
      class(site_obs_type), intent(inout) :: this
      integer,              intent(in)    :: idate(3)
      real(r8),             intent(in)    :: deltim

      integer                             :: sdate(3)                  ! Timestep start time adjusted to the beginning of step
      integer                             :: i                         ! Observation index
      integer                             :: month, mday, hour         ! Calendar month, day of month, and UTC hour
      character(len=4)                    :: yearstr                   ! YYYY string for file name
      character(len=2)                    :: monthstr                  ! MM string for file name
      character(len=2)                    :: daystr                    ! DD string for file name
      character(len=2)                    :: hourstr                   ! HH string for file name
      character(len=256)                  :: obs_file_name             ! Full path of current timestep obs file
      logical                             :: exists_file               ! Whether the expected obs file exists
      real(r8), allocatable               :: lat(:)                    ! Raw obs latitudes
      real(r8), allocatable               :: lon(:)                    ! Raw obs longitudes
      real(r8), allocatable               :: time(:)                   ! Raw obs times [s since current UTC day]
      real(r8), allocatable               :: y(:)                      ! Raw obs values
      real(r8), allocatable               :: sigma(:)                  ! Raw obs error standard deviation
      logical,  allocatable               :: valid(:)                  ! Mask for obs inside time window and domain
!-----------------------------------------------------------------------------
      CALL this%clear()

      sdate = idate
      CALL backtime(deltim, sdate)
      CALL adj2begin(sdate)
      CALL julian2monthday(sdate(1), sdate(2), month, mday)
      hour = int(sdate(3)/3600)
      write (yearstr,  '(I4.4)') sdate(1)
      write (monthstr, '(I2.2)') month
      write (daystr,   '(I2.2)') mday
      write (hourstr,  '(I2.2)') hour

      ! Use the hourly observation file for the current DA window.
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

            this%lat   = pack(lat,   valid)
            this%lon   = pack(lon,   valid)
            this%time  = pack(time,  valid)
            this%y     = pack(y,     valid)
            this%sigma = pack(sigma, valid)

            CALL this%map()
         ENDIF

         IF (allocated(valid)) deallocate(valid)
         IF (allocated(lat  )) deallocate(lat  )
         IF (allocated(lon  )) deallocate(lon  )
         IF (allocated(time )) deallocate(time )
         IF (allocated(y    )) deallocate(y    )
         IF (allocated(sigma)) deallocate(sigma)
      ENDIF

      IF (p_is_master) THEN
         IF (exists_file) THEN
            WRITE (*,'(A,I0,2A)') '[DA] Selected', this%nobs, 'observations from ', trim(obs_file_name)
         ELSE
            WRITE (*,'(2A)') '[DA] Observation file not found: ', trim(obs_file_name)
         ENDIF
      ENDIF

   END SUBROUTINE Type_Site_read

!-----------------------------------------------------------------------------

   SUBROUTINE Type_Site_map(this)

!-----------------------------------------------------------------------------
      class(site_obs_type), intent(inout) :: this                      ! Current observation vectors and local mapping

      integer                             :: iobs                      ! Observation index
      integer                             :: np                        ! Local patch index
      integer                             :: ie                        ! Local mesh element index
      integer                             :: ipxl                      ! Pixel index within the mesh element
      integer                             :: ipxstt                    ! First pixel index of the patch in the mesh element
      integer                             :: ipxend                    ! Last pixel index of the patch in the mesh element
      integer                             :: ilat                      ! Latitude index in the shared pixel grid
      integer                             :: ilon                      ! Longitude index in the shared pixel grid
      integer, allocatable                :: pixel_ilat(:)             ! Observation pixel latitude indices; -1 if not found
      integer, allocatable                :: pixel_ilon(:)             ! Observation pixel longitude indices; -1 if not found
!-----------------------------------------------------------------------------
      allocate(this%ipatch(this%nobs))
      allocate(pixel_ilat(this%nobs), pixel_ilon(this%nobs))
      this%ipatch = -1
      pixel_ilat = -1
      pixel_ilon = -1

      ! Locate current observations in the shared pixel grid.
      IF (p_is_master) THEN
         DO iobs = 1, this%nobs
            DO ilat = 1, pixel%nlat
               IF (pixel%lat_s(ilat) <= this%lat(iobs) .and. &
                  pixel%lat_n(ilat) >  this%lat(iobs)) THEN
                  pixel_ilat(iobs) = ilat
                  EXIT
               ENDIF
            ENDDO
            DO ilon = 1, pixel%nlon
               IF (lon_between_floor(this%lon(iobs),pixel%lon_w(ilon),pixel%lon_e(ilon))) THEN
                  pixel_ilon(iobs) = ilon
                  EXIT
               ENDIF
            ENDDO
         ENDDO
      ENDIF
#ifdef USEMPI
      CALL mpi_bcast(pixel_ilat, this%nobs, MPI_INTEGER, p_address_master, p_comm_glb, p_err)
      CALL mpi_bcast(pixel_ilon, this%nobs, MPI_INTEGER, p_address_master, p_comm_glb, p_err)
#endif

      ! Retain the first local patch containing each observation's pixel.
      ! Keep the complete observation vector for subsequent H(x) sharing.
      IF (p_is_worker) THEN
         DO iobs = 1, this%nobs
            IF (pixel_ilat(iobs) == -1 .or. pixel_ilon(iobs) == -1) CYCLE

            patch_loop: DO np = 1, landpatch%nset
               ie = landpatch%ielm(np)
               ipxstt = landpatch%ipxstt(np)
               ipxend = landpatch%ipxend(np)

               DO ipxl = ipxstt, ipxend
                  IF (mesh(ie)%ilat(ipxl) /= pixel_ilat(iobs)) CYCLE
                  IF (mesh(ie)%ilon(ipxl) /= pixel_ilon(iobs)) CYCLE

                  this%ipatch(iobs) = np
                  EXIT patch_loop
               ENDDO
            ENDDO patch_loop
         ENDDO
      ENDIF

      deallocate(pixel_ilat, pixel_ilon)

   END SUBROUTINE Type_Site_map

!-----------------------------------------------------------------------------
END MODULE MOD_DA_Type_Site
#endif
