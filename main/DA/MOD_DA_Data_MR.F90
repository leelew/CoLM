#include <define.h>
#ifdef DataAssimilation
MODULE MOD_DA_Data_MR
!-----------------------------------------------------------------------------
! DESCRIPTION:
!   Moderate-resolution satellite snow-cover observations for
!   snow-depth data assimilation, including MODIS snow-cover products.
!
! WORKFLOW:
!   1. Init: Store observation stream configurations and initialize
!      the reference grid and spatial mapping through GridType.
!   2. Forward: Read satellite observations, compute model-space H(x)
!      using the snow depletion curve, map ensemble H(x) to the
!      observation grid, and gather and broadcast the results.
!      Concatenate observations from configured streams.
!   3. Clear: Release current observations and H(x), retaining
!      configurations and spatial mappings.
!
! HISTORY:
!   Zhuo Wang, 11/2026: Moderate-resolution snow observation module
!                      development and refactoring.
!-----------------------------------------------------------------------------
   USE MOD_Precision
   USE MOD_SPMD_Task
   USE MOD_Namelist
   USE MOD_Pixelset
   USE MOD_Vars_Global
   USE MOD_Vars_TimeInvariants
   USE MOD_DA_Data_GridType
   USE MOD_Block
   USE MOD_DA_Vars_TimeVars
   IMPLICIT NONE

!-----------------------------------------------------------------------------
! MODIS observation derived type.
!-----------------------------------------------------------------------------
   type :: MR_type

      real(r8), allocatable               :: hx_model(:,:)                 ! Model-space H(x) on local patches
      type(grid_obs_type)                 :: y                             ! Observations, reference grid, and patch mapping
      real(r8), allocatable               :: hx_obs(:,:)                   ! Observation-space ensemble H(x)

   CONTAINS

      procedure, PUBLIC                   :: init       => MR_init         ! Initialize the observation reader and grid mapping
      procedure, PUBLIC                   :: forward    => MR_forward      ! Compute model- and observation-space H(x)
      procedure, PUBLIC                   :: clear      => MR_clear        ! Clear current observations and H(x), retaining the mapping

   END type MR_type

   type :: MR_config_type

      character(len=16)                   :: source_name
      character(len=32)                   :: sensor_name
      character(len=16)                   :: var_name
      integer                             :: istream

   END type MR_config_type

!-----------------------------------------------------------------------------
! Collection of MODIS observation streams and their combined data.
!-----------------------------------------------------------------------------
   type :: MR_set_type

      integer                             :: nsensor = 0                   ! Number of configured observation streams
      type(MR_type), allocatable          :: sensors(:)                    ! Individual observation streams
      type(MR_config_type), allocatable   :: cfgs(:)                       ! Configuration of each observation stream

      integer                             :: nobs = 0                      ! Total number of observations across streams
      real(r8), allocatable               :: lat(:)                        ! Observation latitudes
      real(r8), allocatable               :: lon(:)                        ! Observation longitudes
      real(r8), allocatable               :: y(:)                          ! Observed values
      real(r8), allocatable               :: sigma(:)                      ! Observation error standard deviations
      real(r8), allocatable               :: hx_obs(:,:)                   ! Observation-space ensemble H(x)

   CONTAINS

      procedure, PUBLIC                   :: init       => MR_set_init     ! Initialize all observation streams
      procedure, PUBLIC                   :: concat     => MR_set_concat   ! Combine observations and matching H(x) in stream order
      procedure, PUBLIC                   :: forward    => MR_set_forward  ! Run forward calculations for all streams and combine their records
      procedure, PUBLIC                   :: clear      => MR_set_clear    ! Clear current observations and H(x), retaining stream configurations

   END type MR_set_type

!-----------------------------------------------------------------------------
CONTAINS

!-----------------------------------------------------------------------------

   SUBROUTINE MR_init(this, source_name, sensor_name, var_name, istream)

!-----------------------------------------------------------------------------
      class(MR_type), intent(inout)       :: this
      character(len=*), intent(in)        :: source_name 
      character(len=*), intent(in)        :: sensor_name 
      character(len=*), intent(in)        :: var_name
      integer, intent(in)                 :: istream
!-----------------------------------------------------------------------------
      CALL this%y%init(source_name, sensor_name, var_name, DEF_DA_OBS_RES(istream))

   END SUBROUTINE MR_init

!-----------------------------------------------------------------------------

   SUBROUTINE MR_forward(this, idate, deltim)

!-----------------------------------------------------------------------------
      class(MR_type), intent(inout)       :: this
      integer,        intent(in)          :: idate(3)
      real(r8),       intent(in)          :: deltim

      logical, allocatable                :: filter(:)                    ! Local patch mask used for mapping
      real(r8)                            :: area_obs                     ! Mapped patch area in one observation grid cell
      type(block_data_real8_2d)           :: area_wgrid                   ! Mapped patch area on obs world grid
      type(block_data_real8_3d)           :: hx_wgrid                     ! Ensemble H(x) mapped to obs world grid
      integer, allocatable                :: iloc(:)
      integer, allocatable                :: tmp_idx(:)
      real(r8), allocatable               :: tmp_data(:,:)
      integer                             :: iobs, iens, np, nens
      integer                             :: ib, jb, il, jl
      integer                             :: ip, ndata, isrc, smesg(2), rmesg(2)
!-----------------------------------------------------------------------------
      CALL this%clear()

      ! Read observations.
      CALL this%y%read(idate, deltim)
      IF (this%y%nobs == 0) RETURN

      ! Compute model-space H(x).
      allocate(this%hx_model(0:DEF_DA_ENS_NUM, numpatch))
      this%hx_model = spval

      IF (p_is_worker) THEN
         nens = 0
         IF (DEF_DA) nens = DEF_DA_ENS_NUM
         DO np = 1, numpatch
            IF (patchtype(np) >= 1) CYCLE

            DO iens = 0, nens
               IF (snowdp_ens(iens,np) == spval .or. scv_ens(iens,np) == spval) CYCLE
               IF (snowdp_ens(iens,np) > 0.0_r8 .and. scv_ens(iens,np) <= 0.0_r8) CYCLE
               CALL SDC(zlnd, scv_ens(iens,np), snowdp_ens(iens,np), this%hx_model(iens,np))
            ENDDO
         ENDDO
      ENDIF

      IF (.not. DEF_DA) RETURN

      ! Keep the mapped numerator and area denominator on the same valid patches.
      allocate(filter(numpatch))
      IF (p_is_worker) filter(:) = all(this%hx_model(1:DEF_DA_ENS_NUM,:) /= spval, dim=1)

      ! Map model-space H(x) to the observation grid.
      IF (p_is_io) THEN
         CALL allocate_block_data(this%y%grid, area_wgrid)
         CALL allocate_block_data(this%y%grid, hx_wgrid, DEF_DA_ENS_NUM)
      ENDIF
      CALL this%y%mg2p%get_sumarea(area_wgrid, filter)
      CALL this%y%mg2p%pset2grid(this%hx_model(1:DEF_DA_ENS_NUM,:), hx_wgrid, spv=spval, msk=filter)
      deallocate(filter)

      ! Extract H(x) at the current observation locations.
      allocate(this%hx_obs(this%y%nobs, DEF_DA_ENS_NUM))

      IF (p_is_io) THEN
         allocate(iloc(this%y%nobs))
         this%hx_obs = spval

         ndata = 0
         DO iobs = 1, this%y%nobs
            ib = this%y%grid%xblk(this%y%jj(iobs))
            jb = this%y%grid%yblk(this%y%ii(iobs))
            il = this%y%grid%xloc(this%y%jj(iobs))
            jl = this%y%grid%yloc(this%y%ii(iobs))
            IF (ib /= 0 .and. jb /= 0) THEN
               IF (gblock%pio(ib,jb) == p_iam_glb) THEN
                  area_obs = area_wgrid%blk(ib,jb)%val(il,jl)
                  IF (area_obs > 0 .and. all(hx_wgrid%blk(ib,jb)%val(:,il,jl) /= spval)) THEN
                     ndata = ndata + 1
                     iloc(ndata) = iobs
                     this%hx_obs(ndata,:) = hx_wgrid%blk(ib,jb)%val(:,il,jl) / area_obs
                  ENDIF
               ENDIF
            ENDIF
         ENDDO

#ifdef USEMPI
         smesg = (/p_iam_glb, ndata/)
         CALL mpi_send(smesg, 2, MPI_INTEGER, p_address_master, mpi_tag_mesg, p_comm_glb, p_err)

         IF (ndata > 0) THEN
            CALL mpi_send(iloc(1:ndata), ndata, MPI_INTEGER, p_address_master, mpi_tag_data, p_comm_glb, p_err)
            allocate(tmp_data(ndata, DEF_DA_ENS_NUM))
            tmp_data = this%hx_obs(1:ndata,:)
            CALL mpi_send(tmp_data, ndata*DEF_DA_ENS_NUM, MPI_REAL8, p_address_master, mpi_tag_data+1, p_comm_glb, p_err)
            deallocate(tmp_data)
         ENDIF
         deallocate(iloc)
         IF (allocated(hx_wgrid%blk  )) deallocate(hx_wgrid%blk  )
         IF (allocated(area_wgrid%blk)) deallocate(area_wgrid%blk)
      ENDIF

      IF (p_is_master) THEN
         this%hx_obs = spval

         DO ip = 0, p_np_io - 1
            CALL mpi_recv(rmesg, 2, MPI_INTEGER, MPI_ANY_SOURCE, mpi_tag_mesg, p_comm_glb, p_stat, p_err)

            ndata = rmesg(2)
            IF (ndata > 0) THEN
               allocate(tmp_idx(ndata))
               allocate(tmp_data(ndata, DEF_DA_ENS_NUM))

               isrc = rmesg(1)
               CALL mpi_recv(tmp_idx, ndata, MPI_INTEGER, isrc, mpi_tag_data, p_comm_glb, p_stat, p_err)
               CALL mpi_recv(tmp_data, ndata*DEF_DA_ENS_NUM, MPI_REAL8, isrc, mpi_tag_data+1, p_comm_glb, p_stat, p_err)
               this%hx_obs(tmp_idx,:) = tmp_data

               deallocate(tmp_idx)
               deallocate(tmp_data)
            ENDIF
         ENDDO
      ENDIF
      CALL mpi_bcast(this%hx_obs, this%y%nobs*DEF_DA_ENS_NUM, MPI_REAL8, p_address_master, p_comm_glb, p_err)
#endif

   END SUBROUTINE MR_forward

!-----------------------------------------------------------------------------

   SUBROUTINE SDC(zlnd, scv, snowdp, fsno)

!-----------------------------------------------------------------------------
! DESCRIPTION:
!   Snow depletion curve observation operator derived from CoLM snowfraction.
!   Convert snow water equivalent and snow depth to fractional snow cover.
!-----------------------------------------------------------------------------
      real(r8), intent(in)  :: zlnd    ! Aerodynamic roughness length over soil [m]
      real(r8), intent(in)  :: scv     ! Snow water equivalent [kg/m2]
      real(r8), intent(in)  :: snowdp  ! Snow depth [m]
      real(r8), intent(out) :: fsno    ! Fractional snow cover [-]

      real(r8) :: fmelt               ! Dimensionless melting factor
      real(r8), parameter :: m = 1.0  ! Melting factor exponent used in CLM4.5
!-----------------------------------------------------------------------------
      fsno = 0.0
      IF (snowdp > 0.) THEN
         fmelt = (scv/snowdp/100.) ** m
         fsno = tanh(snowdp/(2.5 * zlnd * fmelt))
      ENDIF

   END SUBROUTINE SDC

!-----------------------------------------------------------------------------

   SUBROUTINE MR_clear(this)

!-----------------------------------------------------------------------------
      class(MR_type), intent(inout)       :: this
!-----------------------------------------------------------------------------
      CALL this%y%clear()
      IF (allocated(this%hx_model)) deallocate(this%hx_model)
      IF (allocated(this%hx_obs  )) deallocate(this%hx_obs  )

   END SUBROUTINE MR_clear

!-----------------------------------------------------------------------------

   SUBROUTINE MR_set_init(this, configs)

!-----------------------------------------------------------------------------
      class(MR_set_type),   intent(inout) :: this
      type(MR_config_type), intent(in)    :: configs(:)

      integer                             :: i
!-----------------------------------------------------------------------------
      CALL this%clear()
      IF (allocated(this%sensors)) deallocate(this%sensors)
      IF (allocated(this%cfgs   )) deallocate(this%cfgs   )

      this%nsensor = 0
      this%nobs = 0
      IF (size(configs) == 0) RETURN

      this%nsensor = size(configs)

      allocate(this%cfgs(size(configs)))
      allocate(this%sensors(size(configs)))
      DO i = 1, size(configs)
         this%cfgs(i) = configs(i)
         CALL this%sensors(i)%init(this%cfgs(i)%source_name, &
            this%cfgs(i)%sensor_name, this%cfgs(i)%var_name, this%cfgs(i)%istream)
      ENDDO

   END SUBROUTINE MR_set_init

!-----------------------------------------------------------------------------

   SUBROUTINE MR_set_clear(this)

!-----------------------------------------------------------------------------
      class(MR_set_type), intent(inout)   :: this
      integer                             :: is
!-----------------------------------------------------------------------------
      this%nobs = 0
      IF (allocated(this%lat   )) deallocate(this%lat   )
      IF (allocated(this%lon   )) deallocate(this%lon   )
      IF (allocated(this%y     )) deallocate(this%y     )
      IF (allocated(this%sigma )) deallocate(this%sigma )
      IF (allocated(this%hx_obs)) deallocate(this%hx_obs)
      IF (.not. allocated(this%sensors)) RETURN
      DO is = 1, this%nsensor
         CALL this%sensors(is)%clear()
      ENDDO

   END SUBROUTINE MR_set_clear

!-----------------------------------------------------------------------------

   SUBROUTINE MR_set_concat(this)

!-----------------------------------------------------------------------------
      class(MR_set_type), intent(inout)   :: this
      integer                             :: is, n, offset
!-----------------------------------------------------------------------------
      this%nobs = 0
      IF (allocated(this%lat   )) deallocate(this%lat   )
      IF (allocated(this%lon   )) deallocate(this%lon   )
      IF (allocated(this%y     )) deallocate(this%y     )
      IF (allocated(this%sigma )) deallocate(this%sigma )
      IF (allocated(this%hx_obs)) deallocate(this%hx_obs)
      DO is = 1, this%nsensor
         IF (.not. allocated(this%sensors(is)%hx_obs)) CYCLE
         this%nobs = this%nobs + this%sensors(is)%y%nobs
      ENDDO
      IF (this%nobs == 0) RETURN
      allocate(this%lat(this%nobs))
      allocate(this%lon(this%nobs))
      allocate(this%y(this%nobs))
      allocate(this%hx_obs(this%nobs, DEF_DA_ENS_NUM))
      allocate(this%sigma(this%nobs))

      ! Concatenate observations and matching H(x) in stream order.
      offset = 0
      DO is = 1, this%nsensor
         IF (.not. allocated(this%sensors(is)%hx_obs)) CYCLE
         n = this%sensors(is)%y%nobs
         IF (n == 0) CYCLE
         this%lat(offset+1:offset+n) = this%sensors(is)%y%lat
         this%lon(offset+1:offset+n) = this%sensors(is)%y%lon
         this%y(offset+1:offset+n) = this%sensors(is)%y%y
         this%sigma(offset+1:offset+n) = this%sensors(is)%y%sigma
         this%hx_obs(offset+1:offset+n,:) = this%sensors(is)%hx_obs
         offset = offset + n
      ENDDO

   END SUBROUTINE MR_set_concat

!-----------------------------------------------------------------------------

   SUBROUTINE MR_set_forward(this, idate, deltim)

!-----------------------------------------------------------------------------
      class(MR_set_type), intent(inout)   :: this
      integer,            intent(in)      :: idate(3)
      real(r8),           intent(in)      :: deltim

      integer                             :: is
!-----------------------------------------------------------------------------
      DO is = 1, this%nsensor
         CALL this%sensors(is)%forward(idate, deltim)
      ENDDO
      CALL this%concat()

   END SUBROUTINE MR_set_forward

!-----------------------------------------------------------------------------
END MODULE MOD_DA_Data_MR
#endif