#include <define.h>

#ifdef DataAssimilation
MODULE MOD_DA_Source_ANATQ
!-----------------------------------------------------------------------------
! DESCRIPTION:
!   Analysis-derived 2 m temperature and relative humidity pseudo-observation
!   handling for land data assimilation.
!
! WORKFLOW:
!   1. Forward: select patches with changed T2M or RH2M ensemble means, use the
!      analysis means as pseudo-observations, and gather matching H(x).
!      Combine temperature records first, followed by humidity records.
!   2. Clear: release current pseudo-observations and H(x).
!
! SUPPORTED:
!   T2M:
!      Pseudo-observations from 2 m temperature analyses [K].
!   RH2M:
!      Pseudo-observations from 2 m relative humidity analyses [0-1].
!
! NOTES:
!   Each assimilation target has at most one ANATQ source, so no separate
!   set or sensor list is needed. The observation error standard deviations
!   are fixed internally (1 K for T2M and 0.04 for RH2M).
!
! HISTORY:
!   Lu Li, 11/2026: DA v1.0
!-----------------------------------------------------------------------------
   USE MOD_Precision
   USE MOD_Namelist
   USE MOD_LandPatch
   USE MOD_SPMD_Task
   USE MOD_Vars_Global
   USE MOD_Vars_TimeInvariants
   USE MOD_DA_Type_Pseudo
   USE MOD_DA_Assim_SCREEN
   IMPLICIT NONE

!-----------------------------------------------------------------------------
! Analysis-derived pseudo-observations for one assimilation target
!-----------------------------------------------------------------------------
   type :: ANATQ_type

      integer                             :: nobs = 0                      ! Total number of temperature and humidity records
      real(r8), allocatable               :: lat(:)                        ! Observation latitudes [deg]
      real(r8), allocatable               :: lon(:)                        ! Observation longitudes [deg]
      real(r8), allocatable               :: y(:)                          ! Analysis ensemble means of the selected variable
      real(r8), allocatable               :: sigma(:)                      ! Observation error standard deviations
      real(r8), allocatable               :: hx_obs(:,:)                   ! Observation-space forecast ensemble H(x)

   CONTAINS

      procedure, PUBLIC                   :: forward => ANATQ_forward      ! Construct and combine both variable groups
      procedure, PUBLIC                   :: clear   => ANATQ_clear        ! Clear current pseudo-observations and H(x)

   END type ANATQ_type

!-----------------------------------------------------------------------------

CONTAINS

!-----------------------------------------------------------------------------

   SUBROUTINE ANATQ_forward(this)

!-----------------------------------------------------------------------------
      class(ANATQ_type), intent(inout)    :: this

      type(pseudo_obs_type)               :: y_t2m, y_rh2m                 ! Pseudo-observations (save in type)
      real(r8), allocatable               :: hx_t2m(:,:), hx_rh2m(:,:)     ! H(x) buffers
      real(r8), allocatable               :: y(:)                          ! Analysis means on local patches
      real(r8)                            :: sigma                         ! Observation error standard deviation
      logical, allocatable                :: mask(:)                       ! Local patches with changed analysis means
      integer                             :: iens                          ! Ensemble member index
      integer                             :: iworker                       ! Worker index
      integer                             :: nlocal                        ! Local record count
      integer                             :: offset                        ! Running record offset
      integer                             :: n                             ! Current-variable record count
!-----------------------------------------------------------------------------
      CALL this%clear()

      IF (p_is_worker) THEN
         allocate(mask(numpatch), y(numpatch))

         sigma = 1.0_r8
         y = sum(tref_ens_a(1:DEF_DA_ENS_NUM,:), dim=1) / DEF_DA_ENS_NUM
         mask = abs(y - sum(tref_ens_f(1:,:), dim=1)/DEF_DA_ENS_NUM) &
            > 0.001_r8*sigma
      ENDIF

      CALL y_t2m%read(mask, y, sigma)
      n = y_t2m%nobs
      IF (n > 0) THEN
         allocate(hx_t2m(DEF_DA_ENS_NUM,n))
         IF (p_is_worker) THEN
            nlocal = count(mask)
            CALL mpi_send(nlocal, 1, MPI_INTEGER, p_address_master, mpi_tag_size, p_comm_glb, p_err)
            IF (nlocal > 0) THEN
               DO iens = 1, DEF_DA_ENS_NUM
                  hx_t2m(iens,1:nlocal) = pack(tref_ens_f(iens,:), mask)
               ENDDO
               CALL mpi_send(hx_t2m(:,1:nlocal), DEF_DA_ENS_NUM*nlocal, MPI_REAL8, &
                  p_address_master, mpi_tag_data, p_comm_glb, p_err)
            ENDIF
         ENDIF

         IF (p_is_master) THEN
            offset = 0
            DO iworker = 0, p_np_worker-1
               CALL mpi_recv(nlocal, 1, MPI_INTEGER, p_address_worker(iworker), &
                  mpi_tag_size, p_comm_glb, p_stat, p_err)
               IF (nlocal > 0) THEN
                  CALL mpi_recv(hx_t2m(:,offset+1:offset+nlocal), DEF_DA_ENS_NUM*nlocal, MPI_REAL8, &
                     p_address_worker(iworker), mpi_tag_data, p_comm_glb, p_stat, p_err)
                  offset = offset + nlocal
               ENDIF
            ENDDO
         ENDIF

         CALL mpi_bcast(hx_t2m, n*DEF_DA_ENS_NUM, MPI_REAL8, &
            p_address_master, p_comm_glb, p_err)
      ENDIF

      IF (p_is_worker) THEN
         sigma = 0.04_r8
         y = sum(rhref_ens_a(1:DEF_DA_ENS_NUM,:), dim=1) / DEF_DA_ENS_NUM
         mask = abs(y - sum(rhref_ens_f(1:,:), dim=1)/DEF_DA_ENS_NUM) &
            > 0.001_r8*sigma
      ENDIF

      CALL y_rh2m%read(mask, y, sigma)
      n = y_rh2m%nobs
      IF (n > 0) THEN
         allocate(hx_rh2m(DEF_DA_ENS_NUM,n))
         IF (p_is_worker) THEN
            nlocal = count(mask)
            CALL mpi_send(nlocal, 1, MPI_INTEGER, p_address_master, mpi_tag_size, p_comm_glb, p_err)
            IF (nlocal > 0) THEN
               DO iens = 1, DEF_DA_ENS_NUM
                  hx_rh2m(iens,1:nlocal) = pack(rhref_ens_f(iens,:), mask)
               ENDDO
               CALL mpi_send(hx_rh2m(:,1:nlocal), DEF_DA_ENS_NUM*nlocal, MPI_REAL8, &
                  p_address_master, mpi_tag_data, p_comm_glb, p_err)
            ENDIF
         ENDIF

         IF (p_is_master) THEN
            offset = 0
            DO iworker = 0, p_np_worker-1
               CALL mpi_recv(nlocal, 1, MPI_INTEGER, p_address_worker(iworker), &
                  mpi_tag_size, p_comm_glb, p_stat, p_err)
               IF (nlocal > 0) THEN
                  CALL mpi_recv(hx_rh2m(:,offset+1:offset+nlocal), DEF_DA_ENS_NUM*nlocal, MPI_REAL8, &
                     p_address_worker(iworker), mpi_tag_data, p_comm_glb, p_stat, p_err)
                  offset = offset + nlocal
               ENDIF
            ENDDO
         ENDIF

         CALL mpi_bcast(hx_rh2m, n*DEF_DA_ENS_NUM, MPI_REAL8, &
            p_address_master, p_comm_glb, p_err)
      ENDIF

      this%nobs = y_t2m%nobs + y_rh2m%nobs
      IF (this%nobs == 0) RETURN

      allocate(this%lat(this%nobs))
      allocate(this%lon(this%nobs))
      allocate(this%y(this%nobs))
      allocate(this%sigma(this%nobs))
      allocate(this%hx_obs(this%nobs, DEF_DA_ENS_NUM))

      offset = 0
      IF (y_t2m%nobs > 0) THEN
         n = y_t2m%nobs
         this%lat(offset+1:offset+n) = y_t2m%lat
         this%lon(offset+1:offset+n) = y_t2m%lon
         this%y(offset+1:offset+n) = y_t2m%y
         this%sigma(offset+1:offset+n) = y_t2m%sigma
         this%hx_obs(offset+1:offset+n,:) = transpose(hx_t2m)
         offset = offset + n
      ENDIF

      IF (y_rh2m%nobs > 0) THEN
         n = y_rh2m%nobs
         this%lat(offset+1:offset+n) = y_rh2m%lat
         this%lon(offset+1:offset+n) = y_rh2m%lon
         this%y(offset+1:offset+n) = y_rh2m%y
         this%sigma(offset+1:offset+n) = y_rh2m%sigma
         this%hx_obs(offset+1:offset+n,:) = transpose(hx_rh2m)
      ENDIF

   END SUBROUTINE ANATQ_forward

!-----------------------------------------------------------------------------

   SUBROUTINE ANATQ_clear(this)

!-----------------------------------------------------------------------------
      class(ANATQ_type), intent(inout)    :: this
!-----------------------------------------------------------------------------
      this%nobs = 0
      IF (allocated(this%lat   )) deallocate(this%lat   )
      IF (allocated(this%lon   )) deallocate(this%lon   )
      IF (allocated(this%y     )) deallocate(this%y     )
      IF (allocated(this%sigma )) deallocate(this%sigma )
      IF (allocated(this%hx_obs)) deallocate(this%hx_obs)

   END SUBROUTINE ANATQ_clear

!-----------------------------------------------------------------------------
END MODULE MOD_DA_Source_ANATQ
#endif
