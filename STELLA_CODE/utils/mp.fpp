# include "define.inc"

!###############################################################################
!                   SET-UP MPI (Message Passing Interface)
!###############################################################################
! 
! <doc> Easier Fortran90 interface to the MPI Message Passing Library. </doc>
! 
!     (c) Copyright 1991 to 1998 by Michael A. Beer, William D. Dorland,
!     P. B. Snyder, Q. P. Liu, and Gregory W. Hammett. ALL RIGHTS RESERVED.
! 
! Modified by Michael Barnes in 2017, 2018 and 2019.
! Modified by Dennis St-Onge in 2020 and 2021.
! Modified by Hanne Thienpondt in 2025: Added NUMA-aware split of processors.
! 
! Communicators
!----------------
!  comm_all      - every processor
!  comm_shared   - every processor on a node (shared memory)
!  comm_group    - every processor on a given job
!  comm_sgroup   - every processor on a node on a given job (shared memory)
! 
!  comm_node     - communicator that links procs of same rank across comm_shared
!  comm_cross    - communicator that links procs of same rank across comm_group
!  comm_scross   - communicator that links procs of same rank across comm_sgroup
! 
! Note: mp_mpi_r8.f90 is a version of mp_mpi.f90 to use when compiling
! with -r8 (where the default real type is taken to be 8 bytes).  Just
! replaced all occurances of MPI_REAL with MPI_DOUBLE_PRECISION and
! MPI_COMPLEX with MPI_DOUBLE_COMPLEX.
! 
!###############################################################################

module mp

#ifndef MPIINC
   use mpi
#endif

   implicit none
   private

   public :: init_mp, finish_mp
   public :: broadcast, sum_reduce, sum_allreduce
   public :: broadcast_with_comm
   public :: max_reduce, max_allreduce
   public :: min_reduce, min_allreduce
   public :: comm_split, comm_free
   public :: nproc, nthreads, iproc, proc0, job, min_proc
   public :: nshared_proc
   public :: send, ssend, receive
   public :: numnodes, inode
   public :: barrier
   public :: waitany
   public :: split_n_tasks
   public :: mp_abort
   public :: mpireal, mpicmplx, real_size, nbytes_real
   public :: sgproc0
! MAB> needed by Trinity
   public :: scope, allprocs, sharedprocs, subprocs, crossdomprocs, sharedsubprocs, scrossdomprocs
   public :: comm_group, comm_sgroup
   public :: all_to_group, group_to_all
   public :: trin_flag
! <MAB
   public :: init_job_topology
   public :: mp_comm, curr_focus
   public :: mp_info
   public :: mp_gather
#ifdef ISO_C_BINDING
   public :: create_shared_memory_window
#endif

#ifdef MPIINC
! CMR: defined MPIINC for machines where need to include mpif.h
   include 'mpif.h'
#endif

   !comm_all      - every processor
   !comm_shared   - every processor on a node (shared memory)
   !comm_group    - every processor on a given job
   !comm_sgroup   - every processor on a node on a given job (shared memory)

   !comm_node     - communicator that links procs of same rank across comm_shared
   !comm_cross    - communicator that links procs of same rank across comm_group
   !comm_scross   - communicator that links procs of same rank across comm_sgroup

   integer, pointer :: nproc
   integer, target :: ntot_proc, nshared_proc, ngroup_proc, ndomain_proc
   integer, target :: nsgroup_proc, nscross_proc

   integer :: numnodes, inode

   integer, pointer :: iproc
   integer, target :: aproc, sproc, gproc, cproc, sgproc, scproc

   logical, pointer :: proc0
   logical, target :: aproc0, sproc0, gproc0, sgproc0

   integer :: mpi_comm_world_private
   integer, pointer :: mp_comm
   integer, target :: comm_all, comm_shared, comm_node, comm_group, comm_cross
   integer, target :: comm_sgroup, comm_scross

   integer :: curr_focus

   integer, parameter :: mp_info = MPI_INFO_NULL

   ! Number of OpenMP threads available at runtime
   integer :: nthreads

   integer :: job = 0, min_proc
   integer(kind(MPI_REAL)) :: mpireal, mpicmplx
   integer(kind=MPI_ADDRESS_KIND) :: real_size

   integer, parameter ::      allprocs = 0, &
                         sharedprocs = 1, &
                         subprocs = 2, &
                         crossdomprocs = 3, &
                         sharedsubprocs = 4, &
                         scrossdomprocs = 5

   integer :: nbytes_real
! needed for Trinity -- MAB
   integer, dimension(:), allocatable :: grp0
   logical :: trin_flag = .false.

   interface broadcast
      module procedure broadcast_integer
      module procedure broadcast_integer_array

      module procedure broadcast_real
      module procedure broadcast_real_array
      module procedure broadcast_real_2array
      module procedure broadcast_real_3array
      module procedure broadcast_real_4array
      module procedure broadcast_real_5array

      module procedure broadcast_complex
      module procedure broadcast_complex_array
      module procedure broadcast_complex_2array
      module procedure broadcast_complex_3array
      module procedure broadcast_complex_4array

      module procedure broadcast_logical
      module procedure broadcast_logical_array

      module procedure bcastfrom_integer
      module procedure bcastfrom_integer_array

      module procedure bcastfrom_real
      module procedure bcastfrom_real_array

      module procedure bcastfrom_complex
      module procedure bcastfrom_complex_array
      module procedure bcastfrom_complex_2array

      module procedure bcastfrom_logical
      module procedure bcastfrom_logical_array

      module procedure broadcast_character
      module procedure bcastfrom_character
   end interface

   interface sum_reduce
      module procedure sum_reduce_integer
      module procedure sum_reduce_integer_array

      module procedure sum_reduce_real
      module procedure sum_reduce_real_array
      module procedure sum_reduce_real_2array
      module procedure sum_reduce_real_3array
      module procedure sum_reduce_real_4array
      module procedure sum_reduce_real_5array

      module procedure sum_reduce_complex
      module procedure sum_reduce_complex_array
      module procedure sum_reduce_complex_2array
      module procedure sum_reduce_complex_3array
      module procedure sum_reduce_complex_4array
      module procedure sum_reduce_complex_5array
   end interface

   !KDN 100526: Allows summing into alternate variable
   !rather than overwriting local data
!  interface sum_reduce_alt
!     module procedure sum_reduce_alt_complex_3array
!  end interface

   interface sum_allreduce
      module procedure sum_allreduce_integer
      module procedure sum_allreduce_integer_array
      module procedure sum_allreduce_integer_2array

      module procedure sum_allreduce_real
      module procedure sum_allreduce_real_array
      module procedure sum_allreduce_real_2array
      module procedure sum_allreduce_real_3array
      module procedure sum_allreduce_real_4array
      module procedure sum_allreduce_real_5array

      module procedure sum_allreduce_complex
      module procedure sum_allreduce_complex_array
      module procedure sum_allreduce_complex_2array
      module procedure sum_allreduce_complex_3array
      module procedure sum_allreduce_complex_4array
      module procedure sum_allreduce_complex_5array
   end interface

   interface max_reduce
      module procedure max_reduce_integer
      module procedure max_reduce_integer_array

      module procedure max_reduce_real
      module procedure max_reduce_real_array
   end interface

   interface max_allreduce
      module procedure max_allreduce_integer
      module procedure max_allreduce_integer_array

      module procedure max_allreduce_real
      module procedure max_allreduce_real_array
   end interface

   interface min_reduce
      module procedure min_reduce_integer
      module procedure min_reduce_integer_array

      module procedure min_reduce_real
      module procedure min_reduce_real_array
   end interface

   interface min_allreduce
      module procedure min_allreduce_integer
      module procedure min_allreduce_integer_array

      module procedure min_allreduce_real
      module procedure min_allreduce_real_array
   end interface

   interface send
      module procedure send_integer
      module procedure send_integer_array

      module procedure send_real
      module procedure send_real_array
      module procedure send_real_array_2d

      module procedure send_complex
      module procedure send_complex_array
      module procedure send_complex_array_4d
      module procedure nonblocking_send_complex_array

      module procedure send_logical
      module procedure send_logical_array

      module procedure send_character
   end interface

   interface receive
      module procedure receive_integer
      module procedure receive_integer_array

      module procedure receive_real
      module procedure receive_real_array
      module procedure receive_real_array_2d

      module procedure receive_complex
      module procedure receive_complex_array
      module procedure receive_complex_2array
      module procedure receive_complex_array_4d
      module procedure nonblocking_receive_complex_array

      module procedure receive_logical
      module procedure receive_logical_array

      module procedure receive_character
   end interface

! MAB> needed for Trinity
! synchronous sends
   interface ssend
      module procedure ssend_integer
      module procedure ssend_integer_array

      module procedure ssend_real
      module procedure ssend_real_array

      module procedure ssend_complex
      module procedure ssend_complex_array
      module procedure ssend_complex_2array

      module procedure ssend_logical
      module procedure ssend_logical_array
   end interface

! send stuff from global proc0 to group proc0s
   interface all_to_group
      module procedure all_to_group_real
      module procedure all_to_group_real_array
   end interface

! send stuff from group proc0s to global proc0
   interface group_to_all
      module procedure group_to_all_real
      module procedure group_to_all_real_array
   end interface
! <MAB

contains

!###############################################################################
!                                INITIALISATION                                 
!###############################################################################

   subroutine init_mp(comm_in)
   
      ! Import numerical precision info and error output unit
      use constants, only: pi, kind_rs, kind_rd
      use file_utils, only: error_unit
#ifdef USE_OPENMP
      use omp_lib
#endif 
      
      implicit none
      
      ! Optional input communicator (allows embedding in a larger MPI program)
      integer, intent(in), optional :: comm_in
      
      ! Local variables
      !integer :: info_numa
      integer :: ierror
      integer :: provided_mpi_thread_level
      integer :: min_shared_proc, max_shared_proc, node_proc, max_node_proc, comm_node_shared
      logical :: init
      
      !-------------------------------------------------------------------------
      ! Ensure MPI is initialized
      !-------------------------------------------------------------------------

      ! Check whether MPI has already been initialized, if not, initialise MPI
      call mpi_initialized(init, ierror)
#ifdef USE_OPENMP
      if (.not. init) call mpi_init_thread(MPI_THREAD_FUNNELED, provided_mpi_thread_level, ierror)
      if(provided_mpi_thread_level < MPI_THREAD_FUNNELED) then
         call mp_abort("ERROR: MPI Implementation does not support MPI_THREAD_FUNNELED. " // &
              "Compile without OpenMP or switch MPI implementation")
      end if
#else
      if (.not. init) call mpi_init(ierror)
#endif
      
      ! Duplicate MPI_COMM_WORLD to avoid accidental modification elsewhere
      call mpi_comm_dup(mpi_comm_world, mpi_comm_world_private, ierror)
      
      ! Use user-supplied communicator if present; otherwise use private WORLD
      ! Set <comm_all> which is the parent communicator, which is typically MPI_COMM_WORLD
      if (present(comm_in)) then
         comm_all = comm_in
      else
         comm_all = mpi_comm_world_private
      end if
      
      !-------------------------------------------------------------------------
      ! Global communicator information
      !-------------------------------------------------------------------------
   
      ! Total number of processes <ntot_proc> in the global communicator
      call mpi_comm_size(comm_all, ntot_proc, ierror)
      
      ! Rank <aproc> of this process in the global communicator
      call mpi_comm_rank(comm_all, aproc, ierror)
      
      ! Set <aproc0> to True if this is rank 0 in the global communicator ("master" rank)
      aproc0 = (aproc == 0)
      
      !-------------------------------------------------------------------------
      ! Create a shared-memory communicator
      !  - MPI-4: split by NUMA domain (resource-guided)
      !  - MPI-3: split by node (mpi_comm_type_shared)
      !-------------------------------------------------------------------------


      ! Split communicator by shared-memory NUMA (Non-Uniform Memory Access) domains (MPI-4 feature)
      ! In short, all processes on the same physical socket / node end up in the same comm_shared.
      ! While the global (or parent) communicator <comm_all> contains all processors,
      ! each <comm_shared> communicator contains the processors which can access the same memory.
      ! This typically groups processor per socket / node, since those can access the same "shared memory"
      ! Recall that <aproc> is the rank on the global communicator <comm_all>
      ! The first option splits by NUMA domains, the second by nodes.
      ! For both it is VERY important that each domain has the same number of CPUs.
#ifdef SPLIT_BY_NUMA
      call mpi_comm_split_type(comm_all, ompi_comm_type_numa, aproc, mp_info, comm_shared, ierror)
#else
      call mpi_comm_split_type(comm_all, mpi_comm_type_shared, aproc, mp_info, comm_shared, ierror)
#endif

      ! Number of processes <nshared_proc> on the shared-memory communicator <comm_shared>
      ! This typically corresponds to the number of processors on a single node
      call mpi_comm_size(comm_shared, nshared_proc, ierror)
      
      ! Rank <sproc> of this process within the shared-memory communicator (i.e. within a node)
      call mpi_comm_rank(comm_shared, sproc, ierror)

#ifdef SPLIT_BY_NUMA
      ! The NUMA domains (sockets) only have the same number of processes if Slurm divides the processes
      ! evenly over the sockets of every node, which it does not do by default (e.g. with only --ntasks).
      ! Moreover, when stella is started with srun instead of mpirun, OpenMPI does not know to which cores
      ! the processes are bound, and puts every process in a NUMA domain of its own, so that nothing is shared.
      ! In both cases, use one shared-memory domain per node instead of stopping with an error.
      call mpi_comm_split_type(comm_all, mpi_comm_type_shared, aproc, mp_info, comm_node_shared, ierror)
      call mpi_comm_size(comm_node_shared, node_proc, ierror)
      call mpi_allreduce(node_proc, max_node_proc, 1, mpi_integer, mpi_max, comm_all, ierror)
      call mpi_allreduce(nshared_proc, min_shared_proc, 1, mpi_integer, mpi_min, comm_all, ierror)
      call mpi_allreduce(nshared_proc, max_shared_proc, 1, mpi_integer, mpi_max, comm_all, ierror)
      if (min_shared_proc /= max_shared_proc .or. (max_shared_proc == 1 .and. max_node_proc > 1)) then
         if (aproc0) then
            if (min_shared_proc /= max_shared_proc) then
               write (*, '(A, I0, A, I0, A)') ' WARNING: the NUMA domains have between ', min_shared_proc, ' and ', &
                  max_shared_proc, ' processes, so one shared-memory domain per node is used instead of one per NUMA domain.'
               write (*, '(A)') '          This is slower; give every socket the same number of processes, e.g. with the Slurm options'
               write (*, '(A)') '          --ntasks-per-node=<n> --ntasks-per-socket=<n/2> --distribution=block:block'
            else
               write (*, '(A)') ' WARNING: MPI put every process in a NUMA domain of its own (e.g. when stella is started with srun),'
               write (*, '(A)') '          so one shared-memory domain per node is used instead of one per NUMA domain.'
               write (*, '(A)') '          Start stella with mpirun to share the response matrix within every NUMA domain.'
            end if
         end if
         call mpi_comm_free(comm_shared, ierror)
         comm_shared = comm_node_shared
         call mpi_comm_size(comm_shared, nshared_proc, ierror)
         call mpi_comm_rank(comm_shared, sproc, ierror)
      else
         call mpi_comm_free(comm_node_shared, ierror)
      end if
#endif
      
      ! Set <sproc0> to True if this is rank 0 in the shared-memory communicator ("master" rank)
      sproc0 = (sproc == 0)
      
      !-------------------------------------------------------------------------
      ! Node-level communicator (one rank per node, grouped across nodes)
      !-------------------------------------------------------------------------
   
      ! Create a communicator that groups processes with the same <sproc> rank
      ! i.e. ranks with the same intra-node index across all nodes
      ! This assumes each shared-memory domain has the same number of CPUs
      call mpi_comm_split(comm_all, sproc, aproc, comm_node, ierror)
      
      ! Number of processes <numnodes> on the intra-node communicator <comm_node>
      ! Number of nodes (i.e. size of this communicator)
      call mpi_comm_size(comm_node, numnodes, ierror)
      
      ! Rank <inode> of this process in the node-level communicator
      call mpi_comm_rank(comm_node, inode, ierror)

      ! Cross-node communicator (one process per node)
      comm_scross = comm_node
      nscross_proc = numnodes
      scproc = inode

      !-------------------------------------------------------------------------
      ! Initialize default "group" communicators
      !-------------------------------------------------------------------------
   
      ! Group communicator is global communicator unless changed by job fork
      comm_group = comm_all
      ngroup_proc = ntot_proc
      gproc = aproc
      gproc0 = aproc0

      ! Shared subgroup communicator (shared memory within a group)
      comm_sgroup = comm_shared
      nsgroup_proc = nshared_proc
      sgproc = sproc
      sgproc0 = sproc0
      
      !-------------------------------------------------------------------------
      ! Set communicator "scope" and synchronize node IDs
      !-------------------------------------------------------------------------

      ! Temporarily switch scope to shared-memory communicator
      call scope(sharedprocs)
      
      ! Broadcast node index so all shared-memory ranks know their node ID
      call broadcast(inode)
      
      ! Restore scope to global communicator
      call scope(allprocs)

      !-------------------------------------------------------------------------
      ! Determine minimum number of shared processes across all nodes
      !-------------------------------------------------------------------------
   
      min_proc = nshared_proc
      call min_allreduce(min_proc)

      !-------------------------------------------------------------------------
      ! Set MPI datatypes and sizes according to real precision
      !-------------------------------------------------------------------------
   
      ! Single precision build (real*4)
      if ((kind(pi) == kind_rs) .and. (kind_rs /= kind_rd)) then
         mpireal = MPI_REAL
         mpicmplx = MPI_COMPLEX
         real_size = 4_MPI_ADDRESS_KIND
         nbytes_real = 4
         
      ! Double precision build (real*8)
      else if (kind(pi) == kind_rd) then
         mpireal = MPI_DOUBLE_PRECISION
         mpicmplx = MPI_DOUBLE_COMPLEX
         real_size = 8_MPI_ADDRESS_KIND
         nbytes_real = 8
         
      ! Precision mismatch: unsupported configuration
      else
         write (error_unit(), *) 'ERROR: precision mismatch in mpi'
      end if

#ifdef USE_OPENMP
      !-------------------------------------------------------------------------
      ! Query how many threads the OpenMP runtime provides
      !-------------------------------------------------------------------------

      !$omp parallel default(none) shared(nthreads)
         nthreads = omp_get_num_threads()
      !$omp end parallel
#else 
      nthreads = 0
#endif

   end subroutine init_mp

!###############################################################################
!                                  MPI SCOPE                                    
!###############################################################################
! This routine rebinds generic MPI handles (mp_comm, nproc, iproc, proc0) to 
! different communicators, allowing the rest of the code to be written simpler.
!###############################################################################
   subroutine scope(focus)

      ! Identifier selecting which communicator to activate
      integer, intent(in) :: focus
      
      ! Global communicator: all MPI processes
      if (focus == allprocs) then
         curr_focus = allprocs
         mp_comm => comm_all
         nproc => ntot_proc
         iproc => aproc
         proc0 => aproc0
      
      ! Shared-memory communicator: processes on the same node
      else if (focus == sharedprocs) then
         curr_focus = sharedprocs
         mp_comm => comm_shared
         nproc => nshared_proc
         iproc => sproc
         proc0 => sproc0
         
      ! Subgroup communicator (e.g. domain decomposition groups)
      else if (focus == subprocs) then
         curr_focus = subprocs
         mp_comm => comm_group
         nproc => ngroup_proc
         iproc => gproc
         proc0 => gproc0
         
      ! Cross-domain communicator (one rank per domain)
      ! Note that there is no meaningful "rank 0" in this communicator... be careful
      else if (focus == crossdomprocs) then
         curr_focus = crossdomprocs
         mp_comm => comm_cross
         nproc => ndomain_proc
         iproc => cproc
         proc0 => null() 
         
      ! Shared-memory subgroup communicator
      else if (focus == sharedsubprocs) then
         curr_focus = sharedsubprocs
         mp_comm => comm_sgroup
         nproc => nsgroup_proc
         iproc => sgproc
         proc0 => sgproc0
         
      ! Shared cross-domain communicator
      ! Note that there is no meaningful "rank 0" in this communicator... be careful
      else if (focus == scrossdomprocs) then
         curr_focus = scrossdomprocs
         mp_comm => comm_scross
         nproc => nscross_proc
         iproc => scproc
         proc0 => null()
      end if

   end subroutine scope

!###############################################################################
!                                    JOBS                                       
!###############################################################################
   subroutine init_job_topology(ncolumns, group0, ierr)

      implicit none
!    integer, parameter :: reorder=1
      ! TT: I changed variable definition by assuming integer 1 corresponds to
      ! TT: logical .true. but I am not sure if reorder is needed.
      ! TT: In any case this subroutine is only called when you use job fork.
      logical, parameter :: reorder = .true.
      integer :: ip, j, comm2d, id2d, ierr, nrows
      integer, intent(in) :: ncolumns
      integer, dimension(0:), intent(out) :: group0
      integer, parameter :: ndim = 2
      integer, dimension(ndim) :: dims
      integer, dimension(0:ndim - 1) :: coords1d, coords2d
      logical, dimension(0:ndim - 1) :: belongs
      logical, dimension(ndim) :: period

      logical :: isroot

      if (.not. allocated(grp0)) allocate (grp0(0:size(group0) - 1))

! calculate dimensions  mpi processor grid will have and check that
! ncolumns*nrows = number of processes

! nrows is # of processors per job (or group)
      nrows = ntot_proc / ncolumns
      dims = (/ncolumns, nrows/)
      if (ntot_proc /= ncolumns * nrows) then
         ierr = 1
         if (aproc0) write (*, *) 'Number of processes must be divisible by number of groups'
         return
      end if
      ngroup_proc = nrows
      ndomain_proc = ncolumns

      ! create 2d cartesian topology for processes

      period = (/.false., .false./)  !! no circular shift

      call mpi_cart_create(comm_all, ndim, dims, period, reorder, comm2d, ierr)
      call mpi_comm_rank(comm2d, id2d, ierr)
      call mpi_cart_coords(comm2d, id2d, ndim, coords2d, ierr)

! each processor knows which subgrid it is in from variable mpi_group
      job = coords2d(0)

! create 1d subgrids from 2d processor grid, variable belongs denotes
! whether processor grid is split by column or row

! this group denotes processors on a single flux tube in a multi-tube
! simulation (e.g. for Trinity)

      belongs(1) = .true.    ! this dimension belongs to subgrid
      belongs(0) = .false.

      call mpi_cart_sub(comm2d, belongs, comm_group, ierr)
      call mpi_comm_rank(comm_group, gproc, ierr)
      call mpi_cart_coords(comm_group, gproc, 1, coords1d, ierr)
      gproc0 = (gproc == 0)

! this group denotes processor with different domains at shared
! vpa_mu_s coordinates, with the intended purpose to couple separate
! flux tubes radially

      belongs(1) = .false.    ! this dimension belongs to subgrid
      belongs(0) = .true.

      call mpi_cart_sub(comm2d, belongs, comm_cross, ierr)
      call mpi_comm_rank(comm_cross, cproc, ierr)
      !call mpi_cart_coords(comm_cross, cproc, 1, crosscoords1d, ierr)

      if (job /= cproc) call mp_abort("topology coordinates")

! find root process of each 1d subgrid and place in array group0 indexed
! from 0 to subgrids-1

! MAB> following two lines were incorrect
!    j=1
!    group0(0) = 0
! replace with
      j = 0
      if (proc0 .and. gproc0) then
         group0(0) = 0
         j = 1
      end if
! <MAB
      do ip = 1, ntot_proc - 1
         if (proc0) then
            call receive(isroot, ip)
            if (isroot) then
               group0(j) = ip
               j = j + 1
            end if
         else if (ip == aproc) then
            call send(gproc0, 0)
         end if
         call barrier
      end do

!the next communicator is between all cores on a given node for a given job(i.e. shared memory)
      call mpi_comm_split_type(comm_group, mpi_comm_type_shared, aproc, mp_info, comm_sgroup, ierr)
      call mpi_comm_size(comm_sgroup, nsgroup_proc, ierr)
      call mpi_comm_rank(comm_sgroup, sgproc, ierr)
      sgproc0 = sgproc == 0

      call mpi_comm_split(comm_group, sgproc, gproc, comm_scross, ierr)
      call mpi_comm_size(comm_scross, nscross_proc, ierr)
      call mpi_comm_rank(comm_scross, scproc, ierr)

!let all processors have the group0 array
      call broadcast(group0)

      grp0 = group0

! TT> brought down here from init_job_name in file_utils.fpp
      call scope(subprocs)
! <TT

!get the minimum number of procs on a node for a given job
      min_proc = nsgroup_proc
      call min_allreduce(min_proc)

   end subroutine init_job_topology


!###############################################################################
!                             SHARED MEMORY WINDOW                              
!###############################################################################
! Creates a shared memory window of a specific size.
! Returns the MPI window, as well as the pointer to the specific
! address in memory to be used with c_f_pointer
!###############################################################################
#ifdef ISO_C_BINDING
   subroutine create_shared_memory_window(win_size, window, cur_pos)

      use, intrinsic :: iso_c_binding, only: c_ptr, c_f_pointer, c_intptr_t
      use mpi

      implicit none

      integer(kind=MPI_ADDRESS_KIND), intent(inout) :: win_size
      integer, intent(out) :: window
      integer(c_intptr_t), optional, intent(out) :: cur_pos
      integer :: disp_unit = 1
      integer :: prior_focus, ierr
      integer(kind=MPI_ADDRESS_KIND) :: memory_model
      logical :: flag
      type(c_ptr) :: cptr

      prior_focus = curr_focus
      call scope(sharedsubprocs)
      call mpi_win_allocate_shared(win_size, disp_unit, MPI_INFO_NULL, mp_comm, cptr, window, ierr)

      ! Make sure all the procs have the right memory address
      if (.not. sgproc0) then
         call mpi_win_shared_query(window, 0, win_size, disp_unit, cptr, ierr)
      end if
      call mpi_win_fence(0, window, ierr)

      call mpi_win_get_attr(window, MPI_WIN_MODEL, memory_model, flag, ierr)

      if (flag) then
         if (memory_model /= MPI_WIN_UNIFIED) then
            call mp_abort('MPI_WIN_MODEL is not MPI_WIN_UNIFIED. Compile withou HAS_ISO_C_BINDING')
         end if
      else
         call mp_abort('MPI_WIN_MODEL not found. Compile withou HAS_ISO_C_BINDING')
      end if

      !the following is a hack that allows us to perform pointer arithmetic in Fortran
      if (present(cur_pos)) cur_pos = transfer(cptr, cur_pos)

      call scope(prior_focus)

   end subroutine create_shared_memory_window
#endif

!###############################################################################
!                         SPLIT TASKS OVER COMMUNICATOR                         
!###############################################################################
! Split <n> tasks over the current communicator. Returns the low and high
! indices for a given processor. Assumes indices start at 1.
! This is used for the LU decomposition and radial variation.
!###############################################################################
   subroutine split_n_tasks(n, lo, hi)

      implicit none

      integer, intent(in) :: n
      integer, intent(out) :: lo, hi

      integer :: n_div, n_mod

      n_div = n / nproc
      n_mod = mod(n, nproc)

      lo = iproc * n_div + 1 + min(iproc, n_mod)
      hi = lo + n_div - 1
      if (iproc < n_mod) hi = hi + 1

   end subroutine split_n_tasks
   
!###############################################################################
!                                  FINISH MPI                                   
!###############################################################################

   subroutine finish_mp
      implicit none
      integer :: ierror

      call mpi_finalize(ierror)
   end subroutine finish_mp

!###############################################################################
!                                  BROADCASTS                                   
!###############################################################################

   subroutine broadcast_character(char)
      implicit none
      character(*), intent(in out) :: char
      integer :: ierror
      call mpi_bcast(char, len(char), MPI_CHARACTER, 0, mp_comm, ierror)
   end subroutine broadcast_character

   subroutine broadcast_integer(i)
      implicit none
      integer, intent(in out) :: i
      integer :: ierror
      call mpi_bcast(i, 1, MPI_INTEGER, 0, mp_comm, ierror)
   end subroutine broadcast_integer

   subroutine broadcast_integer_array(i)
      implicit none
      integer, dimension(:), intent(in out) :: i
      integer :: ierror
      call mpi_bcast(i, size(i), MPI_INTEGER, 0, mp_comm, ierror)
   end subroutine broadcast_integer_array

   subroutine broadcast_real(x)
      implicit none
      real, intent(in out) :: x
      integer :: ierror
      call mpi_bcast(x, 1, mpireal, 0, mp_comm, ierror)
   end subroutine broadcast_real

   subroutine broadcast_real_array(x)
      implicit none
      real, dimension(:), intent(in out) :: x
      integer :: ierror
      call mpi_bcast(x, size(x), mpireal, 0, mp_comm, ierror)
   end subroutine broadcast_real_array

   subroutine broadcast_real_2array(x)
      implicit none
      real, dimension(:, :), intent(in out) :: x
      integer :: ierror
      call mpi_bcast(x, size(x), mpireal, 0, mp_comm, ierror)
   end subroutine broadcast_real_2array

   subroutine broadcast_real_3array(x)
      implicit none
      real, dimension(:, :, :), intent(in out) :: x
      integer :: ierror
      call mpi_bcast(x, size(x), mpireal, 0, mp_comm, ierror)
   end subroutine broadcast_real_3array

   subroutine broadcast_real_4array(x)
      implicit none
      real, dimension(:, :, :, :), intent(in out) :: x
      integer :: ierror
      call mpi_bcast(x, size(x), mpireal, 0, mp_comm, ierror)
   end subroutine broadcast_real_4array

   subroutine broadcast_real_5array(x)
      implicit none
      real, dimension(:, :, :, :, :), intent(in out) :: x
      integer :: ierror
      call mpi_bcast(x, size(x), mpireal, 0, mp_comm, ierror)
   end subroutine broadcast_real_5array

   subroutine broadcast_complex(z)
      implicit none
      complex, intent(in out) :: z
      integer :: ierror
      call mpi_bcast(z, 1, mpicmplx, 0, mp_comm, ierror)
   end subroutine broadcast_complex

   subroutine broadcast_complex_array(z)
      implicit none
      complex, dimension(:), intent(in out) :: z
      integer :: ierror
      call mpi_bcast(z, size(z), mpicmplx, 0, mp_comm, ierror)
   end subroutine broadcast_complex_array

   subroutine broadcast_complex_2array(z)
      implicit none
      complex, dimension(:, :), intent(in out) :: z
      integer :: ierror
      call mpi_bcast(z, size(z), mpicmplx, 0, mp_comm, ierror)
   end subroutine broadcast_complex_2array

   subroutine broadcast_complex_3array(z)
      implicit none
      complex, dimension(:, :, :), intent(in out) :: z
      integer :: ierror
      call mpi_bcast(z, size(z), mpicmplx, 0, mp_comm, ierror)
   end subroutine broadcast_complex_3array

   subroutine broadcast_complex_4array(z)
      implicit none
      complex, dimension(:, :, :, :), intent(in out) :: z
      integer :: ierror
      call mpi_bcast(z, size(z), mpicmplx, 0, mp_comm, ierror)
   end subroutine broadcast_complex_4array

   subroutine broadcast_logical(f)
      implicit none
      logical, intent(in out) :: f
      integer :: ierror
      call mpi_bcast(f, 1, MPI_LOGICAL, 0, mp_comm, ierror)
   end subroutine broadcast_logical

   subroutine broadcast_logical_array(f)
      implicit none
      logical, dimension(:), intent(in out) :: f
      integer :: ierror
      call mpi_bcast(f, size(f), MPI_LOGICAL, 0, mp_comm, ierror)
   end subroutine broadcast_logical_array

   subroutine bcastfrom_logical(f, src)
      implicit none
      logical, intent(in out) :: f
      integer, intent(in) :: src
      integer :: ierror
      call mpi_bcast(f, 1, MPI_LOGICAL, src, mp_comm, ierror)
   end subroutine bcastfrom_logical

   subroutine bcastfrom_logical_array(f, src)
      implicit none
      logical, dimension(:), intent(in out) :: f
      integer, intent(in) :: src
      integer :: ierror
      call mpi_bcast(f, size(f), MPI_LOGICAL, src, mp_comm, ierror)
   end subroutine bcastfrom_logical_array

   subroutine bcastfrom_character(c, src)
      implicit none
      character(*), intent(in out) :: c
      integer, intent(in) :: src
      integer :: ierror
      call mpi_bcast(c, len(c), MPI_CHARACTER, src, mp_comm, ierror)
   end subroutine bcastfrom_character

   subroutine bcastfrom_integer(i, src)
      implicit none
      integer, intent(in out) :: i
      integer, intent(in) :: src
      integer :: ierror
      call mpi_bcast(i, 1, MPI_INTEGER, src, mp_comm, ierror)
   end subroutine bcastfrom_integer

   subroutine bcastfrom_integer_array(i, src)
      implicit none
      integer, dimension(:), intent(in out) :: i
      integer, intent(in) :: src
      integer :: ierror
      call mpi_bcast(i, size(i), MPI_INTEGER, src, mp_comm, ierror)
   end subroutine bcastfrom_integer_array

   subroutine bcastfrom_real(x, src)
      implicit none
      real, intent(in out) :: x
      integer, intent(in) :: src
      integer :: ierror
      call mpi_bcast(x, 1, mpireal, src, mp_comm, ierror)
   end subroutine bcastfrom_real

   subroutine bcastfrom_real_array(x, src)
      implicit none
      real, dimension(:), intent(in out) :: x
      integer, intent(in) :: src
      integer :: ierror
      call mpi_bcast(x, size(x), mpireal, src, mp_comm, ierror)
   end subroutine bcastfrom_real_array

   subroutine bcastfrom_complex(z, src)
      implicit none
      complex, intent(in out) :: z
      integer, intent(in) :: src
      integer :: ierror
      call mpi_bcast(z, 1, mpicmplx, src, mp_comm, ierror)
   end subroutine bcastfrom_complex

   subroutine bcastfrom_complex_array(z, src)
      implicit none
      complex, dimension(:), intent(in out) :: z
      integer, intent(in) :: src
      integer :: ierror
      call mpi_bcast(z, size(z), mpicmplx, src, mp_comm, ierror)
   end subroutine bcastfrom_complex_array

   subroutine bcastfrom_complex_2array(z, src)
      implicit none
      complex, dimension(:, :), intent(in out) :: z
      integer, intent(in) :: src
      integer :: ierror
      call mpi_bcast(z, size(z), mpicmplx, src, mp_comm, ierror)
   end subroutine bcastfrom_complex_2array

!###############################################################################
!                                  REDUCTIONS                                   
!###############################################################################

   subroutine sum_reduce_integer(i, dest)
      implicit none
      integer, intent(in out) :: i
      integer, intent(in) :: dest
      integer :: ierror
      if (iproc == dest) then
         call mpi_reduce &
            (MPI_IN_PLACE, i, 1, MPI_INTEGER, MPI_SUM, dest, mp_comm, ierror)
      else
         call mpi_reduce &
            (i, i, 1, MPI_INTEGER, MPI_SUM, dest, mp_comm, ierror)
      end if
   end subroutine sum_reduce_integer

   subroutine sum_reduce_integer_array(i, dest)
      implicit none
      integer, dimension(:), intent(in out) :: i
      integer, intent(in) :: dest
      integer :: ierror
      if (iproc == dest) then
         call mpi_reduce &
            (MPI_IN_PLACE, i, size(i), MPI_INTEGER, MPI_SUM, dest, mp_comm, ierror)
      else
         call mpi_reduce &
            (i, i, size(i), MPI_INTEGER, MPI_SUM, dest, mp_comm, ierror)
      end if
   end subroutine sum_reduce_integer_array

!   subroutine sum_reduce_logical (a, dest)
!     implicit none
!     logical, intent (in out) :: a
!     integer, intent (in) :: dest
!     integer :: ierror
!     if(iproc.eq.dest)then
!        call mpi_reduce &
!             (MPI_IN_PLACE, a, 1, MPI_LOGICAL, MPI_LOR, dest, mp_comm, ierror)
!     else
!        call mpi_reduce &
!             (a, a, 1, MPI_LOGICAL, MPI_LOR, dest, mp_comm, ierror)
!     endif
!   end subroutine sum_reduce_logical

   subroutine sum_reduce_real(a, dest)
      implicit none
      real, intent(in out) :: a
      integer, intent(in) :: dest
      integer :: ierror
      if (iproc == dest) then
         call mpi_reduce &
            (MPI_IN_PLACE, a, 1, mpireal, MPI_SUM, dest, mp_comm, ierror)
      else
         call mpi_reduce &
            (a, a, 1, mpireal, MPI_SUM, dest, mp_comm, ierror)
      end if
   end subroutine sum_reduce_real

   subroutine sum_reduce_real_array(a, dest)
      implicit none
      real, dimension(:), intent(in out) :: a
      integer, intent(in) :: dest
      integer :: ierror
      if (iproc == dest) then
         call mpi_reduce &
            (MPI_IN_PLACE, a, size(a), mpireal, MPI_SUM, dest, mp_comm, ierror)
      else
         call mpi_reduce &
            (a, a, size(a), mpireal, MPI_SUM, dest, mp_comm, ierror)
      end if
   end subroutine sum_reduce_real_array

   subroutine sum_reduce_real_2array(a, dest)
      implicit none
      real, dimension(:, :), intent(in out) :: a
      integer, intent(in) :: dest
      integer :: ierror
      if (iproc == dest) then
         call mpi_reduce &
            (MPI_IN_PLACE, a, size(a), mpireal, MPI_SUM, dest, mp_comm, ierror)
      else
         call mpi_reduce &
            (a, a, size(a), mpireal, MPI_SUM, dest, mp_comm, ierror)
      end if
   end subroutine sum_reduce_real_2array

   subroutine sum_reduce_real_3array(a, dest)
      implicit none
      real, dimension(:, :, :), intent(in out) :: a
      integer, intent(in) :: dest
      integer :: ierror
      if (iproc == dest) then
         call mpi_reduce &
            (MPI_IN_PLACE, a, size(a), mpireal, MPI_SUM, dest, mp_comm, ierror)
      else
         call mpi_reduce &
            (a, a, size(a), mpireal, MPI_SUM, dest, mp_comm, ierror)
      end if
   end subroutine sum_reduce_real_3array

   subroutine sum_reduce_real_4array(a, dest)
      implicit none
      real, dimension(:, :, :, :), intent(in out) :: a
      integer, intent(in) :: dest
      integer :: ierror
      if (iproc == dest) then
         call mpi_reduce &
            (MPI_IN_PLACE, a, size(a), mpireal, MPI_SUM, dest, mp_comm, ierror)
      else
         call mpi_reduce &
            (a, a, size(a), mpireal, MPI_SUM, dest, mp_comm, ierror)
      end if
   end subroutine sum_reduce_real_4array

   subroutine sum_reduce_real_5array(a, dest)
      implicit none
      real, dimension(:, :, :, :, :), intent(in out) :: a
      integer, intent(in) :: dest
      integer :: ierror
      if (iproc == dest) then
         call mpi_reduce &
            (MPI_IN_PLACE, a, size(a), mpireal, MPI_SUM, dest, mp_comm, ierror)
      else
         call mpi_reduce &
            (a, a, size(a), mpireal, MPI_SUM, dest, mp_comm, ierror)
      end if
   end subroutine sum_reduce_real_5array

   subroutine sum_reduce_complex(z, dest)
      implicit none
      complex, intent(in out) :: z
      integer, intent(in) :: dest
      integer :: ierror
      if (iproc == dest) then
         call mpi_reduce &
            (MPI_IN_PLACE, z, 1, mpicmplx, MPI_SUM, dest, mp_comm, ierror)
      else
         call mpi_reduce &
            (z, z, 1, mpicmplx, MPI_SUM, dest, mp_comm, ierror)
      end if
   end subroutine sum_reduce_complex

   subroutine sum_reduce_complex_array(z, dest)
      implicit none
      complex, dimension(:), intent(in out) :: z
      integer, intent(in) :: dest
      integer :: ierror
      if (iproc == dest) then
         call mpi_reduce &
            (MPI_IN_PLACE, z, size(z), mpicmplx, MPI_SUM, dest, mp_comm, ierror)
      else
         call mpi_reduce &
            (z, z, size(z), mpicmplx, MPI_SUM, dest, mp_comm, ierror)
      end if
   end subroutine sum_reduce_complex_array

   subroutine sum_reduce_complex_2array(z, dest)
      implicit none
      complex, dimension(:, :), intent(in out) :: z
      integer, intent(in) :: dest
      integer :: ierror
      if (iproc == dest) then
         call mpi_reduce &
            (MPI_IN_PLACE, z, size(z), mpicmplx, MPI_SUM, dest, mp_comm, ierror)
      else
         call mpi_reduce &
            (z, z, size(z), mpicmplx, MPI_SUM, dest, mp_comm, ierror)
      end if
   end subroutine sum_reduce_complex_2array

   subroutine sum_reduce_complex_3array(z, dest)
      implicit none
      complex, dimension(:, :, :), intent(in out) :: z
      integer, intent(in) :: dest
      integer :: ierror
      if (iproc == dest) then
         call mpi_reduce &
            (MPI_IN_PLACE, z, size(z), mpicmplx, MPI_SUM, dest, mp_comm, ierror)
      else
         call mpi_reduce &
            (z, z, size(z), mpicmplx, MPI_SUM, dest, mp_comm, ierror)
      end if
   end subroutine sum_reduce_complex_3array

   subroutine sum_reduce_complex_4array(z, dest)
      implicit none
      complex, dimension(:, :, :, :), intent(in out) :: z
      integer, intent(in) :: dest
      integer :: ierror
      if (iproc == dest) then
         call mpi_reduce &
            (MPI_IN_PLACE, z, size(z), mpicmplx, MPI_SUM, dest, mp_comm, ierror)
      else
         call mpi_reduce &
            (z, z, size(z), mpicmplx, MPI_SUM, dest, mp_comm, ierror)
      end if
   end subroutine sum_reduce_complex_4array

   subroutine sum_reduce_complex_5array(z, dest)
      implicit none
      complex, dimension(:, :, :, :, :), intent(in out) :: z
      integer, intent(in) :: dest
      integer :: ierror
      if (iproc == dest) then
         call mpi_reduce &
            (MPI_IN_PLACE, z, size(z), mpicmplx, MPI_SUM, dest, mp_comm, ierror)
      else
         call mpi_reduce &
            (z, z, size(z), mpicmplx, MPI_SUM, dest, mp_comm, ierror)
      end if
   end subroutine sum_reduce_complex_5array

! Sum all z1 values into z2 at dest
!   subroutine sum_reduce_alt_complex_3array (z1,z2,dest)
!     implicit none
!     complex, dimension (:,:,:), intent (in out) :: z1
!     complex, dimension (:,:,:), intent (in out) :: z2
!     integer, intent (in) :: dest
!     integer :: ierror
!     call mpi_reduce &
!          (z1, z2, size(z1), mpicmplx, MPI_SUM, dest, mp_comm, ierror)
!   end subroutine sum_reduce_alt_complex_3array

   subroutine sum_allreduce_integer(i)
      implicit none
      integer, intent(in out) :: i
      integer :: ierror
      call mpi_allreduce &
         (MPI_IN_PLACE, i, 1, MPI_INTEGER, MPI_SUM, mp_comm, ierror)
   end subroutine sum_allreduce_integer

   subroutine sum_allreduce_integer_array(i)
      implicit none
      integer, dimension(:), intent(in out) :: i
      integer :: ierror
      call mpi_allreduce &
         (MPI_IN_PLACE, i, size(i), MPI_INTEGER, MPI_SUM, mp_comm, ierror)
   end subroutine sum_allreduce_integer_array

   subroutine sum_allreduce_integer_2array(i)
      implicit none
      integer, dimension(:, :), intent(in out) :: i
      integer :: ierror
      call mpi_allreduce &
         (MPI_IN_PLACE, i, size(i), MPI_INTEGER, MPI_SUM, mp_comm, ierror)
   end subroutine sum_allreduce_integer_2array

   subroutine sum_allreduce_real(a)
      implicit none
      real, intent(in out) :: a
      integer :: ierror
      call mpi_allreduce &
         (MPI_IN_PLACE, a, 1, mpireal, MPI_SUM, mp_comm, ierror)
   end subroutine sum_allreduce_real

   subroutine sum_allreduce_real_array(a)
      implicit none
      real, dimension(:), intent(in out) :: a
      integer :: ierror
      call mpi_allreduce &
         (MPI_IN_PLACE, a, size(a), mpireal, MPI_SUM, mp_comm, ierror)
   end subroutine sum_allreduce_real_array

   subroutine sum_allreduce_real_2array(a)
      implicit none
      real, dimension(:, :), intent(in out) :: a
      integer :: ierror
      call mpi_allreduce &
         (MPI_IN_PLACE, a, size(a), mpireal, MPI_SUM, mp_comm, ierror)
   end subroutine sum_allreduce_real_2array

   subroutine sum_allreduce_real_3array(a)
      implicit none
      real, dimension(:, :, :), intent(in out) :: a
      integer :: ierror
      call mpi_allreduce &
         (MPI_IN_PLACE, a, size(a), mpireal, MPI_SUM, mp_comm, ierror)
   end subroutine sum_allreduce_real_3array

   subroutine sum_allreduce_real_4array(a)
      implicit none
      real, dimension(:, :, :, :), intent(in out) :: a
      integer :: ierror
      call mpi_allreduce &
         (MPI_IN_PLACE, a, size(a), mpireal, MPI_SUM, mp_comm, ierror)
   end subroutine sum_allreduce_real_4array

   subroutine sum_allreduce_real_5array(a)
      implicit none
      real, dimension(:, :, :, :, :), intent(in out) :: a
      integer :: ierror
      call mpi_allreduce &
         (MPI_IN_PLACE, a, size(a), mpireal, MPI_SUM, mp_comm, ierror)
   end subroutine sum_allreduce_real_5array

   subroutine sum_allreduce_complex(z)
      implicit none
      complex, intent(in out) :: z
      integer :: ierror
      call mpi_allreduce &
         (MPI_IN_PLACE, z, 1, mpicmplx, MPI_SUM, mp_comm, ierror)
   end subroutine sum_allreduce_complex

   subroutine sum_allreduce_complex_array(z)
      implicit none
      complex, dimension(:), intent(in out) :: z
      integer :: ierror
      call mpi_allreduce &
         (MPI_IN_PLACE, z, size(z), mpicmplx, MPI_SUM, mp_comm, ierror)
   end subroutine sum_allreduce_complex_array

   subroutine sum_allreduce_complex_2array(z)
      implicit none
      complex, dimension(:, :), intent(in out) :: z
      integer :: ierror
      call mpi_allreduce &
         (MPI_IN_PLACE, z, size(z), mpicmplx, MPI_SUM, mp_comm, ierror)
   end subroutine sum_allreduce_complex_2array

   subroutine sum_allreduce_complex_3array(z)
      implicit none
      complex, dimension(:, :, :), intent(in out) :: z
      integer :: ierror
      call mpi_allreduce &
         (MPI_IN_PLACE, z, size(z), mpicmplx, MPI_SUM, mp_comm, ierror)
   end subroutine sum_allreduce_complex_3array

   subroutine sum_allreduce_complex_4array(z)
      implicit none
      complex, dimension(:, :, :, :), intent(in out) :: z
      integer :: ierror
      call mpi_allreduce &
         (MPI_IN_PLACE, z, size(z), mpicmplx, MPI_SUM, mp_comm, ierror)
   end subroutine sum_allreduce_complex_4array

   subroutine sum_allreduce_complex_5array(z)
      implicit none
      complex, dimension(:, :, :, :, :), intent(in out) :: z
      integer :: ierror
      call mpi_allreduce &
         (MPI_IN_PLACE, z, size(z), mpicmplx, MPI_SUM, mp_comm, ierror)
   end subroutine sum_allreduce_complex_5array

   subroutine max_reduce_integer(i, dest)
      implicit none
      integer, intent(in out) :: i
      integer, intent(in) :: dest
      integer :: ierror
      if (iproc == dest) then
         call mpi_reduce &
            (MPI_IN_PLACE, i, 1, MPI_INTEGER, MPI_MAX, dest, mp_comm, ierror)
      else
         call mpi_reduce &
            (i, i, 1, MPI_INTEGER, MPI_MAX, dest, mp_comm, ierror)
      end if
   end subroutine max_reduce_integer

   subroutine max_reduce_integer_array(i, dest)
      implicit none
      integer, dimension(:), intent(in out) :: i
      integer, intent(in) :: dest
      integer :: ierror
      if (iproc == dest) then
         call mpi_reduce &
            (MPI_IN_PLACE, i, size(i), MPI_INTEGER, MPI_MAX, dest, mp_comm, ierror)
      else
         call mpi_reduce &
            (i, i, size(i), MPI_INTEGER, MPI_MAX, dest, mp_comm, ierror)
      end if
   end subroutine max_reduce_integer_array

   subroutine max_reduce_real(a, dest)
      implicit none
      real, intent(in out) :: a
      integer, intent(in) :: dest
      integer :: ierror
      if (iproc == dest) then
         call mpi_reduce &
            (MPI_IN_PLACE, a, 1, mpireal, MPI_MAX, dest, mp_comm, ierror)
      else
         call mpi_reduce &
            (a, a, 1, mpireal, MPI_MAX, dest, mp_comm, ierror)
      end if
   end subroutine max_reduce_real

   subroutine max_reduce_real_array(a, dest)
      implicit none
      real, dimension(:), intent(in out) :: a
      integer, intent(in) :: dest
      integer :: ierror
      if (iproc == dest) then
         call mpi_reduce &
            (MPI_IN_PLACE, a, size(a), mpireal, MPI_MAX, dest, mp_comm, ierror)
      else
         call mpi_reduce &
            (a, a, size(a), mpireal, MPI_MAX, dest, mp_comm, ierror)
      end if
   end subroutine max_reduce_real_array

   subroutine max_allreduce_integer(i)
      implicit none
      integer, intent(in out) :: i
      integer :: ierror
      call mpi_allreduce &
         (MPI_IN_PLACE, i, 1, MPI_INTEGER, MPI_MAX, mp_comm, ierror)
   end subroutine max_allreduce_integer

   subroutine max_allreduce_integer_array(i)
      implicit none
      integer, dimension(:), intent(in out) :: i
      integer :: ierror
      call mpi_allreduce &
         (MPI_IN_PLACE, i, size(i), MPI_INTEGER, MPI_MAX, mp_comm, ierror)
   end subroutine max_allreduce_integer_array

   subroutine max_allreduce_real(a)
      implicit none
      real, intent(in out) :: a
      integer :: ierror
      call mpi_allreduce &
         (MPI_IN_PLACE, a, 1, mpireal, MPI_MAX, mp_comm, ierror)
   end subroutine max_allreduce_real

   subroutine max_allreduce_real_array(a)
      implicit none
      real, dimension(:), intent(in out) :: a
      integer :: ierror
      call mpi_allreduce &
         (MPI_IN_PLACE, a, size(a), mpireal, MPI_MAX, mp_comm, ierror)
   end subroutine max_allreduce_real_array

   subroutine min_reduce_integer(i, dest)
      implicit none
      integer, intent(in out) :: i
      integer, intent(in) :: dest
      integer :: ierror
      if (iproc == dest) then
         call mpi_reduce &
            (MPI_IN_PLACE, i, 1, MPI_INTEGER, MPI_MIN, dest, mp_comm, ierror)
      else
         call mpi_reduce &
            (i, i, 1, MPI_INTEGER, MPI_MIN, dest, mp_comm, ierror)
      end if
   end subroutine min_reduce_integer

   subroutine min_reduce_integer_array(i, dest)
      implicit none
      integer, dimension(:), intent(in out) :: i
      integer, intent(in) :: dest
      integer :: ierror
      if (iproc == dest) then
         call mpi_reduce &
            (MPI_IN_PLACE, i, size(i), MPI_INTEGER, MPI_MIN, dest, mp_comm, ierror)
      else
         call mpi_reduce &
            (i, i, size(i), MPI_INTEGER, MPI_MIN, dest, mp_comm, ierror)
      end if
   end subroutine min_reduce_integer_array

   subroutine min_reduce_real(a, dest)
      implicit none
      real, intent(in out) :: a
      integer, intent(in) :: dest
      integer :: ierror
      if (iproc == dest) then
         call mpi_reduce &
            (MPI_IN_PLACE, a, 1, mpireal, MPI_MIN, dest, mp_comm, ierror)
      else
         call mpi_reduce &
            (a, a, 1, mpireal, MPI_MIN, dest, mp_comm, ierror)
      end if
   end subroutine min_reduce_real

   subroutine min_reduce_real_array(a, dest)
      implicit none
      real, dimension(:), intent(in out) :: a
      integer, intent(in) :: dest
      integer :: ierror
      if (iproc == dest) then
         call mpi_reduce &
            (MPI_IN_PLACE, a, size(a), mpireal, MPI_MIN, dest, mp_comm, ierror)
      else
         call mpi_reduce &
            (a, a, size(a), mpireal, MPI_MIN, dest, mp_comm, ierror)
      end if
   end subroutine min_reduce_real_array

   subroutine min_allreduce_integer(i)
      implicit none
      integer, intent(in out) :: i
      integer :: ierror
      call mpi_allreduce &
         (MPI_IN_PLACE, i, 1, MPI_INTEGER, MPI_MIN, mp_comm, ierror)
   end subroutine min_allreduce_integer

   subroutine min_allreduce_integer_array(i)
      implicit none
      integer, dimension(:), intent(in out) :: i
      integer :: ierror
      call mpi_allreduce &
         (MPI_IN_PLACE, i, size(i), MPI_INTEGER, MPI_MIN, mp_comm, ierror)
   end subroutine min_allreduce_integer_array

   subroutine min_allreduce_real(a)
      implicit none
      real, intent(in out) :: a
      integer :: ierror
      call mpi_allreduce &
         (MPI_IN_PLACE, a, 1, mpireal, MPI_MIN, mp_comm, ierror)
   end subroutine min_allreduce_real

   subroutine min_allreduce_real_array(a)
      implicit none
      real, dimension(:), intent(in out) :: a
      integer :: ierror
      call mpi_allreduce &
         (MPI_IN_PLACE, a, size(a), mpireal, MPI_MIN, mp_comm, ierror)
   end subroutine min_allreduce_real_array

   subroutine comm_split(color, comm_out, ierr)
      implicit none
      integer, intent(in) :: color
      integer, intent(out) :: comm_out, ierr
      call mpi_comm_split(mp_comm, color, iproc, comm_out, ierr)
   end subroutine comm_split

   subroutine comm_free(comm_in, ierr)
      implicit none
      integer, intent(in) :: comm_in
      integer, intent(out) :: ierr
      ! this seemingly unnecessary complication appears to be needed
      ! for compiling with open-mpi and gfortran on macosx
      integer, pointer :: comm_local
      integer, target :: comm_target

      comm_target = comm_in
      comm_local => comm_target
      call mpi_comm_free(comm_local, ierr)
   end subroutine comm_free


!###############################################################################
!                                  MPI BARRIER                                  
!###############################################################################

   subroutine barrier
      implicit none
      integer :: ierror
      call mpi_barrier(mp_comm, ierror)
   end subroutine barrier

!###############################################################################
!                                     SEND                                      
!###############################################################################

   subroutine send_integer(i, dest, tag)
      implicit none
      integer, intent(in) :: i
      integer, intent(in) :: dest
      integer, intent(in), optional :: tag
      integer :: ierror
      integer :: tagp
      tagp = 0
      if (present(tag)) tagp = tag
      call mpi_send(i, 1, MPI_INTEGER, dest, tagp, mp_comm, ierror)
   end subroutine send_integer

   subroutine send_integer_array(i, dest, tag)
      implicit none
      integer, dimension(:), intent(in) :: i
      integer, intent(in) :: dest
      integer, intent(in), optional :: tag
      integer :: ierror
      integer :: tagp
      tagp = 0
      if (present(tag)) tagp = tag
      call mpi_send(i, size(i), MPI_INTEGER, dest, tagp, mp_comm, ierror)
   end subroutine send_integer_array

   subroutine send_real(a, dest, tag)
      implicit none
      real, intent(in) :: a
      integer, intent(in) :: dest
      integer, intent(in), optional :: tag
      integer :: ierror
      integer :: tagp
      tagp = 0
      if (present(tag)) tagp = tag
      call mpi_send(a, 1, mpireal, dest, tagp, mp_comm, ierror)
   end subroutine send_real

   subroutine send_real_array(a, dest, tag)
      implicit none
      real, dimension(:), intent(in) :: a
      integer, intent(in) :: dest
      integer, intent(in), optional :: tag
      integer :: ierror
      integer :: tagp
      tagp = 0
      if (present(tag)) tagp = tag
      call mpi_send(a, size(a), mpireal, dest, tagp, mp_comm, ierror)
   end subroutine send_real_array

   subroutine send_real_array_2d(a, dest, tag)
      implicit none
      real, dimension(:, :), intent(in) :: a
      integer, intent(in) :: dest
      integer, intent(in), optional :: tag
      integer :: ierror
      integer :: tagp
      tagp = 0
      if (present(tag)) tagp = tag
      call mpi_send(a, size(a), mpireal, dest, tagp, mp_comm, ierror)
   end subroutine send_real_array_2d

   subroutine send_complex(z, dest, tag)
      implicit none
      complex, intent(in) :: z
      integer, intent(in) :: dest
      integer, intent(in), optional :: tag
      integer :: ierror
      integer :: tagp
      tagp = 0
      if (present(tag)) tagp = tag
      call mpi_send(z, 1, mpicmplx, dest, tagp, mp_comm, ierror)
   end subroutine send_complex

   subroutine send_complex_array(z, dest, tag)
      implicit none
      complex, dimension(:), intent(in) :: z
      integer, intent(in) :: dest
      integer, intent(in), optional :: tag
      integer :: ierror
      integer :: tagp
      tagp = 0
      if (present(tag)) tagp = tag
      call mpi_send(z, size(z), mpicmplx, dest, tagp, mp_comm, ierror)
   end subroutine send_complex_array

   subroutine send_complex_array_4d(z, dest, tag)
      implicit none
      complex, dimension(:, :, :, :), intent(in) :: z
      integer, intent(in) :: dest
      integer, intent(in), optional :: tag
      integer :: ierror
      integer :: tagp
      tagp = 0
      if (present(tag)) tagp = tag
      call mpi_send(z, size(z), mpicmplx, dest, tagp, mp_comm, ierror)
   end subroutine send_complex_array_4d

   subroutine nonblocking_send_complex_array(z, dest, tag, request)
      implicit none
      complex, dimension(:), intent(in) :: z
      integer, intent(in) :: dest
      integer, intent(in), optional :: tag
      integer, intent(out) :: request
      integer :: ierror
      integer :: tagp
      tagp = 0
      if (present(tag)) tagp = tag
      call mpi_isend(z, size(z), mpicmplx, dest, tagp, mp_comm, request, ierror)
   end subroutine nonblocking_send_complex_array

   subroutine send_logical(f, dest, tag)
      implicit none
      logical, intent(in) :: f
      integer, intent(in) :: dest
      integer, intent(in), optional :: tag
      integer :: ierror
      integer :: tagp
      tagp = 0
      if (present(tag)) tagp = tag
      call mpi_send(f, 1, MPI_LOGICAL, dest, tagp, mp_comm, ierror)
   end subroutine send_logical

   subroutine send_logical_array(f, dest, tag)
      implicit none
      logical, dimension(:), intent(in) :: f
      integer, intent(in) :: dest
      integer, intent(in), optional :: tag
      integer :: ierror
      integer :: tagp
      tagp = 0
      if (present(tag)) tagp = tag
      call mpi_send(f, size(f), MPI_LOGICAL, dest, tagp, mp_comm, ierror)
   end subroutine send_logical_array

   subroutine send_character(s, dest, tag)
      implicit none
      character(*), intent(in) :: s
      integer, intent(in) :: dest
      integer, intent(in), optional :: tag
      integer :: ierror
      integer :: tagp
      tagp = 0
      if (present(tag)) tagp = tag
      call mpi_send &
         (s, len(s), MPI_CHARACTER, dest, tagp, mp_comm, ierror)
   end subroutine send_character

!###############################################################################
!                              SYNCHRONOUS SENDS                                
!###############################################################################
! Needed for Trinity.
!###############################################################################

   subroutine ssend_integer(i, dest, tag)
      implicit none
      integer, intent(in) :: i
      integer, intent(in) :: dest
      integer, intent(in), optional :: tag
      integer :: ierror
      integer :: tagp
      tagp = 0
      if (present(tag)) tagp = tag
      call mpi_ssend(i, 1, MPI_INTEGER, dest, tagp, mp_comm, ierror)
   end subroutine ssend_integer

   subroutine ssend_integer_array(i, dest, tag)
      implicit none
      integer, dimension(:), intent(in) :: i
      integer, intent(in) :: dest
      integer, intent(in), optional :: tag
      integer :: ierror
      integer :: tagp
      tagp = 0
      if (present(tag)) tagp = tag
      call mpi_ssend(i, size(i), MPI_INTEGER, dest, tagp, mp_comm, ierror)
   end subroutine ssend_integer_array

   subroutine ssend_real(a, dest, tag)
      implicit none
      real, intent(in) :: a
      integer, intent(in) :: dest
      integer, intent(in), optional :: tag
      integer :: ierror
      integer :: tagp
      tagp = 0
      if (present(tag)) tagp = tag
      call mpi_ssend(a, 1, MPI_DOUBLE_PRECISION, dest, tagp, mp_comm, ierror)
   end subroutine ssend_real

   subroutine ssend_real_array(a, dest, tag)
      implicit none
      real, dimension(:), intent(in) :: a
      integer, intent(in) :: dest
      integer, intent(in), optional :: tag
      integer :: ierror
      integer :: tagp
      tagp = 0
      if (present(tag)) tagp = tag
      call mpi_ssend(a, size(a), MPI_DOUBLE_PRECISION, dest, tagp, mp_comm, ierror)
   end subroutine ssend_real_array

   subroutine ssend_complex(z, dest, tag)
      implicit none
      complex, intent(in) :: z
      integer, intent(in) :: dest
      integer, intent(in), optional :: tag
      integer :: ierror
      integer :: tagp
      tagp = 0
      if (present(tag)) tagp = tag
      call mpi_ssend(z, 1, MPI_DOUBLE_COMPLEX, dest, tagp, mp_comm, ierror)
   end subroutine ssend_complex

   subroutine ssend_complex_array(z, dest, tag)
      implicit none
      complex, dimension(:), intent(in) :: z
      integer, intent(in) :: dest
      integer, intent(in), optional :: tag
      integer :: ierror
      integer :: tagp
      tagp = 0
      if (present(tag)) tagp = tag
      call mpi_ssend(z, size(z), MPI_DOUBLE_COMPLEX, dest, tagp, mp_comm, ierror)
   end subroutine ssend_complex_array

   subroutine ssend_complex_2array(z, dest, tag)
      implicit none
      complex, dimension(:, :), intent(in) :: z
      integer, intent(in) :: dest
      integer, intent(in), optional :: tag
      integer :: ierror
      integer :: tagp
      tagp = 0
      if (present(tag)) tagp = tag
      call mpi_ssend(z, size(z), MPI_DOUBLE_COMPLEX, dest, tagp, mp_comm, ierror)
   end subroutine ssend_complex_2array

   subroutine ssend_logical(f, dest, tag)
      implicit none
      logical, intent(in) :: f
      integer, intent(in) :: dest
      integer, intent(in), optional :: tag
      integer :: ierror
      integer :: tagp
      tagp = 0
      if (present(tag)) tagp = tag
      call mpi_ssend(f, 1, MPI_LOGICAL, dest, tagp, mp_comm, ierror)
   end subroutine ssend_logical

   subroutine ssend_logical_array(f, dest, tag)
      implicit none
      logical, dimension(:), intent(in) :: f
      integer, intent(in) :: dest
      integer, intent(in), optional :: tag
      integer :: ierror
      integer :: tagp
      tagp = 0
      if (present(tag)) tagp = tag
      call mpi_ssend(f, size(f), MPI_LOGICAL, dest, tagp, mp_comm, ierror)
   end subroutine ssend_logical_array

!   subroutine ssend_character (s, dest, tag)
!     implicit none
!     character(*), intent (in) :: s
!     integer, intent (in) :: dest
!     integer, intent (in), optional :: tag
!     integer :: ierror
!     integer :: tagp
!     tagp = 0
!     if (present(tag)) tagp = tag
!     call mpi_ssend &
!          (s, len(s), MPI_CHARACTER, dest, tagp, mp_comm, ierror)
!   end subroutine ssend_character
! <MAB


!###############################################################################
!                                   RECEIVE                                     
!###############################################################################

   subroutine receive_integer(i, src, tag)
      implicit none
      integer, intent(out) :: i
      integer, intent(in) :: src
      integer, intent(in), optional :: tag
      integer :: ierror
      integer :: tagp
      integer, dimension(MPI_STATUS_SIZE) :: status
      tagp = 0
      if (present(tag)) tagp = tag
      call mpi_recv(i, 1, MPI_INTEGER, src, tagp, mp_comm, &
                    status, ierror)
   end subroutine receive_integer

   subroutine receive_integer_array(i, src, tag)
      implicit none
      integer, dimension(:), intent(out) :: i
      integer, intent(in) :: src
      integer, intent(in), optional :: tag
      integer :: ierror
      integer :: tagp
      integer, dimension(MPI_STATUS_SIZE) :: status
      tagp = 0
      if (present(tag)) tagp = tag
      call mpi_recv(i, size(i), MPI_INTEGER, src, tagp, mp_comm, &
                    status, ierror)
   end subroutine receive_integer_array

   subroutine receive_real(a, src, tag)
      implicit none
      real, intent(out) :: a
      integer, intent(in) :: src
      integer, intent(in), optional :: tag
      integer :: ierror
      integer :: tagp
      integer, dimension(MPI_STATUS_SIZE) :: status
      tagp = 0
      if (present(tag)) tagp = tag
      call mpi_recv(a, 1, mpireal, src, tagp, mp_comm, &
                    status, ierror)
   end subroutine receive_real

   subroutine receive_real_array(a, src, tag)
      implicit none
      real, dimension(:), intent(out) :: a
      integer, intent(in) :: src
      integer, intent(in), optional :: tag
      integer :: ierror
      integer :: tagp
      integer, dimension(MPI_STATUS_SIZE) :: status
      tagp = 0
      if (present(tag)) tagp = tag
      call mpi_recv(a, size(a), mpireal, src, tagp, mp_comm, &
                    status, ierror)
   end subroutine receive_real_array

   subroutine receive_real_array_2d(a, src, tag)
      implicit none
      real, dimension(:, :), intent(out) :: a
      integer, intent(in) :: src
      integer, intent(in), optional :: tag
      integer :: ierror
      integer :: tagp
      integer, dimension(MPI_STATUS_SIZE) :: status
      tagp = 0
      if (present(tag)) tagp = tag
      call mpi_recv(a, size(a), mpireal, src, tagp, mp_comm, &
                    status, ierror)
   end subroutine receive_real_array_2d

   subroutine receive_complex(z, src, tag)
      implicit none
      complex, intent(out) :: z
      integer, intent(in) :: src
      integer, intent(in), optional :: tag
      integer :: ierror
      integer :: tagp
      integer, dimension(MPI_STATUS_SIZE) :: status
      tagp = 0
      if (present(tag)) tagp = tag
      call mpi_recv(z, 1, mpicmplx, src, tagp, mp_comm, &
                    status, ierror)
   end subroutine receive_complex

   subroutine receive_complex_array(z, src, tag)
      implicit none
      complex, dimension(:), intent(out) :: z
      integer, intent(in) :: src
      integer, intent(in), optional :: tag
      integer :: ierror
      integer :: tagp
      integer, dimension(MPI_STATUS_SIZE) :: status
      tagp = 0
      if (present(tag)) tagp = tag
      call mpi_recv(z, size(z), mpicmplx, src, tagp, mp_comm, &
                    status, ierror)
   end subroutine receive_complex_array

   subroutine receive_complex_2array(z, src, tag)
      implicit none
      complex, dimension(:, :), intent(out) :: z
      integer, intent(in) :: src
      integer, intent(in), optional :: tag
      integer :: ierror
      integer :: tagp
      integer, dimension(MPI_STATUS_SIZE) :: status
      tagp = 0
      if (present(tag)) tagp = tag
      call mpi_recv(z, size(z), mpicmplx, src, tagp, mp_comm, &
                    status, ierror)
   end subroutine receive_complex_2array

   subroutine receive_complex_array_4d(z, src, tag)
      implicit none
      complex, dimension(:, :, :, :), intent(out) :: z
      integer, intent(in) :: src
      integer, intent(in), optional :: tag
      integer :: ierror
      integer :: tagp
      integer, dimension(MPI_STATUS_SIZE) :: status
      tagp = 0
      if (present(tag)) tagp = tag
      call mpi_recv(z, size(z), mpicmplx, src, tagp, mp_comm, &
                    status, ierror)
   end subroutine receive_complex_array_4d

   subroutine nonblocking_receive_complex_array(z, src, tag, request)
      implicit none
      complex, dimension(:), intent(inout) :: z
      integer, intent(in) :: src
      integer, intent(in), optional :: tag
      integer, intent(out) :: request
      integer :: ierror
      integer :: tagp
      tagp = 0
      if (present(tag)) tagp = tag
      call mpi_irecv(z, size(z), mpicmplx, src, tagp, mp_comm, &
                     request, ierror)
   end subroutine nonblocking_receive_complex_array

   subroutine receive_logical(f, src, tag)
      implicit none
      logical, intent(out) :: f
      integer, intent(in) :: src
      integer, intent(in), optional :: tag
      integer :: ierror
      integer :: tagp
      integer, dimension(MPI_STATUS_SIZE) :: status
      tagp = 0
      if (present(tag)) tagp = tag
      call mpi_recv(f, 1, MPI_LOGICAL, src, tagp, mp_comm, &
                    status, ierror)
   end subroutine receive_logical

   subroutine receive_logical_array(f, src, tag)
      implicit none
      logical, dimension(:), intent(out) :: f
      integer, intent(in) :: src
      integer, intent(in), optional :: tag
      integer :: ierror
      integer :: tagp
      integer, dimension(MPI_STATUS_SIZE) :: status
      tagp = 0
      if (present(tag)) tagp = tag
      call mpi_recv(f, size(f), MPI_LOGICAL, src, tagp, mp_comm, &
                    status, ierror)
   end subroutine receive_logical_array

   subroutine receive_character(s, src, tag)
      implicit none
      character(*), intent(out) :: s
      integer, intent(in) :: src
      integer, intent(in), optional :: tag
      integer :: ierror
      integer :: tagp
      integer, dimension(MPI_STATUS_SIZE) :: status
      tagp = 0
      if (present(tag)) tagp = tag
      call mpi_recv(s, len(s), MPI_CHARACTER, src, tagp, mp_comm, &
                    status, ierror)
   end subroutine receive_character
   
!###############################################################################
!                                    WAIT                                       
!###############################################################################

   subroutine waitany(count, requests, requestindex, status)

      implicit none
      integer, intent(in) :: count
      integer, dimension(:), intent(inout) :: requests
      integer, intent(out) :: requestindex
      integer, dimension(MPI_STATUS_SIZE), intent(out) :: status

      integer :: ierror

      call mpi_waitany(count, requests, requestindex, status, ierror)

   end subroutine waitany

!###############################################################################
!                                                                               
!###############################################################################

   subroutine all_to_group_real(all, group, njobs)

      implicit none

      real, dimension(:), intent(in) :: all
      real, intent(out) :: group
      integer, intent(in) :: njobs

      integer :: ik, tag, idx

      tag = 1000

!    do ik = 0, njobs-1
!       if (proc0) then
!          if (iproc == grp0(ik)) then
!             group = all(ik+1)
!          else
!             call ssend (all(ik+1), grp0(ik), tag)
!          end if
!       else if (iproc == grp0(ik)) then
!          call receive (group, 0, tag)
!       end if
!!       call barrier
!    end do
      do ik = 0, njobs - 1
         if (proc0) then
            idx = mod(ik, size(all))
            if (iproc == grp0(ik)) then
               group = all(idx + 1)
            else
               call ssend(all(idx + 1), grp0(ik), tag)
            end if
         else if (iproc == grp0(ik)) then
            call receive(group, 0, tag)
         end if
!       call barrier
      end do

   end subroutine all_to_group_real

   subroutine all_to_group_real_array(all, group, njobs)

      implicit none

      real, dimension(:, :), intent(in) :: all
      real, dimension(:), intent(out) :: group
      integer, intent(in) :: njobs

      integer :: ik, tag, idx

      tag = 1001

!    do ik = 0, njobs-1
!       if (proc0) then
!          if (iproc == grp0(ik)) then
!             group = all(ik+1,:)
!          else
!             call ssend (all(ik+1,:), grp0(ik), tag)
!          end if
!       else if (iproc == grp0(ik)) then
!          call receive (group, 0, tag)
!       end if
!!       call barrier
!    end do
      do ik = 0, njobs - 1
         if (proc0) then
            idx = mod(ik, size(all, dim=1))
            if (iproc == grp0(ik)) then
               group = all(idx + 1, :)
            else
               call ssend(all(idx + 1, :), grp0(ik), tag)
            end if
         else if (iproc == grp0(ik)) then
            call receive(group, 0, tag)
         end if
!       call barrier
      end do

   end subroutine all_to_group_real_array

   subroutine group_to_all_real(group, all, njobs)

      implicit none

      real, intent(in) :: group
      real, dimension(:), intent(out) :: all
      integer, intent(in) :: njobs

      integer :: ik, tag, idx

      tag = 1002

      do ik = 0, njobs - 1
         if (iproc == grp0(ik)) then
            if (.not. proc0) then
               call ssend(group, 0, tag)
            else
               idx = mod(ik, size(all))
               all(idx + 1) = group
            end if
         else if (proc0) then
            idx = mod(ik, size(all))
            call receive(all(idx + 1), grp0(ik), tag)
         end if
!       call barrier
      end do

   end subroutine group_to_all_real

   subroutine group_to_all_real_array(group, all, njobs)

      implicit none

      real, dimension(:), intent(in) :: group
      real, dimension(:, :), intent(out) :: all
      integer, intent(in) :: njobs

      integer :: ik, tag, idx

      tag = 1003

      do ik = 0, njobs - 1
         if (iproc == grp0(ik)) then
            if (.not. proc0) then
               call ssend(group, 0, tag)
            else
               idx = mod(ik, size(all))
               all(idx + 1, :) = group
            end if
         else if (proc0) then
            idx = mod(ik, size(all))
            call receive(all(idx + 1, :), grp0(ik), tag)
         end if
!       call barrier
      end do

   end subroutine group_to_all_real_array

!###############################################################################
!                                  MPI ABORT                                    
!###############################################################################

   subroutine mp_abort(msg)
      use file_utils, only: error_unit, flush_output_file
      implicit none
      character(len=*), intent(in) :: msg
      integer :: ierror
      integer, parameter :: error_code = MPI_ERR_UNKNOWN

      if (proc0) then
         write(*,*) ' '; write (*,*) "Error: "//msg; write(*,*) ' '
         write (error_unit(), *) "Error: "//msg
         call flush_output_file(error_unit())
      end if

      call mpi_abort(comm_all, error_code, ierror)

   end subroutine mp_abort

!###############################################################################
!                                   GATHER                                      
!###############################################################################
! This gathers a single integer from each processor into an array on proc0
!###############################################################################

   subroutine mp_gather(senddata, recvarray)

      implicit none

      integer, intent(in) :: senddata
      integer, dimension(:), intent(out) :: recvarray

      integer :: ierr

      call mpi_gather(senddata, 1, mpi_integer, recvarray, &
                      1, mpi_integer, 0, mp_comm, ierr)
   end subroutine mp_gather

!###############################################################################
!                                 BROADCAST                                     
!###############################################################################

   subroutine broadcast_with_comm(x, comm)
      implicit none
      real, dimension(:), intent(in out) :: x
      integer, intent(in) :: comm
      integer :: ierror
      call mpi_bcast(x, size(x), mpireal, 0, comm, ierror)
   end subroutine broadcast_with_comm

end module mp
