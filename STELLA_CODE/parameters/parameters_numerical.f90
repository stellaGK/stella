!###############################################################################
!########################## READ NUMERICAL PARAMETERS ##########################
!###############################################################################
! Namelists: 
! &time_trace_options
! &time_step
! &numerical_algorithms 
! &numerical_upwinding_for_derivatives
! &flux_annulus - to be changed
! These flags will allow you to toggle the algorithm choices in stella.
!###############################################################################
module parameters_numerical
   
   ! Read the parameters for <delt_option_switch> from namelist_parameters_numerical.f90
   use namelist_parameters_numerical, only: delt_option_hand
   use namelist_parameters_numerical, only: delt_option_auto
   
   ! Read the parameters for <explicit_algorithm_switch> from namelist_parameters_numerical.f90
   use namelist_parameters_numerical, only: explicit_algorithm_rk2
   use namelist_parameters_numerical, only: explicit_algorithm_rk3
   use namelist_parameters_numerical, only: explicit_algorithm_rk4
   use namelist_parameters_numerical, only: explicit_algorithm_euler
   use namelist_parameters_numerical, only: explicit_algorithm_ssp32
   use namelist_parameters_numerical, only: explicit_algorithm_ssp42
   use namelist_parameters_numerical, only: explicit_algorithm_ssp52
   use namelist_parameters_numerical, only: explicit_algorithm_ssp43
   use namelist_parameters_numerical, only: explicit_algorithm_ssp93
   use namelist_parameters_numerical, only: explicit_algorithm_rk64

   implicit none
   
   ! Although the parameters are available through namelist_species
   ! make them available through grids_species as well
   public :: delt_option_hand, delt_option_auto
   public :: explicit_algorithm_rk3, explicit_algorithm_rk2
   public :: explicit_algorithm_rk4, explicit_algorithm_euler
   public :: explicit_algorithm_ssp32, explicit_algorithm_ssp42, explicit_algorithm_ssp52
   public :: explicit_algorithm_ssp43, explicit_algorithm_ssp93, explicit_algorithm_rk64

   ! Time trace options
   public :: nstep, tend
   public :: autostop
   public :: avail_cpu_time

   ! Time step options
   public :: delt
   public :: delt_option_switch
   public :: delt_max, delt_min
   public :: cfl_cushion_upper, cfl_cushion_middle, cfl_cushion_lower

   ! Numerical algorithms
   public :: explicit_algorithm_switch
   public :: flip_flop
   public :: set_default_flip_flop
   public :: stream_implicit, stream_iterative_implicit, stream_matrix_inversion, driftkinetic_implicit
   public :: mirror_implicit, mirror_semi_lagrange, mirror_linear_interp
   public :: drifts_implicit
   public :: fully_implicit, fully_explicit
   public :: maxwellian_inside_zed_derivative, use_deltaphi_for_response_matrix
   public :: split_parallel_dynamics

   ! numerical_upwinding_for_derivatives
   public :: time_upwind, time_upwind_plus, time_upwind_minus
   public :: zed_upwind, zed_upwind_plus, zed_upwind_minus
   public :: vpa_upwind

   ! Flux annulus options
   public :: nitt
   
   ! Public subroutines that are read by the main stella routine.
   public :: read_parameters_numerical, finish_read_parameters_numerical

   !------------------------------------------------------------------
   private
   
   ! Time trace options
   integer :: nstep 
   real :: tend
   real :: avail_cpu_time
   logical :: autostop

   ! Time step options
   real :: delt
   integer :: delt_option_switch
   real :: delt_max, delt_min
   real :: cfl_cushion_upper, cfl_cushion_middle, cfl_cushion_lower

   ! Numerical algorithms
   integer :: explicit_algorithm_switch
   logical :: flip_flop, flip_flop_is_set
   logical :: stream_implicit, stream_iterative_implicit, stream_matrix_inversion, driftkinetic_implicit
   logical :: mirror_implicit, mirror_semi_lagrange, mirror_linear_interp
   logical :: drifts_implicit, fully_implicit, fully_explicit
   logical :: maxwellian_inside_zed_derivative, use_deltaphi_for_response_matrix
   
   ! if split_parallel_dynamics = .true. (default), use operator splitting
   ! to treat parallel streaming and mirror term separately
   logical :: split_parallel_dynamics

   ! numerical_upwinding_for_derivatives
   real :: time_upwind, time_upwind_plus, time_upwind_minus
   real :: zed_upwind, zed_upwind_plus, zed_upwind_minus
   real :: vpa_upwind

   ! Extra - need to move
   integer :: nitt

   ! Internal
   logical :: initialised = .false.
   
contains

  !======================================================================
  !===================== READ NUMERICAL PARAMETERS ======================
  !======================================================================
   subroutine read_parameters_numerical(fields_kxkyz)

      use mp, only: proc0, mp_abort
      use text_options, only: text_option, get_option_value
      use file_utils, only: input_unit, input_unit_exist
      use namelist_parameters_numerical, only: read_namelist_time_trace_options
      use namelist_parameters_numerical, only: read_namelist_time_step
      use namelist_parameters_numerical, only: read_namelist_numerical_algorithms
      use namelist_parameters_numerical, only: read_namelist_numerical_upwinding_for_derivatives
      use namelist_parameters_numerical, only: read_namelist_flux_annulus
      use parameters_physics, only: include_apar
      use parameters_physics, only: full_flux_surface

      implicit none
         
      logical, intent(in out) :: fields_kxkyz
      logical :: error = .false.

      !-------------------------------------------------------------------------

      ! Only initialise once
      if (initialised) return
      initialised = .true.

      ! Read the input parameters
      if (proc0) call read_namelist_time_trace_options(nstep, tend, autostop, avail_cpu_time)
      if (proc0) call read_namelist_time_step(delt, delt_option_switch, delt_max, delt_min, &
         cfl_cushion_upper, cfl_cushion_middle, cfl_cushion_lower)
      if (proc0) call read_namelist_numerical_algorithms(explicit_algorithm_switch, flip_flop, flip_flop_is_set, &
         stream_implicit, stream_iterative_implicit, stream_matrix_inversion, driftkinetic_implicit, &
         mirror_implicit, mirror_semi_lagrange, mirror_linear_interp, drifts_implicit, &
         fully_implicit, fully_explicit, maxwellian_inside_zed_derivative, &
         use_deltaphi_for_response_matrix, split_parallel_dynamics, full_flux_surface)
      if (proc0) call read_namelist_numerical_upwinding_for_derivatives(include_apar, time_upwind, zed_upwind, vpa_upwind)
      if (proc0) call read_namelist_flux_annulus(nitt)
      
      ! Check the numerical inputs
      if (proc0) call check_numerical_inputs(fields_kxkyz)

      ! Broadcast the input parameters to all processors
      call broadcast_parameters

   contains

      !**********************************************************************
      !                         READ INPUT OPTIONS                          !
      !**********************************************************************
      ! Change the other parameters for consistently.
      !**********************************************************************
      subroutine check_numerical_inputs(fields_kxkyz)

         use parameters_physics, only: full_flux_surface
         use parameters_physics, only: include_apar
         use parameters_physics, only: include_parallel_streaming
         use parameters_physics, only: include_mirror
         use parameters_physics, only: include_nonlinear
         use parameters_physics, only: include_xdrift, include_ydrift
         use parameters_physics, only: include_drive
         use mp, only: mp_abort
         
         implicit none
         
         logical, intent(in out) :: fields_kxkyz

         !----------------------------------------------------------------------

         ! Abort if neither tend nor nstep are set
         if (tend < 0 .and. nstep < 0) then
            call mp_abort('Please specify either <nstep> or <tend> in the <parameters_numerical> namelist. Aborting')
         end if

         ! Abort if cfl_cushion_lower>cfl_cushion_upper or if cfl_cushion_lower==cfl_cushion_upper
         if (cfl_cushion_lower > cfl_cushion_upper - 0.001) then
            call mp_abort('Please make sure that <cfl_cushion_upper> is bigger than <cfl_cushion_lower>. Aborting')
         end if
         if (cfl_cushion_middle > cfl_cushion_upper - 0.001) then
            call mp_abort('Please make sure that <cfl_cushion_upper> is bigger than <cfl_cushion_middle>. Aborting')
         end if
         if (cfl_cushion_middle < cfl_cushion_lower + 0.001) then
            call mp_abort('Please make sure that <cfl_cushion_middle> is bigger than <cfl_cushion_lower>. Aborting')
         end if
         
         ! The flag <split_parallel_dynamics> does not do anything for now
         if (.not. split_parallel_dynamics) then
            call mp_abort('The option split_parallel_dynamics = .false. has not been implemented yet. Aborting.')
         end if

         ! Semi-lagrange advance of mirror term is not supported for EM simulations
         if (include_apar .and. mirror_semi_lagrange) then
            write (*, *) '!!!WARNING!!!'
            write (*, *) 'mirror_semi_lagrange = .true. is not supported for electromagnetic simulations.'
            write (*, *) 'forcing mirror_semi_lagrange = .false.'
            write (*, *) '!!!WARNING!!!'
            mirror_semi_lagrange = .false.
         end if

         ! Upwinding of the parallel streaming acts as a numerical diffusion along the field line. With A_parallel this
         ! diffusion of the electrons spoils the near-cancellation of the electron and ion responses that sets the
         ! charge balance of a kinetic-ballooning mode at low ky, so the error grows as zed_upwind * delzed / ky^2
         if (include_apar .and. zed_upwind > 0.0) then
            write (*, *) '!!!WARNING!!!'
            write (*, *) 'zed_upwind > 0 with include_apar = .true.: the upwinding of the parallel streaming acts as a'
            write (*, *) 'numerical diffusion of the electrons along the field line. In electromagnetic modes such as the'
            write (*, *) 'kinetic-ballooning mode this lowers the growth rate, by an amount that grows as 1/ky^2: with'
            write (*, *) 'zed_upwind = 0.02 the growth rate can fall to zero for ky -> 0. Use zed_upwind = 0 (the default'
            write (*, *) 'with include_apar = .true.) unless the upwinding is needed for numerical stability, and check'
            write (*, *) 'the growth rate at the lowest ky against a run with zed_upwind = 0.'
            write (*, *) '!!!WARNING!!!'
         end if

         ! The implicit drifts are part of the implicit parallel streaming. They are on by default, so
         ! without implicit streaming they are switched off with a note rather than a warning
         if (drifts_implicit) then
            if (.not. stream_implicit) then
               write (*, *) 'drifts_implicit = T requires stream_implicit = T: the drifts are advanced explicitly.'
               drifts_implicit = .false.
            else if (.not. include_parallel_streaming) then
               write (*, *) 'drifts_implicit = T requires include_parallel_streaming = T: the drifts are advanced explicitly.'
               drifts_implicit = .false.
            end if
         end if

         if (.not. full_flux_surface) then
            nitt = 1
         end if

         ! Print warning messages and override inconsistent or unsupported options for full_flux_surface = T
         if (full_flux_surface) then
            if (fields_kxkyz) then
               write (*, *)
               write (*, *) '!!!WARNING!!!'
               write (*, *) 'The option fields_kxkyz=T is not currently supported for full_flux_surface=T.'
               write (*, *) 'Forcing fields_kxkyz=F.'
               write (*, *) '!!!WARNING!!!'
               write (*, *)
               fields_kxkyz = .false.
            end if
            if (mirror_semi_lagrange) then
               write (*, *)
               write (*, *) '!!!WARNING!!!'
               write (*, *) 'The option mirror_semi_lagrange=T is not consistent with full_flux_surface=T.'
               write (*, *) 'Forcing mirror_semi_lagrange=F.'
               write (*, *) '!!!WARNING!!!'
               mirror_semi_lagrange = .false.
            end if
            if (drifts_implicit) then
               write (*, *)
               write (*, *) '!!!WARNING!!!'
               write (*, *) 'The option drifts_implicit=T only uses the drifts of the first field line (ia = 1),'
               write (*, *) 'which is not consistent with full_flux_surface=T. Forcing drifts_implicit=F.'
               write (*, *) '!!!WARNING!!!'
               write (*, *)
               drifts_implicit = .false.
            end if
            if (stream_implicit) then
               driftkinetic_implicit = .true.
            end if
            
         else
            driftkinetic_implicit = .false.
         end if
         
         ! Calculate some useful derived quantities that are used repeatedly across modules
         time_upwind_plus = 0.5 * (1.0 + time_upwind)
         time_upwind_minus = 0.5 * (1.0 - time_upwind)
         zed_upwind_plus = 0.5 * (1.0 + zed_upwind)
         zed_upwind_minus = 0.5 * (1.0 - zed_upwind)
         
         if (.not. include_mirror) mirror_implicit = .false.
         
         if (.not. include_parallel_streaming) then
            stream_implicit = .false.
            driftkinetic_implicit = .false.
         end if

         if ( (.not. include_mirror .or. .not. mirror_implicit ) .and. &
              (.not. include_parallel_streaming .or. .not. stream_implicit ) .and. &
              (.not. (include_xdrift .and. include_ydrift) .or. .not. drifts_implicit ) ) then 
            fully_explicit = .true.
         else
            fully_explicit = .false.
         end if

         if (fully_explicit) flip_flop = .false.
         
         ! The explicit part is skipped when fully_implicit = .true., so every term that is only
         ! advanced explicitly has to be absent. The drive is only part of the implicit solve when
         ! drifts_implicit = .true.; without that check, switching off both drifts silently removed
         ! the drive (November 2026).
         if ( (.not. include_mirror .or. mirror_implicit ) .and. &
              (.not. include_parallel_streaming .or. stream_implicit ) .and. &
              (.not. (include_xdrift .or. include_ydrift) .or. drifts_implicit ) .and. &
              (.not. include_drive .or. drifts_implicit ) .and. &
               .not. include_nonlinear ) then
            fully_implicit = .true.
         else
            fully_implicit = .false.
         end if

         if (fully_explicit .and. fully_implicit) then
            write(*,*) 'WARNING: NO TERMS BEING INCLUDED - setting fully_explicit = .true.'
            fully_implicit = .false.
            fully_explicit = .true.
          end if
         
         ! Linear simulations can be stopped automatically when the growth rate
         ! becomes saturated. Make sure this flag is off for nonlinear simulations.
         if (include_nonlinear) autostop = .false.

       end subroutine check_numerical_inputs

      !**********************************************************************
      !                         BROADCAST OPTIONS                           !
      !**********************************************************************
      ! Broadcast these parameters to all the processors - necessary because
      ! the above was only done for the first processor (proc0).
      !**********************************************************************
      subroutine broadcast_parameters

         use mp, only: broadcast
         
         implicit none
         
         ! Exit stella if we ran into an error
         call broadcast(error)
         if (error) call mp_abort('Aborting in parameters_numerical.f90')

         ! Time trace options
         call broadcast(nstep)
         call broadcast(tend)
         call broadcast(avail_cpu_time)
         call broadcast(autostop)

         ! Time step options
         call broadcast(delt)
         call broadcast(delt_option_switch)
         call broadcast(delt_max)
         call broadcast(delt_min)
         call broadcast(cfl_cushion_upper)
         call broadcast(cfl_cushion_middle)
         call broadcast(cfl_cushion_lower)

         ! Numerical algorithms
         call broadcast(explicit_algorithm_switch)
         call broadcast(flip_flop)
         call broadcast(flip_flop_is_set)
         call broadcast(stream_implicit)
         call broadcast(stream_iterative_implicit)
         call broadcast(stream_matrix_inversion)
         call broadcast(driftkinetic_implicit)
         call broadcast(mirror_implicit)
         call broadcast(mirror_semi_lagrange)
         call broadcast(mirror_linear_interp)
         call broadcast(drifts_implicit)
         call broadcast(fully_explicit)
         call broadcast(fully_implicit)
         call broadcast(maxwellian_inside_zed_derivative)
         call broadcast(use_deltaphi_for_response_matrix)
         call broadcast(split_parallel_dynamics)

         ! numerical_upwinding_for_derivatives
         call broadcast(time_upwind_plus)
         call broadcast(time_upwind_minus)
         call broadcast(zed_upwind_plus)
         call broadcast(zed_upwind_minus)
         call broadcast(zed_upwind)
         call broadcast(vpa_upwind)
         call broadcast(time_upwind)

         ! Extra - need to move
         call broadcast(nitt)
         
      end subroutine broadcast_parameters
    
    end subroutine read_parameters_numerical

   !****************************************************************************
   !                         DEFAULT OF FLIP_FLOP                              !
   !****************************************************************************
   ! The default of <flip_flop> depends on the species, which are read after the
   ! numerical parameters, so it is set here once <adiabatic_electrons> is known
   ! (init_grids_and_geometry in init_stella.f90). With adiabatic electrons,
   ! flip_flop = .true. makes two time steps a symmetric splitting of the explicit
   ! and implicit terms. With kinetic electrons it is unstable at time steps that
   ! flip_flop = .false. handles (see advance_distribution_function_and_fields in
   ! stella.f90), so it stays off, and a value set in the input file gets a warning.
   ! Fully explicit simulations have no splitting, so <flip_flop> stays off, and so
   ! do full-flux-surface simulations, whose implicit terms are treated differently.
   !****************************************************************************
   subroutine set_default_flip_flop(adiabatic_electrons)

      use mp, only: proc0
      use parameters_physics, only: full_flux_surface

      implicit none

      logical, intent(in) :: adiabatic_electrons

      !-------------------------------------------------------------------------

      if (.not. flip_flop_is_set) flip_flop = adiabatic_electrons .and. .not. (fully_explicit .or. full_flux_surface)

      if (proc0 .and. flip_flop_is_set .and. flip_flop .and. .not. adiabatic_electrons) then
         write (*, *)
         write (*, '(A)') 'WARNING: flip_flop = .true. with kinetic electrons can be unstable at time steps that'
         write (*, '(A)') '         flip_flop = .false. handles (see stella.f90). Remove flip_flop from the input'
         write (*, '(A)') '         file to use the default for kinetic electrons, flip_flop = .false.'
         write (*, *)
      end if

   end subroutine set_default_flip_flop
  
  subroutine finish_read_parameters_numerical
    
    implicit none
    initialised = .false.
    
  end subroutine finish_read_parameters_numerical

end module parameters_numerical
