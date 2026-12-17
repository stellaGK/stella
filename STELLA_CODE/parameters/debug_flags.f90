!###############################################################################
!############################### READ DEBUG FLAGS ##############################
!###############################################################################
! Namelist: &debug_flags
! These flags will allow you to toggle the debug flags in each file of stella.
! If you would like to debug a specific file then the corresponding flag to turn
! the debug messages in that file will be <FileNameStem_debug>.
! As an example, if you want to debug the fields.fpp debug flags then the
! corresponding debug flag in the input file will be <fields_debug = .true.>.
! If you would like all the debug flags on in every file then simply set 
! <debug_all = .true.> in the input file; this will set every debug flag to true
!###############################################################################
module debug_flags

   implicit none

   ! Public routines
   public :: read_debug_flags

   ! Debug flags
   public :: stella_debug
   public :: fields_debug
   public :: fields_fluxtube_debug
   public :: fields_electromagnetic_debug
   public :: fields_ffs_debug
   public :: time_advance_debug
   public :: implicit_solve_debug
   public :: parallel_streaming_debug
   public :: response_matrix_debug
   public :: mirror_terms_debug
   public :: neoclassical_terms_debug
   public :: extended_grid_debug
   public :: diagnostics_debug
   public :: diagnostics_parameters
   public :: diagnostics_fluxes_fluxtube_debug
   public :: diagnostics_omega_debug
   public :: fluxes_debug
   public :: geometry_debug
   public :: dist_fn_debug
   public :: gyro_averages_debug
   public :: parallelisation_debug
   public :: print_extra_info_to_terminal

   ! Extra debug flags used when developing new routines
   public :: debug_test_gyro_average
   public :: calculations_debug

   ! Debug flug for debugging full flux surface
   ! This will set the geometry of all field lines to be equation to
   ! the geometry on alpha = 0 (i.e. the first field line) 
   public :: const_alpha_geo

   private

   ! Every flag is .false. until read_debug_flags() reads the input file: init_stella() uses stella_debug before
   ! that, and without a value the flags were undefined there (the debug build, which sets undefined logicals to
   ! .true., printed the first steps of init_stella)

   ! Debug flags
   logical :: debug_all = .false.
   logical :: dist_fn_debug = .false.
   logical :: gyro_averages_debug = .false.
   logical :: parallelisation_debug = .false.

   ! Main stella file debug flag
   logical :: stella_debug = .false.

   ! Fields debug flags
   logical :: fields_all_debug = .false.
   logical :: fields_debug = .false.
   logical :: fields_fluxtube_debug = .false.
   logical :: fields_electromagnetic_debug = .false.
   logical :: fields_ffs_debug = .false.

   ! Gyrokinetic term debug flags
   logical :: time_advance_debug = .false.
   logical :: implicit_solve_debug = .false.
   logical :: parallel_streaming_debug = .false.
   logical :: response_matrix_debug = .false.
   logical :: mirror_terms_debug = .false.
   logical :: neoclassical_terms_debug = .false.
   logical :: extended_grid_debug = .false.

   ! Diagnostics debug flags
   logical :: diagnostics_all_debug = .false.
   logical :: diagnostics_debug = .false.
   logical :: diagnostics_parameters = .false.
   logical :: diagnostics_fluxes_fluxtube_debug = .false.
   logical :: diagnostics_omega_debug = .false.
   logical :: fluxes_debug = .false.

   ! Geometry debug flags
   logical :: geometry_debug = .false.

   ! For full-flux-surface simulation domain
   logical :: const_alpha_geo = .false.

   ! Print extra information to command prompt
   logical :: print_extra_info_to_terminal = .false.

   ! Extra debug flags used when developing new routines
   logical :: debug_test_gyro_average = .false.
   logical :: calculations_debug = .false.

contains

   !======================================================================
   !========================= READ DEBUG FLAGS  ==========================
   !======================================================================
   subroutine read_debug_flags

      use mp, only: proc0
      use namelist_debug, only: read_namelist_debug_flags

      implicit none

      !-------------------------------------------------------------------------

      ! Read the "debug_flags" namelist in the input file
      call read_namelist_debug_flags (debug_all, stella_debug, fields_all_debug, fields_debug, &
         fields_fluxtube_debug, fields_electromagnetic_debug, fields_ffs_debug, & 
         implicit_solve_debug, parallel_streaming_debug, mirror_terms_debug, neoclassical_terms_debug, &
         response_matrix_debug, time_advance_debug, extended_grid_debug, &
         diagnostics_all_debug, diagnostics_parameters, diagnostics_fluxes_fluxtube_debug, &
         diagnostics_omega_debug, diagnostics_debug, dist_fn_debug,&
         gyro_averages_debug, fluxes_debug, geometry_debug,  const_alpha_geo, print_extra_info_to_terminal, &
         debug_test_gyro_average, calculations_debug, parallelisation_debug)

      ! Broadcast the parameters to all processors
      call broadcast_parameters
      
      ! Most debug flags only control write messages, which we only want to see on proc0
      ! Exceptions are debug flags that control routines like:
      !     - const_alpha_geo
      !     - debug_test_gyro_average
      !     - calculations_debug
      !     - parallelisation_debug
      ! Turn off debug flags if not on proc0
      if (.not. proc0) then
         stella_debug = .false.
         fields_debug = .false.
         fields_fluxtube_debug = .false.
         fields_electromagnetic_debug = .false.
         fields_ffs_debug = .false.
         implicit_solve_debug = .false.
         mirror_terms_debug = .false.
         neoclassical_terms_debug = .false.
         parallel_streaming_debug = .false.
         response_matrix_debug = .false.
         time_advance_debug = .false.
         extended_grid_debug = .false.
         diagnostics_debug = .false.
         diagnostics_parameters = .false.
         diagnostics_fluxes_fluxtube_debug = .false.
         diagnostics_omega_debug = .false. 
         dist_fn_debug = .false.
         gyro_averages_debug = .false.
         fluxes_debug = .false. 
         geometry_debug = .false.
         parallelisation_debug = .false.
         print_extra_info_to_terminal = .false.
      end if
   
   contains

      !**********************************************************************
      !                         BROADCAST OPTIONS                           !
      !**********************************************************************
      ! Broadcast these parameters to all the processors - necessary because
      ! the above was only done for the first processor (proc0).
      !**********************************************************************
      subroutine broadcast_parameters

         use mp, only: broadcast

         call broadcast(stella_debug)
         call broadcast(fields_debug)
         call broadcast(fields_fluxtube_debug)
         call broadcast(fields_electromagnetic_debug)
         call broadcast(fields_ffs_debug)
         call broadcast(implicit_solve_debug)
         call broadcast(mirror_terms_debug)
         call broadcast(neoclassical_terms_debug)
         call broadcast(parallel_streaming_debug)
         call broadcast(response_matrix_debug)
         call broadcast(time_advance_debug)
         call broadcast(extended_grid_debug)
         call broadcast(diagnostics_debug)
         call broadcast(diagnostics_parameters)
         call broadcast(diagnostics_fluxes_fluxtube_debug)
         call broadcast(diagnostics_omega_debug)
         call broadcast(dist_fn_debug)
         call broadcast(gyro_averages_debug)
         call broadcast(fluxes_debug)
         call broadcast(geometry_debug)
         call broadcast(const_alpha_geo)
         call broadcast(print_extra_info_to_terminal)
         call broadcast(debug_test_gyro_average)
         call broadcast(calculations_debug)
         call broadcast(parallelisation_debug)

      end subroutine broadcast_parameters

   end subroutine read_debug_flags
   
end module debug_flags
