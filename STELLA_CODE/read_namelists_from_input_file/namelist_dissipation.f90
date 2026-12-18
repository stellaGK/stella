!###############################################################################
!#################### READ STELLA NAMELISTS FOR DISSIPATION ####################
!###############################################################################
! 
! This module will read the namelists associated with dissipation:
! 
!   dissipation_and_collisions_options
!     include_collisions = .false.
!     hyper_dissipation = .false.
!     end_damping = .false.
!     collision_model = 'landau'
!     nu_ref = -1.0
!     nu_ii = -1.0
!     nu_ee = -1.0
!   
!   collisions_dougherty
!     momentum_conservation = .true.
!     energy_conservation = .true.
!     include_vpa_operator = .true.
!     include_mu_operator = .true.
!     include_electron_ion_collisions = .false.
!     collisions_implicit = .true.
!   
!   collisions_landau
!     field_part_model = 'hirshman-sigmar' (with the implicit algorithm, otherwise 'none')
!     include_flr_terms = .true.
!     include_like_species_collisions = .true.
!     include_unlike_species_collisions = .true.
!     scale_nu_ii = 1.0
!     scale_nu_ie = 1.0
!     scale_nu_ee = 1.0
!     scale_nu_ei = 1.0
!     scale_flr_terms = 1.0
!   
!   collisions_landau_developers
!     include_mixed_derivative_terms = .true.
!     exact_conservation = .false.
!     collisions_implicit = .true.
!     include_test_particle_part = .true.
!     field_particle_lmax = 1
!     field_particle_jmax = 1
!     include_pitch_angle_scattering = .true.
!     spitzer_scale_pitch_angle_scattering_ei = 1.0
!     spitzer_scale_energy_diffusion_ei = 1.0
!     include_vpa_derivatives = .true.
!     include_mu_derivatives = .true.
!     include_j1_l1_term = .true.
!     include_j1_l2_term = .true.
!     include_j0_l2_term = .true.
!     mass_ratio_approximation_ei = .false.
!     conservative_test_particle_density = .false.
!     field_particle_density_from_test_particle = .false.
!     spitzer_problem = .false.
!     spitzer_scale_epar = 1.0
!     spitzer_scale_grad_t = 0.0
!     scale_mixed_derivative_terms = 1.0
!     exact_conservation_algorithm = 'automatic'
!   
!   hyper_dissipation
!     include_perpendicular_hyper_dissipation = .true.
!     include_zed_hyper_dissipation = .false.
!     include_vpa_hyper_dissipation = .false.
!     d_perp = 0.05
!     d_zed = 0.05
!     d_vpa = 0.05
!     use_physical_ksqr = .true.
!     scale_to_outboard = .false.
!   
!   end_damping
!     widthfrac = 0.125
!     amplitude = 0.1
!     amplitude_per_time_step = .false.
!     damp_single_segment_modes = .true.
!     adaptive = .false.
!     adaptive_target_ratio = 0.35
!     adaptive_time = 20.0
!     adaptive_averaging_time = 5.0
!     adaptive_rate_scale = 1.0
!     adaptive_rate_max = 10.0
! 
! Text options for <dissipation:collision_model> are:
!   {dougherty, landau}, in any case and with '_' or '-'; 'fokker-planck' is the old name of 'landau'
! Text options for <collisions_landau:field_part_model> are:
!   {hirshman-sigmar, none}, in any case and with '_' or '-'
! 
! For each namelists two (or three) routines exist:
!    - set_default_parameters_<namelist>
!    - read_namelist_<namelist>
!    - check_inputs_<namelist>
! 
! First the default input parameters are set, then the default options are
! overwritten with those specified in the input file. Optionally, it is
! checked whether any input variables are clashing with each other.
! 
!###############################################################################
module namelist_dissipation

   implicit none

   ! Make reading routines accesible to other modules
   public :: read_namelist_dissipation_and_collisions_options
   public :: read_namelist_collisions_dougherty
   public :: read_namelist_collisions_landau
   public :: read_namelist_hyper_dissipation
   public :: read_namelist_end_damping
   
   private
   
   ! These variables are used in every single subroutine, so make them global
   integer :: in_file
   logical :: dexist

   ! Whether the input file uses the name of the Landau operator before Nov 2026 (collision_model = 'fokker-planck')
   logical :: old_collision_model_name = .false.

   ! collisions_implicit was set in <dissipation_and_collisions_options> for all collision models before Dec 2026;
   ! it is now set in <collisions_dougherty>, and in <collisions_landau_developers> since the explicit algorithm of
   ! the Landau operator is a developer option. The old value, and whether it was set, are kept for these namelists
   logical :: collisions_implicit_old = .true.
   logical :: collisions_implicit_old_set = .false.

contains

   !****************************************************************************
   !                                DISSIPATION                                !
   !****************************************************************************
   subroutine read_namelist_dissipation_and_collisions_options(include_collisions, &
      collision_model, hyper_dissipation, end_damping, ecoll_zeff, zeff, nu_ref, nu_ii, nu_ee)

      ! ecoll_zeff and zeff are the options before Dec 2026 that became include_electron_ion_collisions in
      ! &collisions_dougherty (read_namelist_collisions_dougherty() combines the old and new names) and zeff in
      ! &species_options (read_parameters_species() combines them)

      use mp, only: proc0, mp_abort
      
      implicit none

      ! Variables that are read from the input file
      logical, intent(out) :: include_collisions, hyper_dissipation, end_damping
      character(30), intent(out) :: collision_model
      logical, intent (out) :: ecoll_zeff
      real, intent(out) :: zeff, nu_ref, nu_ii, nu_ee

      ! The name of nu_ref before Dec 2026
      real :: vnew_ref

      ! The old place of collisions_implicit (before Dec 2026), now in <collisions_dougherty> and
      ! <collisions_landau_developers>
      logical :: collisions_implicit

      ! Whether <collision_model> is given in the input file (the default changed from dougherty to landau in Dec 2026)
      logical :: collision_model_given
         
      !-------------------------------------------------------------------------

      if (.not. proc0) return
      call set_default_parameters_dissipation_and_collisions_options
      call read_input_file_dissipation_and_collisions_options
      call check_inputs_dissipation_and_collisions_options
      call write_parameters_to_input_file

   contains 
      
      !------------------------ Default input parameters -----------------------
      subroutine set_default_parameters_dissipation_and_collisions_options

         implicit none

         ! By default we do not include collisions nor dissipation
         include_collisions = .false.
         collisions_implicit = .true.
         hyper_dissipation = .false.
         end_damping = .false.
         ecoll_zeff = .false.
         zeff = -1.0

         ! The collision frequency is given by one of nu_ref, nu_ii or nu_ee (in units of v_th,ref/a, see
         ! set_reference_collision_frequency in dissipation_and_collisions.f90); -1 means that it is not given.
         ! There is no default collision frequency: with include_collisions = .true., stella stops unless exactly
         ! one of them is given, or the species are read from profiles, which give nu_ref
         nu_ref = -1.0
         nu_ii = -1.0
         nu_ee = -1.0
         vnew_ref = -1.0
         
         ! Text options: landau (the linearised Landau operator, the default since Dec 2026) or dougherty
         collision_model = 'landau'

      end subroutine set_default_parameters_dissipation_and_collisions_options

      !---------------------------- Read input file ----------------------------
      subroutine read_input_file_dissipation_and_collisions_options

         use file_utils, only: input_unit_exist, input_option_is_set
         implicit none

         namelist /dissipation_and_collisions_options/ include_collisions, collisions_implicit, &
            collision_model, hyper_dissipation, end_damping, ecoll_zeff, zeff, nu_ref, nu_ii, nu_ee, vnew_ref
         in_file = input_unit_exist('dissipation_and_collisions_options', dexist)

         ! Read <collision_model> into a blank string, so that we know whether it was given
         collision_model = ''
         if (dexist) read (unit=in_file, nml=dissipation_and_collisions_options)
         collision_model_given = (collision_model /= '')
         if (.not. collision_model_given) collision_model = 'landau'

         ! Keep the old collisions_implicit for the namelist of the collision model
         collisions_implicit_old = collisions_implicit
         collisions_implicit_old_set = input_option_is_set('dissipation_and_collisions_options', 'collisions_implicit')

      end subroutine read_input_file_dissipation_and_collisions_options

      !------------------------- Check input parameters ------------------------
      subroutine check_inputs_dissipation_and_collisions_options

         use file_utils, only: input_unit_exist

         implicit none

         integer :: unit_dummy
         logical :: namelist_exists, landau_namelist_exists

         ! nu_ref was called vnew_ref before Dec 2026
         if (vnew_ref /= -1.0) then
            if (nu_ref /= -1.0) call mp_abort('Both the deprecated option vnew_ref and its new name nu_ref are set '// &
               'in &dissipation_and_collisions_options: set only nu_ref. Aborting.')
            if (include_collisions) write (*, '(A)') 'Note: vnew_ref in &dissipation_and_collisions_options is '// &
               'deprecated: use nu_ref in &dissipation_and_collisions_options instead.'
            nu_ref = vnew_ref
         end if

         ! With collisions, at most one of nu_ref, nu_ii and nu_ee may be given (the others follow from it), and a
         ! given collision frequency must not be negative (-1 means not given). That one of them is given is checked
         ! in set_reference_collision_frequency, after the species are read, since profiles can also give nu_ref
         if (include_collisions) then
            if (count([nu_ref, nu_ii, nu_ee] /= -1.0) > 1) then
               call mp_abort('Only one of nu_ref, nu_ii and nu_ee can be set in &dissipation_and_collisions_options, '// &
                  'since each of them sets all collision frequencies. Aborting.')
            end if
            if (any([nu_ref, nu_ii, nu_ee] < 0.0 .and. [nu_ref, nu_ii, nu_ee] /= -1.0)) then
               call mp_abort('The collision frequency nu_ref, nu_ii or nu_ee in &dissipation_and_collisions_options '// &
                  'must not be negative. Aborting.')
            end if
         end if

         ! Accept the collision model in any case and with an underscore, e.g. 'Landau' or 'Fokker_Planck'
         call normalise_text_option(collision_model)

         ! The Landau operator was called the Fokker-Planck operator before Nov 2026; Dougherty, Lorentz and
         ! Sugama operators are Fokker-Planck operators too, so 'landau' names the operator that stella uses
         if (collision_model == 'fokker-planck') then
            if (include_collisions) write (*, '(A)') 'Note: collision_model = "fokker-planck" has been renamed '// &
               '"landau" (the linearised Landau operator): use collision_model = "landau" instead.'
            collision_model = 'landau'
            old_collision_model_name = .true.
         end if

         ! The default collision model was the Dougherty operator before Dec 2026: tell the user, since input files
         ! written for older versions without <collision_model> now use the Landau operator
         if (include_collisions .and. .not. collision_model_given) then
            write (*, '(A)') 'Note: collision_model is not set in &dissipation_and_collisions_options, so the Landau '// &
               'operator is used, which is the default since Dec 2026 (the Dougherty operator was the default before): '// &
               'set collision_model = "dougherty" to use the Dougherty operator.'
         end if

         ! ecoll_zeff and zeff only act on the Dougherty operator, and are now read from &collisions_dougherty; with the
         ! Landau operator, which has the collisions between electrons and ions, they are ignored (zeff on its own,
         ! e.g. the old default zeff = 1.0 in input files written with the defaults, had no effect anyway)
         if (include_collisions .and. collision_model /= 'dougherty') then
            if (ecoll_zeff) write (*, '(A)') 'Warning: ecoll_zeff in &dissipation_and_collisions_options is ignored, '// &
               'since it is only used by the Dougherty operator (now as include_electron_ion_collisions in '// &
               '&collisions_dougherty); the Landau operator has the collisions between electrons and ions.'
            ecoll_zeff = .false.
            zeff = -1.0
         end if

         ! The namelists of a collision model are only read when that model is used, and <hyper_dissipation> only
         ! with hyper_dissipation = .true.; warn instead of silently ignoring them
         unit_dummy = input_unit_exist('collisions_dougherty', namelist_exists)
         if (namelist_exists .and. .not. (include_collisions .and. collision_model == 'dougherty')) then
            write (*, '(A)') 'Warning: the namelist &collisions_dougherty is ignored, since it is only read with '// &
               'include_collisions = .true. and collision_model = "dougherty" in &dissipation_and_collisions_options.'
         end if
         landau_namelist_exists = .false.
         unit_dummy = input_unit_exist('collisions_landau', namelist_exists)
         landau_namelist_exists = landau_namelist_exists .or. namelist_exists
         unit_dummy = input_unit_exist('collisions_landau_developers', namelist_exists)
         landau_namelist_exists = landau_namelist_exists .or. namelist_exists
         unit_dummy = input_unit_exist('collisions_fokker_planck', namelist_exists)
         landau_namelist_exists = landau_namelist_exists .or. namelist_exists
         unit_dummy = input_unit_exist('collisions_fokker_planck_developers', namelist_exists)
         landau_namelist_exists = landau_namelist_exists .or. namelist_exists
         if (landau_namelist_exists .and. .not. (include_collisions .and. collision_model == 'landau')) then
            write (*, '(A)') 'Warning: the namelists &collisions_landau and &collisions_landau_developers '// &
               'are ignored, since they are only read with include_collisions = .true. and collision_model = '// &
               '"landau" in &dissipation_and_collisions_options.'
         end if
         unit_dummy = input_unit_exist('hyper_dissipation', namelist_exists)
         if (namelist_exists .and. .not. hyper_dissipation) then
            write (*, '(A)') 'Warning: the namelist &hyper_dissipation is ignored, since it is only read with '// &
               'hyper_dissipation = .true. in &dissipation_and_collisions_options.'
         end if

      end subroutine check_inputs_dissipation_and_collisions_options
      
      !------------------------- Write input parameters ------------------------
      subroutine write_parameters_to_input_file

         use file_units, only: unit => unit_input_file_with_defaults

         implicit none

         !-------------------------------------------------------------------------

         write (unit, '(A)') '&dissipation_and_collisions_options'
         write (unit, '(A, L1)') '  hyper_dissipation = ', hyper_dissipation
         write (unit, '(A, L1)') '  end_damping = ', end_damping
         write (unit, '(A, L1)') '  include_collisions = ', include_collisions
         write (unit, '(A, A, A)') '  collision_model = "', trim(collision_model),'"'
         write (unit, '(A, ES12.4)') '  nu_ref = ', nu_ref
         write (unit, '(A, ES12.4)') '  nu_ii = ', nu_ii
         write (unit, '(A, ES12.4)') '  nu_ee = ', nu_ee
         write (unit, '(A)') '/'
         write (unit, '(A)') ''

      end subroutine write_parameters_to_input_file

   end subroutine read_namelist_dissipation_and_collisions_options

   !****************************************************************************
   !                           COLLISIONS: DOUGHERTY                           !
   !****************************************************************************
   subroutine read_namelist_collisions_dougherty(momentum_conservation, &
      energy_conservation, vpa_operator, mu_operator, include_electron_ion_collisions, collisions_implicit)

      use mp, only: proc0, mp_abort
      
      implicit none

      ! Variables that are read from the input file
      logical, intent(out) :: momentum_conservation, energy_conservation, vpa_operator, mu_operator
      logical, intent(out) :: collisions_implicit

      ! include_electron_ion_collisions comes in with the value of its old name ecoll_zeff in
      ! &dissipation_and_collisions_options (.false. if it is not set)
      logical, intent(in out) :: include_electron_ion_collisions
         
      !-------------------------------------------------------------------------

      if (.not. proc0) return
      call set_default_parameters_collisions_dougherty
      call read_input_file_collisions_dougherty
      call write_parameters_to_input_file
      
   contains
      
      !------------------------ Default input parameters -----------------------
      subroutine set_default_parameters_collisions_dougherty

         implicit none

         momentum_conservation = .true.       ! momentum conservation for Dougherty operator
         energy_conservation = .true.         ! energy conservation for Dougherty operator
         vpa_operator = .true.                ! include vpa components in Dougherty operator
         mu_operator = .true.                 ! include mu components in Dougherty operator
         collisions_implicit = .true.         ! implicit (.true.) or explicit (.false.) algorithm

      end subroutine set_default_parameters_collisions_dougherty

      !---------------------------- Read input file ----------------------------
      ! Before Nov 2026 include_vpa_operator and include_mu_operator were called vpa_operator and mu_operator;
      ! the old names are still read, with a note, and setting both the old and the new name stops stella
      subroutine read_input_file_collisions_dougherty

         use file_utils, only: input_unit_exist, input_option_is_set

         implicit none

         logical :: include_vpa_operator, include_mu_operator
         logical :: ecoll_zeff, include_electron_ion_collisions_new

         ! The Dougherty operator only has collisions between particles of the same species. With
         ! include_electron_ion_collisions = .true., the collisions of the electrons with the ions are added to the
         ! electron-electron collisions, as nu_ee (1 + Z_eff), the approximation of the pitch-angle scattering of
         ! electrons off ions of effective charge Z_eff = sum_i n_i Z_i^2 / n_e; the electrons still feel no friction
         ! with the ions, since the operator conserves their momentum. Z_eff is that of the species, or zeff in
         ! &species_options without kinetic ions (check_quasineutrality_and_zeff() in grids_species.f90)
         namelist /collisions_dougherty/ momentum_conservation, energy_conservation, include_vpa_operator, &
            include_mu_operator, vpa_operator, mu_operator, include_electron_ion_collisions, collisions_implicit

         include_vpa_operator = .true.
         include_mu_operator = .true.

         ! The old name ecoll_zeff in &dissipation_and_collisions_options (before Dec 2026)
         ecoll_zeff = include_electron_ion_collisions
         include_electron_ion_collisions = .false.

         in_file = input_unit_exist('collisions_dougherty', dexist)
         if (dexist) read (unit=in_file, nml=collisions_dougherty)

         ! Combine the old and the new names
         include_electron_ion_collisions_new = include_electron_ion_collisions
         if (ecoll_zeff) then
            if (include_electron_ion_collisions_new) call mp_abort('Both the deprecated option ecoll_zeff in '// &
               '&dissipation_and_collisions_options and its new name include_electron_ion_collisions in '// &
               '&collisions_dougherty are set: set only include_electron_ion_collisions. Aborting.')
            write (*, '(A)') 'Note: ecoll_zeff in &dissipation_and_collisions_options is deprecated: use '// &
               'include_electron_ion_collisions in &collisions_dougherty instead.'
            include_electron_ion_collisions = .true.
         end if
         call combine_renamed_logical('vpa_operator', vpa_operator, 'include_vpa_operator', include_vpa_operator, &
            'collisions_dougherty')
         call combine_renamed_logical('mu_operator', mu_operator, 'include_mu_operator', include_mu_operator, &
            'collisions_dougherty')
         call combine_moved_collisions_implicit(collisions_implicit, &
            input_option_is_set('collisions_dougherty', 'collisions_implicit'), 'collisions_dougherty')

      end subroutine read_input_file_collisions_dougherty
      
      !------------------------- Write input parameters ------------------------
      subroutine write_parameters_to_input_file

         use file_units, only: unit => unit_input_file_with_defaults

         implicit none

         !-------------------------------------------------------------------------

         write (unit, '(A)') '&collisions_dougherty'
         write (unit, '(A, L1)') '  momentum_conservation = ', momentum_conservation
         write (unit, '(A, L1)') '  energy_conservation = ', energy_conservation
         write (unit, '(A, L1)') '  include_vpa_operator = ', vpa_operator
         write (unit, '(A, L1)') '  include_mu_operator = ', mu_operator
         write (unit, '(A, L1)') '  include_electron_ion_collisions = ', include_electron_ion_collisions
         write (unit, '(A, L1)') '  collisions_implicit = ', collisions_implicit
         write (unit, '(A)') '/'
         write (unit, '(A)') ''
         
      end subroutine write_parameters_to_input_file

   end subroutine read_namelist_collisions_dougherty

   !****************************************************************************
   !                            COLLISIONS: LANDAU                             !
   !****************************************************************************
   ! The linearised Landau operator of [2024 - Von Boetticher - Linearised Fokker-Planck collision model for
   ! gyrokinetic simulations, PPCF 66 105016]: an exact test-particle part (pitch-angle scattering, energy
   ! diffusion and the mixed vpa-mu terms with the Chandrasekhar functions, without a mass-ratio expansion;
   ! section 2.1 of the paper) and a field-particle part from the expansion of Hirshman and Sigmar in spherical
   ! harmonics (l <= field_particle_lmax) and Laguerre polynomials (j <= field_particle_jmax), section 2.2.
   ! It is not the exact linearised operator, since the field-particle part is truncated.
   !
   ! Its options are read from two namelists:
   !   <collisions_landau> holds the choices a user makes: the model of the field-particle part and whether to
   !      include the finite-Larmor-radius terms, and the collision channels (like-species and unlike-species
   !      collisions), the factors on the collision frequencies and the factor on the finite-Larmor-radius
   !      terms, to isolate their effects;
   !   <collisions_landau_developers> holds the options that change the operator for tests and benchmarks of
   !      the operator itself (switching off parts of the operator, the mixed-derivative terms, the
   !      conservation options, scale factors, the explicit algorithm, the Spitzer problem). stella prints a
   !      warning whenever one of them is changed.
   !
   ! The conservation options and the equations of the paper that they implement:
   !   conservative_test_particle_density: the conservative discretisation of the test-particle part
   !      (eqs. 55-56, and eq. 60 for the mixed derivatives), which conserves density on the equally spaced
   !      grids (with conservative_wgts_vpa);
   !   field_particle_density_from_test_particle: the term F*_0 psi in the field-particle part that removes
   !      the density that the test-particle part creates on the Gauss-Laguerre mu grid (eqs. 83-84);
   !   (always on) the density moment of the energy-restoring (l = 0) terms Delta_j^l of the field-particle
   !      part is removed with F*_0 of eq. 84 (eq. 85, modmw in collisions_fokkerplanck); the option
   !      exact_field_particle_density, which removed it again with F_0, only changed the results by round-off
   !      and has been retired;
   !   exact_conservation: computes the momentum- and energy-restoring terms of the field-particle part from
   !      the test-particle operator, so that they cancel the momentum and energy that the test-particle part
   !      changes: with eqs. 89 and 93 on the equally spaced mu grid ('block_products'), and with eqs. 86 and
   !      90 on the Gauss-Laguerre grid ('test_particle_matrix').
   ! The paper defines conservation for k_perp = 0 (eq. 94): the finite-Larmor-radius terms (the classical
   ! diffusion of the test-particle part and the Bessel functions) change the gyrocentre density, momentum
   ! and energy physically, so these options only make them exact without those terms.
   !
   ! Before Nov 2026 the Landau operator was called the Fokker-Planck operator, and all options were in
   ! <collisions_fokker_planck>, under other names (e.g. fieldpart, cfac, nuxfac, iiknob, no_j1l1). The old
   ! namelists <collisions_fokker_planck> and <collisions_fokker_planck_developers> are still read instead of
   ! <collisions_landau> and <collisions_landau_developers>, and the old names, and exact_conservation, are
   ! still accepted in <collisions_fokker_planck>, with a note that tells which new option to use; setting
   ! both the old and the new name of an option stops stella. A namelist read cannot tell an option that was left
   ! out from one set to its default, so whether an option is set is read from the text of the input file.
   !
   ! The values are returned under the internal names of the module collisions_fokkerplanck, which are the old
   ! names; cfac, nuxfac and deflknob combine the include_* switch with the scale_* factor of the same terms,
   ! and fieldpart is .true. with field_part_model = 'hirshman-sigmar'.
   !****************************************************************************
   subroutine read_namelist_collisions_landau(testpart, fieldpart, lmax, jmax, &
      interspec, intraspec, iiknob, ieknob, eeknob, eiknob, eiediffknob, eideflknob, deflknob, eimassr_approx, &
      spitzer_problem, density_conservation, density_conservation_tp, &
      exact_conservation, exact_conservation_algorithm, vpa_operator, mu_operator, &
      cfac, nuxfac, i1fac, i2fac, no_j1l1, no_j1l2, no_j0l2, explicit_algorithm)

      use mp, only: proc0, mp_abort

      implicit none

      ! Variables that are read from the input file, under their internal (old) names
      logical, intent (out) :: fieldpart, testpart
      integer, intent (out) :: jmax, lmax
      logical, intent (out) :: interspec, intraspec
      logical, intent (out) :: eimassr_approx, spitzer_problem
      logical, intent (out) :: density_conservation, density_conservation_tp
      logical, intent (out) :: exact_conservation
      character(len=30), intent (out) :: exact_conservation_algorithm
      logical, intent (out) :: vpa_operator, mu_operator
      logical, intent (out) :: no_j1l1, no_j1l2, no_j0l2
      real, intent (out) :: iiknob, ieknob, eeknob, eiknob, eiediffknob, eideflknob, deflknob
      real, intent (out) :: cfac, nuxfac, i1fac, i2fac
      logical, intent (out) :: explicit_algorithm

      ! Options of <collisions_landau>
      character(len=30) :: field_part_model
      logical :: include_flr_terms
      logical :: include_like_species_collisions, include_unlike_species_collisions
      real :: scale_nu_ii, scale_nu_ie, scale_nu_ee, scale_nu_ei, scale_flr_terms

      ! Options of <collisions_landau_developers>
      logical :: include_mixed_derivative_terms
      ! exact_conservation of <collisions_landau_developers> (the old exact_conservation has the same name)
      logical :: exact_conservation_developers
      logical :: collisions_implicit
      ! The developer option before Dec 2026 that chose the explicit algorithm, now collisions_implicit = .false.
      logical :: use_explicit_algorithm
      logical :: include_test_particle_part
      integer :: field_particle_lmax, field_particle_jmax
      logical :: include_pitch_angle_scattering
      real :: spitzer_scale_pitch_angle_scattering_ei, spitzer_scale_energy_diffusion_ei
      logical :: include_vpa_derivatives, include_mu_derivatives
      logical :: include_j1_l1_term, include_j1_l2_term, include_j0_l2_term
      logical :: mass_ratio_approximation_ei
      logical :: conservative_test_particle_density, exact_field_particle_density
      logical :: field_particle_density_from_test_particle
      ! spitzer_problem of <collisions_landau_developers> (the old spitzer_problem has the same name)
      logical :: spitzer_problem_developers
      real :: spitzer_scale_epar, spitzer_scale_grad_t
      real :: scale_mixed_derivative_terms

      ! Removed or renamed options that are still accepted in <collisions_fokker_planck>
      integer :: nvel_local
      logical :: advfield_coll, exact_conservation_tp
      ! The retired exact_field_particle_density, and its name before Nov 2026
      logical :: density_conservation_field
      ! The name of the field-particle switch from Nov 2026 until field_part_model replaced it
      logical :: include_field_particle_part

      ! The default of the field-particle part: on with the implicit algorithm (the only one that has it)
      logical :: default_field_particle_part
      ! Names of the developer options that were changed, for the warning
      character(len=1000) :: changed

      !-------------------------------------------------------------------------

      if (.not. proc0) return
      call set_default_parameters_collisions_landau_developers
      call read_input_file_collisions_landau_developers
      explicit_algorithm = .not. collisions_implicit
      default_field_particle_part = .not. explicit_algorithm
      call set_default_parameters_collisions_landau
      call read_input_file_collisions_landau
      call combine_old_and_new_options
      call check_inputs_collisions_landau
      call write_parameters_to_input_file

   contains

      !------------------------ Default input parameters -----------------------
      subroutine set_default_parameters_collisions_landau

         implicit none

         ! The model of the field-particle part: 'hirshman-sigmar' (the expansion of Hirshman and Sigmar) or
         ! 'none' (the test-particle operator alone). The field-particle part restores the conservation of
         ! momentum and energy that the test-particle part alone violates; without it, zonal flows decay too
         ! fast (about 3 times faster at nu_ii = 0.01). The explicit algorithm only has 'none'.
         if (default_field_particle_part) then
            field_part_model = 'hirshman-sigmar'
         else
            field_part_model = 'none'
         end if
         ! The finite-Larmor-radius terms: the classical diffusion of the test-particle part and the J_1 terms of
         ! the field-particle part; without them (.false.) the operator is the drift-kinetic one
         include_flr_terms = .true.
         ! Collisions between particles of the same species, and between different species
         include_like_species_collisions = .true.
         include_unlike_species_collisions = .true.
         ! Factors on the ion-ion, ion-electron, electron-electron and electron-ion collision frequencies
         scale_nu_ii = 1.
         scale_nu_ie = 1.
         scale_nu_ee = 1.
         scale_nu_ei = 1.
         ! Factor on the finite-Larmor-radius terms (when they are included)
         scale_flr_terms = 1.

         ! The old names, set to the values that mean "not set" (the defaults of the new options)
         exact_conservation = .false.
         include_field_particle_part = default_field_particle_part
         fieldpart = default_field_particle_part
         testpart = .true.
         lmax = 1
         jmax = 1
         nvel_local = -1
         interspec = .true.
         intraspec = .true.
         iiknob = 1.
         ieknob = 1.
         eeknob = 1.
         eiknob = 1.
         eiediffknob = 1.
         eideflknob = 1.
         deflknob = 1.
         eimassr_approx = .false.
         advfield_coll = .true.
         spitzer_problem = .false.
         density_conservation = .false.
         density_conservation_field = .false.
         density_conservation_tp = .false.
         exact_conservation_tp = .false.
         vpa_operator = .true.
         mu_operator = .true.
         cfac = 1.
         nuxfac = 1.
         i1fac = 1.
         i2fac = 0.
         no_j1l1 = .false.
         no_j1l2 = .false.
         no_j0l2 = .false.

      end subroutine set_default_parameters_collisions_landau

      subroutine set_default_parameters_collisions_landau_developers

         implicit none

         ! The mixed-derivative (nu_x) terms of the test-particle part; exact_conservation needs them switched off
         include_mixed_derivative_terms = .true.
         ! Conserve momentum and energy to machine precision (needs include_mixed_derivative_terms = .false. and
         ! conservative_wgts_vpa = .true.); the algorithm is chosen from the mu grid, see collisions_fokkerplanck
         ! (eqs. 89 and 93 of [2024 - Von Boetticher] on the equally spaced mu grid, eqs. 86 and 90 otherwise)
         exact_conservation_developers = .false.
         ! The implicit algorithm; .false. uses the explicit algorithm, which has only the test-particle part and
         ! only like-species collisions, and is kept to compare parts of the operator with the implicit algorithm
         collisions_implicit = .true.
         use_explicit_algorithm = .false.
         ! The test-particle part; .false. leaves only the field-particle part, to test it alone
         include_test_particle_part = .true.
         ! The maximum l (Legendre) and j (Laguerre) of the expansion of the field-particle part
         field_particle_lmax = 1
         field_particle_jmax = 1
         ! Pitch-angle scattering (nu_D) of the test-particle part
         include_pitch_angle_scattering = .true.
         ! Factors on the electron-ion pitch-angle scattering and energy diffusion
         spitzer_scale_pitch_angle_scattering_ei = 1.
         spitzer_scale_energy_diffusion_ei = 1.
         ! The vpa and mu derivatives of the test-particle part
         include_vpa_derivatives = .true.
         include_mu_derivatives = .true.
         ! The (j, l) = (1, 1), (1, 2) and (0, 2) terms of the field-particle part; (1, 1) is needed with the
         ! finite-Larmor-radius terms to agree with GS2 and CGYRO
         include_j1_l1_term = .true.
         include_j1_l2_term = .true.
         include_j0_l2_term = .true.
         ! The mass-ratio approximation of the electron-ion pitch-angle scattering (beta)
         mass_ratio_approximation_ei = .false.
         ! Discretise the test-particle part so that it conserves density to machine precision (eqs. 55-56 and
         ! 60; needs the equally spaced mu grid and conservative_wgts_vpa); exact_conservation switches it on
         conservative_test_particle_density = .false.
         ! Retired: stella always removes the density moment of the l = 0 terms of the field-particle part (eq. 85)
         exact_field_particle_density = .false.
         ! Add the term F*_0 psi to the field-particle part, computed with the test-particle matrix, that conserves
         ! density, also on the Gauss-Laguerre mu grid (eqs. 83-84)
         field_particle_density_from_test_particle = .false.
         ! Solve the Spitzer problem, a test of the operator, with factors on E_par and grad T
         spitzer_problem_developers = .false.
         spitzer_scale_epar = 1.
         spitzer_scale_grad_t = 0.
         ! Factor on the mixed-derivative terms (when they are included)
         scale_mixed_derivative_terms = 1.
         ! The algorithm of exact_conservation: 'automatic' chooses from the mu grid, 'block_products' is the one
         ! of the equally spaced grid, 'test_particle_matrix' the one of the Gauss-Laguerre grid (which also
         ! works on the equally spaced grid, to compare the two)
         exact_conservation_algorithm = 'automatic'

      end subroutine set_default_parameters_collisions_landau_developers

      !---------------------------- Read input file ----------------------------
      subroutine read_input_file_collisions_landau

         use file_utils, only: input_unit_exist, input_option_is_set

         implicit none

         logical :: old_namelist_exists

         ! Variables in the <collisions_landau> namelist
         namelist /collisions_landau/ field_part_model, include_flr_terms, &
            include_like_species_collisions, include_unlike_species_collisions, &
            scale_nu_ii, scale_nu_ie, scale_nu_ee, scale_nu_ei, scale_flr_terms

         ! Variables in the old <collisions_fokker_planck> namelist: the options of Nov 2026, and the old names
         namelist /collisions_fokker_planck/ include_field_particle_part, include_flr_terms, &
            include_like_species_collisions, include_unlike_species_collisions, &
            scale_nu_ii, scale_nu_ie, scale_nu_ee, scale_nu_ei, scale_flr_terms, &
            exact_conservation, testpart, fieldpart, lmax, jmax, nvel_local, &
            interspec, intraspec, iiknob, ieknob, eeknob, eiknob, eiediffknob, eideflknob, &
            deflknob, eimassr_approx, advfield_coll, spitzer_problem, density_conservation, &
            density_conservation_field, density_conservation_tp, exact_conservation_tp, &
            vpa_operator, mu_operator, cfac, nuxfac, i1fac, i2fac, no_j1l1, no_j1l2, no_j0l2

         !----------------------------------------------------------------------

         ! Overwrite the default input parameters by those specified in the input file
         in_file = input_unit_exist('collisions_fokker_planck', old_namelist_exists)
         if (old_namelist_exists) then
            read (unit=in_file, nml=collisions_fokker_planck)
            call note_renamed_namelist('collisions_fokker_planck', 'collisions_landau')
         end if
         in_file = input_unit_exist('collisions_landau', dexist)
         if (dexist) then
            if (old_namelist_exists) call stop_renamed_namelist_set_twice('collisions_fokker_planck', 'collisions_landau')
            read (unit=in_file, nml=collisions_landau)
         end if

         ! The field-particle part was off by default before Nov 2026, so an old input file that did not set
         ! fieldpart now runs with it
         if ((old_collision_model_name .or. old_namelist_exists) .and. .not. dexist .and. default_field_particle_part &
             .and. .not. input_option_is_set('collisions_fokker_planck', 'fieldpart') &
             .and. .not. input_option_is_set('collisions_fokker_planck', 'include_field_particle_part')) then
            write (*, '(A)') "Warning: the field-particle part of the Landau operator is on by default since Nov 2026 "// &
               "(field_part_model = 'hirshman-sigmar'), and was off before unless fieldpart = .true. was set: to run an "// &
               "older input file that did not set fieldpart = .true. as before, set field_part_model = 'none' in "// &
               "&collisions_landau."
         end if

      end subroutine read_input_file_collisions_landau

      subroutine read_input_file_collisions_landau_developers

         use file_utils, only: input_unit_exist, input_option_is_set

         implicit none

         ! This spitzer_problem and exact_conservation are those of the developer namelist; the host's
         ! spitzer_problem and exact_conservation are the old ones of <collisions_fokker_planck>
         logical :: spitzer_problem, exact_conservation
         logical :: old_namelist_exists, collisions_implicit_set
         character(len=40) :: namelist_name

         namelist /collisions_landau_developers/ include_mixed_derivative_terms, exact_conservation, &
            collisions_implicit, use_explicit_algorithm, include_test_particle_part, field_particle_lmax, field_particle_jmax, &
            include_pitch_angle_scattering, spitzer_scale_pitch_angle_scattering_ei, spitzer_scale_energy_diffusion_ei, &
            include_vpa_derivatives, include_mu_derivatives, include_j1_l1_term, include_j1_l2_term, &
            include_j0_l2_term, mass_ratio_approximation_ei, conservative_test_particle_density, &
            exact_field_particle_density, field_particle_density_from_test_particle, spitzer_problem, &
            spitzer_scale_epar, spitzer_scale_grad_t, scale_mixed_derivative_terms, &
            exact_conservation_algorithm

         ! The name of <collisions_landau_developers> before it was renamed in Nov 2026
         namelist /collisions_fokker_planck_developers/ include_mixed_derivative_terms, exact_conservation, &
            collisions_implicit, use_explicit_algorithm, include_test_particle_part, field_particle_lmax, field_particle_jmax, &
            include_pitch_angle_scattering, spitzer_scale_pitch_angle_scattering_ei, spitzer_scale_energy_diffusion_ei, &
            include_vpa_derivatives, include_mu_derivatives, include_j1_l1_term, include_j1_l2_term, &
            include_j0_l2_term, mass_ratio_approximation_ei, conservative_test_particle_density, &
            exact_field_particle_density, field_particle_density_from_test_particle, spitzer_problem, &
            spitzer_scale_epar, spitzer_scale_grad_t, scale_mixed_derivative_terms, &
            exact_conservation_algorithm

         !----------------------------------------------------------------------

         spitzer_problem = spitzer_problem_developers
         exact_conservation = exact_conservation_developers
         in_file = input_unit_exist('collisions_fokker_planck_developers', old_namelist_exists)
         if (old_namelist_exists) then
            read (unit=in_file, nml=collisions_fokker_planck_developers)
            call note_renamed_namelist('collisions_fokker_planck_developers', 'collisions_landau_developers')
         end if
         in_file = input_unit_exist('collisions_landau_developers', dexist)
         if (dexist) then
            if (old_namelist_exists) call stop_renamed_namelist_set_twice('collisions_fokker_planck_developers', &
               'collisions_landau_developers')
            read (unit=in_file, nml=collisions_landau_developers)
         end if
         spitzer_problem_developers = spitzer_problem
         exact_conservation_developers = exact_conservation

         namelist_name = 'collisions_landau_developers'
         if (old_namelist_exists) namelist_name = 'collisions_fokker_planck_developers'
         collisions_implicit_set = input_option_is_set(trim(namelist_name), 'collisions_implicit')

         ! use_explicit_algorithm = .true. in the developer namelist chose the explicit algorithm before Dec 2026
         if (input_option_is_set(trim(namelist_name), 'use_explicit_algorithm')) then
            if (collisions_implicit_set) call mp_abort('Both the old option use_explicit_algorithm and its '// &
               'replacement collisions_implicit are set in &'//trim(namelist_name)//': use only collisions_implicit. '// &
               'Aborting.')
            write (*, '(A)') 'Note: use_explicit_algorithm in &'//trim(namelist_name)//' has been replaced by '// &
               'collisions_implicit (use_explicit_algorithm = .true. is collisions_implicit = .false.); please use '// &
               'collisions_implicit.'
            collisions_implicit = .not. use_explicit_algorithm
            collisions_implicit_set = .true.
         end if

         ! The explicit algorithm is a developer option, so collisions_implicit = .false. in its old place in
         ! <dissipation_and_collisions_options> stops stella, as it did before Dec 2026, unless the developer namelist
         ! also asks for it
         if (collisions_implicit_old_set .and. .not. collisions_implicit_old .and. .not. collisions_implicit_set) then
            call mp_abort('The explicit algorithm of the Landau operator (collisions_implicit = .false. in '// &
               '&dissipation_and_collisions_options) is a developer option: it has only the test-particle part and '// &
               'only like-species collisions. Use the implicit algorithm, or set collisions_implicit = .false. in '// &
               '&collisions_landau_developers. Aborting.')
         end if
         call combine_moved_collisions_implicit(collisions_implicit, collisions_implicit_set, 'collisions_landau_developers')

      end subroutine read_input_file_collisions_landau_developers

      !--------------------- Combine the old and new names ---------------------
      ! On return, the internal (old) names hold the values to use
      subroutine combine_old_and_new_options

         implicit none

         character(len=*), parameter :: old = 'collisions_fokker_planck'
         character(len=*), parameter :: user = 'collisions_landau'
         character(len=*), parameter :: developers = 'collisions_landau_developers'
         character(len=30) :: old_name
         character(len=50) :: new_name

         !----------------------------------------------------------------------

         ! Options of <collisions_landau>
         call combine_logical('intraspec', intraspec, old, 'include_like_species_collisions', &
            include_like_species_collisions, user)
         call combine_logical('interspec', interspec, old, 'include_unlike_species_collisions', &
            include_unlike_species_collisions, user)
         call combine_real('iiknob', iiknob, old, 'scale_nu_ii', scale_nu_ii, user)
         call combine_real('ieknob', ieknob, old, 'scale_nu_ie', scale_nu_ie, user)
         call combine_real('eeknob', eeknob, old, 'scale_nu_ee', scale_nu_ee, user)
         call combine_real('eiknob', eiknob, old, 'scale_nu_ei', scale_nu_ei, user)

         ! fieldpart (before Nov 2026), and then include_field_particle_part, became field_part_model
         call normalise_text_option(field_part_model)
         if (.not. any(field_part_model == [character(len=30) :: 'hirshman-sigmar', 'none'])) then
            call mp_abort('field_part_model in &collisions_landau must be "hirshman-sigmar" or "none". Aborting.')
         end if
         if (is_set('include_field_particle_part', old)) then
            if (is_set('fieldpart', old)) call stop_both_set('fieldpart', old, &
               'include_field_particle_part', old)
            fieldpart = include_field_particle_part
            old_name = 'include_field_particle_part'
         else
            old_name = 'fieldpart'
         end if
         if (fieldpart) then
            new_name = "field_part_model = 'hirshman-sigmar'"
         else
            new_name = "field_part_model = 'none'"
         end if
         call combine_logical(trim(old_name), fieldpart, old, trim(new_name), field_part_model == 'hirshman-sigmar', &
            user)

         call combine_switch_and_scale('cfac', cfac, old, 'include_flr_terms', include_flr_terms, user, &
            'scale_flr_terms', scale_flr_terms, user)

         ! Options of <collisions_landau_developers>
         call combine_switch_and_scale('nuxfac', nuxfac, old, 'include_mixed_derivative_terms', &
            include_mixed_derivative_terms, developers, 'scale_mixed_derivative_terms', &
            scale_mixed_derivative_terms, developers)
         ! exact_conservation keeps its name, but moves to the developer namelist
         call combine_logical('exact_conservation', exact_conservation, old, 'exact_conservation', &
            exact_conservation_developers, developers)
         if (is_set('exact_conservation_tp', old)) then
            if (is_set('exact_conservation', old) .or. is_set('exact_conservation', developers)) &
               call stop_both_set('exact_conservation_tp', old, 'exact_conservation', developers)
            call note_deprecated('exact_conservation_tp', old, 'exact_conservation (stella chooses the algorithm '// &
               'from the mu grid)', developers)
            exact_conservation = exact_conservation_tp
         end if
         call combine_logical('testpart', testpart, old, 'include_test_particle_part', include_test_particle_part, &
            developers)
         call combine_integer('lmax', lmax, old, 'field_particle_lmax', field_particle_lmax, developers)
         call combine_integer('jmax', jmax, old, 'field_particle_jmax', field_particle_jmax, developers)
         call combine_real('eideflknob', eideflknob, old, 'spitzer_scale_pitch_angle_scattering_ei', &
            spitzer_scale_pitch_angle_scattering_ei, developers)
         call combine_real('eiediffknob', eiediffknob, old, 'spitzer_scale_energy_diffusion_ei', &
            spitzer_scale_energy_diffusion_ei, developers)
         ! deflknob is a factor on nu_D that is only meaningful as 0 or 1
         if (is_set('deflknob', old)) then
            if (is_set('include_pitch_angle_scattering', developers)) call stop_both_set('deflknob', old, &
               'include_pitch_angle_scattering', developers)
            if (deflknob /= 0. .and. deflknob /= 1.) call mp_abort('deflknob must be 0 or 1 in '// &
               '&collisions_fokker_planck. Aborting.')
            if (deflknob == 0.) then
               call note_deprecated('deflknob = 0', old, 'include_pitch_angle_scattering = .false.', developers)
            else
               call note_deprecated('deflknob = 1', old, 'include_pitch_angle_scattering = .true.', developers)
            end if
         else if (.not. include_pitch_angle_scattering) then
            deflknob = 0.
         end if
         call combine_logical('vpa_operator', vpa_operator, old, 'include_vpa_derivatives', include_vpa_derivatives, &
            developers)
         call combine_logical('mu_operator', mu_operator, old, 'include_mu_derivatives', include_mu_derivatives, &
            developers)
         ! no_j1l1, no_j1l2 and no_j0l2 switch the terms off, the new options switch them on
         call combine_logical('no_j1l1', no_j1l1, old, 'include_j1_l1_term (the opposite of no_j1l1)', &
            .not. include_j1_l1_term, developers)
         call combine_logical('no_j1l2', no_j1l2, old, 'include_j1_l2_term (the opposite of no_j1l2)', &
            .not. include_j1_l2_term, developers)
         call combine_logical('no_j0l2', no_j0l2, old, 'include_j0_l2_term (the opposite of no_j0l2)', &
            .not. include_j0_l2_term, developers)
         call combine_logical('eimassr_approx', eimassr_approx, old, 'mass_ratio_approximation_ei', &
            mass_ratio_approximation_ei, developers)
         call combine_logical('density_conservation', density_conservation, old, 'conservative_test_particle_density', &
            conservative_test_particle_density, developers)
         call combine_logical('density_conservation_tp', density_conservation_tp, old, &
            'field_particle_density_from_test_particle', field_particle_density_from_test_particle, developers)
         ! spitzer_problem keeps its name, but moves to the developer namelist
         call combine_logical('spitzer_problem', spitzer_problem, old, 'spitzer_problem', spitzer_problem_developers, &
            developers)
         call combine_real('i1fac', i1fac, old, 'spitzer_scale_epar', spitzer_scale_epar, developers)
         call combine_real('i2fac', i2fac, old, 'spitzer_scale_grad_t', spitzer_scale_grad_t, developers)

         ! Removed options; nvel_local = 512, its old default, is in every input file written with the defaults
         if (density_conservation_field .or. exact_field_particle_density) then
            write (*, '(A)') 'Note: exact_field_particle_density (density_conservation_field before Nov 2026) is no '// &
               'longer used and is ignored: stella always removes the density moment of the energy-exchange (l = 0) '// &
               'terms of the field-particle part, with F*_0 of eq. 84 of von Boetticher et al. (2024); remove it from '// &
               'the input file.'
         end if
         if (nvel_local /= -1 .and. nvel_local /= 512) then
            write (*, '(A)') 'Note: nvel_local in &collisions_fokker_planck is no longer used and is ignored '// &
               '(it set up a speed grid that was never used); remove it from the input file.'
         end if
         if (.not. advfield_coll) then
            call mp_abort('advfield_coll = .false. (the field-particle part without the electrostatic potential '// &
               'terms) has been removed from the Landau operator. Aborting.')
         end if

      end subroutine combine_old_and_new_options

      !------------------------------ Check inputs -----------------------------
      subroutine check_inputs_collisions_landau

         implicit none

         character(len=20) :: value

         !----------------------------------------------------------------------

         ! Accept the algorithm in any case and with '-' instead of '_', e.g. 'Block-Products'
         call normalise_text_option(exact_conservation_algorithm, separator='_')
         if (.not. any(exact_conservation_algorithm == [character(len=30) :: 'automatic', 'block_products', &
            'test_particle_matrix'])) then
            call mp_abort('exact_conservation_algorithm in &collisions_landau_developers must be "automatic", '// &
               '"block_products" or "test_particle_matrix". Aborting.')
         end if

         if (exact_conservation_algorithm /= 'automatic' .and. .not. exact_conservation) then
            write (*, '(A)') 'Warning: exact_conservation_algorithm in &collisions_landau_developers is '// &
               'ignored, since it is only used with exact_conservation = .true.'
         end if

         if (explicit_algorithm) then
            write (*, '(A)') 'Warning: the explicit algorithm of the Landau operator has only the test-particle part and '// &
               'only like-species collisions, so it does not conserve momentum and energy.'
         end if

         ! The field-particle part switched off with the implicit algorithm
         if (.not. explicit_algorithm .and. .not. fieldpart) then
            write (*, '(A)') 'Warning: the field-particle part of the Landau operator is switched off '// &
               "(field_part_model = 'none'), so the collisions do not conserve momentum and energy; "// &
               'zonal flows then decay too fast (about 3 times faster at nu_ii = 0.01).'
         end if
         if (cfac == 0.) then
            write (*, '(A)') 'Warning: the finite-Larmor-radius terms of the Landau operator are switched off '// &
               '(include_flr_terms = .false.): this is the drift-kinetic operator.'
         end if

         ! List the developer options that differ from their defaults
         changed = ''
         if (nuxfac == 0.) call add_changed('include_mixed_derivative_terms', .false.)
         if (exact_conservation) call add_changed('exact_conservation', .true.)
         if (explicit_algorithm) call add_changed('collisions_implicit', .false.)
         if (.not. testpart) call add_changed('include_test_particle_part', .false.)
         if (lmax /= 1) call add_changed_integer('field_particle_lmax', lmax)
         if (jmax /= 1) call add_changed_integer('field_particle_jmax', jmax)
         if (deflknob /= 1.) call add_changed('include_pitch_angle_scattering', .false.)
         if (eideflknob /= 1.) call add_changed_real('spitzer_scale_pitch_angle_scattering_ei', eideflknob)
         if (eiediffknob /= 1.) call add_changed_real('spitzer_scale_energy_diffusion_ei', eiediffknob)
         if (.not. vpa_operator) call add_changed('include_vpa_derivatives', .false.)
         if (.not. mu_operator) call add_changed('include_mu_derivatives', .false.)
         if (no_j1l1) call add_changed('include_j1_l1_term', .false.)
         if (no_j1l2) call add_changed('include_j1_l2_term', .false.)
         if (no_j0l2) call add_changed('include_j0_l2_term', .false.)
         if (eimassr_approx) call add_changed('mass_ratio_approximation_ei', .true.)
         if (density_conservation) call add_changed('conservative_test_particle_density', .true.)
         if (density_conservation_tp) call add_changed('field_particle_density_from_test_particle', .true.)
         if (spitzer_problem) call add_changed('spitzer_problem', .true.)
         if (i1fac /= 1.) call add_changed_real('spitzer_scale_epar', i1fac)
         if (i2fac /= 0.) call add_changed_real('spitzer_scale_grad_t', i2fac)
         if (nuxfac /= 0. .and. nuxfac /= 1.) call add_changed_real('scale_mixed_derivative_terms', nuxfac)
         if (exact_conservation_algorithm /= 'automatic') then
            value = '"'//trim(exact_conservation_algorithm)//'"'
            changed = trim(changed)//' exact_conservation_algorithm = '//trim(value)//','
         end if
         if (len_trim(changed) > 0) then
            write (*, '(A)') 'Warning: developer options of the Landau operator changed:'// &
               changed(1:len_trim(changed) - 1)//'. These change the operator and are meant for tests.'
         end if

      end subroutine check_inputs_collisions_landau

      !------------------------- Write input parameters ------------------------
      subroutine write_parameters_to_input_file

         use file_units, only: unit => unit_input_file_with_defaults

         implicit none

         !-------------------------------------------------------------------------

         write (unit, '(A)') '&collisions_landau'
         if (fieldpart) then
            write (unit, '(A)') "  field_part_model = 'hirshman-sigmar'"
         else
            write (unit, '(A)') "  field_part_model = 'none'"
         end if
         write (unit, '(A, L1)') '  include_flr_terms = ', cfac /= 0.
         write (unit, '(A, L1)') '  include_like_species_collisions = ', intraspec
         write (unit, '(A, L1)') '  include_unlike_species_collisions = ', interspec
         write (unit, '(A, ES12.4)') '  scale_nu_ii = ', iiknob
         write (unit, '(A, ES12.4)') '  scale_nu_ie = ', ieknob
         write (unit, '(A, ES12.4)') '  scale_nu_ee = ', eeknob
         write (unit, '(A, ES12.4)') '  scale_nu_ei = ', eiknob
         write (unit, '(A, ES12.4)') '  scale_flr_terms = ', merge(cfac, 1., cfac /= 0.)
         write (unit, '(A)') '/'
         write (unit, '(A)') ''
         write (unit, '(A)') '&collisions_landau_developers'
         write (unit, '(A, L1)') '  include_mixed_derivative_terms = ', nuxfac /= 0.
         write (unit, '(A, L1)') '  exact_conservation = ', exact_conservation
         write (unit, '(A, L1)') '  collisions_implicit = ', .not. explicit_algorithm
         write (unit, '(A, L1)') '  include_test_particle_part = ', testpart
         write (unit, '(A, I0)') '  field_particle_lmax = ', lmax
         write (unit, '(A, I0)') '  field_particle_jmax = ', jmax
         write (unit, '(A, L1)') '  include_pitch_angle_scattering = ', deflknob /= 0.
         write (unit, '(A, ES12.4)') '  spitzer_scale_pitch_angle_scattering_ei = ', eideflknob
         write (unit, '(A, ES12.4)') '  spitzer_scale_energy_diffusion_ei = ', eiediffknob
         write (unit, '(A, L1)') '  include_vpa_derivatives = ', vpa_operator
         write (unit, '(A, L1)') '  include_mu_derivatives = ', mu_operator
         write (unit, '(A, L1)') '  include_j1_l1_term = ', .not. no_j1l1
         write (unit, '(A, L1)') '  include_j1_l2_term = ', .not. no_j1l2
         write (unit, '(A, L1)') '  include_j0_l2_term = ', .not. no_j0l2
         write (unit, '(A, L1)') '  mass_ratio_approximation_ei = ', eimassr_approx
         write (unit, '(A, L1)') '  conservative_test_particle_density = ', density_conservation
         write (unit, '(A, L1)') '  field_particle_density_from_test_particle = ', density_conservation_tp
         write (unit, '(A, L1)') '  spitzer_problem = ', spitzer_problem
         write (unit, '(A, ES12.4)') '  spitzer_scale_epar = ', i1fac
         write (unit, '(A, ES12.4)') '  spitzer_scale_grad_t = ', i2fac
         write (unit, '(A, ES12.4)') '  scale_mixed_derivative_terms = ', merge(nuxfac, 1., nuxfac /= 0.)
         write (unit, '(A)') "  exact_conservation_algorithm = '"//trim(exact_conservation_algorithm)//"'"
         write (unit, '(A)') '/'
         write (unit, '(A)') ''

      end subroutine write_parameters_to_input_file

      !------------------------------- Helpers ---------------------------------
      ! Whether the option, the first word of name, is set in the namelist nml (or in the name of nml before
      ! Nov 2026), also when it is set to its default
      logical function is_set(name, nml)

         use file_utils, only: input_option_is_set

         implicit none

         character(len=*), intent(in) :: name, nml
         character(len=len(name)) :: option

         option = name(1:scan(name//' ', ' ') - 1)
         is_set = input_option_is_set(nml, trim(option))
         if (nml == 'collisions_landau') is_set = is_set .or. input_option_is_set('collisions_fokker_planck', trim(option))
         if (nml == 'collisions_landau_developers') is_set = is_set .or. &
            input_option_is_set('collisions_fokker_planck_developers', trim(option))

      end function is_set

      ! Each combine_* routine takes the value of an old name (in old_value) and of its new name, and returns in
      ! old_value the value to use: the new one, or the old one (with a note) if only the old name was set
      subroutine combine_logical(old_name, old_value, old_namelist, new_name, new_value, new_namelist)

         implicit none

         character(len=*), intent(in) :: old_name, old_namelist, new_name, new_namelist
         logical, intent(in out) :: old_value
         logical, intent(in) :: new_value

         if (is_set(old_name, old_namelist)) then
            if (is_set(new_name, new_namelist)) call stop_both_set(old_name, old_namelist, new_name, new_namelist)
            call note_deprecated(old_name, old_namelist, new_name, new_namelist)
         else
            old_value = new_value
         end if

      end subroutine combine_logical

      subroutine combine_real(old_name, old_value, old_namelist, new_name, new_value, new_namelist)

         implicit none

         character(len=*), intent(in) :: old_name, old_namelist, new_name, new_namelist
         real, intent(in out) :: old_value
         real, intent(in) :: new_value

         if (is_set(old_name, old_namelist)) then
            if (is_set(new_name, new_namelist)) call stop_both_set(old_name, old_namelist, new_name, new_namelist)
            call note_deprecated(old_name, old_namelist, new_name, new_namelist)
         else
            old_value = new_value
         end if

      end subroutine combine_real

      subroutine combine_integer(old_name, old_value, old_namelist, new_name, new_value, new_namelist)

         implicit none

         character(len=*), intent(in) :: old_name, old_namelist, new_name, new_namelist
         integer, intent(in out) :: old_value
         integer, intent(in) :: new_value

         if (is_set(old_name, old_namelist)) then
            if (is_set(new_name, new_namelist)) call stop_both_set(old_name, old_namelist, new_name, new_namelist)
            call note_deprecated(old_name, old_namelist, new_name, new_namelist)
         else
            old_value = new_value
         end if

      end subroutine combine_integer

      ! The old factors cfac and nuxfac (default 1) of old_namelist became a switch (0 or 1) and a scale factor (any
      ! other value), in the namelists switch_namelist and scale_namelist; factor returns the combination
      subroutine combine_switch_and_scale(old_name, factor, old_namelist, switch_name, switch, switch_namelist, &
         scale_name, scale, scale_namelist)

         implicit none

         character(len=*), intent(in) :: old_name, old_namelist, switch_name, scale_name, switch_namelist, scale_namelist
         real, intent(in out) :: factor
         logical, intent(in) :: switch
         real, intent(in) :: scale

         if (is_set(old_name, old_namelist)) then
            if (is_set(switch_name, switch_namelist) .or. is_set(scale_name, scale_namelist)) &
               call stop_both_set(old_name, old_namelist, &
               switch_name//' or '//scale_name, switch_namelist)
            if (factor == 0.) then
               call note_deprecated(old_name//' = 0', old_namelist, switch_name//' = .false.', switch_namelist)
            else
               call note_deprecated(old_name, old_namelist, scale_name, scale_namelist)
            end if
         else if (switch) then
            factor = scale
         else
            if (is_set(scale_name, scale_namelist)) write (*, '(A)') 'Warning: '//scale_name//' in &'// &
               scale_namelist//' is ignored, since '//switch_name//' = .false.'
            factor = 0.
         end if

      end subroutine combine_switch_and_scale

      subroutine note_deprecated(old_name, old_namelist, new_name, new_namelist)

         implicit none

         character(len=*), intent(in) :: old_name, old_namelist, new_name, new_namelist

         write (*, '(A)') 'Note: '//old_name//' in &'//old_namelist//' is deprecated: use '//new_name// &
            ' in &'//new_namelist//' instead.'

      end subroutine note_deprecated

      ! Names the namelists, since exact_conservation and spitzer_problem keep their name in the new namelist
      subroutine stop_both_set(old_name, old_namelist, new_name, new_namelist)

         implicit none

         character(len=*), intent(in) :: old_name, old_namelist, new_name, new_namelist

         call mp_abort('Both the deprecated option '//old_name//' in &'//old_namelist//' and its new name '// &
            new_name//' in &'//new_namelist//' of the Landau operator are set in the input file: set only '// &
            new_name//' in &'//new_namelist//'. Aborting.')

      end subroutine stop_both_set

      subroutine add_changed(name, value)

         implicit none

         character(len=*), intent(in) :: name
         logical, intent(in) :: value

         if (value) then
            changed = trim(changed)//' '//name//' = .true.,'
         else
            changed = trim(changed)//' '//name//' = .false.,'
         end if

      end subroutine add_changed

      subroutine add_changed_real(name, value)

         implicit none

         character(len=*), intent(in) :: name
         real, intent(in) :: value
         character(len=20) :: text

         write (text, '(G0.4)') value
         changed = trim(changed)//' '//name//' = '//trim(adjustl(text))//','

      end subroutine add_changed_real

      subroutine add_changed_integer(name, value)

         implicit none

         character(len=*), intent(in) :: name
         integer, intent(in) :: value
         character(len=20) :: text

         write (text, '(I0)') value
         changed = trim(changed)//' '//name//' = '//trim(text)//','

      end subroutine add_changed_integer

   end subroutine read_namelist_collisions_landau

   !****************************************************************************
   !                              HYPER DISSIPATION                            !
   !****************************************************************************
   subroutine read_namelist_hyper_dissipation(D_hyper, D_zed, D_vpa, hyp_zed, &
      hyp_vpa, use_physical_ksqr, scale_to_outboard, hyp_perp)

      use mp, only: proc0, mp_abort
      use parameters_physics, only: initialised_parameters_physics
      
      implicit none

      ! Variables that are read from the input file
      logical, intent (out) :: use_physical_ksqr, scale_to_outboard
      real, intent (out) :: D_hyper, D_zed, D_vpa
      logical, intent (out) :: hyp_vpa, hyp_zed, hyp_perp

      ! The names since Nov 2026 of D_hyper, hyp_zed and hyp_vpa, and the switch of the perpendicular term
      real :: d_perp
      logical :: include_zed_hyper_dissipation, include_vpa_hyper_dissipation
      logical :: include_perpendicular_hyper_dissipation
         
      !-------------------------------------------------------------------------
      
      ! The <use_physical_ksqr> flag is turned off for full_flux_surface and radial_variation
      ! Therefore, we need to read the physics parameters first
      if (.not. initialised_parameters_physics) then
         call mp_abort('Initialise physics parameters before reading dissipation namelists. Aborting.')
      end if

      ! Set the default input parameters and read the input file
      if (.not. proc0) return
      call set_default_parameters_hyper_dissipation
      call read_input_file_hyper_dissipation
      call write_parameters_to_input_file
      
   contains
      
      !------------------------ Default input parameters -----------------------
      subroutine set_default_parameters_hyper_dissipation

         use parameters_physics, only: full_flux_surface, radial_variation

         implicit none

         use_physical_ksqr = .not. (full_flux_surface .or. radial_variation)  ! use kperp2, instead of akx^2 + aky^2
         scale_to_outboard = .false.                                          ! scales hyperdissipation to zed = 0
         D_hyper = 0.05
         D_zed = 0.05
         D_vpa = 0.05
         hyp_vpa = .false.
         hyp_zed = .false.

         ! The names since Nov 2026: the perpendicular term, dg/dt = -d_perp (k_perp/k_perp_max)^4 g, can be
         ! switched off, to use only the hyper-dissipation in z or vpa
         include_perpendicular_hyper_dissipation = .true.
         include_zed_hyper_dissipation = .false.
         include_vpa_hyper_dissipation = .false.
         d_perp = 0.05

      end subroutine set_default_parameters_hyper_dissipation

      !---------------------------- Read input file ----------------------------
      subroutine read_input_file_hyper_dissipation

         use file_utils, only: input_unit_exist, input_option_is_set

         implicit none

         ! Variables in the <hyper_dissipation> namelist: the names since Nov 2026, and the old names D_hyper,
         ! hyp_zed and hyp_vpa, which are still read, with a note (setting both the old and the new name stops stella)
         namelist /hyper_dissipation/ include_perpendicular_hyper_dissipation, include_zed_hyper_dissipation, &
            include_vpa_hyper_dissipation, d_perp, D_zed, D_vpa, use_physical_ksqr, scale_to_outboard, &
            D_hyper, hyp_zed, hyp_vpa
         
         !----------------------------------------------------------------------

         ! Overwrite the default input parameters by those specified in the input file
         in_file = input_unit_exist('hyper_dissipation', dexist)
         if (dexist) read (unit=in_file, nml=hyper_dissipation)

         ! Combine the old and the new names
         if (input_option_is_set('hyper_dissipation', 'd_hyper')) then
            if (input_option_is_set('hyper_dissipation', 'd_perp')) &
               call stop_renamed_option_set_twice('d_hyper', 'd_perp', 'hyper_dissipation')
            call note_renamed_option('d_hyper', 'd_perp', 'hyper_dissipation')
         else
            D_hyper = d_perp
         end if
         call combine_renamed_logical('hyp_zed', hyp_zed, 'include_zed_hyper_dissipation', &
            include_zed_hyper_dissipation, 'hyper_dissipation')
         call combine_renamed_logical('hyp_vpa', hyp_vpa, 'include_vpa_hyper_dissipation', &
            include_vpa_hyper_dissipation, 'hyper_dissipation')
         hyp_perp = include_perpendicular_hyper_dissipation

      end subroutine read_input_file_hyper_dissipation
      
      
      !------------------------- Write input parameters ------------------------
      subroutine write_parameters_to_input_file

         use file_units, only: unit => unit_input_file_with_defaults

         implicit none

         !-------------------------------------------------------------------------

         write (unit, '(A)') '&hyper_dissipation'
         write (unit, '(A, L1)') '  include_perpendicular_hyper_dissipation = ', hyp_perp
         write (unit, '(A, L1)') '  include_zed_hyper_dissipation = ', hyp_zed
         write (unit, '(A, L1)') '  include_vpa_hyper_dissipation = ', hyp_vpa
         write (unit, '(A, ES12.4)') '  d_perp = ', D_hyper
         write (unit, '(A, ES12.4)') '  d_zed = ', D_zed
         write (unit, '(A, ES12.4)') '  d_vpa = ', D_vpa
         write (unit, '(A, L1)') '  use_physical_ksqr = ', use_physical_ksqr
         write (unit, '(A, L1)') '  scale_to_outboard = ', scale_to_outboard
         write (unit, '(A)') '/'
         write (unit, '(A)') ''

      end subroutine write_parameters_to_input_file

   end subroutine read_namelist_hyper_dissipation

   !****************************************************************************
   !                       Options that were renamed                           !
   !****************************************************************************
   ! Whether an option is set is read from the text of the input file (Fortran namelists cannot tell an option
   ! that was left out from one set to its default); on return, old_value holds the value to use
   subroutine combine_renamed_logical(old_name, old_value, new_name, new_value, namelist_name)

      use file_utils, only: input_option_is_set

      implicit none

      character(len=*), intent(in) :: old_name, new_name, namelist_name
      logical, intent(in out) :: old_value
      logical, intent(in) :: new_value

      if (input_option_is_set(namelist_name, old_name)) then
         if (input_option_is_set(namelist_name, new_name)) call stop_renamed_option_set_twice(old_name, new_name, &
            namelist_name)
         call note_renamed_option(old_name, new_name, namelist_name)
      else
         old_value = new_value
      end if

   end subroutine combine_renamed_logical

   ! collisions_implicit moved from <dissipation_and_collisions_options> to the namelist of the collision model in
   ! Dec 2026: use the old value if only the old one is set, and stop if both are set to different values
   subroutine combine_moved_collisions_implicit(new_value, new_value_set, namelist_name)

      use mp, only: mp_abort

      implicit none

      logical, intent(in out) :: new_value
      logical, intent(in) :: new_value_set
      character(len=*), intent(in) :: namelist_name

      if (.not. collisions_implicit_old_set) return
      if (new_value_set .and. (new_value .neqv. collisions_implicit_old)) call mp_abort('collisions_implicit is set '// &
         'to different values in &dissipation_and_collisions_options and in &'//namelist_name//': set it only in &'// &
         namelist_name//'. Aborting.')
      write (*, '(A)') 'Note: collisions_implicit has moved from &dissipation_and_collisions_options to &'// &
         namelist_name//'; please set it there.'
      new_value = collisions_implicit_old

   end subroutine combine_moved_collisions_implicit

   subroutine note_renamed_option(old_name, new_name, namelist_name)

      implicit none

      character(len=*), intent(in) :: old_name, new_name, namelist_name

      write (*, '(A)') 'Note: '//old_name//' in &'//namelist_name//' has been renamed '//new_name// &
         '; please use the new name.'

   end subroutine note_renamed_option

   subroutine stop_renamed_option_set_twice(old_name, new_name, namelist_name)

      use mp, only: mp_abort

      implicit none

      character(len=*), intent(in) :: old_name, new_name, namelist_name

      call mp_abort('Both the old option '//old_name//' and its new name '//new_name//' are set in &'// &
         namelist_name//': use only '//new_name//'. Aborting.')

   end subroutine stop_renamed_option_set_twice

   subroutine note_renamed_namelist(old_name, new_name)

      implicit none

      character(len=*), intent(in) :: old_name, new_name

      write (*, '(A)') 'Note: the namelist &'//old_name//' has been renamed &'//new_name// &
         '; please use the new name.'

   end subroutine note_renamed_namelist

   subroutine stop_renamed_namelist_set_twice(old_name, new_name)

      use mp, only: mp_abort

      implicit none

      character(len=*), intent(in) :: old_name, new_name

      call mp_abort('Both the old namelist &'//old_name//' and its new name &'//new_name//' are in the '// &
         'input file: use only &'//new_name//'. Aborting.')

   end subroutine stop_renamed_namelist_set_twice

   !****************************************************************************
   !                              Text options                                 !
   !****************************************************************************
   ! Text options are accepted in any case and with '_' instead of '-', e.g. 'Fokker_Planck' for 'fokker-planck';
   ! the options whose words are separated by '_' (e.g. 'block_products') pass separator = '_', and are then
   ! accepted with '-' instead of '_'
   subroutine normalise_text_option(text, separator)

      implicit none

      character(len=*), intent(in out) :: text
      character(len=1), intent(in), optional :: separator
      character(len=1) :: sep, other
      integer :: i

      sep = '-'
      if (present(separator)) sep = separator
      other = merge('_', '-', sep == '-')
      do i = 1, len_trim(text)
         if (text(i:i) >= 'A' .and. text(i:i) <= 'Z') text(i:i) = achar(iachar(text(i:i)) + 32)
         if (text(i:i) == other) text(i:i) = sep
      end do

   end subroutine normalise_text_option

   !****************************************************************************
   !            DAMPING AT THE ENDS OF THE CHAINS (EXTENDED Z-GRID)            !
   !****************************************************************************
   subroutine read_namelist_end_damping(widthfrac, amplitude, amplitude_per_time_step, &
      damp_single_segment_modes, adaptive, adaptive_target_ratio, adaptive_time, &
      adaptive_averaging_time, adaptive_rate_scale, adaptive_rate_max)

      use mp, only: proc0

      implicit none

      ! Variables that are read from the input file
      real, intent(out) :: widthfrac, amplitude
      logical, intent(out) :: amplitude_per_time_step, damp_single_segment_modes, adaptive
      real, intent(out) :: adaptive_target_ratio, adaptive_time, adaptive_averaging_time
      real, intent(out) :: adaptive_rate_scale, adaptive_rate_max

      !-------------------------------------------------------------------------

      if (.not. proc0) return
      call set_default_parameters_end_damping
      call read_input_file_end_damping
      call write_parameters_to_input_file

   contains

      !------------------------ Default input parameters -----------------------
      subroutine set_default_parameters_end_damping

         implicit none

         ! Damp the outer 1/8 of the points of every chain at both ends, as GX (damp_ends_widthfrac)
         widthfrac = 0.125
         ! Fixed damping rate in v_th/a, or per time step (rate = amplitude/dt) as GX's damp_ends_amp
         amplitude = 0.1
         amplitude_per_time_step = .false.
         ! Also damp the ends (z = +-pi) of the modes whose chains are single 2pi segments (high ky), as GX
         damp_single_segment_modes = .true.
         ! Adapt the rate of every ky to the energy at the ends of its chains (see dissipation_end_damping.f90).
         ! The target 0.35 is just above the sensor of runs that are resolved in kx (0.30 in the CBC ITG case
         ! with shat = 0.2 at kx_max = 4 and 6), and below the 0.52 of the under-resolved run at kx_max = 2.06
         adaptive = .false.
         adaptive_target_ratio = 0.35
         adaptive_time = 20.0
         adaptive_averaging_time = 5.0
         adaptive_rate_scale = 1.0
         adaptive_rate_max = 10.0

      end subroutine set_default_parameters_end_damping

      !---------------------------- Read input file ----------------------------
      subroutine read_input_file_end_damping

         use file_utils, only: input_unit_exist

         implicit none

         namelist /end_damping/ widthfrac, amplitude, amplitude_per_time_step, &
            damp_single_segment_modes, adaptive, adaptive_target_ratio, adaptive_time, &
            adaptive_averaging_time, adaptive_rate_scale, adaptive_rate_max

         in_file = input_unit_exist('end_damping', dexist)
         if (dexist) read (unit=in_file, nml=end_damping)

      end subroutine read_input_file_end_damping

      !------------------------- Write input parameters ------------------------
      subroutine write_parameters_to_input_file

         use file_units, only: unit => unit_input_file_with_defaults

         implicit none

         write (unit, '(A)') '&end_damping'
         write (unit, '(A, ES12.4)') '  widthfrac = ', widthfrac
         write (unit, '(A, ES12.4)') '  amplitude = ', amplitude
         write (unit, '(A, L1)') '  amplitude_per_time_step = ', amplitude_per_time_step
         write (unit, '(A, L1)') '  damp_single_segment_modes = ', damp_single_segment_modes
         write (unit, '(A, L1)') '  adaptive = ', adaptive
         write (unit, '(A, ES12.4)') '  adaptive_target_ratio = ', adaptive_target_ratio
         write (unit, '(A, ES12.4)') '  adaptive_time = ', adaptive_time
         write (unit, '(A, ES12.4)') '  adaptive_averaging_time = ', adaptive_averaging_time
         write (unit, '(A, ES12.4)') '  adaptive_rate_scale = ', adaptive_rate_scale
         write (unit, '(A, ES12.4)') '  adaptive_rate_max = ', adaptive_rate_max
         write (unit, '(A)') '/'
         write (unit, '(A)') ''

      end subroutine write_parameters_to_input_file

   end subroutine read_namelist_end_damping

end module namelist_dissipation
