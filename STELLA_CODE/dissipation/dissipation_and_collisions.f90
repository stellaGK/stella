!###############################################################################
!                          DISSIPATION AND COLLISIONS                           
!###############################################################################
! 
! Add various types of dissipation to the simulations:
!     - hyper dissipation
!     - dougherty collisions
!     - Landau collisions (collision_model = 'landau', called 'fokker-planck' before Nov 2026)
! 
!###############################################################################
module dissipation_and_collisions

   implicit none

   ! Make routines available to other modules
   public :: read_parameters_dissipation_and_collisions
   public :: init_dissipation, finish_dissipation
   public :: init_collisions, initialised_collisions
   public :: set_reference_collision_frequency
   public :: advance_collisions_explicit, advance_collisions_implicit
   
   ! Make parameters available
   public :: include_collisions, hyper_dissipation, include_electron_ion_collisions, end_damping
   public :: collisions_implicit, cfl_dt_collisions
   public :: zeff_deprecated, nu_ref, nu_ii, nu_ee

   private

   ! Flags
   logical :: include_collisions
   logical :: collisions_implicit
   logical :: hyper_dissipation
   ! The Dougherty operator only has collisions between particles of the same species; with
   ! include_electron_ion_collisions (in &collisions_dougherty) the electron-electron collision frequency becomes
   ! nu_ee (1 + Z_eff), with the Z_eff of the species module (zeff in &species_options, checked against the species)
   logical :: include_electron_ion_collisions
   logical :: end_damping
   
   ! Collision model is "dougherty" or "landau"
   character(30) :: collision_model

   ! Parameters
   real :: cfl_dt_collisions = huge(0.0)
   ! The zeff of &dissipation_and_collisions_options before Dec 2026, now in &species_options; it is passed to
   ! read_parameters_species() when the Dougherty operator uses it, and is -1 otherwise
   real :: zeff_deprecated

   ! The collision frequencies, in units of v_th,ref/a, of which the input file gives one (-1 means not given):
   !     nu_ref   the collision frequency of the reference species (dens = temp = mass = 1, |z| = 1) with itself
   !     nu_ii    the collision frequency of the first ion species with itself
   !     nu_ee    the collision frequency of the electrons with themselves
   ! stella uses nu_ref, and set_reference_collision_frequency() computes it from nu_ii or nu_ee, see there
   real :: nu_ref, nu_ii, nu_ee

   ! Whether the input file gives one of nu_ref, nu_ii or nu_ee; with species read from profiles, which give nu_ref,
   ! stella stops if it does, since one of the two would be ignored
   logical :: collision_frequency_in_input_file
   
   ! Only initialise once
   logical :: initialised_read_dissipation_and_collisions = .false.
   logical :: initialised_dissipation = .false.
   logical :: initialised_collisions = .false.
   logical :: initialised_reference_collision_frequency = .false.

contains

!###############################################################################
!################################ READ NAMELIST ################################
!###############################################################################

   subroutine read_parameters_dissipation_and_collisions

      ! Parallelisation
      use mp, only: proc0, broadcast
      
      ! Files
      use file_utils, only: input_unit_exist
      
      ! Read the <dissipation> namelist in the input file
      use namelist_dissipation, only: read_namelist_dissipation_and_collisions_options
      
      ! Read other input parameters related to specific collision models
      use collisions_dougherty, only: read_parameters_dougherty
      use collisions_fokkerplanck, only: read_parameters_fp
      use dissipation_hyper, only: read_parameters_hyper
      use dissipation_end_damping, only: read_parameters_end_damping
      use parameters_numerical, only: fully_explicit
      use parameters_physics, only: radial_variation
      use mp, only: mp_abort

      implicit none
      
      !-------------------------------------------------------------------------

      ! Only initialise once
      if (initialised_read_dissipation_and_collisions) return
      initialised_read_dissipation_and_collisions = .true.
      
      ! Read <dissipation> namelist in the input file
      call read_namelist_dissipation_and_collisions_options(include_collisions, &
         collision_model, hyper_dissipation, end_damping, include_electron_ion_collisions, zeff_deprecated, &
         nu_ref, nu_ii, nu_ee)

      ! Broadcast to all processors
      call broadcast(include_collisions)
      call broadcast(collision_model)
      call broadcast(hyper_dissipation)
      call broadcast(end_damping)
      call broadcast(include_electron_ion_collisions)
      call broadcast(nu_ref)
      call broadcast(nu_ii)
      call broadcast(nu_ee)
      collision_frequency_in_input_file = any([nu_ref, nu_ii, nu_ee] >= 0.0)

      ! An unknown collision model would otherwise run without collisions. These checks stop on proc0 only, since
      ! mp_abort only prints the message there and another processor could otherwise end the run first
      if (proc0 .and. include_collisions .and. &
          .not. (collision_model == "dougherty" .or. collision_model == "landau")) then
         call mp_abort('Unknown collision_model "'//trim(collision_model)//'" in &dissipation_and_collisions_options: '// &
            'use "dougherty" or "landau". Aborting.')
      end if

      ! Read input parameters for the Dougherty or Landau collision model, which also choose between the implicit
      ! and explicit algorithm (collisions_implicit in <collisions_dougherty> or <collisions_landau_developers>)
      collisions_implicit = .false.
      if (include_collisions) then
         if (collision_model == "dougherty") then
            call read_parameters_dougherty(include_electron_ion_collisions, collisions_implicit)
         else if (collision_model == "landau") then
            call read_parameters_fp(collisions_implicit)
         end if
      end if
      call broadcast(collisions_implicit)

      ! The radial variation of the background (radial_variation) is only implemented in the explicit Dougherty
      ! operator; the implicit Dougherty and both Landau algorithms would silently ignore it
      if (proc0 .and. include_collisions .and. radial_variation .and. (collision_model == "landau" .or. collisions_implicit)) then
         call mp_abort('Collisions with radial_variation are only implemented for the explicit Dougherty operator '// &
            '(collision_model = "dougherty", collisions_implicit = .false. in &collisions_dougherty). Aborting.')
      end if
      call broadcast(include_electron_ion_collisions)
      ! The old zeff only matters for the electron-ion collisions of the Dougherty operator
      if (.not. (include_collisions .and. collision_model == "dougherty" .and. include_electron_ion_collisions)) then
         zeff_deprecated = -1.0
      end if
      call broadcast(zeff_deprecated)

      ! Implicit collisions are advanced in the implicit part of the time step, which is skipped
      ! when fully_explicit = .true. (set in read_parameters_numerical, which is called before this
      ! routine, when the mirror term, the parallel streaming and the drifts are all explicit).
      ! Without this, implicit Dougherty collisions were silently skipped in such runs (November 2026).
      if (include_collisions .and. collisions_implicit) fully_explicit = .false.

      ! Read input parameters for the hyper-dissipation
      if (hyper_dissipation) then
         call read_parameters_hyper
         fully_explicit = .false.
      end if

      ! Read input parameters for the damping at the ends of the chains (applied in the implicit step)
      if (end_damping) then
         call read_parameters_end_damping
         fully_explicit = .false.
      end if

   end subroutine read_parameters_dissipation_and_collisions
   
   
!###############################################################################
!#################### INITIALISE DISSIPATION AND COLLISIONS #################### 
!###############################################################################

   !--------------------------- Initialise dissipation -------------------------
   subroutine init_dissipation
   
      use dissipation_hyper, only: init_hyper
      use dissipation_end_damping, only: init_end_damping

      implicit none
      
      !-------------------------------------------------------------------------

      ! Only initialise once
      if (initialised_dissipation) return
      initialised_dissipation = .true.

      ! Initialise hyper dissipation
      if (hyper_dissipation) then
         call init_hyper
      end if

      ! Initialise the damping at the ends of the chains (needs the extended z-grid)
      if (end_damping) then
         call init_end_damping
      end if
   
   end subroutine init_dissipation

   !-------------------- Set the reference collision frequency -----------------
   ! The collision frequency of species a with species b, in units of v_th,ref/a (init_species in grids_species.f90),
   !
   !     nu_ab = nu_ref * n_b Z_a^2 Z_b^2 / (sqrt(m_a) T_a^(3/2)),
   !
   ! with the density n, charge Z, mass m and temperature T of the species in units of those of the reference species
   ! (the species with dens = temp = mass = 1 and |z| = 1, whichever its place in the input file). nu_ref is the
   ! collision frequency of the reference species with itself, in SI units
   !
   !     nu_ref = 4 sqrt(2 pi) n_ref e^4 ln(Lambda) / (3 (4 pi epsilon_0)^2 sqrt(m_ref) T_ref^(3/2)),
   !
   ! so that in units of v_th,ref/a, with v_th,ref = sqrt(2 T_ref/m_ref),
   !
   !     nu_ref a/v_th,ref = 4 sqrt(pi) n_ref e^4 ln(Lambda) a / (3 (4 pi epsilon_0)^2 T_ref^2).
   !
   ! The mass cancels: nu_ref only depends on (n_ref, T_ref, a), and is the same number whether the deuterium ions,
   ! hydrogen ions or electrons are the reference species. The collision frequencies of the ions and electrons with
   ! themselves follow from nu_ab with a = b,
   !
   !     nu_ii = nu_ref * n_i Z_i^4 / (sqrt(m_i) T_i^(3/2))   (the first ion species in the input file),
   !     nu_ee = nu_ref * n_e / (sqrt(m_e) T_e^(3/2)),
   !
   ! so that with the ions as the reference species nu_ii = nu_ref, and nu_ee = sqrt(m_i/m_e) nu_ii, about 43 nu_ii
   ! for hydrogen and 61 nu_ii for deuterium (n_e = n_i, T_e = T_i, Z_i = 1). The input file gives one of nu_ref,
   ! nu_ii and nu_ee, and this routine computes nu_ref from it, after the species are read and before init_species()
   ! computes nu_ab. With species_option = 'input.profiles' or 'euterpe', nu_ref is computed from the profiles
   ! (read_parameters_species), and none of the three is given in the input file.
   subroutine set_reference_collision_frequency

      use mp, only: proc0, broadcast, mp_abort
      use grids_species, only: nspec, spec, ion_species, electron_species, zeff
      use grids_species, only: species_option_switch, species_option_inputprofs, species_option_euterpe
      use debug_flags, only: print_extra_info_to_terminal

      implicit none

      integer :: is, ion, electron

      !-------------------------------------------------------------------------

      ! Only initialise once
      if (initialised_reference_collision_frequency) return
      initialised_reference_collision_frequency = .true.

      ! The species parameters are only known on proc0 until init_species() broadcasts them; only proc0 stops,
      ! since mp_abort only prints the message there and another processor could otherwise end the run first
      if (.not. proc0) then
         call broadcast(nu_ref)
            return
      end if

      ! The first ion species and the electron species, if they are kinetic species
      ion = 0; electron = 0
      do is = nspec, 1, -1
         if (spec(is)%type == ion_species) ion = is
         if (spec(is)%type == electron_species) electron = is
      end do

      if (include_collisions) then

         ! With species read from profiles, nu_ref is computed from the profiles (read_inputprof_spec() used to
         ! overwrite a nu_ref of the input file, and read_species_euterpe() to keep it), so the input file must not
         ! give a collision frequency
         if ((species_option_switch == species_option_inputprofs .or. species_option_switch == species_option_euterpe) &
             .and. collision_frequency_in_input_file) then
            call mp_abort('The collision frequency is computed from the profiles of the species (species_option = '// &
               '"input.profiles" or "euterpe"): do not set nu_ref, nu_ii or nu_ee in &dissipation_and_collisions_options. '// &
               'Aborting.')
         end if

         ! nu_ref from nu_ii or nu_ee; namelist_dissipation.f90 has checked that at most one of the three is given
         if (nu_ii >= 0.0 .or. nu_ee >= 0.0) then
            if (nu_ii >= 0.0) then
               if (ion == 0) call mp_abort('nu_ii in &dissipation_and_collisions_options needs a kinetic ion '// &
                  'species: set nu_ref or nu_ee instead. Aborting.')
               ! With several ion species (main ions and impurities, or deuterium and tritium) nu_ii does not say
               ! which ion species it belongs to
               if (count(spec(:nspec)%type == ion_species) > 1) call mp_abort('nu_ii in '// &
                  '&dissipation_and_collisions_options is ambiguous with several ion species (e.g. impurities or '// &
                  'deuterium and tritium): set nu_ref or nu_ee instead. Aborting.')
               nu_ref = nu_ii * sqrt(spec(ion)%mass) * spec(ion)%temp**1.5 / (spec(ion)%dens * spec(ion)%z**4)
            else
               if (electron == 0) call mp_abort('nu_ee in &dissipation_and_collisions_options needs a kinetic '// &
                  'electron species: set nu_ref or nu_ii instead. Aborting.')
               nu_ref = nu_ee * sqrt(spec(electron)%mass) * spec(electron)%temp**1.5 / (spec(electron)%dens * spec(electron)%z**4)
            end if
         end if

         ! There is no default collision frequency, since even weak collisions change the results
         if (nu_ref < 0.0) then
            call mp_abort('include_collisions = .true. needs a collision frequency: set one of nu_ref, nu_ii or '// &
               'nu_ee (in units of v_th,ref/a) in &dissipation_and_collisions_options. Aborting.')
         end if

         ! The electron-ion collisions of the Dougherty operator, nu_ee (1 + Z_eff), with the Z_eff of the species
         ! module: zeff in &species_options, which must match sum_i n_i Z_i^2 / n_e of the kinetic species unless
         ! allow_inconsistent_zeff = .true., or that of the species if zeff is not given
         if (collision_model == "dougherty" .and. include_electron_ion_collisions) then
            if (electron == 0) then
               write (*, '(A)') 'Warning: include_electron_ion_collisions in &collisions_dougherty has no effect '// &
                  'without kinetic electrons.'
            else if (zeff < 0.0) then
               call mp_abort('include_electron_ion_collisions in &collisions_dougherty needs zeff in '// &
                  '&species_options, since there are no kinetic ion species to compute it from. Aborting.')
            end if
         end if

      end if

      ! Print the collisions section to the terminal here rather than when the namelist is read, since the
      ! collision frequencies of the ions and electrons need the species; the collision frequencies are also printed
      ! without print_extra_info_to_terminal
      if (print_extra_info_to_terminal) then
         write (*, *)
         write (*, '(A)') "############################################################"
         write (*, '(A)') "                         COLLISIONS"
         write (*, '(A)') "############################################################"
         write (*, *)
         if (include_collisions) then
            if (collision_model == "dougherty") write (*, *) 'Coll. model:     Dougherty'
            if (collision_model == "landau") write (*, *) 'Coll. model:     Landau'
            if (collisions_implicit) then
               write (*, *) 'Coll. algorithm: implicit'
            else
               write (*, *) 'Coll. algorithm: explicit'
            end if
         else
            write (*, *) 'Coll. model:     None'
         end if
         write (*, *)
      end if
      if (include_collisions) then
         write (*, '(A)') ' Collision frequencies (in units of v_th,ref/a):'
         write (*, '(A, ES12.4, A)') '   nu_ref = ', nu_ref, '  (the reference species with itself)'
         ! The collision frequency of every kinetic species with itself (nu_ii for each ion species)
         do is = 1, nspec
            if (spec(is)%type == ion_species) write (*, '(A)', advance='no') '   nu_ii  = '
            if (spec(is)%type == electron_species) write (*, '(A)', advance='no') '   nu_ee  = '
            write (*, '(ES12.4, A, I0, A)') nu_ref * spec(is)%dens * spec(is)%z**4 &
               / (sqrt(spec(is)%mass) * spec(is)%temp**1.5), '  (species ', is, ' with itself)'
         end do
         if (collision_model == "dougherty" .and. include_electron_ion_collisions .and. electron > 0) then
            write (*, '(A, ES12.4, A)') '   Z_eff  = ', zeff, '  (the Dougherty operator adds the electron-ion '// &
               'collisions as nu_ee (1 + Z_eff))'
         end if
         write (*, *)
      end if

      call broadcast(nu_ref)

   end subroutine set_reference_collision_frequency

   !--------------------------- Initialise collisions --------------------------
   subroutine init_collisions

      use mp, only: proc0, mp_abort
      use grids_species, only: nspec, spec, has_electron_species
      use grids_velocity, only: conservative_wgts_vpa
      use collisions_dougherty, only: init_collisions_dougherty
      use collisions_fokkerplanck, only: init_collisions_fp

      implicit none

      ! The checks below are made once, also when reset_dt() calls this routine again
      logical, save :: checked_collisions = .false.

      !-------------------------------------------------------------------------

      ! Only initialise once
      if (initialised_collisions) return
      initialised_collisions = .true.

      if (.not. checked_collisions) then
         checked_collisions = .true.

         ! The Dougherty operator conserves the density with the uniform vpa weights that the collision step uses,
         ! but not with the default (Simpson) weights of quasineutrality; with kinetic electrons, quasineutrality
         ! amplifies the change of the electron density by 1/(k_perp rho_i)^2, so that collisions alone made the
         ! potential drift (|phi|^2 by a factor 40 by t = 1.5 at k_y = 0.01, Dec 2026). Require conservative_wgts_vpa
         if (proc0 .and. collision_model == "dougherty" .and. has_electron_species(spec) .and. &
             .not. conservative_wgts_vpa) then
            call mp_abort('The Dougherty operator with kinetic electrons needs conservative_wgts_vpa = .true. in '// &
               '&velocity_grids, since it only conserves the density with these vpa integration weights. Aborting.')
         end if

         ! The Dougherty operator only has collisions between particles of the same species (nu(is) of every
         ! species), so the collision frequencies between different species are left out
         if (proc0 .and. collision_model == "dougherty" .and. nspec > 1 .and. .not. include_electron_ion_collisions) then
            write (*, '(A)') 'Warning: the Dougherty operator only has collisions between particles of the same '// &
               'species, so the collisions between different species (e.g. between electrons and ions) are left '// &
               'out. Set include_electron_ion_collisions = .true. in &collisions_dougherty to include the '// &
               'electron-ion collisions in the electron collision frequency, or use collision_model = "landau".'
         end if
      end if

      ! Initialise collision model
      if (collision_model == "dougherty") then
         call init_collisions_dougherty(collisions_implicit, cfl_dt_collisions)
      else if (collision_model == "landau") then
         call init_collisions_fp(collisions_implicit, cfl_dt_collisions)
      end if

   end subroutine init_collisions

!###############################################################################
!##################### FINALISE DISSIPATION AND COLLISIONS ##################### 
!###############################################################################

   !---------------------------- Finalise dissipation --------------------------
   subroutine finish_dissipation

      use dissipation_end_damping, only: finish_end_damping

      implicit none

      call finish_collisions
      if (end_damping) call finish_end_damping

   end subroutine finish_dissipation

   !---------------------------- Finalise collisions ---------------------------
   subroutine finish_collisions

      use collisions_dougherty, only: finish_collisions_dougherty
      use collisions_fokkerplanck, only: finish_collisions_fp

      implicit none

      if (collision_model == "dougherty") then
         call finish_collisions_dougherty
      else if (collision_model == "landau") then
         call finish_collisions_fp
      end if

      initialised_collisions = .false.

   end subroutine finish_collisions

!###############################################################################
!################################## ROUTINES ###################################
!###############################################################################

   !----------------------- Advance collisions: explicit -----------------------
   subroutine advance_collisions_explicit(g, phi, bpar, gke_rhs)

      ! Parallelisation
      use mp, only: mp_abort
      use timers, only: time_collisions
      
      ! Grids
      use grids_z, only: nzgrid
      use parallelisation_layouts, only: vmu_lo
      
      ! Flags
      use parameters_physics, only: full_flux_surface
      
      ! Collision models
      use collisions_dougherty, only: advance_collisions_dougherty_explicit
      use collisions_fokkerplanck, only: advance_collisions_fp_explicit

      implicit none

      ! Fields
      complex, dimension(:, :, -nzgrid:, :), intent(in) :: phi, bpar
      complex, dimension(:, :, -nzgrid:, :, vmu_lo%llim_proc:), intent(in) :: g
      complex, dimension(:, :, -nzgrid:, :, vmu_lo%llim_proc:), intent(in out) :: gke_rhs
      
      !-------------------------------------------------------------------------

      ! Abort if collisions are on in full_flux_surface simulations
      if (full_flux_surface) then
         call mp_abort("Collisions are not currently supported for full_flux_surface = True. Aborting.")
      end if

      ! Advance the explicit collisions
      if (collision_model == "dougherty") then
         call advance_collisions_dougherty_explicit(g, phi, bpar, gke_rhs, time_collisions)
      else if (collision_model == "landau") then
         call advance_collisions_fp_explicit(g, phi, bpar, gke_rhs, time_collisions)
      end if

   end subroutine advance_collisions_explicit

   !----------------------- Advance collisions: implicit -----------------------
   subroutine advance_collisions_implicit(mirror_implicit, phi, apar, bpar, g)

      ! Parallelisation
      use mp, only: proc0
      use redistribute, only: gather, scatter
      use initialise_redistribute, only: kxkyz2vmu
      use job_manage, only: time_message
      use timers, only: time_collisions
      
      ! Grids
      use grids_z, only: nzgrid
      use grids_velocity, only: set_vpa_weights
      use parallelisation_layouts, only: vmu_lo
      
      ! Fields
      use arrays_distribution_function, only: gvmu
      
      ! Collision models
      use collisions_dougherty, only: advance_collisions_dougherty_implicit
      use collisions_fokkerplanck, only: advance_collisions_fp_implicit

      implicit none

      ! Numerical schemes
      logical, intent(in) :: mirror_implicit
      
      ! Fields
      complex, dimension(:, :, -nzgrid:, :), intent(in out) :: phi, apar, bpar
      complex, dimension(:, :, -nzgrid:, :, vmu_lo%llim_proc:), intent(in out) :: g

      ! Local variables
      logical :: conservative_wgts
      
      !-------------------------------------------------------------------------

      ! Start timer
      if (proc0) call time_message(.false., time_collisions(:, 1), ' collisions')

      ! Switch the vpa integration weights to ensure correct integration by parts
      conservative_wgts = .true.
      call set_vpa_weights(conservative_wgts)

      ! Redistribute the distribution function from ikxkyz to imuvpa
      if (proc0) call time_message(.false., time_collisions(:, 2), ' coll_redist')
      call scatter(kxkyz2vmu, g, gvmu)
      if (proc0) call time_message(.false., time_collisions(:, 2), ' coll_redist')

      ! Advance the implicit collisions
      if (collision_model == "dougherty") then
         call advance_collisions_dougherty_implicit(phi, apar, bpar)
      else if (collision_model == "landau") then
         call advance_collisions_fp_implicit(phi, apar, bpar)
      end if

      ! Take the results and remap again so ky,kx,z is local.
      if (.not. mirror_implicit) then
         if (proc0) call time_message(.false., time_collisions(:, 2), ' coll_redist')
         call gather(kxkyz2vmu, gvmu, g)
         if (proc0) call time_message(.false., time_collisions(:, 2), ' coll_redist')
      end if

      ! Switch the vpa integration weights back to its original definition
      conservative_wgts = .false.
      call set_vpa_weights(conservative_wgts)

      ! Stop timer
      if (proc0) call time_message(.false., time_collisions(:, 1), ' collisions')

   end subroutine advance_collisions_implicit

end module dissipation_and_collisions
