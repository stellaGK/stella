!###############################################################################
!                                MODULE SPECIES
!###############################################################################
! This module reads the number of species and the specifics of each species.
!###############################################################################
module grids_species

   use common_types, only: spec_type
   
   ! Read the parameters for <species_option_switch> from namelist_species.f90
   use namelist_species, only: species_option_stella
   use namelist_species, only: species_option_inputprofs
   use namelist_species, only: species_option_euterpe
   use namelist_species, only: species_option_multibox
   
   ! Read the parameters for <type> from namelist_species.f90
   use namelist_species, only: ion_species
   use namelist_species, only: electron_species
   
   ! Read the parameters for <adiabatic_option_switch> from namelist_species.f90
   use namelist_species, only: adiabatic_option_periodic
   use namelist_species, only: adiabatic_option_fieldlineavg

   implicit none

   ! Make routines available to other modules
   public :: init_species, finish_species
   public :: read_parameters_species
   public :: communicate_species_multibox
   
   ! Although the parameters are available through namelist_species, 
   ! make them available through grids_species as well
   public :: ion_species, electron_species
   public :: species_option_stella, species_option_inputprofs
   public :: species_option_euterpe, species_option_multibox
   public :: adiabatic_option_periodic, adiabatic_option_fieldlineavg
   
   ! Make the following parameters public
   public :: nspec, spec
   public :: has_electron_species, has_ion_species
   public :: zeff
   
   ! Adiabatic species
   public :: modified_adiabatic_electrons
   public :: adiabatic_electrons
   public :: adiabatic_option_switch
   public :: tite, nine
   
   ! Pressure variation
   public :: pfac
   
   ! Allow other routines to check whether we are using multibox
   public :: species_option_switch
   
   private
   
   ! Flags for radial variation
   logical :: read_profile_variation
   logical :: write_profile_variation
   logical :: allow_non_quasineutral, allow_inconsistent_zeff
   integer :: quasineutral_species

   ! The effective charge Z_eff = sum_i n_i Z_i^2 / n_e of the kinetic species, or the zeff of the input file
   ! without kinetic ions or electrons (-1 if neither is known), see check_quasineutrality_and_zeff()
   real :: zeff = -1.0

   ! Species parameters
   integer :: nspec
   integer :: species_option_switch
   type(spec_type), dimension(:), allocatable :: spec
 
   ! Adiabatic species flags and options
   logical :: modified_adiabatic_electrons
   logical :: adiabatic_electrons
   integer :: adiabatic_option_switch
   real :: tite, nine
   
   ! Pressure variation
   real :: pfac
   
   logical :: initialised_init_species = .false.
   logical :: initialised_read_species = .false.

contains

!###############################################################################
!################################ READ NAMELIST ################################
!###############################################################################

   subroutine read_parameters_species(nu_ref, zeff_deprecated)
   
      use mp, only: proc0, broadcast, mp_abort
      use namelist_species, only: read_namelist_species_options
      use namelist_species, only: read_namelist_species_stella
      use namelist_species, only: read_namelist_adiabatic_electron_response
      use namelist_species, only: read_namelist_adiabatic_ion_response
      use grids_species_from_euterpe, only: read_species_euterpe
      use geometry_inputprofiles_interface, only: read_inputprof_spec

      implicit none
      
      real, intent(in out) :: nu_ref

      ! The zeff of &dissipation_and_collisions_options before Dec 2026, for the electron-ion collisions of the
      ! Dougherty operator (-1 if it is not used); it is now zeff in &species_options
      real, intent(in), optional :: zeff_deprecated
      
      !-------------------------------------------------------------------------
      
      ! Only initialise once
      if (initialised_read_species) return
      initialised_read_species = .true.

      ! Read the "species_options" namelists in the input file
      call read_namelist_species_options(nspec, species_option_switch, &
         read_profile_variation, write_profile_variation, allow_non_quasineutral, quasineutral_species, zeff, &
         allow_inconsistent_zeff)
   
      ! Broadcast the species options to all processors
      call broadcast_species_options
         
      ! Allocate species now that we know <nspec>
      allocate (spec(nspec))
         
      ! Read the "species_parameters_i" namelists in the input file
      call read_namelist_species_stella(nspec, spec)
      
      ! If there are no kinetic electrons, or no kinetic ions, treat them with a Boltzmann response
      call add_adiabatic_species
       
      ! Read the "euterpe_parameters" namelists in the input file or an input profile
      ! Note that these will set their own <nine> and <tite> for adiabatic species
      if (proc0) then
         if (species_option_switch == species_option_inputprofs) then
            call read_inputprof_spec(nspec, spec, nu_ref)
         end if
         if (species_option_switch == species_option_euterpe) then
            call read_species_euterpe(nspec, spec, tite, nine, nu_ref)
         end if
         if (present(zeff_deprecated)) then
            if (zeff_deprecated /= -1.0) then
               if (zeff /= -1.0) call mp_abort('Both the deprecated option zeff in &dissipation_and_collisions_options '// &
                  'and its new place zeff in &species_options are set: set only zeff in &species_options. Aborting.')
               write (*, '(A)') 'Note: zeff in &dissipation_and_collisions_options is deprecated: use zeff in '// &
                  '&species_options instead.'
               zeff = zeff_deprecated
            end if
         end if
         call check_quasineutrality_and_zeff
      end if
      call broadcast(zeff)
      
   contains

      !------------------- Check quasineutrality and Z_eff ---------------------
      ! The background must be quasineutral, sum_s Z_s n_s = 0, and so must its radial derivatives,
      ! sum_s Z_s n_s fprim_s = 0 (with fprim_s = -a dln(n_s)/dr) and sum_s Z_s n_s d2ndr2_s = 0 (with
      ! d2ndr2_s = (1/n_s) d^2 n_s/drho^2, used with radial variation); otherwise the equilibrium has a net charge or
      ! charge gradient that the gyrokinetic equations assume to be zero. With quasineutral_species = N, the density
      ! and its derivatives of species N follow from these conditions,
      !     n_N = -sum_(s /= N) Z_s n_s / Z_N,   fprim_N = -sum_(s /= N) Z_s n_s fprim_s / (Z_N n_N),
      !     d2ndr2_N = -sum_(s /= N) Z_s n_s d2ndr2_s / (Z_N n_N),
      ! and otherwise stella stops when they are not met (relative tolerance 1e-6, which allows densities rounded to
      ! about seven digits), unless allow_non_quasineutral = .true. With adiabatic electrons, whose density is
      ! n_e = n_1/nine (nine in &adiabatic_electron_response, with species 1 an ion species, as in the field
      ! equations), only the density is checked, since the adiabatic electrons have no gradient in the input file;
      ! with adiabatic ions nothing is checked. The effective charge Z_eff = sum_i n_i Z_i^2 / n_e then follows from the
      ! species; a zeff given in the input file must match it (a check of e.g. the impurity density), unless
      ! allow_inconsistent_zeff = .true.
      subroutine check_quasineutrality_and_zeff

         use mp, only: mp_abort

         implicit none

         integer :: is, iqn, electron
         real :: charge, charge_gradient, charge_curvature, scale_charge, scale_gradient, scale_curvature
         real :: dens_electrons, zeff_species
         logical :: adiabatic_electrons_only
         character(len=300) :: message

         ! With kinetic ions and adiabatic electrons, the electron density is n_1/nine; without kinetic ions, only a
         ! zeff of the input file is known
         adiabatic_electrons_only = has_ion_species(spec) .and. .not. has_electron_species(spec)
         if (.not. has_ion_species(spec)) then
            if (quasineutral_species > 0) call mp_abort('quasineutral_species in &species_options needs kinetic ions '// &
               'and electrons, since an adiabatic species has no density in the input file. Aborting.')
            if (zeff >= 0.0) write (*, '(A, ES12.4, A)') ' Z_eff = ', zeff, '  (from zeff in &species_options)'
            return
         end if
         if (adiabatic_electrons_only .and. quasineutral_species > 0) call mp_abort('quasineutral_species in '// &
            '&species_options needs kinetic ions and electrons; with adiabatic electrons, set nine in '// &
            '&adiabatic_electron_response instead. Aborting.')

         ! The density and its derivatives of <quasineutral_species> from quasineutrality
         iqn = quasineutral_species
         if (iqn > 0) then
            spec(iqn)%dens = -sum(spec(:nspec)%z * spec(:nspec)%dens, mask=[(is /= iqn, is = 1, nspec)]) / spec(iqn)%z
            spec(iqn)%dens_psi0 = spec(iqn)%dens
            if (spec(iqn)%dens <= 0.0) call mp_abort('quasineutral_species in &species_options gives a negative '// &
               'density: check the charges and densities of the other species. Aborting.')
            spec(iqn)%fprim = -sum(spec(:nspec)%z * spec(:nspec)%dens * spec(:nspec)%fprim, &
               mask=[(is /= iqn, is = 1, nspec)]) / (spec(iqn)%z * spec(iqn)%dens)
            spec(iqn)%d2ndr2 = -sum(spec(:nspec)%z * spec(:nspec)%dens * spec(:nspec)%d2ndr2, &
               mask=[(is /= iqn, is = 1, nspec)]) / (spec(iqn)%z * spec(iqn)%dens)
            write (*, '(A, I0, A, ES12.4, A, ES12.4, A, ES12.4, A)') ' Quasineutrality sets species ', iqn, ': dens = ', &
               spec(iqn)%dens, ', fprim = ', spec(iqn)%fprim, ', d2ndr2 = ', spec(iqn)%d2ndr2, &
               '  (quasineutral_species in &species_options)'
         end if

         ! The electron density: that of the kinetic electrons, or n_1/nine for adiabatic electrons
         if (adiabatic_electrons_only) then
            dens_electrons = spec(1)%dens / nine
         else
            electron = 0
            do is = nspec, 1, -1
               if (spec(is)%type == electron_species) electron = is
            end do
            dens_electrons = spec(electron)%dens
         end if

         ! Quasineutrality of the densities and of their derivatives
         scale_charge = sum(abs(spec(:nspec)%z * spec(:nspec)%dens))
         if (adiabatic_electrons_only) then
            charge = sum(spec(:nspec)%z * spec(:nspec)%dens) - dens_electrons
            if (abs(charge) > 1.e-6 * scale_charge) then
               write (message, '(A, ES12.4, A, ES12.4, A, ES12.4, A)') 'The species are not quasineutral: the '// &
                  'adiabatic electrons have the density dens_1/nine =', dens_electrons, ', but sum_s z_s dens_s of '// &
                  'the kinetic ions is', dens_electrons + charge, ' (nine =', spec(1)%dens / (dens_electrons + charge), &
                  ' would make them quasineutral)'
               if (.not. allow_non_quasineutral) call mp_abort(trim(message)//'. Correct nine in '// &
                  '&adiabatic_electron_response or the ion densities, or set allow_non_quasineutral = .true. in '// &
                  '&species_options. Aborting.')
               write (*, '(A)') 'Warning: '//trim(message)//', which allow_non_quasineutral = .true. allows.'
            end if
         else
            charge = sum(spec(:nspec)%z * spec(:nspec)%dens)
            charge_gradient = sum(spec(:nspec)%z * spec(:nspec)%dens * spec(:nspec)%fprim)
            charge_curvature = sum(spec(:nspec)%z * spec(:nspec)%dens * spec(:nspec)%d2ndr2)
            scale_gradient = max(sum(abs(spec(:nspec)%z * spec(:nspec)%dens * spec(:nspec)%fprim)), scale_charge)
            scale_curvature = max(sum(abs(spec(:nspec)%z * spec(:nspec)%dens * spec(:nspec)%d2ndr2)), scale_charge)
            if (abs(charge) > 1.e-6 * scale_charge .or. abs(charge_gradient) > 1.e-6 * scale_gradient &
                .or. abs(charge_curvature) > 1.e-6 * scale_curvature) then
               write (message, '(A, ES12.4, A, ES12.4, A, ES12.4, A)') 'The species are not quasineutral: sum_s z_s '// &
                  'dens_s =', charge, ', sum_s z_s dens_s fprim_s =', charge_gradient, ' and sum_s z_s dens_s d2ndr2_s =', &
                  charge_curvature, ' (all must be zero)'
               if (.not. allow_non_quasineutral) call mp_abort(trim(message)//'. Correct dens, fprim or d2ndr2 of the '// &
                  'species, set quasineutral_species, or set allow_non_quasineutral = .true. in &species_options. Aborting.')
               write (*, '(A)') 'Warning: '//trim(message)//', which allow_non_quasineutral = .true. allows.'
            end if
         end if

         ! The effective charge of the species, Z_eff = sum_i n_i Z_i^2 / n_e, and the check of a given zeff
         zeff_species = sum(spec(:nspec)%dens * spec(:nspec)%z**2, mask=spec(:nspec)%type == ion_species) &
            / dens_electrons
         if (zeff >= 0.0 .and. abs(zeff - zeff_species) > 1.e-6 * zeff_species) then
            write (message, '(A, ES12.4, A, ES12.4)') 'zeff = ', zeff, ' in &species_options differs from the Z_eff '// &
               'of the species, sum_i n_i Z_i^2 / n_e =', zeff_species
            if (.not. allow_inconsistent_zeff) call mp_abort(trim(message)//': correct the densities or charges of '// &
               'the species or zeff, leave zeff out, or set allow_inconsistent_zeff = .true. Aborting.')
            write (*, '(A)') 'Warning: '//trim(message)//', which allow_inconsistent_zeff = .true. allows; zeff is used.'
         else
            zeff = zeff_species
         end if
         write (*, '(A, ES12.4, A)') ' Z_eff = ', zeff, '  (sum_i n_i Z_i^2 / n_e of the species)'
         write (*, *)

      end subroutine check_quasineutrality_and_zeff
   
      !-------------------------- Broadcast parameters--------------------------
      subroutine broadcast_species_options

         use mp, only: broadcast

         implicit none

         call broadcast(nspec)
         call broadcast(read_profile_variation)
         call broadcast(write_profile_variation)
         call broadcast(species_option_switch)

      end subroutine broadcast_species_options
      
      !------------------------- Add adiabatic species -------------------------
      subroutine add_adiabatic_species

         use mp, only: proc0
         use mp, only: broadcast
         use debug_flags, only: print_extra_info_to_terminal

         implicit none
      
         integer :: is
      
         !----------------------------------------------------------------------
         
         ! Make sure all processors know which species types we have
         do is = 1, nspec
            call broadcast(spec(is)%type)
         end do
         
         ! Set default values to nonsense, these should not be read 
         ! if all species are kinetic, i.e., if no adiabatic species are added
         adiabatic_option_switch = -1
         tite = -1.0
         nine = -1.0
         
         ! Print info to the command prompt
         if (proc0 .and. print_extra_info_to_terminal) then
            if ((.not. has_electron_species(spec)) .or. (.not. has_electron_species(spec))) then
               write (*, '(A)') "############################################################"
               write (*, '(A)') "                      ADIABATIC SPECIES"
               write (*, '(A)') "############################################################"
               if (.not. has_electron_species(spec)) then
                  write(*,*) 'No kinetic electrons have been found.'
                  write(*,*) 'Using a modified Bolztmann response for the electrons.'
                  write (*, *)
               end if
               if (.not. has_ion_species(spec)) then
                  write(*,*) 'No kinetic ions have been found.'
                  write(*,*) 'Using a periodic Bolztmann response for the ions.'
                  write (*, *)
               end if
            end if
         end if
            
         ! Read the namelist for adiabatic electrons in the input file
         if (.not. has_electron_species(spec)) then
            call read_namelist_adiabatic_electron_response(adiabatic_option_switch, tite, nine)
         end if
         
         ! Read the namelist for adiabatic ions in the input file
         if (.not. has_ion_species(spec)) then
            call read_namelist_adiabatic_ion_response(adiabatic_option_switch, tite, nine)
         end if
         
         ! The namelists are only read on the first processor, so broadcast the results
         if ((.not. has_electron_species(spec)) .or. (.not. has_electron_species(spec))) then
            call broadcast(adiabatic_option_switch)
            call broadcast(tite)
            call broadcast(nine)
         end if
         
         ! The adiabatic ion response is assuming the first species are electrons
         ! and then adding a Boltzmann response for the ions. The way the code is 
         ! written for now, we can say the first species type is ions, but use
         ! a normal Botlzmann response instead of a modified Boltzmann reponse.
         ! This way the '.not. has_electron_species' will be triggered which 
         ! adds Boltzmann responses. This hack needs to be checked carefully!
         if (.not. has_ion_species(spec)) then
            do is = 1, nspec
               spec(is)%type = ion_species
            end do
            nine = 1 / nine
            tite = 1 / tite
            call mp_abort('The code for adiabatic ions has not beed tested yet. Aborting.')
         end if
         
      end subroutine add_adiabatic_species
      
   end subroutine read_parameters_species

!###############################################################################
!########################### INITIALISE SPECIES GRID ###########################
!###############################################################################

   !****************************************************************************
   !                                INITIALISE SPECIES
   !****************************************************************************
   subroutine init_species(include_electron_ion_collisions, nu_ref)

      use mp, only: broadcast, mp_abort
      use parameters_multibox, only: include_pressure_variation
      use parameters_physics, only: full_flux_surface
      
      implicit none

      ! Mote that the dissipation_and_collisions module depends on the species module 
      ! so we can not import collision parameters and have to pass it through instead
      logical, intent (in) :: include_electron_ion_collisions
      real, intent(in) :: nu_ref

      ! Local variables
      integer :: is, is2
      
      !-------------------------------------------------------------------------

      ! Only initialise once
      if (initialised_init_species) return
      initialised_init_species = .true.
      
      ! Based on <include_electron_ion_collisions> set the collision frequencies
      call init_collision_frequencies(zeff, nu_ref)

      ! Pressure variation
      pfac = 1.0
      if (.not. include_pressure_variation) pfac = 0.0

      ! Broadcast the species parameters
      call broadcast_species_parameters

      ! Check whether any of the species are labelled as 'electrons' in spec%type
      ! Set the <adiabatic_electrons> flag to true if no kinetic electron species are present
      adiabatic_electrons = .not. has_electron_species(spec)
      
      ! Use a modified adiabatic electron response if do not have kinetic electrons and we want 
      ! set flag modified_adiabatic_electrons to true if no kinetic electron species evolved
      ! and field-line-avg chosen as the adiabatic option
      modified_adiabatic_electrons = adiabatic_electrons .and. (adiabatic_option_switch == adiabatic_option_fieldlineavg)

      if(has_electron_species(spec) .and. full_flux_surface) then
         write (*,*) 'full_flux_surface is not set up for kinetic electrons yet'
         call mp_abort('full_flux_surface is not set up for kinetic electrons yet')
      end if
      
   contains
     
      !-------------------- Initialise collision frequencies -------------------
      subroutine init_collision_frequencies(zeff, nu_ref)
      
         ! Parallelisation
         use mp, only: proc0

         implicit none
         
         ! Get the reference collision frequency, the collision frequency of the reference species with itself in
         ! units of v_th,ref/a, which only depends on (n_ref, T_ref, a) and not on the mass of the reference species,
         ! and the effective charge of the plasma. The collision frequency of species is with species is2 below is
         ! nu_ref * n_is2 Z_is^2 Z_is2^2 / (sqrt(m_is) T_is^(3/2)), see set_reference_collision_frequency() in
         ! dissipation_and_collisions.f90, which computes nu_ref from nu_ii or nu_ee if the input file gives one of them
         real, intent(in) :: zeff, nu_ref
         
         !-------------------------------------------------------------------------
 
         ! Calculate collision frequencies only on the first processor
         if (.not. proc0) return

         ! If <include_electron_ion_collisions> = True (Dougherty operator), we only consider intra-species collisions, so
         ! account for e-i and e-impurity collisions using zeff.
         if (include_electron_ion_collisions) then
         
            ! Iterate over the species
            do is = 1, nspec
            
               ! Initialise nu_ss' = 0 for all s'
               spec(is)%vnew = 0.
               
               ! Set collision frequency for self collisions, i.e., is=is; the collisions between different
               ! species are left out (for operators that only have like-species collisions, e.g. Dougherty)
               spec(is)%vnew(is) = nu_ref * spec(is)%dens * spec(is)%z**4 &
                   / (sqrt(spec(is)%mass) * spec(is)%temp**1.5)
                   
               ! Add the electron-ion (and electron-impurity) collisions to the electron self-collision frequency:
               ! nu_ee (1 + Z_eff), the usual approximation of the pitch-angle scattering of electrons off ions with
               ! effective charge Z_eff, which is then treated as part of the electron-electron operator
               if (spec(is)%type == electron_species) then
                  spec(is)%vnew(is) = spec(is)%vnew(is) * (1.+zeff)
               end if
               
            end do
            
         ! If <include_electron_ion_collisions> = False, we consider full intra- and inter-species collision frequencies
         else
         
            ! Iterate over the species
            do is = 1, nspec
            
               ! Initialise nu_ss' = 0 for all s', since <vnew> has more elements than species
               spec(is)%vnew = 0.
               
               do is2 = 1, nspec
               
                  ! Set electron-electron collision frequency
                  if (spec(is)%type == electron_species) then
                     spec(is)%vnew(is2) = nu_ref * spec(is2)%dens * spec(is)%z**2 * spec(is2)%z**2 &
                         / (sqrt(spec(is)%mass) * spec(is)%temp**1.5)
                         
                  ! Set ion-ion collision frequency
                  else if ((spec(is)%type == ion_species) .and. (spec(is2)%type == ion_species)) then
                     spec(is)%vnew(is2) = nu_ref * spec(is2)%dens * spec(is)%z**2 * spec(is2)%z**2 &
                         / (sqrt(spec(is)%mass) * spec(is)%temp**1.5)
                         
                  ! Set ion-electron collision frequency
                  else if ((spec(is)%type == ion_species) .and. (spec(is2)%type == electron_species)) then
                     spec(is)%vnew(is2) = nu_ref * spec(is2)%dens * spec(is)%z**2 * spec(is2)%z**2 &
                         / (sqrt(spec(is)%mass) * spec(is)%temp**1.5)
                  end if
                  
               end do
            end do
            
         end if

         call write_species_parameters_to_txt_file
      
      end subroutine init_collision_frequencies

      !--------------------------- Broadcast parameters----------------------------
      subroutine broadcast_species_parameters

         use mp, only: broadcast

         implicit none

         integer :: is
         
         !-------------------------------------------------------------------------

         ! Iterate over the species
         do is = 1, nspec
         
            ! Broadcast data from first processor to all processors
            call broadcast(spec(is)%z)
            call broadcast(spec(is)%mass)
            call broadcast(spec(is)%dens)
            call broadcast(spec(is)%temp)
            call broadcast(spec(is)%tprim)
            call broadcast(spec(is)%fprim)
            call broadcast(spec(is)%vnew)
            call broadcast(spec(is)%d2ndr2)
            call broadcast(spec(is)%d2Tdr2)
            call broadcast(spec(is)%dens_psi0)
            call broadcast(spec(is)%temp_psi0)
            call broadcast(spec(is)%bess_fac)
            call broadcast(spec(is)%type)

            ! Calculate extra useful quantities on all  processors
            spec(is)%stm = sqrt(spec(is)%temp / spec(is)%mass)
            spec(is)%zstm = spec(is)%z / sqrt(spec(is)%temp * spec(is)%mass)
            spec(is)%tz = spec(is)%temp / spec(is)%z
            spec(is)%zt = spec(is)%z / spec(is)%temp
            spec(is)%smz = abs(sqrt(spec(is)%temp * spec(is)%mass) / spec(is)%z)

            ! Perform the same calculations on <psi0> for radial variation runs
            spec(is)%stm_psi0 = sqrt(spec(is)%temp_psi0 / spec(is)%mass)
            spec(is)%zstm_psi0 = spec(is)%z / sqrt(spec(is)%temp_psi0 * spec(is)%mass)
            spec(is)%tz_psi0 = spec(is)%temp_psi0 / spec(is)%z
            spec(is)%zt_psi0 = spec(is)%z / spec(is)%temp_psi0
            spec(is)%smz_psi0 = abs(sqrt(spec(is)%temp_psi0 * spec(is)%mass) / spec(is)%z)
            
         end do

      end subroutine broadcast_species_parameters

   end subroutine init_species


!###############################################################################
!################################## FUNCTIONS ##################################
!###############################################################################

   pure function has_electron_species(spec)
      use common_types, only: spec_type
      implicit none
      type(spec_type), dimension(:), intent(in) :: spec
      logical :: has_electron_species
      has_electron_species = any(spec%type == electron_species)
   end function has_electron_species

   pure function has_ion_species(spec)
      use common_types, only: spec_type
      implicit none
      type(spec_type), dimension(:), intent(in) :: spec
      logical :: has_ion_species
      has_ion_species = any(spec%type == ion_species)
   end function has_ion_species
   
!###############################################################################
!########################## WRITE SPECIES TO TXT FILE ##########################
!###############################################################################
   subroutine write_species_parameters_to_txt_file

      use file_utils, only: run_name

      implicit none

      integer :: is
      character(300) :: filename
         
      !-------------------------------------------------------------------------

      filename = trim(trim(run_name)//'.species.input')
      open (1003, file=filename, status='unknown')
      write (1003, '(9a12,a9)') '#1.z', '2.mass', '3.dens', &
         '4.temp', '5.tprim', '6.fprim', '7.vnewss', &
         '8.dens_psi0', '9.temp_psi0', '11.type'
      do is = 1, nspec
         write (1003, '(9e12.4,i9)') spec(is)%z, spec(is)%mass, &
            spec(is)%dens, spec(is)%temp, spec(is)%tprim, &
            spec(is)%fprim, spec(is)%vnew(is), &
            spec(is)%dens_psi0, spec(is)%temp_psi0, &
            spec(is)%type
      end do
      close (1003)

   end subroutine write_species_parameters_to_txt_file

!###############################################################################
!################################ FINISH SPECIES ###############################
!###############################################################################
   subroutine finish_species

      implicit none

      deallocate (spec)

      initialised_init_species = .false.

   end subroutine finish_species

!###############################################################################
!######################### MULTIBOX - RADIAL VARIATION #########################
!###############################################################################
   subroutine communicate_species_multibox(dr_m, dr_p)
   
      ! Parallelisation
      use job_manage, only: njobs
      use mp, only: job, scope, mp_abort
      use mp, only: crossdomprocs, subprocs
      use mp, only: send, receive

      implicit none

      real, optional, intent(in) :: dr_m, dr_p

      real, dimension(:), allocatable :: dens, ldens, ltemp, lfprim, ltprim
      real, dimension(:), allocatable :: temp, rdens, rtemp, rfprim, rtprim

      integer :: i
         
      !-------------------------------------------------------------------------

      ! Allocate species arrays
      allocate (dens(nspec))
      allocate (temp(nspec))
      allocate (ldens(nspec))
      allocate (ltemp(nspec))
      allocate (lfprim(nspec))
      allocate (ltprim(nspec))
      allocate (rdens(nspec))
      allocate (rtemp(nspec))
      allocate (rfprim(nspec))
      allocate (rtprim(nspec))

      ! Iterate over the jobs
      if (job == 1) then

         ! Recall that fprim and tprim are the negative gradients
         ldens = spec%dens * (1.0 - dr_m * spec%fprim)! + 0.5*dr_m**2*spec%d2ndr2)
         ltemp = spec%temp * (1.0 - dr_m * spec%tprim)! + 0.5*dr_m**2*spec%d2Tdr2)
         lfprim = (spec%fprim - dr_m * spec%d2ndr2) * (spec%dens / ldens)
         ltprim = (spec%tprim - dr_m * spec%d2Tdr2) * (spec%temp / ltemp) 
         rdens = spec%dens * (1.0 - dr_p * spec%fprim)! + 0.5*dr_p**2*spec%d2ndr2)
         rtemp = spec%temp * (1.0 - dr_p * spec%tprim)! + 0.5*dr_p**2*spec%d2Tdr2)
         rfprim = (spec%fprim - dr_p * spec%d2ndr2) * (spec%dens / rdens)
         rtprim = (spec%tprim - dr_p * spec%d2Tdr2) * (spec%temp / rtemp)

         ! Iterate over the species
         do i = 1, nspec
            if (ldens(i) < 0 .or. ltemp(i) < 0 .or. &
                rdens(i) < 0 .or. rtemp(i) < 0) then
               call mp_abort('Negative n/T encountered. Try reducing rhostar.')
            end if
         end do
         
      end if

      ! Parallelisation
      call scope(crossdomprocs)

      ! Parallelisation
      if (job == 1) then
         call send(ldens, 0, 120)
         call send(ltemp, 0, 121)
         call send(lfprim, 0, 122)
         call send(ltprim, 0, 123)
         call send(spec%dens, 0, 124)
         call send(spec%temp, 0, 125)
         call send(rdens, njobs - 1, 130)
         call send(rtemp, njobs - 1, 131)
         call send(rfprim, njobs - 1, 132)
         call send(rtprim, njobs - 1, 133)
         call send(spec%dens, njobs - 1, 134)
         call send(spec%temp, njobs - 1, 135)
      elseif (job == 0) then
         call receive(ldens, 1, 120)
         call receive(ltemp, 1, 121)
         call receive(lfprim, 1, 122)
         call receive(ltprim, 1, 123)
         call receive(dens, 1, 124)
         call receive(temp, 1, 125)
         spec%dens = ldens
         spec%temp = ltemp
         spec%fprim = lfprim
         spec%tprim = ltprim
         spec%dens_psi0 = dens
         spec%temp_psi0 = temp
      elseif (job == njobs - 1) then
         call receive(rdens, 1, 130)
         call receive(rtemp, 1, 131)
         call receive(rfprim, 1, 132)
         call receive(rtprim, 1, 133)
         call receive(dens, 1, 134)
         call receive(temp, 1, 135)
         spec%dens = rdens
         spec%temp = rtemp
         spec%fprim = rfprim
         spec%tprim = rtprim
         spec%dens_psi0 = dens
         spec%temp_psi0 = temp
      end if

      ! Parallelisation
      call scope(subprocs)

      ! Deallocate arrays
      deallocate (dens)
      deallocate (temp)
      deallocate (ldens)
      deallocate (ltemp)
      deallocate (lfprim)
      deallocate (ltprim)
      deallocate (rdens)
      deallocate (rtemp)
      deallocate (rfprim)
      deallocate (rtprim)

   end subroutine communicate_species_multibox

end module grids_species
