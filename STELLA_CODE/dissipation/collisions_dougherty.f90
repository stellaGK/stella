!###############################################################################
!                    Dougherty model Fokker-Planck operator                     
!###############################################################################
! 
! This module adds collisions to the gyrokinetic equation, based on the Dougherty 
! model Fokker-Planck operator: pitch-angle scattering and energy diffusion with
! the same collision frequency, a finite-Larmor-radius (classical diffusion)
! term, and the momentum and energy restoring terms (momentum_conservation and
! energy_conservation). It only has collisions between particles of the same
! species (it uses spec(is)%nu(is)). The vpa and mu parts can be left out with
! include_vpa_operator and include_mu_operator in <collisions_dougherty> (called
! vpa_operator and mu_operator before Nov 2026, and in this module).
! 
! Two algorithms:
!   explicit (advance_collisions_dougherty_explicit): the operator is applied to
!      h and added to the right-hand side of the gyrokinetic equation; the only
!      collision operator that supports radial_variation;
!   implicit (advance_collisions_dougherty_implicit, the default): the vpa part
!      (advance_vpadiff_implicit) and the mu part (advance_mudiff_implicit) are
!      solved one after the other as tridiagonal systems on kxkyz_lo, with the
!      potential and the conservation terms from response matrices built in
!      init_vpadiff_conserve and init_mudiff_conserve.
! 
! TODO - Split up in smaller modules; the vpa and mu routines are near copies
! 
!###############################################################################
module collisions_dougherty

   implicit none

   ! Make routines available to other modules
   public :: read_parameters_dougherty
   public :: init_collisions_dougherty
   public :: finish_collisions_dougherty
   public :: advance_collisions_dougherty_explicit
   public :: advance_collisions_dougherty_implicit

   private

   ! Parameters
   logical :: vpa_operator, mu_operator
   logical :: momentum_conservation, energy_conservation
   integer :: nresponse_vpa = 1
   integer :: nresponse_mu = 1
   real, dimension(:, :), allocatable :: aa_vpa, bb_vpa, cc_vpa
   real, dimension(:, :, :), allocatable :: aa_mu, cc_mu
   real, dimension(:, :), allocatable :: bb_mu
   complex, dimension(:, :, :), allocatable :: vpadiff_response
   integer, dimension(:, :), allocatable :: vpadiff_idx
   complex, dimension(:, :, :), allocatable :: mudiff_response
   integer, dimension(:, :), allocatable :: mudiff_idx
   complex, dimension(:, :, :), allocatable :: vpadiff_zf_response
   integer, dimension(:, :), allocatable :: vpadiff_zf_idx
   real, dimension(:, :), allocatable :: energy_offset_vpa, energy_offset_mu
   complex, dimension(:, :, :), allocatable :: mudiff_zf_response
   integer, dimension(:, :), allocatable :: mudiff_zf_idx

   ! Set once the collision model has been built; reset by finish_collisions_dougherty
   logical :: initialised_dougherty = .false.

contains

!###############################################################################
!################################ READ PARAMETERS ##############################
!###############################################################################

   !****************************************************************************
   !                               Read input file                              
   !****************************************************************************
   subroutine read_parameters_dougherty(include_electron_ion_collisions, collisions_implicit)

      use mp, only: broadcast
      use namelist_dissipation, only: read_namelist_collisions_dougherty

      implicit none

      ! The electron-ion collisions through nu_ee (1 + Z_eff) are kept in dissipation_and_collisions.f90, since the
      ! species module, which sets the collision frequencies, needs them; it comes in with its old name ecoll_zeff
      ! in &dissipation_and_collisions_options
      logical, intent(in out) :: include_electron_ion_collisions

      ! Whether the implicit (default) or explicit algorithm is used, kept in dissipation_and_collisions.f90
      logical, intent(out) :: collisions_implicit

      !-------------------------------------------------------------------------

      ! Read collisions namelist from input file
      call read_namelist_collisions_dougherty(momentum_conservation, energy_conservation, vpa_operator, mu_operator, &
         include_electron_ion_collisions, collisions_implicit)

      ! Broadcast the parameters to all processors
      call broadcast(momentum_conservation)
      call broadcast(energy_conservation)
      call broadcast(vpa_operator)
      call broadcast(mu_operator)

   end subroutine read_parameters_dougherty

!###############################################################################
!########################## INITIALISE COLLISION MODEL #########################
!###############################################################################

   !****************************************************************************
   !                       Initialise the collision model                       
   !****************************************************************************
   subroutine init_collisions_dougherty(collisions_implicit, cfl_dt_collisions)

      use grids_species, only: spec, nspec
      use grids_velocity, only: nvpa, nmu, vpa, dvpa, dmu
      use grids_velocity, only: mu_cell, dmu_cell, wgts_mu_bare
      use grids_z, only: nzgrid
      use geometry, only: bmag
      use arrays, only: kperp2

      implicit none

      ! Arguments
      logical, intent(in) :: collisions_implicit
      real, intent(out) :: cfl_dt_collisions

      ! Local variables
      integer :: is, iv, imu, iz, ia
      real :: kfac, rate_vpa, rate_mu, rate_flr, row, mm, m0, mp

      !----------------------------------------------------------------------

      ! Do not return early if <initialised_dougherty> is set: the implicit matrices are
      ! (1 - code_dt*nu*L), and the conservation response matrices are built from them,
      ! so they must be rebuilt whenever code_dt changes. reset_dt() clears the outer
      ! <initialised_collisions> flag and calls init_collisions() for exactly this reason.
      initialised_dougherty = .true.

      call init_energy_offsets

      ! Initialise implicit collision scheme
      if (collisions_implicit) then
         if (vpa_operator) then
            call init_vpadiff_matrix
            call init_vpadiff_conserve
         end if
         if (mu_operator) then
            call init_mudiff_matrix
            call init_mudiff_conserve
         end if
         
      ! Initialise explicit collision scheme
      else
         ! The explicit time advance is stable if code_dt * |lambda| < 2 for every eigenvalue
         ! lambda of the collision operator (forward Euler; the Runge-Kutta schemes are at least
         ! as stable for real negative eigenvalues). The vpa operator, the mu operator and the
         ! classical (gyro-)diffusion act on the same h, so their rates add: bound |lambda| by the
         ! largest row sum of the operator applied in <advance_collisions_dougherty_explicit>
         ! (Gershgorin). Separate limits for the vpa and mu operators allowed time steps for
         ! which the sum is unstable.
         ia = 1
         kfac = 0.0
         if (mu_operator) kfac = kfac + 0.5
         if (vpa_operator) kfac = kfac + 0.5

         ! Rows of <vpa_differential_operator> (tfac = 1)
         rate_vpa = 0.0
         if (vpa_operator) then
            do iv = 2, nvpa - 1
               row = (0.5 * abs(1.0 / dvpa + vpa(iv + 1)) + 1.0 / dvpa + 0.5 * abs(1.0 / dvpa - vpa(iv - 1))) / dvpa
               rate_vpa = max(rate_vpa, row)
            end do
         end if

         ! Rows of <mu_differential_operator> (tfac = 1)
         rate_mu = 0.0
         if (mu_operator) then
            do iz = -nzgrid, nzgrid
               do imu = 2, nmu - 1
                  mm = mu_cell(imu - 1) * (1.0 / (bmag(ia, iz) * dmu(imu - 1)) - 1.0) / wgts_mu_bare(imu)
                  m0 = -(mu_cell(imu) / dmu(imu) + mu_cell(imu - 1) / dmu(imu - 1)) &
                       / (wgts_mu_bare(imu) * bmag(ia, iz)) + dmu_cell(imu) / wgts_mu_bare(imu)
                  mp = mu_cell(imu) * (1.0 / (bmag(ia, iz) * dmu(imu)) + 1.0) / wgts_mu_bare(imu)
                  rate_mu = max(rate_mu, abs(mm) + abs(m0) + abs(mp))
               end do
            end do
         end if

         ! The classical (gyro-)diffusion, 0.5 * kfac * kperp^2 (smz/B)^2, differs per species
         cfl_dt_collisions = huge(0.0)
         do is = 1, nspec
            rate_flr = 0.5 * kfac * maxval(kperp2) * (spec(is)%smz / minval(bmag))**2
            cfl_dt_collisions = min(cfl_dt_collisions, &
               2.0 / max(maxval(spec(is)%nu) * (rate_vpa + rate_mu + rate_flr), epsilon(0.0)))
         end do
      end if
      
   end subroutine init_collisions_dougherty

   !****************************************************************************
   !        Offsets of the energy factor of the energy conservation terms
   !****************************************************************************
   ! The energy conservation terms are proportional to J0 F0 (v_par^2 - 1/2 + v_perp^2 - 1). On the velocity grid,
   ! the integrals of F0 (v_par^2 - 1/2) and F0 (v_perp^2 - 1) are not exactly zero, so these terms changed the
   ! density. With kinetic electrons, the electron density changed by about 1e-6 per time step on the default mu
   ! grid and 4e-4 on the equally spaced mu grid (nu_ee = 13, dt = 0.01), which quasineutrality amplifies by
   ! 1/(k_perp rho_i)^2, so that collisions alone were unstable (Dec 2026). Use the averages of v_par^2 and v_perp^2
   ! over F0 on the grid instead of 1/2 and 1, so that the factor has no density for J0 = 1; the density due to J0
   ! (finite Larmor radius) is kept. The integrals use the vpa weights of the collision operator (dvpa/sqrt(pi)),
   ! for which the vpa operator conserves the density.
   !****************************************************************************
   subroutine init_energy_offsets

      use constants, only: pi
      use grids_species, only: nspec
      use grids_z, only: nzgrid
      use grids_velocity, only: vpa, dvpa, vperp2, maxwell_vpa, maxwell_mu, wgts_mu

      implicit none

      ! Local variables
      integer :: iz, is, ia
      real :: dens_vpa, dens_mu

      !----------------------------------------------------------------------

      ia = 1
      if (.not. allocated(energy_offset_vpa)) allocate (energy_offset_vpa(-nzgrid:nzgrid, nspec))
      if (.not. allocated(energy_offset_mu)) allocate (energy_offset_mu(-nzgrid:nzgrid, nspec))

      do is = 1, nspec
         dens_vpa = sum(maxwell_vpa(:, is)) * dvpa / sqrt(pi)
         do iz = -nzgrid, nzgrid
            dens_mu = sum(wgts_mu(ia, iz, :) * maxwell_mu(ia, iz, :, is))
            energy_offset_vpa(iz, is) = sum(vpa**2 * maxwell_vpa(:, is)) * dvpa / sqrt(pi) / dens_vpa
            energy_offset_mu(iz, is) = sum(wgts_mu(ia, iz, :) * vperp2(ia, iz, :) * maxwell_mu(ia, iz, :, is)) / dens_mu
         end do
      end do

   end subroutine init_energy_offsets

   !****************************************************************************
   !                                      Title
   !****************************************************************************
   subroutine init_vpadiff_matrix

      use grids_time, only: code_dt
      use grids_species, only: nspec, spec
      use grids_velocity, only: dvpa, vpa, nvpa
      use parallelisation_layouts, only: kxkyz_lo
      use parallelisation_layouts, only: iky_idx, ikx_idx, iz_idx, is_idx
      use geometry, only: bmag
      use arrays, only: kperp2

      implicit none

      ! Local variables
      integer :: ikxkyz, iky, ikx, iz, is
      integer :: ia

      !----------------------------------------------------------------------

      ! Allocate arrays
      if (.not. allocated(aa_vpa)) allocate (aa_vpa(nvpa, nspec))
      if (.not. allocated(bb_vpa)) allocate (bb_vpa(nvpa, kxkyz_lo%llim_proc:kxkyz_lo%ulim_alloc))
      if (.not. allocated(cc_vpa)) allocate (cc_vpa(nvpa, nspec))

      ! Deal with boundary points (no flux through +/- vpa_max, see vpa_differential_operator)
      aa_vpa(1, :) = 0.0; cc_vpa(nvpa, :) = 0.0
      
      ! 2nd order centered differences for d/dvpa (1/2 dh/dvpa + vpa h)
      do is = 1, nspec
         aa_vpa(2:, is) = -code_dt * spec(is)%nu(is) * 0.5 * (1.0 / dvpa - vpa(:nvpa - 1)) / dvpa
         cc_vpa(:nvpa - 1, is) = -code_dt * spec(is)%nu(is) * 0.5 * (1.0 / dvpa + vpa(2:)) / dvpa
      end do

      ia = 1
      !$omp parallel do default(none) &
      !$omp firstprivate(kxkyz_lo, ia, nvpa) &
      !$omp private(ikxkyz, iky, ikx, iz, is) &
      !$omp shared(bb_vpa, code_dt, spec, kperp2, bmag, dvpa, vpa)
      do ikxkyz = kxkyz_lo%llim_proc, kxkyz_lo%ulim_proc
         iky = iky_idx(kxkyz_lo, ikxkyz)
         ikx = ikx_idx(kxkyz_lo, ikxkyz)
         iz = iz_idx(kxkyz_lo, ikxkyz)
         is = is_idx(kxkyz_lo, ikxkyz)
         bb_vpa(:, ikxkyz) = 1.0 + code_dt * spec(is)%nu(is) &
            * (0.25 * kperp2(iky, ikx, ia, iz) * (spec(is)%smz / bmag(ia, iz))**2 + 1./dvpa**2)
         bb_vpa(1, ikxkyz) = 1.0 + code_dt * spec(is)%nu(is) &
            * (0.25 * kperp2(iky, ikx, ia, iz) * (spec(is)%smz / bmag(ia, iz))**2 + 0.5 * (1.0 / dvpa - vpa(1)) / dvpa)
         bb_vpa(nvpa, ikxkyz) = 1.0 + code_dt * spec(is)%nu(is) &
            * (0.25 * kperp2(iky, ikx, ia, iz) * (spec(is)%smz / bmag(ia, iz))**2 + 0.5 * (1.0 / dvpa + vpa(nvpa)) / dvpa)
      end do
      !$omp end parallel do

   end subroutine init_vpadiff_matrix

   !****************************************************************************
   !                                      Title
   !****************************************************************************
   subroutine init_mudiff_matrix

      use grids_time, only: code_dt
      use grids_species, only: nspec, spec
      use grids_z, only: nzgrid
      use geometry, only: bmag
      use grids_velocity, only: dmu, nmu
      use grids_velocity, only: dmu_cell, mu_cell, wgts_mu_bare
      use parallelisation_layouts, only: kxkyz_lo
      use parallelisation_layouts, only: iky_idx, ikx_idx, iz_idx, is_idx
      use arrays, only: kperp2

      implicit none

      ! Local variables
      integer :: ikxkyz, iky, ikx, iz, is
      integer :: ia

      !----------------------------------------------------------------------

      ! Allocate arrays
      if (.not. allocated(aa_mu)) allocate (aa_mu(-nzgrid:nzgrid, nmu, nspec))
      if (.not. allocated(bb_mu)) allocate (bb_mu(nmu, kxkyz_lo%llim_proc:kxkyz_lo%ulim_alloc))
      if (.not. allocated(cc_mu)) allocate (cc_mu(-nzgrid:nzgrid, nmu, nspec))

      ia = 1

      ! Deal with boundary points (BC is f(mu)=0 beyond mu_max and collision operator vanishes for mu -> 0)
      aa_mu(:, 1, :) = 0.0; cc_mu(:, nmu, :) = 0.0
      
      ! 2nd order centered differences for dt * nu * d/dmu (mu/B*dh/dmu + 2*mu*h)
      do is = 1, nspec
         do iz = -nzgrid, nzgrid
            aa_mu(iz, 2:, is) = -code_dt * spec(is)%nu(is) * mu_cell(:nmu - 1) * (1.0 / (bmag(ia, iz) * dmu) - 1.0) / wgts_mu_bare(2:)
            cc_mu(iz, :nmu - 1, is) = -code_dt * spec(is)%nu(is) * mu_cell(:nmu - 1) * (1.0 / (bmag(ia, iz) * dmu) + 1.0) / wgts_mu_bare(:nmu - 1)
         end do
      end do

      ! 1st derivative here is  2 d/dmu( mu h) -> (mu(i+1/2)h(i+1/2) - mu(i-1/2)h(i-1/2))/(mu(i+1/2)-mu(i-1/2))
      ! where h(i+1/2) = 0.5*[h(i+1)+h(i)] and mu(i+1/2) = 0.5*(mu(i+1)+mu(i))
      ! 2nd derivative here is d/dmu ( mu dh/dmu ) = (mu(i+1/2)h'(i+1/2) - mu(i-1/2)h'(i-1/2))/(mu(i+1/2)-mu(i-1/2))
      ! where h'(i+1/2) = (h(i+1)-h(i))/(mu(i+1)-mu(i))
      ! left  endpoint i=1   -> mu(i-1/2) = 0
      ! right endpoint i=nmu -> h(i+1/2) = h'(i+1/2) = 0 (these are the two boundary conditions)
      !$omp parallel do default(none) &
      !$omp firstprivate(kxkyz_lo, ia, nmu) &
      !$omp private(ikxkyz, iky, ikx, iz, is) &
      !$omp shared(bb_mu, code_dt, spec, kperp2, bmag, dmu, dmu_cell, mu_cell, wgts_mu_bare)
      do ikxkyz = kxkyz_lo%llim_proc, kxkyz_lo%ulim_proc
         iky = iky_idx(kxkyz_lo, ikxkyz)
         ikx = ikx_idx(kxkyz_lo, ikxkyz)
         iz = iz_idx(kxkyz_lo, ikxkyz)
         is = is_idx(kxkyz_lo, ikxkyz)
         bb_mu(1, ikxkyz) = 1.0 + code_dt * spec(is)%nu(is) &
             * (0.25 * kperp2(iky, ikx, ia, iz) * (spec(is)%smz / bmag(ia, iz))**2 &
                + dmu_cell(1) * (1.0 / (dmu(1) * bmag(ia, iz)) - 1.0) / wgts_mu_bare(1))
         bb_mu(2:nmu - 1, ikxkyz) = 1.0 + code_dt * spec(is)%nu(is) &
            * (0.25 * kperp2(iky, ikx, ia, iz) * (spec(is)%smz / bmag(ia, iz))**2 &
               + (mu_cell(2:nmu - 1) / dmu(2:) + mu_cell(:nmu - 2) / dmu(:nmu - 2)) &
               / (wgts_mu_bare(2:nmu - 1) * bmag(ia, iz)) - dmu_cell(2:nmu - 1) / wgts_mu_bare(2:nmu - 1))
         bb_mu(nmu, ikxkyz) = 1.0 + code_dt * spec(is)%nu(is) &
            * (0.25 * kperp2(iky, ikx, ia, iz) * (spec(is)%smz / bmag(ia, iz))**2 &
               + mu_cell(nmu - 1) * (1.0 / (dmu(nmu - 1) * bmag(ia, iz)) + 1.0) / wgts_mu_bare(nmu))
      end do
      !$omp end parallel do

   end subroutine init_mudiff_matrix

   !****************************************************************************
   !                                      Title
   !****************************************************************************
   subroutine init_vpadiff_conserve

      use mp, only: sum_allreduce
      use calculations_finite_differences, only: tridag
      use linear_solve, only: lu_decomposition, lu_inverse
      use grids_time, only: code_dt
      use grids_species, only: nspec, spec, has_electron_species
      use grids_z, only: nzgrid, ntubes
      use grids_velocity, only: ztmax, maxwell_vpa, maxwell_mu
      use grids_velocity, only: nmu, vpa, vperp2
      use grids_velocity, only: set_vpa_weights
      use grids_kxky, only: naky, nakx
      use grids_kxky, only: zonal_mode
      use parallelisation_layouts, only: kxkyz_lo
      use parallelisation_layouts, only: iky_idx, ikx_idx, iz_idx, it_idx, is_idx
      use geometry, only: dl_over_b
      use arrays_distribution_function, only: gvmu
      use arrays_gyro_averages, only: aj0v
      use field_equations_fluxtube, only: advance_fields_fluxtube_using_field_equations
      use field_equations_collisions, only: get_fields_by_spec
      use arrays, only: efac, denominator_fields_h
      use grids_species, only: adiabatic_option_switch
      use grids_species, only: adiabatic_option_fieldlineavg

      implicit none

      ! Local variables
      integer :: ikxkyz, iky, ikx, iz, it, is, ia
      integer :: imu
      integer :: idx
      logical :: conservative_wgts
      real :: dum2
      complex, dimension(:, :, :, :), allocatable :: dum1
      complex, dimension(:, :, :, :), allocatable :: dum3
      complex, dimension(:, :, :, :, :), allocatable :: field
      complex, dimension(:, :), allocatable :: temp_mat

      !----------------------------------------------------------------------

      ia = 1

      nresponse_vpa = 1
      
      if (momentum_conservation) nresponse_vpa = nresponse_vpa + nspec
      if (energy_conservation) nresponse_vpa = nresponse_vpa + nspec

      if (.not. allocated(vpadiff_response)) then
         allocate (vpadiff_response(nresponse_vpa, nresponse_vpa, kxkyz_lo%llim_proc:kxkyz_lo%ulim_alloc))
         allocate (vpadiff_idx(nresponse_vpa, kxkyz_lo%llim_proc:kxkyz_lo%ulim_alloc))
      end if

      ! Zero on every call, since this routine is called again from reset_dt() and the
      ! response matrix is LU-factorised in place, so the previous factors must not be kept
      vpadiff_response = 0.

      if (.not. has_electron_species(spec) .and. adiabatic_option_switch == adiabatic_option_fieldlineavg) then
         if (.not. allocated(vpadiff_zf_response)) then
            allocate (vpadiff_zf_response(nresponse_vpa, nresponse_vpa, nakx))
            vpadiff_zf_response = 0.
            allocate (vpadiff_zf_idx(nresponse_vpa, nakx))
         end if
      end if

      ! Allocate temporary arrays
      allocate (dum1(naky, nakx, -nzgrid:nzgrid, ntubes))
      allocate (dum3(naky, nakx, -nzgrid:nzgrid, ntubes))
      allocate (field(naky, nakx, -nzgrid:nzgrid, ntubes, nspec))

      ! Set wgts to be equally spaced to ensure exact conservation properties
      conservative_wgts = .true.
      call set_vpa_weights(conservative_wgts)

      do ikxkyz = kxkyz_lo%llim_proc, kxkyz_lo%ulim_proc
         iky = iky_idx(kxkyz_lo, ikxkyz)
         ikx = ikx_idx(kxkyz_lo, ikxkyz)
         iz = iz_idx(kxkyz_lo, ikxkyz)
         is = is_idx(kxkyz_lo, ikxkyz)
         do imu = 1, nmu
            gvmu(:, imu, ikxkyz) = ztmax(:, is) * maxwell_mu(1, iz, imu, is) * aj0v(imu, ikxkyz)
            call tridag(1, aa_vpa(:, is), bb_vpa(:, ikxkyz), cc_vpa(:, is), gvmu(:, imu, ikxkyz))
         end do
      end do

      ! gvmu contains dhs/dphi
      ! for phi equation, need 1-P[dhs/dphi]
      ! for upar equations, need -Us[dhs/dphi]
      ! for energy conservation, need -Qs[dhs/dphi]
      call advance_fields_fluxtube_using_field_equations(gvmu, field(:, :, :, :, 1), dum1, dum3, dist='h', skip_fsa=.true.)

      do ikxkyz = kxkyz_lo%llim_proc, kxkyz_lo%ulim_proc
         iky = iky_idx(kxkyz_lo, ikxkyz)
         ikx = ikx_idx(kxkyz_lo, ikxkyz)
         iz = iz_idx(kxkyz_lo, ikxkyz)
         it = it_idx(kxkyz_lo, ikxkyz)
         vpadiff_response(1, 1, ikxkyz) = 1.0 - field(iky, ikx, iz, it, 1)
      end do
      idx = 2
      if (momentum_conservation) then
         call get_upar(gvmu, field)
         do ikxkyz = kxkyz_lo%llim_proc, kxkyz_lo%ulim_proc
            iky = iky_idx(kxkyz_lo, ikxkyz)
            ikx = ikx_idx(kxkyz_lo, ikxkyz)
            iz = iz_idx(kxkyz_lo, ikxkyz)
            it = it_idx(kxkyz_lo, ikxkyz)
            vpadiff_response(idx:idx + nspec - 1, 1, ikxkyz) = -field(iky, ikx, iz, it, :)
         end do
         idx = idx + nspec
      end if
      if (energy_conservation) then
         call get_temp(gvmu, field)
         do ikxkyz = kxkyz_lo%llim_proc, kxkyz_lo%ulim_proc
            iky = iky_idx(kxkyz_lo, ikxkyz)
            ikx = ikx_idx(kxkyz_lo, ikxkyz)
            iz = iz_idx(kxkyz_lo, ikxkyz)
            it = it_idx(kxkyz_lo, ikxkyz)
            vpadiff_response(idx:idx + nspec - 1, 1, ikxkyz) = -field(iky, ikx, iz, it, :)
         end do
      end if
      idx = 2

      if (momentum_conservation) then
         do ikxkyz = kxkyz_lo%llim_proc, kxkyz_lo%ulim_proc
            iz = iz_idx(kxkyz_lo, ikxkyz)
            is = is_idx(kxkyz_lo, ikxkyz)
            do imu = 1, nmu
               gvmu(:, imu, ikxkyz) = 2.*code_dt * spec(is)%nu(is) * vpa * aj0v(imu, ikxkyz) * maxwell_vpa(:, is) * maxwell_mu(1, iz, imu, is)
               call tridag(1, aa_vpa(:, is), bb_vpa(:, ikxkyz), cc_vpa(:, is), gvmu(:, imu, ikxkyz))
            end do
         end do
         ! gvmu now contains dhs/dupars
         ! need to get -Ps[dhs/dupars] for phi equation
         ! need to get 1-Us[dhs/dupars] for momentum conservation
         ! need to get -Qs[dhs/dupars] for energy conservation
         call get_fields_by_spec(gvmu, field, skip_fsa=.true.)
         do ikxkyz = kxkyz_lo%llim_proc, kxkyz_lo%ulim_proc
            iky = iky_idx(kxkyz_lo, ikxkyz)
            ikx = ikx_idx(kxkyz_lo, ikxkyz)
            iz = iz_idx(kxkyz_lo, ikxkyz)
            it = it_idx(kxkyz_lo, ikxkyz)
            vpadiff_response(1, idx:idx + nspec - 1, ikxkyz) = -field(iky, ikx, iz, it, :)
         end do

         call get_upar(gvmu, field)
         do ikxkyz = kxkyz_lo%llim_proc, kxkyz_lo%ulim_proc
            iky = iky_idx(kxkyz_lo, ikxkyz)
            ikx = ikx_idx(kxkyz_lo, ikxkyz)
            iz = iz_idx(kxkyz_lo, ikxkyz)
            it = it_idx(kxkyz_lo, ikxkyz)
            do is = 1, nspec
               vpadiff_response(idx + is - 1, idx + is - 1, ikxkyz) = 1.0 - field(iky, ikx, iz, it, is)
            end do
         end do

         if (energy_conservation) then
            call get_temp(gvmu, field)
            do ikxkyz = kxkyz_lo%llim_proc, kxkyz_lo%ulim_proc
               iky = iky_idx(kxkyz_lo, ikxkyz)
               ikx = ikx_idx(kxkyz_lo, ikxkyz)
               iz = iz_idx(kxkyz_lo, ikxkyz)
               it = it_idx(kxkyz_lo, ikxkyz)
               do is = 1, nspec
                  vpadiff_response(idx + is + nspec - 1, idx + is - 1, ikxkyz) = -field(iky, ikx, iz, it, is)
               end do
            end do
         end if
         idx = idx + nspec
      end if

      if (energy_conservation) then
         do ikxkyz = kxkyz_lo%llim_proc, kxkyz_lo%ulim_proc
            iz = iz_idx(kxkyz_lo, ikxkyz)
            is = is_idx(kxkyz_lo, ikxkyz)
            do imu = 1, nmu
               gvmu(:, imu, ikxkyz) = 2.*code_dt * spec(is)%nu(is) * (vpa**2 + vperp2(1, iz, imu) - energy_offset_vpa(iz, is) - energy_offset_mu(iz, is)) &
                                      * aj0v(imu, ikxkyz) * maxwell_vpa(:, is) * maxwell_mu(1, iz, imu, is)
               call tridag(1, aa_vpa(:, is), bb_vpa(:, ikxkyz), cc_vpa(:, is), gvmu(:, imu, ikxkyz))
            end do
         end do
         ! gvmu now contains dhs/dQs
         ! need to get -Ps[dhs/dQs] for phi equation
         ! need to get 1-Us[dhs/dQs] for momentum conservation
         ! need to get -Qs[dhs/dQs] for energy conservation
         call get_fields_by_spec(gvmu, field, skip_fsa=.true.)
         do ikxkyz = kxkyz_lo%llim_proc, kxkyz_lo%ulim_proc
            iky = iky_idx(kxkyz_lo, ikxkyz)
            ikx = ikx_idx(kxkyz_lo, ikxkyz)
            iz = iz_idx(kxkyz_lo, ikxkyz)
            it = it_idx(kxkyz_lo, ikxkyz)
            vpadiff_response(1, idx:idx + nspec - 1, ikxkyz) = -field(iky, ikx, iz, it, :)
         end do

         if (momentum_conservation) then
            call get_upar(gvmu, field)
            do ikxkyz = kxkyz_lo%llim_proc, kxkyz_lo%ulim_proc
               iky = iky_idx(kxkyz_lo, ikxkyz)
               ikx = ikx_idx(kxkyz_lo, ikxkyz)
               iz = iz_idx(kxkyz_lo, ikxkyz)
               it = it_idx(kxkyz_lo, ikxkyz)
               do is = 1, nspec
                  vpadiff_response(idx + is - 1 - nspec, idx + is - 1, ikxkyz) = -field(iky, ikx, iz, it, is)
               end do
            end do
         end if

         call get_temp(gvmu, field)
         do ikxkyz = kxkyz_lo%llim_proc, kxkyz_lo%ulim_proc
            iky = iky_idx(kxkyz_lo, ikxkyz)
            ikx = ikx_idx(kxkyz_lo, ikxkyz)
            iz = iz_idx(kxkyz_lo, ikxkyz)
            it = it_idx(kxkyz_lo, ikxkyz)
            do is = 1, nspec
               vpadiff_response(idx + is - 1, idx + is - 1, ikxkyz) = 1.0 - field(iky, ikx, iz, it, is)
            end do
         end do
      end if

      ! Now get LU decomposition for vpadiff_response
      do ikxkyz = kxkyz_lo%llim_proc, kxkyz_lo%ulim_proc
         call lu_decomposition(vpadiff_response(:, :, ikxkyz), vpadiff_idx(:, ikxkyz), dum2)
      end do

      ! If electrons are adiabatic, compute the matrices for the flux-surface-average
      if (.not. has_electron_species(spec) .and. zonal_mode(1) &
          .and. adiabatic_option_switch == adiabatic_option_fieldlineavg) then
         allocate (temp_mat(nresponse_vpa, nresponse_vpa))
         vpadiff_zf_response = 0.0
         do ikxkyz = kxkyz_lo%llim_proc, kxkyz_lo%ulim_proc
            iky = iky_idx(kxkyz_lo, ikxkyz)
            ikx = ikx_idx(kxkyz_lo, ikxkyz)
            iz = iz_idx(kxkyz_lo, ikxkyz)
            it = it_idx(kxkyz_lo, ikxkyz)
            if (iky /= 1 .or. it /= 1) cycle

            ! Calculate inverse of vpadiff_response
            call lu_inverse(vpadiff_response(:, :, ikxkyz), vpadiff_idx(:, ikxkyz), temp_mat)

            ! Calculate -inv(vpadiff_response).Q, where Q has a single entry
            do idx = 1, nresponse_vpa
               vpadiff_zf_response(idx, 1, ikx) = vpadiff_zf_response(idx, 1, ikx) &
                                                  - temp_mat(idx, 1) * (efac / denominator_fields_h) * dl_over_b(ia, iz)
            end do
         end do

         ! Finish the flux surface average
         call sum_allreduce(vpadiff_zf_response)

         ! Calculate 1 - fsa(inv(vpadiff_response).Q)
         do idx = 1, nresponse_vpa
            vpadiff_zf_response(idx, idx, :) = vpadiff_zf_response(idx, idx, :) + 1.0
         end do

         do ikx = 1, nakx
            call lu_decomposition(vpadiff_zf_response(:, :, ikx), vpadiff_zf_idx(:, ikx), dum2)
         end do

         deallocate (temp_mat)
      end if

      ! Reset wgts to default setting
      conservative_wgts = .false.
      call set_vpa_weights(conservative_wgts)

      ! Deallocate temporary arrays
      deallocate (dum1, dum3, field)

   end subroutine init_vpadiff_conserve

   !****************************************************************************
   !                                      Title
   !****************************************************************************
   subroutine init_mudiff_conserve

      use mp, only: sum_allreduce
      use calculations_finite_differences, only: tridag
      use linear_solve, only: lu_decomposition, lu_inverse
      use grids_time, only: code_dt
      use grids_species, only: nspec, spec, has_electron_species
      use grids_z, only: nzgrid, ntubes
      use grids_velocity, only: ztmax, maxwell_vpa, maxwell_mu
      use grids_velocity, only: nvpa, vpa, vperp2
      use grids_kxky, only: naky, nakx
      use grids_kxky, only: zonal_mode
      use geometry, only: dl_over_b, bmag
      use parallelisation_layouts, only: kxkyz_lo
      use parallelisation_layouts, only: iky_idx, ikx_idx, iz_idx, it_idx, is_idx
      use arrays_distribution_function, only: gvmu
      use arrays, only: kperp2
      use arrays_gyro_averages, only: aj0v, aj1v
      use field_equations_fluxtube, only: advance_fields_fluxtube_using_field_equations
      use field_equations_collisions, only: get_fields_by_spec
      use arrays, only: efac, denominator_fields_h
      use grids_species, only: adiabatic_option_switch
      use grids_species, only: adiabatic_option_fieldlineavg

      implicit none

      ! Local variables
      integer :: ikxkyz, iky, ikx, iz, it, is, ia
      integer :: iv
      integer :: idx
      real :: dum2
      complex, dimension(:, :), allocatable :: temp_mat
      complex, dimension(:, :, :, :), allocatable :: dum1, dum3
      complex, dimension(:, :, :, :, :), allocatable :: field

      !----------------------------------------------------------------------

      ia = 1

      nresponse_mu = 1
      if (momentum_conservation) nresponse_mu = nresponse_mu + nspec
      if (energy_conservation) nresponse_mu = nresponse_mu + nspec

      if (.not. allocated(mudiff_response)) then
         allocate (mudiff_response(nresponse_mu, nresponse_mu, kxkyz_lo%llim_proc:kxkyz_lo%ulim_alloc))
         allocate (mudiff_idx(nresponse_mu, kxkyz_lo%llim_proc:kxkyz_lo%ulim_alloc))
      end if

      ! Zero on every call, since this routine is called again from reset_dt() and the
      ! response matrix is LU-factorised in place, so the previous factors must not be kept
      mudiff_response = 0.

      if (.not. has_electron_species(spec) .and. adiabatic_option_switch == adiabatic_option_fieldlineavg) then
         if (.not. allocated(mudiff_zf_response)) then
            allocate (mudiff_zf_response(nresponse_mu, nresponse_mu, nakx))
            mudiff_zf_response = 0.
            allocate (mudiff_zf_idx(nresponse_mu, nakx))
         end if
      end if

      ! Allocate temporary arrays
      allocate (dum1(naky, nakx, -nzgrid:nzgrid, ntubes))
      allocate (dum3(naky, nakx, -nzgrid:nzgrid, ntubes))
      allocate (field(naky, nakx, -nzgrid:nzgrid, ntubes, nspec))

      do ikxkyz = kxkyz_lo%llim_proc, kxkyz_lo%ulim_proc
         iky = iky_idx(kxkyz_lo, ikxkyz)
         ikx = ikx_idx(kxkyz_lo, ikxkyz)
         iz = iz_idx(kxkyz_lo, ikxkyz)
         is = is_idx(kxkyz_lo, ikxkyz)
         do iv = 1, nvpa
            gvmu(iv, :, ikxkyz) = ztmax(iv, is) * maxwell_mu(1, iz, :, is) * aj0v(:, ikxkyz)
            call tridag(1, aa_mu(iz, :, is), bb_mu(:, ikxkyz), cc_mu(iz, :, is), gvmu(iv, :, ikxkyz))
         end do
      end do

      ! gvmu contains dhs/dphi
      ! for phi equation, need 1-P[dhs/dphi]
      ! for uperp equations, need -Us[dhs/dphi]
      ! for energy conservation, need -Qs[dhs/dphi]
      call advance_fields_fluxtube_using_field_equations(gvmu, field(:, :, :, :, 1), dum1, dum3, dist='h', skip_fsa=.true.)

      do ikxkyz = kxkyz_lo%llim_proc, kxkyz_lo%ulim_proc
         iky = iky_idx(kxkyz_lo, ikxkyz)
         ikx = ikx_idx(kxkyz_lo, ikxkyz)
         iz = iz_idx(kxkyz_lo, ikxkyz)
         it = it_idx(kxkyz_lo, ikxkyz)
         mudiff_response(1, 1, ikxkyz) = 1.0 - field(iky, ikx, iz, it, 1)
      end do
      idx = 2
      if (momentum_conservation) then
         call get_uperp(gvmu, field)
         do ikxkyz = kxkyz_lo%llim_proc, kxkyz_lo%ulim_proc
            iky = iky_idx(kxkyz_lo, ikxkyz)
            ikx = ikx_idx(kxkyz_lo, ikxkyz)
            iz = iz_idx(kxkyz_lo, ikxkyz)
            it = it_idx(kxkyz_lo, ikxkyz)
            mudiff_response(idx:idx + nspec - 1, 1, ikxkyz) = -field(iky, ikx, iz, it, :)
         end do
         idx = idx + nspec
      end if
      if (energy_conservation) then
         call get_temp_mu(gvmu, field)
         do ikxkyz = kxkyz_lo%llim_proc, kxkyz_lo%ulim_proc
            iky = iky_idx(kxkyz_lo, ikxkyz)
            ikx = ikx_idx(kxkyz_lo, ikxkyz)
            iz = iz_idx(kxkyz_lo, ikxkyz)
            it = it_idx(kxkyz_lo, ikxkyz)
            mudiff_response(idx:idx + nspec - 1, 1, ikxkyz) = -field(iky, ikx, iz, it, :)
         end do
      end if
      idx = 2

      if (momentum_conservation) then
         do ikxkyz = kxkyz_lo%llim_proc, kxkyz_lo%ulim_proc
            iky = iky_idx(kxkyz_lo, ikxkyz)
            ikx = ikx_idx(kxkyz_lo, ikxkyz)
            iz = iz_idx(kxkyz_lo, ikxkyz)
            is = is_idx(kxkyz_lo, ikxkyz)
            do iv = 1, nvpa
               gvmu(iv, :, ikxkyz) = 2.*code_dt * spec(is)%nu(is) * kperp2(iky, ikx, ia, iz) * vperp2(ia, iz, :) &
                                     * (spec(is)%smz / bmag(ia, iz))**2 * aj1v(:, ikxkyz) * maxwell_vpa(iv, is) * maxwell_mu(ia, iz, :, is)
               call tridag(1, aa_mu(iz, :, is), bb_mu(:, ikxkyz), cc_mu(iz, :, is), gvmu(iv, :, ikxkyz))
            end do
         end do
         ! gvmu now contains dhs/dupars
         ! need to get -Ps[dhs/dupars] for phi equation
         ! need to get 1-Us[dhs/dupars] for momentum conservation
         ! need to get -Qs[dhs/dupars] for energy conservation
         call get_fields_by_spec(gvmu, field, skip_fsa=.true.)
         do ikxkyz = kxkyz_lo%llim_proc, kxkyz_lo%ulim_proc
            iky = iky_idx(kxkyz_lo, ikxkyz)
            ikx = ikx_idx(kxkyz_lo, ikxkyz)
            iz = iz_idx(kxkyz_lo, ikxkyz)
            it = it_idx(kxkyz_lo, ikxkyz)
            mudiff_response(1, idx:idx + nspec - 1, ikxkyz) = -field(iky, ikx, iz, it, :)
         end do

         call get_uperp(gvmu, field)
         do ikxkyz = kxkyz_lo%llim_proc, kxkyz_lo%ulim_proc
            iky = iky_idx(kxkyz_lo, ikxkyz)
            ikx = ikx_idx(kxkyz_lo, ikxkyz)
            iz = iz_idx(kxkyz_lo, ikxkyz)
            it = it_idx(kxkyz_lo, ikxkyz)
            do is = 1, nspec
               mudiff_response(idx + is - 1, idx + is - 1, ikxkyz) = 1.0 - field(iky, ikx, iz, it, is)
            end do
         end do

         if (energy_conservation) then
            call get_temp_mu(gvmu, field)
            do ikxkyz = kxkyz_lo%llim_proc, kxkyz_lo%ulim_proc
               iky = iky_idx(kxkyz_lo, ikxkyz)
               ikx = ikx_idx(kxkyz_lo, ikxkyz)
               iz = iz_idx(kxkyz_lo, ikxkyz)
               it = it_idx(kxkyz_lo, ikxkyz)
               do is = 1, nspec
                  mudiff_response(idx + is + nspec - 1, idx + is - 1, ikxkyz) = -field(iky, ikx, iz, it, is)
               end do
            end do
         end if
         idx = idx + nspec
      end if

      if (energy_conservation) then
         do ikxkyz = kxkyz_lo%llim_proc, kxkyz_lo%ulim_proc
            iz = iz_idx(kxkyz_lo, ikxkyz)
            is = is_idx(kxkyz_lo, ikxkyz)
            do iv = 1, nvpa
               gvmu(iv, :, ikxkyz) = 2.0 * code_dt * spec(is)%nu(is) * (vpa(iv)**2 + vperp2(1, iz, :) - energy_offset_vpa(iz, is) - energy_offset_mu(iz, is)) &
                                     * aj0v(:, ikxkyz) * maxwell_vpa(iv, is) * maxwell_mu(1, iz, :, is)
               call tridag(1, aa_mu(iz, :, is), bb_mu(:, ikxkyz), cc_mu(iz, :, is), gvmu(iv, :, ikxkyz))
            end do
         end do
         ! gvmu now contains dhs/dQs
         ! need to get -Ps[dhs/dQs] for phi equation
         ! need to get 1-Us[dhs/dQs] for momentum conservation
         ! need to get -Qs[dhs/dQs] for energy conservation
         call get_fields_by_spec(gvmu, field, skip_fsa=.true.)
         do ikxkyz = kxkyz_lo%llim_proc, kxkyz_lo%ulim_proc
            iky = iky_idx(kxkyz_lo, ikxkyz)
            ikx = ikx_idx(kxkyz_lo, ikxkyz)
            iz = iz_idx(kxkyz_lo, ikxkyz)
            it = it_idx(kxkyz_lo, ikxkyz)
            mudiff_response(1, idx:idx + nspec - 1, ikxkyz) = -field(iky, ikx, iz, it, :)
         end do

         if (momentum_conservation) then
            call get_uperp(gvmu, field)
            do ikxkyz = kxkyz_lo%llim_proc, kxkyz_lo%ulim_proc
               iky = iky_idx(kxkyz_lo, ikxkyz)
               ikx = ikx_idx(kxkyz_lo, ikxkyz)
               iz = iz_idx(kxkyz_lo, ikxkyz)
               it = it_idx(kxkyz_lo, ikxkyz)
               do is = 1, nspec
                  mudiff_response(idx + is - 1 - nspec, idx + is - 1, ikxkyz) = -field(iky, ikx, iz, it, is)
               end do
            end do
         end if

         call get_temp_mu(gvmu, field)
         do ikxkyz = kxkyz_lo%llim_proc, kxkyz_lo%ulim_proc
            iky = iky_idx(kxkyz_lo, ikxkyz)
            ikx = ikx_idx(kxkyz_lo, ikxkyz)
            iz = iz_idx(kxkyz_lo, ikxkyz)
            it = it_idx(kxkyz_lo, ikxkyz)
            do is = 1, nspec
               mudiff_response(idx + is - 1, idx + is - 1, ikxkyz) = 1.0 - field(iky, ikx, iz, it, is)
            end do
         end do
      end if

      ! Now get LU decomposition for mudiff_response
      do ikxkyz = kxkyz_lo%llim_proc, kxkyz_lo%ulim_proc
         call lu_decomposition(mudiff_response(:, :, ikxkyz), mudiff_idx(:, ikxkyz), dum2)
      end do

      ! If electrons are adiabatic, compute the matrices for the flux-surface-average
      if (.not. has_electron_species(spec) .and. zonal_mode(1) &
          .and. adiabatic_option_switch == adiabatic_option_fieldlineavg) then
         allocate (temp_mat(nresponse_mu, nresponse_mu))
         mudiff_zf_response = 0.0
         do ikxkyz = kxkyz_lo%llim_proc, kxkyz_lo%ulim_proc
            iky = iky_idx(kxkyz_lo, ikxkyz)
            ikx = ikx_idx(kxkyz_lo, ikxkyz)
            iz = iz_idx(kxkyz_lo, ikxkyz)
            it = it_idx(kxkyz_lo, ikxkyz)
            if (iky /= 1 .or. it /= 1) cycle

            ! Calculate inverse of mudiff_response
            call lu_inverse(mudiff_response(:, :, ikxkyz), mudiff_idx(:, ikxkyz), temp_mat)

            ! Calculate -inv(mudiff_response).Q, where Q has a single entry
            do idx = 1, nresponse_mu
               mudiff_zf_response(idx, 1, ikx) = mudiff_zf_response(idx, 1, ikx) &
                                                 - temp_mat(idx, 1) * (efac / denominator_fields_h) * dl_over_b(ia, iz)
            end do
         end do

         ! Finish the flux surface average
         call sum_allreduce(mudiff_zf_response)

         ! Calculate 1 - fsa(inv(mudiff_response).Q)
         do idx = 1, nresponse_mu
            mudiff_zf_response(idx, idx, :) = mudiff_zf_response(idx, idx, :) + 1.0
         end do

         do ikx = 1, nakx
            call lu_decomposition(mudiff_zf_response(:, :, ikx), mudiff_zf_idx(:, ikx), dum2)
         end do

         deallocate (temp_mat)
         
      end if

      ! Deallocate temporary arrays
      deallocate (dum1, dum3, field)

   end subroutine init_mudiff_conserve


!###############################################################################
!############################ FINISH COLLISION MODEL ###########################
!###############################################################################
 
   subroutine finish_collisions_dougherty

      implicit none

      call finish_vpadiff_matrix
      call finish_mudiff_matrix
      call finish_vpadiff_response
      call finish_mudiff_response

      initialised_dougherty = .false.

   end subroutine finish_collisions_dougherty

   !----------------------------------------------------------------------------
   subroutine finish_vpadiff_matrix

      implicit none

      if (allocated(aa_vpa)) deallocate (aa_vpa)
      if (allocated(bb_vpa)) deallocate (bb_vpa)
      if (allocated(cc_vpa)) deallocate (cc_vpa)

   end subroutine finish_vpadiff_matrix

   !----------------------------------------------------------------------------
   subroutine finish_mudiff_matrix

      implicit none

      if (allocated(aa_mu)) deallocate (aa_mu)
      if (allocated(bb_mu)) deallocate (bb_mu)
      if (allocated(cc_mu)) deallocate (cc_mu)

   end subroutine finish_mudiff_matrix

   !----------------------------------------------------------------------------
   subroutine finish_vpadiff_response

      implicit none

      if (allocated(vpadiff_response)) deallocate (vpadiff_response)
      if (allocated(vpadiff_idx)) deallocate (vpadiff_idx)
      if (allocated(vpadiff_zf_response)) deallocate (vpadiff_zf_response)
      if (allocated(vpadiff_zf_idx)) deallocate (vpadiff_zf_idx)

   end subroutine finish_vpadiff_response

   !----------------------------------------------------------------------------
   subroutine finish_mudiff_response

      implicit none

      if (allocated(mudiff_response)) deallocate (mudiff_response)
      if (allocated(mudiff_idx)) deallocate (mudiff_idx)
      if (allocated(mudiff_zf_response)) deallocate (mudiff_zf_response)
      if (allocated(mudiff_zf_idx)) deallocate (mudiff_zf_idx)

   end subroutine finish_mudiff_response

!###############################################################################
!################################# CALCULATIONS ################################
!###############################################################################

   !****************************************************************************
   !                                      Title
   !****************************************************************************
   subroutine get_upar(g, fld)

      use mp, only: sum_allreduce
      use grids_z, only: nzgrid
      use calculations_velocity_integrals, only: integrate_vmu
      use grids_velocity, only: nvpa, nmu
      use grids_velocity, only: vpa
      use parallelisation_layouts, only: kxkyz_lo
      use parallelisation_layouts, only: iky_idx, ikx_idx, iz_idx, it_idx, is_idx
      use arrays_gyro_averages, only: aj0v

      implicit none

      ! Arguments
      complex, dimension(:, :, kxkyz_lo%llim_proc:), intent(in) :: g
      complex, dimension(:, :, -nzgrid:, :, :), intent(out) :: fld

      ! Local variables
      integer :: ikxkyz, iky, ikx, iz, it, is
      complex, dimension(:, :), allocatable :: g0

      !----------------------------------------------------------------------

      ! Initialise sum
      fld = 0.

      ! Every (kx,ky,z,species) point fills its own element of <fld>, so the threads do not share any data
      !$omp parallel default(none) &
      !$omp firstprivate(kxkyz_lo, nvpa, nmu) &
      !$omp private(ikxkyz, iky, ikx, iz, it, is, g0) &
      !$omp shared(g, fld, vpa, aj0v)
      allocate (g0(nvpa, nmu))
      !$omp do
      do ikxkyz = kxkyz_lo%llim_proc, kxkyz_lo%ulim_proc
         iky = iky_idx(kxkyz_lo, ikxkyz)
         ikx = ikx_idx(kxkyz_lo, ikxkyz)
         iz = iz_idx(kxkyz_lo, ikxkyz)
         it = it_idx(kxkyz_lo, ikxkyz)
         is = is_idx(kxkyz_lo, ikxkyz)
         g0 = g(:, :, ikxkyz) * spread(vpa, 2, nmu) * spread(aj0v(:, ikxkyz), 1, nvpa)
         call integrate_vmu(g0, iz, fld(iky, ikx, iz, it, is))
      end do
      !$omp end do
      deallocate (g0)
      !$omp end parallel
      
      ! Sum the values on all processors and send them to <proc0>
      call sum_allreduce(fld)

   end subroutine get_upar

   !****************************************************************************
   !                                      Title
   !****************************************************************************
   subroutine get_uperp(g, fld)

      use mp, only: sum_allreduce
      use grids_z, only: nzgrid
      use calculations_velocity_integrals, only: integrate_vmu
      use grids_velocity, only: nvpa, nmu
      use grids_velocity, only: vperp2
      use parallelisation_layouts, only: kxkyz_lo
      use parallelisation_layouts, only: iky_idx, ikx_idx, iz_idx, it_idx, is_idx
      use arrays_gyro_averages, only: aj1v

      implicit none

      ! Arguments
      complex, dimension(:, :, kxkyz_lo%llim_proc:), intent(in) :: g
      complex, dimension(:, :, -nzgrid:, :, :), intent(out) :: fld

      ! Local variables
      integer :: ikxkyz, iky, ikx, iz, it, is
      complex, dimension(:, :), allocatable :: g0

      !----------------------------------------------------------------------

      ! Initialise sum
      fld = 0.

      ! Every (kx,ky,z,species) point fills its own element of <fld>, so the threads do not share any data
      !$omp parallel default(none) &
      !$omp firstprivate(kxkyz_lo, nvpa, nmu) &
      !$omp private(ikxkyz, iky, ikx, iz, it, is, g0) &
      !$omp shared(g, fld, vperp2, aj1v)
      allocate (g0(nvpa, nmu))
      !$omp do
      do ikxkyz = kxkyz_lo%llim_proc, kxkyz_lo%ulim_proc
         iky = iky_idx(kxkyz_lo, ikxkyz)
         ikx = ikx_idx(kxkyz_lo, ikxkyz)
         iz = iz_idx(kxkyz_lo, ikxkyz)
         it = it_idx(kxkyz_lo, ikxkyz)
         is = is_idx(kxkyz_lo, ikxkyz)
         ! Perpendicular momentum: the moment that goes with the restoring term of init_mudiff_conserve,
         ! 2 nu kperp^2 (smz/B)^2 vperp^2 J1/a F0, i.e. vperp^2 J1/a (as in the explicit algorithm,
         ! conserve_momentum, and in conserve_momentum_vmulo). It used to be (vperp^2 - 1/2) J1/a, which
         ! made the implicit momentum conservation differ from the explicit one (benchmark C1, Oct 2026)
         g0 = g(:, :, ikxkyz) * spread(vperp2(1, iz, :) * aj1v(:, ikxkyz), 1, nvpa)
         call integrate_vmu(g0, iz, fld(iky, ikx, iz, it, is))
      end do
      !$omp end do
      deallocate (g0)
      !$omp end parallel

      ! Sum the values on all processors and send them to <proc0>
      call sum_allreduce(fld)

   end subroutine get_uperp

   !****************************************************************************
   !                                      Title
   !****************************************************************************
   subroutine get_temp(g, fld)

      use mp, only: sum_allreduce
      use grids_z, only: nzgrid
      use calculations_velocity_integrals, only: integrate_vmu
      use grids_velocity, only: nvpa, nmu
      use grids_velocity, only: vpa
      use parallelisation_layouts, only: kxkyz_lo
      use parallelisation_layouts, only: iky_idx, ikx_idx, iz_idx, it_idx, is_idx
      use arrays_gyro_averages, only: aj0v

      implicit none

      ! Arguments
      complex, dimension(:, :, kxkyz_lo%llim_proc:), intent(in) :: g
      complex, dimension(:, :, -nzgrid:, :, :), intent(out) :: fld

      ! Local variables
      integer :: ikxkyz, iky, ikx, iz, it, is
      complex, dimension(:, :), allocatable :: g0

      !----------------------------------------------------------------------

      ! Initialise sum
      fld = 0.

      ! Every (kx,ky,z,species) point fills its own element of <fld>, so the threads do not share any data
      !$omp parallel default(none) &
      !$omp firstprivate(kxkyz_lo, nvpa, nmu) &
      !$omp private(ikxkyz, iky, ikx, iz, it, is, g0) &
      !$omp shared(g, fld, vpa, aj0v)
      allocate (g0(nvpa, nmu))
      !$omp do
      do ikxkyz = kxkyz_lo%llim_proc, kxkyz_lo%ulim_proc
         iky = iky_idx(kxkyz_lo, ikxkyz)
         ikx = ikx_idx(kxkyz_lo, ikxkyz)
         iz = iz_idx(kxkyz_lo, ikxkyz)
         it = it_idx(kxkyz_lo, ikxkyz)
         is = is_idx(kxkyz_lo, ikxkyz)
         g0 = g(:, :, ikxkyz) * (spread(vpa**2, 2, nmu) - 0.5) &
              * spread(aj0v(:, ikxkyz), 1, nvpa) / 1.5
         call integrate_vmu(g0, iz, fld(iky, ikx, iz, it, is))
      end do
      !$omp end do
      deallocate (g0)
      !$omp end parallel

      ! Sum the values on all processors and send them to <proc0>
      call sum_allreduce(fld)

   end subroutine get_temp

   !****************************************************************************
   !                                      Title
   !****************************************************************************
   subroutine get_temp_mu(g, fld)

      use mp, only: sum_allreduce
      use grids_z, only: nzgrid
      use calculations_velocity_integrals, only: integrate_vmu
      use grids_velocity, only: nvpa, nmu, vperp2
      use parallelisation_layouts, only: kxkyz_lo
      use parallelisation_layouts, only: iky_idx, ikx_idx, iz_idx, it_idx, is_idx
      use arrays_gyro_averages, only: aj0v

      implicit none

      ! Arguments
      complex, dimension(:, :, kxkyz_lo%llim_proc:), intent(in) :: g
      complex, dimension(:, :, -nzgrid:, :, :), intent(out) :: fld

      ! Local variables
      integer :: ikxkyz, iky, ikx, iz, it, is
      complex, dimension(:, :), allocatable :: g0

      !----------------------------------------------------------------------

      ! Initialise sum
      fld = 0.

      ! Every (kx,ky,z,species) point fills its own element of <fld>, so the threads do not share any data
      !$omp parallel default(none) &
      !$omp firstprivate(kxkyz_lo, nvpa, nmu) &
      !$omp private(ikxkyz, iky, ikx, iz, it, is, g0) &
      !$omp shared(g, fld, vperp2, aj0v)
      allocate (g0(nvpa, nmu))
      !$omp do
      do ikxkyz = kxkyz_lo%llim_proc, kxkyz_lo%ulim_proc
         iky = iky_idx(kxkyz_lo, ikxkyz)
         ikx = ikx_idx(kxkyz_lo, ikxkyz)
         iz = iz_idx(kxkyz_lo, ikxkyz)
         it = it_idx(kxkyz_lo, ikxkyz)
         is = is_idx(kxkyz_lo, ikxkyz)
         g0 = g(:, :, ikxkyz) * (spread(vperp2(1, iz, :), 1, nvpa) - 1.0) &
              * spread(aj0v(:, ikxkyz), 1, nvpa) / 1.5
         call integrate_vmu(g0, iz, fld(iky, ikx, iz, it, is))
      end do
      !$omp end do
      deallocate (g0)
      !$omp end parallel

      ! Sum the values on all processors and send them to <proc0>
      call sum_allreduce(fld)

   end subroutine get_temp_mu

!###############################################################################
!######################### ADVANCE COLLISIONS: EXPLICIT ########################
!###############################################################################

   !****************************************************************************
   !                                      Title
   !****************************************************************************
   subroutine advance_collisions_dougherty_explicit(g, phi, bpar, gke_rhs)

      use mp, only: mp_abort
      use timers, only: region_start, region_end
      use redistribute, only: scatter, gather
      use grids_time, only: code_dt
      use grids_z, only: nzgrid, ntubes
      use grids_species, only: spec
      use parameters_physics, only: fphi
      use parameters_physics, only: radial_variation, full_flux_surface
      use grids_kxky, only: naky, nakx
      use grids_kxky, only: rho_d_clamped
      use calculations_kxky, only: multiply_by_rho
      use grids_velocity, only: nvpa, nmu
      use grids_velocity, only: set_vpa_weights
      use geometry, only: bmag, dBdrho
      use parallelisation_layouts, only: vmu_lo, kxkyz_lo
      use parallelisation_layouts, only: is_idx, iky_idx, ikx_idx, iz_idx
      use initialise_redistribute, only: kxkyz2vmu
      use arrays_distribution_function, only: gvmu
      use arrays, only: kperp2, dkperp2dr
      use arrays_fields, only: phi_corr_QN
      use calculations_tofrom_ghf, only: g_to_h
      use calculations_transforms, only: transform_kx2x_unpadded, transform_x2kx_unpadded

      implicit none

      ! Arguments
      complex, dimension(:, :, -nzgrid:, :, vmu_lo%llim_proc:), intent(in) :: g
      complex, dimension(:, :, -nzgrid:, :), intent(in) :: phi, bpar
      complex, dimension(:, :, -nzgrid:, :, vmu_lo%llim_proc:), intent(in out) :: gke_rhs

      ! Local variables
      integer :: is, ikxkyz, imu, iv, ivmu, ikx, iky, iz, ia, it
      logical :: conservative_wgts
      real :: tfac, kfac
      complex, dimension(:), allocatable :: mucoll
      complex, dimension(:, :, :), allocatable :: coll
      complex, dimension(:, :, :, :, :), allocatable :: tmp_vmulo
      complex, dimension(:, :), allocatable :: g0k, g0x

      !----------------------------------------------------------------------

      ia = 1

      if (full_flux_surface) then
         call mp_abort("collisions not currently supported for full_flux_surface=T.  Aborting.")
      end if

      call region_start('collisions')

      kfac = 0.0
      if (mu_operator) kfac = kfac + 0.5
      if (vpa_operator) kfac = kfac + 0.5

      allocate (tmp_vmulo(naky, nakx, -nzgrid:nzgrid, ntubes, vmu_lo%llim_proc:vmu_lo%ulim_alloc))

      ! Want exact conservation properties for collision operator
      conservative_wgts = .true.
      call set_vpa_weights(conservative_wgts)

      if (radial_variation) then
         allocate (g0k(naky, nakx))
         allocate (g0x(naky, nakx))
         !TODO (DSO) - could perhaps operator split the profile variation pieces off the main pieces, and so
         !             this portion of the code could just treat the terms that vary in x

         ! Switch from g = <f> to h = f + Z*e*phi/T * F0
         tmp_vmulo = g
         call g_to_h(tmp_vmulo, phi, bpar, fphi, phi_corr_QN)

         ! Handle gyroviscous term
         do ivmu = vmu_lo%llim_proc, vmu_lo%ulim_proc
            is = is_idx(vmu_lo, ivmu)
            do it = 1, ntubes
               do iz = -nzgrid, nzgrid
                  g0k = 0.5 * kfac * tmp_vmulo(:, :, iz, it, ivmu) * kperp2(:, :, ia, iz) * (spec(is)%smz / bmag(ia, iz))**2
                  gke_rhs(:, :, iz, it, ivmu) = gke_rhs(:, :, iz, it, ivmu) - code_dt * spec(is)%nu(is) * g0k

                  g0k = g0k * (dkperp2dr(:, :, ia, iz) - 2.0 * dBdrho(iz) / bmag(ia, iz) - spec(is)%tprim)
                  call multiply_by_rho(g0k)
                  gke_rhs(:, :, iz, it, ivmu) = gke_rhs(:, :, iz, it, ivmu) - code_dt * spec(is)%nu(is) * g0k
               end do
            end do
         end do

         ! Handle the conservation terms
         if (momentum_conservation) call conserve_momentum_vmulo(tmp_vmulo, gke_rhs)
         if (energy_conservation) call conserve_energy_vmulo(tmp_vmulo, gke_rhs)

         ! Since Bessel functions do not appear under the velocity derivatives, these terms are one-point in x space
         ! and we can simply inverse Fourier transform
         do ivmu = vmu_lo%llim_proc, vmu_lo%ulim_proc
            do it = 1, ntubes
               do iz = -nzgrid, nzgrid
                  call transform_kx2x_unpadded(tmp_vmulo(:, :, iz, it, ivmu), g0x)
                  tmp_vmulo(:, :, iz, it, ivmu) = g0x
               end do
            end do
         end do

         ! Remap so that (vpa,mu) local
         call region_start('collisions_redistribute')
         call scatter(kxkyz2vmu, tmp_vmulo, gvmu)
         call region_end('collisions_redistribute')

         ! Take vpa derivatives
         allocate (coll(nvpa, nmu, kxkyz_lo%llim_proc:kxkyz_lo%ulim_alloc))
         !$omp parallel default(none) &
         !$omp firstprivate(kxkyz_lo, nvpa, nmu, ia, vpa_operator, mu_operator) &
         !$omp private(ikxkyz, iky, ikx, iz, is, imu, iv, tfac, mucoll) &
         !$omp shared(gvmu, coll, spec, rho_d_clamped, bmag, dBdrho, kperp2)
         allocate (mucoll(nmu))
         !$omp do
         do ikxkyz = kxkyz_lo%llim_proc, kxkyz_lo%ulim_proc
            iky = iky_idx(kxkyz_lo, ikxkyz)
            ikx = ikx_idx(kxkyz_lo, ikxkyz)
            iz = iz_idx(kxkyz_lo, ikxkyz)
            is = is_idx(kxkyz_lo, ikxkyz)

            ! Fix the temperature term
            if (vpa_operator) then
               tfac = (spec(is)%temp / spec(is)%temp_psi0) * (1.0 - rho_d_clamped(ikx) * spec(is)%tprim)
               do imu = 1, nmu
                  call vpa_differential_operator(tfac, gvmu(:, imu, ikxkyz), coll(:, imu, ikxkyz))
               end do
            else
               coll(:, :, ikxkyz) = 0.0
            end if

            ! Fix the temperature/bmag term
            if (mu_operator) then
               tfac = (spec(is)%temp / spec(is)%temp_psi0) &
                      * (1.0 - rho_d_clamped(ikx) * (spec(is)%tprim + dBdrho(iz) / bmag(ia, iz)))
               do iv = 1, nvpa
                  call mu_differential_operator(tfac, iz, ia, gvmu(iv, :, ikxkyz), mucoll)
                  coll(iv, :, ikxkyz) = coll(iv, :, ikxkyz) + mucoll
               end do
            end if
            gvmu(:, :, ikxkyz) = coll(:, :, ikxkyz)
         end do
         !$omp end do
         deallocate (mucoll)
         !$omp end parallel
         deallocate (coll)

         ! Remap so that (ky,kx,z,tube) local
         call gather(kxkyz2vmu, gvmu, tmp_vmulo)

         ! Don't forget to Fourier transform
         do ivmu = vmu_lo%llim_proc, vmu_lo%ulim_proc
            is = is_idx(vmu_lo, ivmu)
            do it = 1, ntubes
               do iz = -nzgrid, nzgrid
                  call transform_x2kx_unpadded(tmp_vmulo(:, :, iz, it, ivmu), g0k)
                  tmp_vmulo(:, :, iz, it, ivmu) = g0k
               end do
            end do
         end do

         do ivmu = vmu_lo%llim_proc, vmu_lo%ulim_proc
            is = is_idx(vmu_lo, ivmu)
            gke_rhs(:, :, :, :, ivmu) = gke_rhs(:, :, :, :, ivmu) + code_dt * spec(is)%nu(is) * tmp_vmulo(:, :, :, :, ivmu)
         end do

         deallocate (g0k, g0x)
         
      else
      
         ! Switch from g = <f> to h = f + Z*e*phi/T * F0
         tmp_vmulo = g
         call g_to_h(tmp_vmulo, phi, bpar, fphi)

         ! Remap so that (vpa,mu) local
         call region_start('collisions_redistribute')
         call scatter(kxkyz2vmu, tmp_vmulo, gvmu)
         call region_end('collisions_redistribute')

         ia = 1

         ! Take vpa derivatives
         allocate (coll(nvpa, nmu, kxkyz_lo%llim_proc:kxkyz_lo%ulim_alloc))
         !$omp parallel default(none) &
         !$omp firstprivate(kxkyz_lo, nvpa, nmu, ia, kfac, vpa_operator, mu_operator, momentum_conservation, energy_conservation) &
         !$omp private(ikxkyz, iky, ikx, iz, is, imu, iv, mucoll) &
         !$omp shared(gvmu, coll, spec, bmag, kperp2)
         allocate (mucoll(nmu))
         !$omp do
         do ikxkyz = kxkyz_lo%llim_proc, kxkyz_lo%ulim_proc
            iky = iky_idx(kxkyz_lo, ikxkyz)
            ikx = ikx_idx(kxkyz_lo, ikxkyz)
            iz = iz_idx(kxkyz_lo, ikxkyz)
            is = is_idx(kxkyz_lo, ikxkyz)
            if (vpa_operator) then
               do imu = 1, nmu
                  call vpa_differential_operator(1.0, gvmu(:, imu, ikxkyz), coll(:, imu, ikxkyz))
               end do
            else
               coll(:, :, ikxkyz) = 0.0
            end if
            if (mu_operator) then
               do iv = 1, nvpa
                  call mu_differential_operator(1.0, iz, ia, gvmu(iv, :, ikxkyz), mucoll)
                  coll(iv, :, ikxkyz) = coll(iv, :, ikxkyz) + mucoll
               end do
            end if
            if (momentum_conservation) call conserve_momentum(iky, ikx, iz, is, ikxkyz, gvmu(:, :, ikxkyz), coll(:, :, ikxkyz))
            if (energy_conservation) call conserve_energy(iz, is, ikxkyz, gvmu(:, :, ikxkyz), coll(:, :, ikxkyz))
            ! save memory by using gvmu and deallocating coll below
            ! before re-allocating tmp_vmulo
            gvmu(:, :, ikxkyz) = coll(:, :, ikxkyz) - 0.5 * kfac * kperp2(iky, ikx, ia, iz) * (spec(is)%smz / bmag(ia, iz))**2 * gvmu(:, :, ikxkyz)
         end do
         !$omp end do
         deallocate (mucoll)
         !$omp end parallel
         deallocate (coll)

         ! Remap so that (ky,kx,z,tube) local
         call gather(kxkyz2vmu, gvmu, tmp_vmulo)

         do ivmu = vmu_lo%llim_proc, vmu_lo%ulim_proc
            is = is_idx(vmu_lo, ivmu)
            gke_rhs(:, :, :, :, ivmu) = gke_rhs(:, :, :, :, ivmu) + code_dt * spec(is)%nu(is) * tmp_vmulo(:, :, :, :, ivmu)
         end do
      end if

      deallocate (tmp_vmulo)

      ! Reset to default integration wgts
      conservative_wgts = .false.
      call set_vpa_weights(conservative_wgts)

      call region_end('collisions')

   end subroutine advance_collisions_dougherty_explicit

   !****************************************************************************
   !                                      Title
   !****************************************************************************
   subroutine vpa_differential_operator(tfac, h, Dh)

      use grids_velocity, only: nvpa, vpa, dvpa

      implicit none

      ! Arguments
      real, intent(in) :: tfac
      complex, dimension(:), intent(in) :: h
      complex, dimension(:), intent(out) :: Dh

      ! Local variables
      integer :: iv

      !----------------------------------------------------------------------

      ! The operator is (flux(iv+1/2) - flux(iv-1/2)) / dvpa, with flux(iv+1/2) = 0.5 * (tfac * (h(iv+1) - h(iv)) / dvpa
      ! + vpa(iv+1) * h(iv+1) + vpa(iv) * h(iv)), and no flux through +/- vpa_max, so that it conserves the density on
      ! the vpa grid. Before (Dec 2026), h = 0 was used beyond +/- vpa_max, so that h, including its Maxwellian part
      ! (Z/T) phi J0 F0, flowed out of the grid: with kinetic electrons, the electron density changed by about 7e-6 per
      ! time step (nu_ee = 13, dt = 0.01, vpa_max = 3), which quasineutrality amplifies by 1/(k_perp rho_i)^2.
      iv = 1
      Dh(iv) = (0.5 * h(iv + 1) * (tfac / dvpa + vpa(iv + 1)) - 0.5 * h(iv) * (tfac / dvpa - vpa(iv))) / dvpa
      iv = nvpa
      Dh(iv) = (-0.5 * h(iv) * (tfac / dvpa + vpa(iv)) + 0.5 * h(iv - 1) * (tfac / dvpa - vpa(iv - 1))) / dvpa
      do iv = 2, nvpa - 1
         Dh(iv) = (0.5 * h(iv + 1) * (tfac / dvpa + vpa(iv + 1)) - tfac * h(iv) / dvpa &
            + 0.5 * h(iv - 1) * (tfac / dvpa - vpa(iv - 1))) / dvpa
      end do

   end subroutine vpa_differential_operator

   !****************************************************************************
   !                                      Title
   !****************************************************************************
   subroutine mu_differential_operator(tfac, iz, ia, h, Dh)

      use grids_velocity, only: nmu, dmu
      use grids_velocity, only: mu_cell, dmu_cell, wgts_mu_bare
      use geometry, only: bmag

      implicit none

      ! Arguments
      real, intent(in) :: tfac
      integer, intent(in) :: iz, ia
      complex, dimension(:), intent(in) :: h
      complex, dimension(:), intent(out) :: Dh

      ! Local variables
      integer :: imu
      real :: mm, m0, mp

      !----------------------------------------------------------------------

      ! The following finite difference method is explained in init_mudiff_matrix

      imu = 1
      m0 = dmu_cell(imu) * (1.0 - tfac / (dmu(imu) * bmag(ia, iz))) / wgts_mu_bare(imu)
      mp = mu_cell(imu) * (tfac / (bmag(ia, iz) * dmu(imu)) + 1.0) / wgts_mu_bare(imu)
      Dh(imu) = m0 * h(imu) + mp * h(imu + 1)

      imu = nmu
      mm = mu_cell(imu - 1) * (tfac / (bmag(ia, iz) * dmu(imu - 1)) - 1.0) / wgts_mu_bare(imu)
      m0 = -mu_cell(imu - 1) * (tfac / (dmu(imu - 1) * bmag(ia, iz)) + 1.0) / wgts_mu_bare(imu)
      Dh(imu) = mm * h(imu - 1) + m0 * h(imu)

      do imu = 2, nmu - 1
         mm = mu_cell(imu - 1) * (tfac / (bmag(ia, iz) * dmu(imu - 1)) - 1.0) / wgts_mu_bare(imu)
         m0 = -(mu_cell(imu) / dmu(imu) + mu_cell(imu - 1) / dmu(imu - 1)) &
              * tfac / (wgts_mu_bare(imu) * bmag(ia, iz)) + dmu_cell(imu) / wgts_mu_bare(imu)
         mp = mu_cell(imu) * (tfac / (bmag(ia, iz) * dmu(imu)) + 1.0) / wgts_mu_bare(imu)
         Dh(imu) = mm * h(imu - 1) + m0 * h(imu) + mp * h(imu + 1)
      end do

   end subroutine mu_differential_operator

   !****************************************************************************
   !                                      Title
   !****************************************************************************
   subroutine conserve_momentum(iky, ikx, iz, is, ikxkyz, h, Ch)

      use grids_species, only: spec
      use geometry, only: bmag
      use calculations_velocity_integrals, only: integrate_vmu
      use grids_velocity, only: vpa, nvpa, nmu, vperp2
      use grids_velocity, only: maxwell_vpa, maxwell_mu
      use arrays, only: kperp2
      use arrays_gyro_averages, only: aj0v, aj1v

      implicit none

      ! Arguments
      integer, intent(in) :: iky, ikx, iz, is, ikxkyz
      complex, dimension(:, :), intent(in) :: h
      complex, dimension(:, :), intent(in out) :: Ch

      ! Local variables
      complex, dimension(:, :), allocatable :: u_fac
      complex :: integral
      integer :: ia

      real :: norm

      !----------------------------------------------------------------------

      allocate (u_fac(nvpa, nmu))

      ia = 1

      norm = 2.0

      if (vpa_operator) then
         u_fac = spread(aj0v(:, ikxkyz), 1, nvpa) * spread(vpa, 2, nmu)
         call integrate_vmu(u_fac * h, iz, integral)

         Ch = Ch + norm * u_fac * integral * spread(maxwell_mu(1, iz, :, is), 1, nvpa) * spread(maxwell_vpa(:, is), 2, nmu)
      end if

      if (mu_operator) then
         u_fac = spread(vperp2(ia, iz, :) * aj1v(:, ikxkyz), 1, nvpa) * sqrt(kperp2(iky, ikx, ia, iz)) * spec(is)%smz / bmag(ia, iz)
         call integrate_vmu(u_fac * h, iz, integral)

         Ch = Ch + norm * u_fac * integral * spread(maxwell_mu(1, iz, :, is), 1, nvpa) * spread(maxwell_vpa(:, is), 2, nmu)
      end if

      deallocate (u_fac)

   end subroutine conserve_momentum

   !****************************************************************************
   !                                      Title
   !****************************************************************************
   subroutine conserve_energy(iz, is, ikxkyz, h, Ch)

      use calculations_velocity_integrals, only: integrate_vmu
      use grids_velocity, only: vpa, nvpa, nmu, vperp2
      use grids_velocity, only: maxwell_vpa, maxwell_mu
      use arrays_gyro_averages, only: aj0v

      implicit none

      ! Arguments
      integer, intent(in) :: iz, is, ikxkyz
      complex, dimension(:, :), intent(in) :: h
      complex, dimension(:, :), intent(in out) :: Ch

      ! Local variables
      complex, dimension(:, :), allocatable :: T_fac
      complex :: integral
      real :: norm

      integer :: ia

      !----------------------------------------------------------------------

      allocate (T_fac(nvpa, nmu))

      ia = 1
      T_fac = 0.0
      ! The gyro-average J0 multiplies the whole energy factor (v_par^2 + v_perp^2 - 3/2), as in the implicit
      ! algorithm and in conserve_energy_vmulo; before, J0 multiplied only v_par^2 (benchmark C1, Oct 2026)
      if (vpa_operator) T_fac = spread(vpa**2, 2, nmu) - energy_offset_vpa(iz, is)
      if (mu_operator) T_fac = T_fac + spread(vperp2(ia, iz, :), 1, nvpa) - energy_offset_mu(iz, is)
      T_fac = spread(aj0v(:, ikxkyz), 1, nvpa) * T_fac
      call integrate_vmu(T_fac * h, iz, integral)

      norm = 2.0 / 3.0

      Ch = Ch + 2.0 * norm * T_fac * integral * spread(maxwell_mu(ia, iz, :, is), 1, nvpa) * spread(maxwell_vpa(:, is), 2, nmu)

      deallocate (T_fac)

   end subroutine conserve_energy

   !****************************************************************************
   !                                      Title
   !****************************************************************************
   subroutine conserve_momentum_vmulo(h, gke_rhs)

      use mp, only: sum_allreduce
      use grids_time, only: code_dt
      use parallelisation_layouts, only: vmu_lo
      use parallelisation_layouts, only: imu_idx, iv_idx, is_idx
      use grids_species, only: spec
      use parameters_physics, only: radial_variation
      use geometry, only: bmag, dBdrho
      use grids_kxky, only: nakx, naky
      use calculations_kxky, only: multiply_by_rho
      use grids_z, only: nzgrid, ntubes
      use calculations_velocity_integrals, only: integrate_species
      use grids_velocity, only: mu, vpa, vperp2
      use grids_velocity, only: maxwell_vpa, maxwell_mu, maxwell_fac
      use arrays, only: kperp2, dkperp2dr
      use calculations_gyro_averages, only: gyro_average, gyro_average_j1
      use arrays_gyro_averages, only: aj0x, aj1x, aj_index

      implicit none

      ! Arguments
      complex, dimension(:, :, -nzgrid:, :, vmu_lo%llim_proc:), intent(in) :: h
      complex, dimension(:, :, -nzgrid:, :, vmu_lo%llim_proc:), intent(in out) :: gke_rhs

      ! Local variables
      complex, dimension(:, :), allocatable :: g0k, g1k
      complex, dimension(:, :, :), allocatable :: gyro_g
      complex, dimension(:, :, :, :), allocatable :: field1, field2
      real :: prefac, energy
      integer :: it, iz, ivmu, imu, iv, ia, is

      !----------------------------------------------------------------------

      ia = 1

      allocate (g0k(naky, nakx))
      allocate (g1k(naky, nakx))
      allocate (gyro_g(naky, nakx, vmu_lo%llim_proc:vmu_lo%ulim_alloc))

      allocate (field1(naky, nakx, -nzgrid:nzgrid, ntubes))
      allocate (field2(naky, nakx, -nzgrid:nzgrid, ntubes))

      ! Component from vpa
      do it = 1, ntubes
         do iz = -nzgrid, nzgrid
            do ivmu = vmu_lo%llim_proc, vmu_lo%ulim_proc
               is = is_idx(vmu_lo, ivmu)
               imu = imu_idx(vmu_lo, ivmu)
               iv = iv_idx(vmu_lo, ivmu)

               call gyro_average(h(:, :, iz, it, ivmu), iz, ivmu, gyro_g(:, :, ivmu))
               gyro_g(:, :, ivmu) = gyro_g(:, :, ivmu) * vpa(iv)
               g0k = 0.0
               if (radial_variation) then
                  g0k(:, :) = gyro_g(:, :, ivmu) &
                              * (-0.5 * aj1x(:, :, iz, aj_index(ivmu)) / aj0x(:, :, iz, aj_index(ivmu)) * (spec(is)%smz)**2 &
                                 * (kperp2(:, :, ia, iz) * vperp2(ia, iz, imu) / bmag(ia, iz)**2) &
                                 * (dkperp2dr(:, :, ia, iz) - dBdrho(iz) / bmag(ia, iz)) &
                                 + dBdrho(iz) / bmag(ia, iz))

                  call multiply_by_rho(g0k)
               end if
               gyro_g(:, :, ivmu) = gyro_g(:, :, ivmu) + g0k

            end do
            call integrate_species(gyro_g, iz, spec%dens_psi0 * spec%temp_psi0, field1(:, :, iz, it), reduce_in=.false.)
         end do
      end do
      call sum_allreduce(field1)

      ! Component from vperp
      do it = 1, ntubes
         do iz = -nzgrid, nzgrid
            do ivmu = vmu_lo%llim_proc, vmu_lo%ulim_proc
               is = is_idx(vmu_lo, ivmu)
               imu = imu_idx(vmu_lo, ivmu)
               iv = iv_idx(vmu_lo, ivmu)

               ! Component from vpa
               call gyro_average_j1(h(:, :, iz, it, ivmu), iz, ivmu, gyro_g(:, :, ivmu))
               gyro_g(:, :, ivmu) = gyro_g(:, :, ivmu) * vperp2(ia, iz, imu) * sqrt(kperp2(:, :, ia, iz)) * spec(is)%smz_psi0 / bmag(ia, iz)
               g0k = 0.0
               if (radial_variation) then
                  g0k = gyro_g(:, :, ivmu) * (dBdrho(iz) / bmag(ia, iz) + 0.5 * dkperp2dr(:, :, ia, iz)) &
                        + h(:, :, iz, it, ivmu) * (0.5 * aj0x(:, :, iz, aj_index(ivmu)) - aj1x(:, :, iz, aj_index(ivmu))) &
                        * (dkperp2dr(:, :, ia, iz) - dBdrho(iz) / bmag(ia, iz)) * vperp2(ia, iz, imu) &
                        * sqrt(kperp2(:, :, ia, iz)) * spec(is)%smz_psi0 / bmag(ia, iz)

                  call multiply_by_rho(g0k)
               end if
               gyro_g(:, :, ivmu) = gyro_g(:, :, ivmu) + g0k

            end do
            call integrate_species(gyro_g, iz, spec%dens_psi0 * spec%temp_psi0, field2(:, :, iz, it), reduce_in=.false.)

         end do
      end do
      call sum_allreduce(field2)
      deallocate (gyro_g)

      do it = 1, ntubes
         do iz = -nzgrid, nzgrid
            do ivmu = vmu_lo%llim_proc, vmu_lo%ulim_proc
               is = is_idx(vmu_lo, ivmu)
               imu = imu_idx(vmu_lo, ivmu)
               iv = iv_idx(vmu_lo, ivmu)

               prefac = 2.0 / (spec(is)%dens * spec(is)%temp) * code_dt * spec(is)%nu(is) &
                        * maxwell_mu(ia, iz, imu, is) * maxwell_vpa(iv, is) * maxwell_fac(is)

               g0k = aj0x(:, :, iz, aj_index(ivmu)) * vpa(iv) * field1(:, :, iz, it) &
                     + aj1x(:, :, iz, aj_index(ivmu)) * vperp2(ia, iz, imu) * field2(:, :, iz, it) &
                     * spec(is)%smz_psi0 * sqrt(kperp2(:, :, ia, iz)) / bmag(ia, iz)

               gke_rhs(:, :, iz, it, ivmu) = gke_rhs(:, :, iz, it, ivmu) + prefac * g0k

               if (radial_variation) then
                  energy = (vpa(iv)**2 + vperp2(ia, iz, imu)) * (spec(is)%temp_psi0 / spec(is)%temp)

                  g1k = field1(:, :, iz, it) * vpa(iv) * (-0.5 * aj1x(:, :, iz, aj_index(ivmu)) * (spec(is)%smz)**2 &
                                                          * (kperp2(:, :, ia, iz) * vperp2(ia, iz, imu) / bmag(ia, iz)**2) &
                                                          * (dkperp2dr(:, :, ia, iz) - dBdrho(iz) / bmag(ia, iz))) &
                        + field2(:, :, iz, it) * spec(is)%smz_psi0 * vperp2(ia, iz, imu) / bmag(ia, iz) * sqrt(kperp2(:, :, ia, iz)) &
                        * (0.5 * aj1x(:, :, iz, aj_index(ivmu)) * dkperp2dr(:, :, ia, iz) + (0.5 * aj0x(:, :, iz, aj_index(ivmu)) - aj1x(:, :, iz, aj_index(ivmu))) &
                           * (dkperp2dr(:, :, ia, iz) - dBdrho(iz) / bmag(ia, iz)))
                  g1k = g1k + g0k * (spec(is)%tprim * (energy - 2.5) + 2 * mu(imu) * dBdrho(iz))

                  call multiply_by_rho(g1k)

                  gke_rhs(:, :, iz, it, ivmu) = gke_rhs(:, :, iz, it, ivmu) + prefac * g1k
               end if
            end do
         end do
      end do

      deallocate (g0k, g1k)
      deallocate (field1, field2)

   end subroutine conserve_momentum_vmulo

   !****************************************************************************
   !                                      Title
   !****************************************************************************
   subroutine conserve_energy_vmulo(h, gke_rhs)

      use mp, only: sum_allreduce
      use grids_time, only: code_dt
      use parallelisation_layouts, only: vmu_lo
      use parallelisation_layouts, only: imu_idx, iv_idx, is_idx
      use grids_species, only: spec
      use parameters_physics, only: radial_variation
      use geometry, only: bmag, dBdrho
      use grids_kxky, only: nakx, naky
      use calculations_kxky, only: multiply_by_rho
      use grids_z, only: nzgrid, ntubes
      use calculations_velocity_integrals, only: integrate_species
      use grids_velocity, only: mu, vpa, vperp2
      use grids_velocity, only: maxwell_vpa, maxwell_mu, maxwell_fac
      use arrays, only: kperp2, dkperp2dr
      use calculations_gyro_averages, only: gyro_average, gyro_average_j1
      use arrays_gyro_averages, only: aj0x, aj1x, aj_index

      implicit none

      ! Arguments
      complex, dimension(:, :, -nzgrid:, :, vmu_lo%llim_proc:), intent(in) :: h
      complex, dimension(:, :, -nzgrid:, :, vmu_lo%llim_proc:), intent(in out) :: gke_rhs

      ! Local variables
      complex, dimension(:, :), allocatable :: g0k, g1k
      complex, dimension(:, :, :), allocatable :: gyro_g
      complex, dimension(:, :, :, :), allocatable :: field
      real :: prefac, energy
      integer :: it, iz, ivmu, imu, iv, ia, is

      !----------------------------------------------------------------------

      ia = 1

      allocate (g0k(naky, nakx))
      allocate (g1k(naky, nakx))
      allocate (gyro_g(naky, nakx, vmu_lo%llim_proc:vmu_lo%ulim_alloc))

      allocate (field(naky, nakx, -nzgrid:nzgrid, ntubes))

      ! Component from vpa
      do it = 1, ntubes
         do iz = -nzgrid, nzgrid
            do ivmu = vmu_lo%llim_proc, vmu_lo%ulim_proc
               is = is_idx(vmu_lo, ivmu)
               imu = imu_idx(vmu_lo, ivmu)
               iv = iv_idx(vmu_lo, ivmu)

               call gyro_average(h(:, :, iz, it, ivmu), iz, ivmu, gyro_g(:, :, ivmu))
               ! The energy offsets (3/2 T/T_psi0 on the grid) remove the density moment of the energy-restoring term
               gyro_g(:, :, ivmu) = gyro_g(:, :, ivmu) * (vpa(iv)**2 + vperp2(ia, iz, imu) - energy_offset_vpa(iz, is) - energy_offset_mu(iz, is))
               g0k = 0.0
               if (radial_variation) then
                  g0k(:, :) = gyro_g(:, :, ivmu) &
                              * (-0.5 * aj1x(:, :, iz, aj_index(ivmu)) / aj0x(:, :, iz, aj_index(ivmu)) * (spec(is)%smz)**2 &
                                 * (kperp2(:, :, ia, iz) * vperp2(ia, iz, imu) / bmag(ia, iz)**2) &
                                 * (dkperp2dr(:, :, ia, iz) - dBdrho(iz) / bmag(ia, iz)) &
                                 + dBdrho(iz) / bmag(ia, iz)) &
                              + h(:, :, iz, it, ivmu) * aj0x(:, :, iz, aj_index(ivmu)) * (vperp2(ia, iz, imu) * dBdrho(iz) / bmag(ia, iz) &
                                                                                + 1.5 * spec(is)%tprim)
                  call multiply_by_rho(g0k)
               end if
               gyro_g(:, :, ivmu) = gyro_g(:, :, ivmu) + g0k

            end do
            call integrate_species(gyro_g, iz, spec%dens_psi0 * spec%temp_psi0**2, field(:, :, iz, it), reduce_in=.false.)
         end do
      end do
      call sum_allreduce(field)

      deallocate (gyro_g)

      do it = 1, ntubes
         do iz = -nzgrid, nzgrid
            do ivmu = vmu_lo%llim_proc, vmu_lo%ulim_proc
               is = is_idx(vmu_lo, ivmu)
               imu = imu_idx(vmu_lo, ivmu)
               iv = iv_idx(vmu_lo, ivmu)

               prefac = 4.0 / (3.0 * spec(is)%dens * spec(is)%temp**2) * code_dt * spec(is)%nu(is) &
                        * maxwell_mu(ia, iz, imu, is) * maxwell_vpa(iv, is) * maxwell_fac(is)

               g0k = aj0x(:, :, iz, aj_index(ivmu)) * field(:, :, iz, it) &
                     * (vpa(iv)**2 + vperp2(ia, iz, imu) - energy_offset_vpa(iz, is) - energy_offset_mu(iz, is))

               gke_rhs(:, :, iz, it, ivmu) = gke_rhs(:, :, iz, it, ivmu) + prefac * g0k

               if (radial_variation) then
                  energy = (vpa(iv)**2 + vperp2(ia, iz, imu)) * (spec(is)%temp_psi0 / spec(is)%temp)

                  g1k = field(:, :, iz, it) * (energy - 1.5) * (-0.5 * aj1x(:, :, iz, aj_index(ivmu)) * (spec(is)%smz)**2 &
                                                                * (kperp2(:, :, ia, iz) * vperp2(ia, iz, imu) / bmag(ia, iz)**2) &
                                                                * (dkperp2dr(:, :, ia, iz) - dBdrho(iz) / bmag(ia, iz))) &
                        + field(:, :, iz, it) * aj0x(:, :, iz, aj_index(ivmu)) * (vperp2(ia, iz, imu) * dBdrho(iz) / bmag(ia, iz) + 1.5 * spec(is)%tprim)

                  g1k = g1k + g0k * (spec(is)%tprim * (energy - 3.5) + 2 * mu(imu) * dBdrho(iz))

                  call multiply_by_rho(g1k)

                  gke_rhs(:, :, iz, it, ivmu) = gke_rhs(:, :, iz, it, ivmu) + prefac * g1k
               end if
            end do
         end do
      end do

      deallocate (g0k, g1k)
      deallocate (field)

   end subroutine conserve_energy_vmulo
   
!###############################################################################
!######################### ADVANCE COLLISIONS: IMPLICIT ########################
!###############################################################################

   !****************************************************************************
   !                                      Title
   !****************************************************************************
   subroutine advance_collisions_dougherty_implicit(phi, apar, bpar)

      use grids_z, only: nzgrid
      use arrays_distribution_function, only: gvmu

      implicit none

      ! Arguments
      complex, dimension(:, :, -nzgrid:, :), intent(in out) :: phi, apar, bpar

      !----------------------------------------------------------------------

      if (vpa_operator) call advance_vpadiff_implicit(phi, apar, bpar, gvmu)
      if (mu_operator) call advance_mudiff_implicit(phi, apar, bpar, gvmu)

   end subroutine advance_collisions_dougherty_implicit

   !****************************************************************************
   !                                      Title
   !****************************************************************************
   subroutine advance_vpadiff_implicit(phi, apar, bpar, g)

      use mp, only: sum_allreduce
      use calculations_finite_differences, only: tridag
      use linear_solve, only: lu_back_substitution
      use grids_time, only: code_dt
      use parameters_physics, only: fphi
      use parameters_physics, only: include_apar, include_bpar
      use grids_species, only: nspec, spec, has_electron_species
      use grids_z, only: nzgrid, ntubes
      use grids_velocity, only: nmu, nvpa
      use grids_velocity, only: maxwell_vpa, maxwell_mu, vpa, vperp2
      use grids_velocity, only: set_vpa_weights
      use grids_kxky, only: naky, nakx
      use grids_kxky, only: zonal_mode
      use geometry, only: dl_over_b
      use parallelisation_layouts, only: kxkyz_lo
      use parallelisation_layouts, only: iky_idx, ikx_idx, iz_idx, it_idx, is_idx
      use calculations_tofrom_ghf, only: g_to_h
      use arrays_gyro_averages, only: aj0v
      use field_equations_fluxtube, only: advance_fields_fluxtube_using_field_equations
      use arrays, only: efac, denominator_fields_h
      use grids_species, only: adiabatic_option_switch
      use grids_species, only: adiabatic_option_fieldlineavg

      implicit none

      ! Arguments
      complex, dimension(:, :, -nzgrid:, :), intent(in out) :: phi, apar, bpar
      complex, dimension(:, :, kxkyz_lo%llim_proc:), intent(in out) :: g

      ! Local variables
      integer :: ikxkyz, iky, ikx, iz, it, is, ia
      integer :: idx
      real, dimension(:, :), allocatable :: tmp
      complex, dimension(:, :, :, :, :), allocatable :: flds, flds_solved
      complex, dimension(:), allocatable :: tmp2
      complex, dimension(:, :, :), allocatable :: flds_zf, g_in

      complex, dimension(:, :, :, :), allocatable :: apar_old, bpar_old, phi_zero
      logical :: em_fields

      !----------------------------------------------------------------------

      ia = 1

      ! Store input g for use later, as g will be overwritten below
      allocate (g_in(nvpa, nmu, kxkyz_lo%llim_proc:kxkyz_lo%ulim_alloc))
      call copy_kxkyz(g, g_in)

      ! h = g + (Z/T) J0 phi F0 + 4 mu (J1/b) bpar F0 uses the B_par of the start of the step, in the inhomogeneous
      ! solution as well as in the final solve. Before, the inhomogeneous solution lacked the B_par part of h, and
      ! its field solve below overwrote B_par (and A_par) with the fields of h_inh, which lacks the Maxwellian
      ! (phi and B_par) part of h; that B_par was then used to convert between g and h.
      em_fields = include_apar .or. include_bpar
      if (em_fields) then
         allocate (apar_old, source=apar); allocate (bpar_old, source=bpar)
         allocate (phi_zero, mold=phi); phi_zero = 0.
         call g_to_h(g, phi_zero, bpar_old, fphi)
      end if

      ! Since backwards difference in time, (I-dt*D)h_inh^{n+1} = g^{***}
      ! g = g^{***}.  tridag below inverts above equation to get h_inh^{n+1}
      call invert_vpadiff_matrix(g)

      allocate (flds(naky, nakx, -nzgrid:nzgrid, ntubes, nresponse_vpa))
      allocate (flds_zf(nakx, ntubes, nresponse_vpa)); flds_zf = 0.

      ! Need to obtain phi^{n+1} and conservation terms using response matrix approach
      ! first get phi_inh^{n+1}
      call advance_fields_fluxtube_using_field_equations(g, phi, apar, bpar, dist='h', skip_fsa=.true.)

      if (em_fields) then
         apar = apar_old; bpar = bpar_old
      end if
      flds(:, :, :, :, 1) = phi

      idx = 2
      
      ! Get upar_inh^{n+1}
      if (momentum_conservation) then
         call get_upar(g, flds(:, :, :, :, idx:idx + nspec - 1))
         idx = idx + nspec
      end if

      ! Get temp_inh^{n+1}
      if (energy_conservation) call get_temp(g, flds(:, :, :, :, idx:idx + nspec - 1))

      ! The response matrix is only applied on the processor that owns is = 1 for each
      ! (ky,kx,z,tube) point, so store the solution in <flds_solved>, which is summed over
      ! all processors below, since the conservation terms need it for every species
      allocate (flds_solved(naky, nakx, -nzgrid:nzgrid, ntubes, nresponse_vpa)); flds_solved = 0.

      phi = 0.0
      do ikxkyz = kxkyz_lo%llim_proc, kxkyz_lo%ulim_proc
         iky = iky_idx(kxkyz_lo, ikxkyz)
         ikx = ikx_idx(kxkyz_lo, ikxkyz)
         iz = iz_idx(kxkyz_lo, ikxkyz)
         it = it_idx(kxkyz_lo, ikxkyz)
         ! all is indices inside ikxkyz super-index have same info
         ! no need to compute multiple times
         is = is_idx(kxkyz_lo, ikxkyz); if (is /= 1) cycle
         call lu_back_substitution(vpadiff_response(:, :, ikxkyz), vpadiff_idx(:, ikxkyz), &
                                   flds(iky, ikx, iz, it, :))
         flds_solved(iky, ikx, iz, it, :) = flds(iky, ikx, iz, it, :)
         if (.not. has_electron_species(spec) .and. zonal_mode(iky) &
             .and. adiabatic_option_switch == adiabatic_option_fieldlineavg) then
            flds_zf(ikx, it, :) = flds_zf(ikx, it, :) + dl_over_b(ia, iz) * flds(iky, ikx, iz, it, :)
         end if
         phi(iky, ikx, iz, it) = flds(iky, ikx, iz, it, 1)
      end do

      if (.not. has_electron_species(spec) .and. zonal_mode(1) &
          .and. adiabatic_option_switch == adiabatic_option_fieldlineavg) then
         ! Complete flux-surface average
         call sum_allreduce(flds_zf)
         do it = 1, ntubes
            do ikx = 1, nakx
               call lu_back_substitution(vpadiff_zf_response(:, :, ikx), vpadiff_zf_idx(:, ikx), &
                                         flds_zf(ikx, it, :))
               ! Multiply by Q, which has a single non-zero component
               flds_zf(ikx, it, 1) = (efac / denominator_fields_h) * flds_zf(ikx, it, 1)
               flds_zf(ikx, it, 2:) = 0.
            end do
         end do

         allocate (tmp2(nresponse_vpa))
         do ikxkyz = kxkyz_lo%llim_proc, kxkyz_lo%ulim_proc
            iky = iky_idx(kxkyz_lo, ikxkyz)
            ikx = ikx_idx(kxkyz_lo, ikxkyz)
            iz = iz_idx(kxkyz_lo, ikxkyz)
            it = it_idx(kxkyz_lo, ikxkyz)
            is = is_idx(kxkyz_lo, ikxkyz)

            if (iky /= 1 .or. is /= 1) cycle

            tmp2 = flds_zf(ikx, it, :)
            call lu_back_substitution(vpadiff_response(:, :, ikxkyz), vpadiff_idx(:, ikxkyz), &
                                      tmp2)

            ! The flux-surface-averaged phi changes all components of the solution, i.e. also
            ! the parallel flow and temperature used in the conservation terms below
            phi(1, ikx, iz, it) = phi(1, ikx, iz, it) + tmp2(1)
            flds_solved(1, ikx, iz, it, :) = flds_solved(1, ikx, iz, it, :) + tmp2
         end do
         deallocate (tmp2)

      end if

      call sum_allreduce(phi)

      ! Collect the solution of the response matrix from all processors
      call sum_allreduce(flds_solved)
      flds = flds_solved
      deallocate (flds_solved)

      call copy_kxkyz(g_in, g)

      ! RHS is g^{***} + Ze/T*<phi^{n+1}>*F0 + 2*dt*nu*J0*F0*(vpa*upar+(v^2-3/2)*temp)
      ! first two terms added via g_to_h subroutine
      call g_to_h(g, phi, bpar, fphi)

      ! Every (kx,ky,z,species) point only changes its own g, so the threads do not share any data
      if (momentum_conservation .or. energy_conservation) then
         !$omp parallel default(none) &
         !$omp firstprivate(kxkyz_lo, nvpa, nmu, idx, momentum_conservation, energy_conservation) &
         !$omp private(ikxkyz, iky, ikx, iz, it, is, tmp) &
         !$omp shared(g, flds, code_dt, spec, maxwell_vpa, maxwell_mu, aj0v, vpa, vperp2, &
         !$omp energy_offset_vpa, energy_offset_mu)
         allocate (tmp(nvpa, nmu))
         !$omp do
         do ikxkyz = kxkyz_lo%llim_proc, kxkyz_lo%ulim_proc
            iky = iky_idx(kxkyz_lo, ikxkyz)
            ikx = ikx_idx(kxkyz_lo, ikxkyz)
            iz = iz_idx(kxkyz_lo, ikxkyz)
            it = it_idx(kxkyz_lo, ikxkyz)
            is = is_idx(kxkyz_lo, ikxkyz)
            tmp = 2.0 * code_dt * spec(is)%nu(is) &
                  * spread(maxwell_vpa(:, is), 2, nmu) * spread(aj0v(:, ikxkyz) * maxwell_mu(1, iz, :, is), 1, nvpa)
            if (momentum_conservation) &
               g(:, :, ikxkyz) = g(:, :, ikxkyz) + tmp * spread(vpa * flds(iky, ikx, iz, it, is + 1), 2, nmu)
            if (energy_conservation) &
               g(:, :, ikxkyz) = g(:, :, ikxkyz) &
                                 + tmp * (spread(vpa**2, 2, nmu) + spread(vperp2(1, iz, :), 1, nvpa) &
                                    - energy_offset_vpa(iz, is) - energy_offset_mu(iz, is)) * flds(iky, ikx, iz, it, idx + is - 1)
         end do
         !$omp end do
         deallocate (tmp)
         !$omp end parallel
      end if

      deallocate (flds, flds_zf)

      ! Now invert system to get h^{n+1}
      call invert_vpadiff_matrix(g)

      ! Now get g^{n+1} from h^{n+1} and phi^{n+1}
      call g_to_h(g, phi, bpar, -fphi)

      deallocate (g_in)
      if (em_fields) deallocate (apar_old, bpar_old, phi_zero)

   end subroutine advance_vpadiff_implicit

   !****************************************************************************
   !                                      Title
   !****************************************************************************
   subroutine advance_mudiff_implicit(phi, apar, bpar, g)

      use mp, only: sum_allreduce
      use calculations_finite_differences, only: tridag
      use linear_solve, only: lu_back_substitution
      use grids_time, only: code_dt
      use parameters_physics, only: fphi
      use parameters_physics, only: include_apar, include_bpar
      use grids_species, only: nspec, spec, has_electron_species
      use grids_z, only: nzgrid, ntubes
      use grids_velocity, only: nmu, nvpa
      use grids_velocity, only: maxwell_vpa, maxwell_mu, vpa, vperp2
      use grids_velocity, only: set_vpa_weights
      use grids_kxky, only: naky, nakx
      use grids_kxky, only: zonal_mode
      use parallelisation_layouts, only: kxkyz_lo
      use parallelisation_layouts, only: iky_idx, ikx_idx, iz_idx, it_idx, is_idx
      use arrays, only: kperp2
      use arrays_gyro_averages, only: aj0v, aj1v
      use calculations_tofrom_ghf, only: g_to_h
      use field_equations_fluxtube, only: advance_fields_fluxtube_using_field_equations
      use arrays, only: efac, denominator_fields_h
      use geometry, only: bmag, dl_over_b
      use grids_species, only: adiabatic_option_switch
      use grids_species, only: adiabatic_option_fieldlineavg

      implicit none

      ! Arguments
      complex, dimension(:, :, -nzgrid:, :), intent(in out) :: phi, apar, bpar
      complex, dimension(:, :, kxkyz_lo%llim_proc:), intent(in out) :: g

      ! Local variables
      integer :: ikxkyz, iky, ikx, iz, it, is, ia
      integer :: idx
      real, dimension(:, :), allocatable :: tmp
      complex, dimension(:), allocatable :: tmp2
      complex, dimension(:, :, :, :, :), allocatable :: flds, flds_solved
      complex, dimension(:, :, :), allocatable :: flds_zf, g_in

      complex, dimension(:, :, :, :), allocatable :: apar_old, bpar_old, phi_zero
      logical :: em_fields

      !----------------------------------------------------------------------

      ia = 1

      ! Store input g for use later, as g will be overwritten below
      allocate (g_in(nvpa, nmu, kxkyz_lo%llim_proc:kxkyz_lo%ulim_alloc))
      call copy_kxkyz(g, g_in)

      ! h = g + (Z/T) J0 phi F0 + 4 mu (J1/b) bpar F0 uses the B_par of the start of the step, in the inhomogeneous
      ! solution as well as in the final solve. Before, the inhomogeneous solution lacked the B_par part of h, and
      ! its field solve below overwrote B_par (and A_par) with the fields of h_inh, which lacks the Maxwellian
      ! (phi and B_par) part of h; that B_par was then used to convert between g and h.
      em_fields = include_apar .or. include_bpar
      if (em_fields) then
         allocate (apar_old, source=apar); allocate (bpar_old, source=bpar)
         allocate (phi_zero, mold=phi); phi_zero = 0.
         call g_to_h(g, phi_zero, bpar_old, fphi)
      end if

      ! Since backwards difference in time, (I-dt*D)h_inh^{n+1} = g^{***}
      ! g = g^{***}.  tridag below inverts above equation to get h_inh^{n+1}
      call invert_mudiff_matrix(g)

      allocate (flds(naky, nakx, -nzgrid:nzgrid, ntubes, nresponse_mu))
      allocate (flds_zf(nakx, ntubes, nresponse_mu)); flds_zf = 0.

      ! Need to obtain phi^{n+1} and conservation terms using response matrix approach
      ! first get phi_inh^{n+1}
      call advance_fields_fluxtube_using_field_equations(g, phi, apar, bpar, dist='h', skip_fsa=.true.)

      if (em_fields) then
         apar = apar_old; bpar = bpar_old
      end if
      flds(:, :, :, :, 1) = phi

      idx = 2
      
      ! Get upar_inh^{n+1}
      if (momentum_conservation) then
         call get_uperp(g, flds(:, :, :, :, idx:idx + nspec - 1))
         idx = idx + nspec
      end if

      ! Get temp_inh^{n+1}
      if (energy_conservation) call get_temp_mu(g, flds(:, :, :, :, idx:idx + nspec - 1))

      ! The response matrix is only applied on the processor that owns is = 1 for each
      ! (ky,kx,z,tube) point, so store the solution in <flds_solved>, which is summed over
      ! all processors below, since the conservation terms need it for every species
      allocate (flds_solved(naky, nakx, -nzgrid:nzgrid, ntubes, nresponse_mu)); flds_solved = 0.

      phi = 0.0
      do ikxkyz = kxkyz_lo%llim_proc, kxkyz_lo%ulim_proc
         iky = iky_idx(kxkyz_lo, ikxkyz)
         ikx = ikx_idx(kxkyz_lo, ikxkyz)
         iz = iz_idx(kxkyz_lo, ikxkyz)
         it = it_idx(kxkyz_lo, ikxkyz)
         ! all is indices inside ikxkyz super-index have same info
         ! no need to compute multiple times
         is = is_idx(kxkyz_lo, ikxkyz); if (is /= 1) cycle
         call lu_back_substitution(mudiff_response(:, :, ikxkyz), mudiff_idx(:, ikxkyz), &
                                   flds(iky, ikx, iz, it, :))
         flds_solved(iky, ikx, iz, it, :) = flds(iky, ikx, iz, it, :)
         if (.not. has_electron_species(spec) .and. zonal_mode(iky) &
             .and. adiabatic_option_switch == adiabatic_option_fieldlineavg) then
            flds_zf(ikx, it, :) = flds_zf(ikx, it, :) + dl_over_b(ia, iz) * flds(iky, ikx, iz, it, :)
         end if
         phi(iky, ikx, iz, it) = flds(iky, ikx, iz, it, 1)
      end do

      if (.not. has_electron_species(spec) .and. zonal_mode(1) &
          .and. adiabatic_option_switch == adiabatic_option_fieldlineavg) then
         ! Complete flux-surface average
         call sum_allreduce(flds_zf)
         do it = 1, ntubes
            do ikx = 1, nakx
               call lu_back_substitution(mudiff_zf_response(:, :, ikx), mudiff_zf_idx(:, ikx), flds_zf(ikx, it, :))
               ! Multiply by Q, which has a single non-zero component
               flds_zf(ikx, it, 1) = (efac / denominator_fields_h) * flds_zf(ikx, it, 1)
               flds_zf(ikx, it, 2:) = 0.
            end do
         end do

         allocate (tmp2(nresponse_mu))
         do ikxkyz = kxkyz_lo%llim_proc, kxkyz_lo%ulim_proc
            iky = iky_idx(kxkyz_lo, ikxkyz)
            ikx = ikx_idx(kxkyz_lo, ikxkyz)
            iz = iz_idx(kxkyz_lo, ikxkyz)
            it = it_idx(kxkyz_lo, ikxkyz)
            is = is_idx(kxkyz_lo, ikxkyz)

            if (iky /= 1 .or. is /= 1) cycle

            tmp2 = flds_zf(ikx, it, :)
            call lu_back_substitution(mudiff_response(:, :, ikxkyz), mudiff_idx(:, ikxkyz), &
                                      tmp2)

            ! The flux-surface-averaged phi changes all components of the solution, i.e. also
            ! the parallel flow and temperature used in the conservation terms below
            phi(1, ikx, iz, it) = phi(1, ikx, iz, it) + tmp2(1)
            flds_solved(1, ikx, iz, it, :) = flds_solved(1, ikx, iz, it, :) + tmp2
         end do
         deallocate (tmp2)

      end if

      call sum_allreduce(phi)

      ! Collect the solution of the response matrix from all processors
      call sum_allreduce(flds_solved)
      flds = flds_solved
      deallocate (flds_solved)

      call copy_kxkyz(g_in, g)

      ! RHS is g^{***} + Ze/T*<phi^{n+1}>*F0 + ...
      ! first two terms added via g_to_h subroutine
      call g_to_h(g, phi, bpar, fphi)

      ! Every (kx,ky,z,species) point only changes its own g, so the threads do not share any data
      if (momentum_conservation .or. energy_conservation) then
         !$omp parallel default(none) &
         !$omp firstprivate(kxkyz_lo, nvpa, nmu, idx, ia, momentum_conservation, energy_conservation) &
         !$omp private(ikxkyz, iky, ikx, iz, it, is, tmp) &
         !$omp shared(g, flds, code_dt, spec, maxwell_vpa, maxwell_mu, kperp2, vperp2, aj0v, aj1v, bmag, vpa, &
         !$omp energy_offset_vpa, energy_offset_mu)
         allocate (tmp(nvpa, nmu))
         !$omp do
         do ikxkyz = kxkyz_lo%llim_proc, kxkyz_lo%ulim_proc
            iky = iky_idx(kxkyz_lo, ikxkyz)
            ikx = ikx_idx(kxkyz_lo, ikxkyz)
            iz = iz_idx(kxkyz_lo, ikxkyz)
            it = it_idx(kxkyz_lo, ikxkyz)
            is = is_idx(kxkyz_lo, ikxkyz)
            tmp = 2.0 * code_dt * spec(is)%nu(is) &
                  * spread(maxwell_vpa(:, is), 2, nmu) * spread(maxwell_mu(1, iz, :, is), 1, nvpa)
            if (momentum_conservation) &
               g(:, :, ikxkyz) = g(:, :, ikxkyz) + tmp * kperp2(iky, ikx, ia, iz) &
                                 * spread(vperp2(ia, iz, :) * aj1v(:, ikxkyz), 1, nvpa) * (spec(is)%smz / bmag(ia, iz))**2 &
                                 * flds(iky, ikx, iz, it, is + 1)
            if (energy_conservation) &
               g(:, :, ikxkyz) = g(:, :, ikxkyz) &
                                 + flds(iky, ikx, iz, it, idx + is - 1) * tmp * spread(aj0v(:, ikxkyz), 1, nvpa) &
                                 * (spread(vpa**2, 2, nmu) + spread(vperp2(1, iz, :), 1, nvpa) &
                                    - energy_offset_vpa(iz, is) - energy_offset_mu(iz, is))
         end do
         !$omp end do
         deallocate (tmp)
         !$omp end parallel
      end if

      deallocate (flds, flds_zf)

      ! Now invert system to get h^{n+1}
      call invert_mudiff_matrix(g)

      ! Now get g^{n+1} from h^{n+1} and phi^{n+1}
      call g_to_h(g, phi, bpar, -fphi)

      deallocate (g_in)
      if (em_fields) deallocate (apar_old, bpar_old, phi_zero)

   end subroutine advance_mudiff_implicit

   !****************************************************************************
   !                 Threaded helper routines of the implicit solve
   !****************************************************************************
   ! The implicit Dougherty operator works on the velocity-local distribution
   ! g(vpa, mu, kxkyz), so every (kx,ky,z,species) point can be treated by its own
   ! thread. These routines thread the loops over the local (kx,ky,z,species) points;
   ! each point only changes its own data, so the results do not depend on the number
   ! of threads.
   !****************************************************************************

   ! Copy g_from into g_to (a whole-array assignment is not shared among the threads)
   subroutine copy_kxkyz(g_from, g_to)

      use parallelisation_layouts, only: kxkyz_lo

      implicit none

      complex, dimension(:, :, kxkyz_lo%llim_proc:), intent(in) :: g_from
      complex, dimension(:, :, kxkyz_lo%llim_proc:), intent(out) :: g_to

      integer :: ikxkyz

      !----------------------------------------------------------------------

      !$omp parallel do default(none) &
      !$omp firstprivate(kxkyz_lo) &
      !$omp private(ikxkyz) &
      !$omp shared(g_from, g_to)
      do ikxkyz = kxkyz_lo%llim_proc, kxkyz_lo%ulim_proc
         g_to(:, :, ikxkyz) = g_from(:, :, ikxkyz)
      end do
      !$omp end parallel do

   end subroutine copy_kxkyz

   ! Solve (I - dt*D_vpa) h = g for every (mu, kx, ky, z, species) point
   subroutine invert_vpadiff_matrix(g)

      use calculations_finite_differences, only: tridag
      use grids_velocity, only: nmu
      use parallelisation_layouts, only: kxkyz_lo, is_idx

      implicit none

      complex, dimension(:, :, kxkyz_lo%llim_proc:), intent(in out) :: g

      integer :: ikxkyz, is, imu

      !----------------------------------------------------------------------

      !$omp parallel do default(none) &
      !$omp firstprivate(kxkyz_lo, nmu) &
      !$omp private(ikxkyz, is, imu) &
      !$omp shared(g, aa_vpa, bb_vpa, cc_vpa)
      do ikxkyz = kxkyz_lo%llim_proc, kxkyz_lo%ulim_proc
         is = is_idx(kxkyz_lo, ikxkyz)
         do imu = 1, nmu
            call tridag(1, aa_vpa(:, is), bb_vpa(:, ikxkyz), cc_vpa(:, is), g(:, imu, ikxkyz))
         end do
      end do
      !$omp end parallel do

   end subroutine invert_vpadiff_matrix

   ! Solve (I - dt*D_mu) h = g for every (vpa, kx, ky, z, species) point
   subroutine invert_mudiff_matrix(g)

      use calculations_finite_differences, only: tridag
      use grids_velocity, only: nvpa
      use parallelisation_layouts, only: kxkyz_lo, iz_idx, is_idx

      implicit none

      complex, dimension(:, :, kxkyz_lo%llim_proc:), intent(in out) :: g

      integer :: ikxkyz, iz, is, iv

      !----------------------------------------------------------------------

      !$omp parallel do default(none) &
      !$omp firstprivate(kxkyz_lo, nvpa) &
      !$omp private(ikxkyz, iz, is, iv) &
      !$omp shared(g, aa_mu, bb_mu, cc_mu)
      do ikxkyz = kxkyz_lo%llim_proc, kxkyz_lo%ulim_proc
         iz = iz_idx(kxkyz_lo, ikxkyz)
         is = is_idx(kxkyz_lo, ikxkyz)
         do iv = 1, nvpa
            call tridag(1, aa_mu(iz, :, is), bb_mu(:, ikxkyz), cc_mu(iz, :, is), g(iv, :, ikxkyz))
         end do
      end do
      !$omp end parallel do

   end subroutine invert_mudiff_matrix

end module collisions_dougherty
