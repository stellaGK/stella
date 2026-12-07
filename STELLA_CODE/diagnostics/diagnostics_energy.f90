!###############################################################################
!                           ENERGY DIAGNOSTICS
!###############################################################################
!
! This module implements a free-energy closure diagnostic for the gyrokinetic
! equation (GKE): the free-energy change dH/dt is obtained as the projection of
! the GKE RHS onto the free-energy kernel at the single time t_n, and the
! individual RHS terms are projected separately. The exact two-level free-energy
! change is kept as a SEPARATE column. On fully explicit decks the endpoint
! closure dedt_total ~ dedt_projected is first order in dt; on implicit decks
! the columns are solver-probe midpoint values and the closure is also O(dt).
! The exact two-level change is not equal to the projection at finite dt.
!
! Closure layout
! --------------
! The working total is the g-form free energy
!
!     W_total = P_g + E_chi,
!     P_g     = project(g,g) = 0.5 (g,g)_K,
!     E_chi   = 0.5 lambda |phi|^2,   lambda = denominator_fields.
!
! The verification total is C_hg = 0.5 (h,g)_K. Under the discrete
! quasineutrality used by the field solve, W_total and C_hg agree to
! round-off; the production-code check is part of the diagnostic regression
! record.
! E_chi is a decomposition piece of W_total, never an addend of (h,g).
! The legacy mixed total G4 = 0.5 P_h + E_chi is not used.
!
! The diagnostic writes, per saved step:
!   col  1  time
!   col  2  particle energy P_g
!   col  3  field energy E_chi (electrostatic; EM deferred)
!   col  4  total energy W_total = P_g + E_chi
!   col  5  dedt_particle = (P_g(t_n) - P_g(t_{n-1}))/(t_n - t_{n-1})
!   col  6  dedt_field    = (E_chi(t_n) - E_chi(t_{n-1}))/(t_n - t_{n-1})
!   col  7  dedt_total    = dedt_particle + dedt_field
!   col  8  dedt_projected = sum(cols 9..18): explicit terms at t_n, implicit terms are solver-probe midpoint values
!   col  9  drive (wstar / background-gradient source)
!   col 10  heat sources (nonlocal) -> 0 in the local flux-tube limit
!   col 11  collisions
!   col 12  hyp_v (parallel-velocity hyperdiffusion = diss_vpa)
!   col 13  hyp_z (z hyperdiffusion = diss_zed)
!   col 14  hyp_x/y (perpendicular hyperdiffusion = diss_perp)
!   col 15  drifts
!   col 16  parallel streaming
!   col 17  mirror
!   col 18  nonlinearity (ExB)
!
! The term columns are the full h-kernel projections (h,L_i g)_K:
!     P_i = 0.5 (h,L_i g)_K,   full rate = 2 P_i = (h,L_i g)_K.
! The columns store the full rate 2 P_i. The projection identity
! col 8 = sum(cols 9..18) holds BY CONSTRUCTION because dedt_projected is
! defined as that sum; the drifts column is computed directly, not as a
! remainder. The physically meaningful closure check is the endpoint identity
! dedt_total = dedt_projected + O(dt) on a fully explicit deck; it is not a
! round-off closure. The trapezoidal average is not used as a gate.
!
! Normalisation
! -------------
! P_g and the term columns use the same discrete measure as the field solve:
! the default <wgts_vpa> (Simpson unless conservative_wgts_vpa is selected),
! <wgts_mu>, <maxwell_*>, mode_fac and dVolume/volume_total. The diagnostic
! does not switch <wgts_vpa>. P_g is
!     P_g = 0.5 * sum_s < (T_s/F0) |g_s|^2 >
! and E_chi is
!     E_chi = sum_k 0.5 * mode_fac(ky) * dVolume * lambda(k) * |phi_k|^2
! with lambda = denominator_fields (the discrete quasineutrality coefficient).
! All scalars are volume averages over the (kx,zed) grid. The drive term is
! projected onto the same h* kernel as all other terms.
!
! Per-mode array normalisation
! ----------------------------
! Every <*_kxkyz> energy array stores NO dVolume; the consumer applies
!
!     scalar = sum_{kx,ky,zed,tube} array * dVolume(kx,zed) / volume_total.
!
! This mirrors qflux_vs_kxkyz. Energy arrays (particle, field) carry the
! 0.5*mode_fac factor:
!
!     array = 0.5 * mode_fac(ky) * <integrand>.
!
! Term arrays carry the FULL-RATE factor (twice the half-rate projection):
!
!     array = mode_fac(ky) * <integrand> = 2 * [0.5*mode_fac*<integrand>].
!
! The vmu arrays are already volume-averaged and reproduce the scalar through
!     scalar = sum_{vpa,mu} wgts_vpa * wgts_mu_bare * array,
! with the same default <wgts_vpa> as the field solve. field_energy_vmu is
! the scalar broadcast: a plotting convenience, NOT an integral density.
! The global attribute energy_kxkyz_convention records the volume convention.
!
! Gated configurations: full flux surface, electromagnetic runs,
! radial_variation, parallel nonlinearity, parallel flow shear, the
! perpendicular flow-shear remap and the Krook source. init_diagnostics warns
! and disables write_energy and its NetCDF outputs for each.
!
! Full flux surface: disabled on this branch. The archived FFS branch used a
! different (alpha-weighted) representation and is not part of this diagnostic.
! The representation in use is recorded in the 'energy_kxkyz_convention'
! NetCDF attribute.
!
! Modified Boltzmann response: supported. On the zonal row (ky = 0) with
! adiabatic electrons using the field-line-average response, the field-solve
! operator is A phi_z = lambda_z phi_z - efac <phi>_w, with
! <phi>_w = sum_z dl_over_b_z phi_z. E_chi uses 1/2 Re(phi, A phi)_dV/V,
! i.e. 1/2 lambda |phi|^2 - 1/2 efac Re(conj(<phi>_dV) <phi>_w), so
! W_total = 0.5<h|g> holds by construction. On non-zonal rows A phi is
! lambda phi as before. The per-mode field_energy_kxkyz(z) stores
! 1/2 mode_fac Re(conj(phi_z) (A phi)_z) without dVolume and can be negative
! per z; its weighted sum is the energy. The real-space map transforms A phi.
!
! Implicit terms
! --------------
! Explicit terms keep the endpoint projection (h, L_i g)_K. For an implicit
! term the diagnostic instead applies the actual implicit operator S_op once
! to its owned copy g_a with the current code_dt, solves its own discrete QN
! for g_b = S_op(g_a), and projects the exact midpoint change
!
!     dW_op = (h_mid, Delta g)_K,  Delta g = g_b - g_a,
!
! with h_mid = (g_a+g_b)/2 + a(phi_mid) and
! phi_mid = (phi_a+phi_b)/2. The columns of implicit terms are therefore
! solver-probe dW/dt values, in the same full-rate h-kernel units as the
! explicit columns. This includes the field-energy change caused by the
! solver. The hyper columns use the same midpoint form on their advancer
! increments. With drifts_implicit the probe first solves the full implicit
! lump, then reconstructs it into streaming, drifts and drive with the same
! response matrix and sweep (one streaming-only solve, one streaming+drifts
! solve, and the full solve). The reconstruction residual
! max|sum_i dg_i-(g_full-g_a)|/max|g_full-g_a| is ~5e-17 on the test decks;
! the three columns sum to the lump, and the solver phi agrees with the
! diagnostic QN phi to ~1e-15. The closure remains dedt_total ~ dedt_projected
! to O(dt), with the operator-splitting cross terms ignored. The probes borrow
! and restore the time-advance scratch (g1/g2, gvmu, fields_updated), the
! drift coefficients, wstar and the global vpa weights; the simulation state
! is not changed.
!
! The probe columns are signed dW_op/dt values, not guaranteed sinks. On a
! drive-off deck the net streaming+mirror probe can be positive when the
! actual W_total of that run grows; on the collisional decks tested here the
! collision probe is positive as well. Do not assert a negative sign or a
! universal dt ratio (~2) on an arbitrary implicit deck: the reversible
! midpoint exchange can dominate the time-upwind damping. On the drive-off
! energy_closure.in variants the probe is ~20x smaller than the old 1.7-H
! mirror proxy and follows the actual dedt_total. The dt-ratio and sign are
! recorded as diagnostics, not as closure assertions.
!
! Cost
! ----
! With write_energy on the diagnostic keeps five g-sized work arrays
! (g_work, h_work, rhs_work, product_work, g_increment_work). An active
! implicit probe adds g_probe and h_mid (two more); drifts_implicit adds
! three dg arrays. The lump split reuses the probe/dg outputs and the probe's
! save fields; only five real w-sized weight-save arrays are temporary. The
! default implicit streaming+mirror configuration runs two extra implicit
! solves (each followed by a QN solve) per output step; drifts_implicit adds
! two reconstruction solves.
!
! Output representations
! -----------------------
! The diagnostic is written out in three representations:
!   - "kxkyz": on the full (ky,kx,zed,tube,species) grid,
!   - "vmu":  spatially averaged, on the (vpa,mu,species) grid, and
!   - "xy_z": true real-space densities on (x,y,zed,tube[,species]), computed
!             by transforming the amplitudes and multiplying in real space
!             (never by transforming a per-mode power spectrum).
! The first two are written when <write_energy_kxkyz> / <write_energy_vmu>;
! the real-space maps are written when <write_energy_xy> and are stored
! unfolded (the consumer applies dVolume/volume_total and 1/(nx*ny)).
! The NetCDF energy arrays are written as double precision unless
! <energy_precision> = 'single'; the in-memory arrays are real either way.
! The combined (sum-over-species) scalars are written to an ascii file
! (<stem>.energy, 18 columns). Per-species files (<stem>.energy_species_<label>)
! are written when <write_energy_species> = .true. (default off).
!
! Electrostatic only: electromagnetic field energy and Poynting/work terms are
! NOT included (deferred).
!###############################################################################
module diagnostics_energy

   implicit none

   public :: energy_diagnostics_type, energy_diag
   public :: init_energy_diagnostic, finish_energy_diagnostic
   public :: get_free_energy

   type :: energy_diagnostics_type

      !> Closure scalars (combined over all species).
      !> - particle_energy_sum: P_g at t_n (g-form particle energy)
      !> - field_energy_sum:    E_chi at t_n (electrostatic field energy)
      !> - total_energy_sum:    P_g + E_chi (col 4; used for dedt_total)
      !> - dedt_proj_sum:       <h|RHS> at t_n (full-rate h-kernel)
      !> - drive/coll/diss_vpa/diss_zed/diss_perp/nonlinearity/streaming/mirror/
      !>   drifts:           the full-rate per-term projections 2 P_i
      real :: particle_energy_sum
      real :: field_energy_sum
      real :: total_energy_sum
      real :: dedt_proj_sum
      real :: dedt_particle_sum, dedt_field_sum, dedt_total_sum
      real :: drive_sum, coll_sum, diss_vpa_sum, diss_zed_sum, diss_perp_sum
      real :: nonlinearity_sum, streaming_sum, mirror_sum, drifts_sum
      real :: last_particle_energy, last_field_energy, last_total_energy, last_time
      logical :: first_energy_call

      !> Per-species closure scalars (nspec). Used for the per-species ascii
      !> files and the combined sums.
      real, dimension(:), allocatable :: energy_spec, dedt_proj_spec
      real, dimension(:), allocatable :: drive_spec, coll_spec
      real, dimension(:), allocatable :: diss_vpa_spec, diss_zed_spec, diss_perp_spec
      real, dimension(:), allocatable :: nonlinearity_spec, streaming_spec, mirror_spec, drifts_spec

      !> Per-species prefactor (dens*temp)
      real, dimension(:), allocatable :: factor_spec

      !> Work arrays for the velocity/spatial integrals in the projections.
      complex, dimension(:, :, :, :, :), allocatable :: mode_velocity_integral
      complex, dimension(:, :, :), allocatable :: vmu_spatial_integral

      !> Diagnostic-owned work arrays. The diagnostic must not borrow the
      !> time-advance scratch (g0..g4) and must not mutate the simulation
      !> arrays (gnew, phi, apar, bpar, fields_updated, wgts_vpa).
      complex, dimension(:, :, :, :, :), allocatable :: g_work, h_work, rhs_work, product_work, g_increment_work
      complex, dimension(:, :, :, :), allocatable :: phi_work, apar_work, bpar_work
      complex, dimension(:, :, :), allocatable :: vmu_work

      !> Owned state for the endpoint probes of the implicit operators. g_probe
      !> is S_op(g_work); h_mid is the midpoint h state; g_increment_work
      !> holds Delta g / code_dt. The <*_save> arrays restore the borrowed
      !> time-advance scratch and the global velocity weights after each probe.
      complex, dimension(:, :, :, :, :), allocatable :: g_probe, h_mid
      complex, dimension(:, :, :, :, :), allocatable :: dg_stream_work, dg_drift_work, dg_drive_work
      complex, dimension(:, :, :, :), allocatable :: phi_probe, apar_probe, bpar_probe, phi_solver_work
      real, dimension(:), allocatable :: wgts_vpa_save
      real :: lump_residual, lump_sum_error, phi_solver_difference

      !> Per-mode (kxkyz representation) closure terms,
      !> (ky,kx,z,tube,species). Written to NetCDF when write_energy_kxkyz.
      real, dimension(:, :, :, :, :), allocatable :: particle_energy_kxkyz
      real, dimension(:, :, :, :, :), allocatable :: dedt_proj_kxkyz
      real, dimension(:, :, :, :, :), allocatable :: drive_kxkyz, coll_kxkyz
      real, dimension(:, :, :, :, :), allocatable :: diss_vpa_kxkyz, diss_zed_kxkyz
      real, dimension(:, :, :, :, :), allocatable :: diss_perp_kxkyz
      real, dimension(:, :, :, :, :), allocatable :: nonlinearity_kxkyz
      real, dimension(:, :, :, :, :), allocatable :: streaming_kxkyz, mirror_kxkyz, drifts_kxkyz
      real, dimension(:, :, :, :, :), allocatable :: field_energy_kxkyz

      !> Real-space energy densities (unfolded: no dVolume/volume_total and no
      !> 1/(nx*ny) FFT factor). Written to NetCDF when write_energy_xy.
      !> field: (x,y,z,tube); particle and terms: (x,y,z,tube,species).
      real, dimension(:, :, :, :), allocatable :: field_energy_xy_z
      real, dimension(:, :, :, :, :), allocatable :: particle_energy_xy_z

      !> Real-space maps of the individual RHS energy terms. Each is the local
      !> product Re[T(x,y,z) h*(x,y,z)] with the same velocity weights as the
      !> corresponding <*_kxkyz> array, so a single term map is NOT the IFFT of
      !> the per-mode array.
      real, dimension(:, :, :, :, :), allocatable :: dedt_proj_xy_z
      real, dimension(:, :, :, :, :), allocatable :: drive_xy_z, coll_xy_z
      real, dimension(:, :, :, :, :), allocatable :: diss_vpa_xy_z, diss_zed_xy_z, diss_perp_xy_z
      real, dimension(:, :, :, :, :), allocatable :: nonlinearity_xy_z, streaming_xy_z, mirror_xy_z, drifts_xy_z

      !> Per-mode (vmu representation) closure terms,
      !> (vpa,mu,species). Written to NetCDF when write_energy_vmu.
      real, dimension(:, :, :), allocatable :: particle_energy_vmu
      real, dimension(:, :, :), allocatable :: dedt_proj_vmu
      real, dimension(:, :, :), allocatable :: drive_vmu, coll_vmu
      real, dimension(:, :, :), allocatable :: diss_vpa_vmu, diss_zed_vmu
      real, dimension(:, :, :), allocatable :: diss_perp_vmu
      real, dimension(:, :, :), allocatable :: nonlinearity_vmu
      real, dimension(:, :, :), allocatable :: streaming_vmu, mirror_vmu, drifts_vmu
      real, dimension(:, :, :), allocatable :: field_energy_vmu
      real, dimension(:, :, :), allocatable :: field_energy_vmu_dummy

      !> Per-species ascii '.energy_species_<label>' files (optional).
      integer, dimension(:), allocatable :: energy_species_units
      character(len=20), dimension(:), allocatable :: energy_species_labels
   end type energy_diagnostics_type

   type(energy_diagnostics_type), save :: energy_diag

   logical, parameter :: debug = .false.

contains

   !> Initialise the free-energy diagnostic. Allocates all per-species scalar
   !> vectors, the work arrays, and (if requested) the per-mode kxkyz/vmu arrays.
   !> Opens the per-species ascii files when write_energy_species = .true.
   subroutine init_energy_diagnostic(write_energy_kxkyz, write_energy_vmu, write_energy_species, write_energy_xy, restart)

      use mp, only: proc0
      use grids_species, only: nspec, spec, ion_species, electron_species
      use grids_kxky, only: nakx, naky, nx, ny, grid_option_switch, grid_option_box
      use grids_z, only: nzgrid, ntubes
      use grids_velocity, only: nmu, nvpa
      use parameters_physics, only: radial_variation
      use parameters_physics, only: include_parallel_streaming, include_mirror
      use parameters_numerical, only: stream_implicit, mirror_implicit, drifts_implicit
      use dissipation_and_collisions, only: include_collisions, collisions_implicit, hyper_dissipation
      use parallelisation_layouts, only: vmu_lo, kxkyz_lo
      use arrays_distribution_function, only: gnew
      use arrays_fields, only: phi
      use initialise_distribution_function, only: tstart
      use file_utils, only: open_output_file, flush_output_file

      implicit none

      logical, intent(in) :: write_energy_kxkyz
      logical, intent(in) :: write_energy_vmu
      logical, intent(in) :: write_energy_species
      logical, intent(in) :: write_energy_xy
      logical, intent(in) :: restart

      integer :: is, ion_count, elec_count
      real, dimension(1, 1, 1) :: vmu_dummy
      logical :: probe_active

      if (write_energy_xy .and. (grid_option_switch /= grid_option_box .or. radial_variation)) then
         if (proc0) write (*, *) 'ERROR: write_energy_xy requires grid_option = box and radial_variation = .false.'
         error stop
      end if

      if (write_energy_species .and. proc0) then
         if (.not. allocated(energy_diag%energy_species_units)) allocate (energy_diag%energy_species_units(nspec))
         if (.not. allocated(energy_diag%energy_species_labels)) allocate (energy_diag%energy_species_labels(nspec))
         ion_count = 0
         elec_count = 0
         do is = 1, nspec
            if (spec(is)%type == electron_species) then
               elec_count = elec_count + 1
               write (energy_diag%energy_species_labels(is), '(A,I0)') 'electron_', elec_count
            else
               ion_count = ion_count + 1
               write (energy_diag%energy_species_labels(is), '(A,I0)') 'ion_', ion_count
            end if
            call open_output_file(energy_diag%energy_species_units(is), '.energy_species_' // energy_diag%energy_species_labels(is), .not. restart)
            write (energy_diag%energy_species_units(is), '(A)') '# 12 columns: time, energy, dedt_proj,'
            write (energy_diag%energy_species_units(is), '(A)') '#            drive, collisions, diss_vpa, diss_zed, diss_perp,'
            write (energy_diag%energy_species_units(is), '(A)') '#            nonlinearity, streaming, mirror, drifts'
            call flush_output_file(energy_diag%energy_species_units(is))
         end do
      end if

      if (.not. allocated(energy_diag%energy_spec)) allocate (energy_diag%energy_spec(nspec)); energy_diag%energy_spec = 0.
      if (.not. allocated(energy_diag%dedt_proj_spec)) allocate (energy_diag%dedt_proj_spec(nspec)); energy_diag%dedt_proj_spec = 0.
      if (.not. allocated(energy_diag%drive_spec)) allocate (energy_diag%drive_spec(nspec)); energy_diag%drive_spec = 0.
      if (.not. allocated(energy_diag%coll_spec)) allocate (energy_diag%coll_spec(nspec)); energy_diag%coll_spec = 0.
      if (.not. allocated(energy_diag%diss_vpa_spec)) allocate (energy_diag%diss_vpa_spec(nspec)); energy_diag%diss_vpa_spec = 0.
      if (.not. allocated(energy_diag%diss_zed_spec)) allocate (energy_diag%diss_zed_spec(nspec)); energy_diag%diss_zed_spec = 0.
      if (.not. allocated(energy_diag%diss_perp_spec)) allocate (energy_diag%diss_perp_spec(nspec)); energy_diag%diss_perp_spec = 0.
      if (.not. allocated(energy_diag%nonlinearity_spec)) allocate (energy_diag%nonlinearity_spec(nspec)); energy_diag%nonlinearity_spec = 0.
      if (.not. allocated(energy_diag%streaming_spec)) allocate (energy_diag%streaming_spec(nspec)); energy_diag%streaming_spec = 0.
      if (.not. allocated(energy_diag%mirror_spec)) allocate (energy_diag%mirror_spec(nspec)); energy_diag%mirror_spec = 0.
      if (.not. allocated(energy_diag%drifts_spec)) allocate (energy_diag%drifts_spec(nspec)); energy_diag%drifts_spec = 0.

      if (.not. allocated(energy_diag%factor_spec)) allocate (energy_diag%factor_spec(nspec)); energy_diag%factor_spec = 0.

      if (.not. allocated(energy_diag%mode_velocity_integral)) then
         allocate (energy_diag%mode_velocity_integral(naky, nakx, -nzgrid:nzgrid, ntubes, nspec))
         energy_diag%mode_velocity_integral = 0.
      end if
      if (write_energy_vmu) then
         if (.not. allocated(energy_diag%vmu_spatial_integral)) then
            allocate (energy_diag%vmu_spatial_integral(nvpa, nmu, nspec))
            energy_diag%vmu_spatial_integral = 0.
         end if
      end if

      ! Diagnostic-owned work copies. These replace the borrowed time-advance
      ! scratch (g0..g4); the diagnostic only reads its intent(in)
      ! arguments and works on these copies.
      if (.not. allocated(energy_diag%g_work)) then
         allocate (energy_diag%g_work(naky, nakx, -nzgrid:nzgrid, ntubes, vmu_lo%llim_proc:vmu_lo%ulim_proc))
         energy_diag%g_work = 0.
      end if
      if (.not. allocated(energy_diag%g_increment_work)) then
         allocate (energy_diag%g_increment_work(naky, nakx, -nzgrid:nzgrid, ntubes, vmu_lo%llim_proc:vmu_lo%ulim_proc))
         energy_diag%g_increment_work = 0.
      end if
      if (.not. allocated(energy_diag%h_work)) then
         allocate (energy_diag%h_work(naky, nakx, -nzgrid:nzgrid, ntubes, vmu_lo%llim_proc:vmu_lo%ulim_proc))
         energy_diag%h_work = 0.
      end if
      if (.not. allocated(energy_diag%rhs_work)) then
         allocate (energy_diag%rhs_work(naky, nakx, -nzgrid:nzgrid, ntubes, vmu_lo%llim_proc:vmu_lo%ulim_proc))
         energy_diag%rhs_work = 0.
      end if
      ! product_work is the per-mode product scratch used by both the kxkyz
      ! scalar projection and the vmu scatter; it cannot be gated on
      ! write_energy_vmu.
      if (.not. allocated(energy_diag%product_work)) then
         allocate (energy_diag%product_work(naky, nakx, -nzgrid:nzgrid, ntubes, vmu_lo%llim_proc:vmu_lo%ulim_proc))
         energy_diag%product_work = 0.
      end if
      if (.not. allocated(energy_diag%phi_work)) then
         allocate (energy_diag%phi_work(naky, nakx, -nzgrid:nzgrid, ntubes))
         energy_diag%phi_work = 0.
      end if
      if (.not. allocated(energy_diag%apar_work)) then
         allocate (energy_diag%apar_work(naky, nakx, -nzgrid:nzgrid, ntubes))
         energy_diag%apar_work = 0.
      end if
      if (.not. allocated(energy_diag%bpar_work)) then
         allocate (energy_diag%bpar_work(naky, nakx, -nzgrid:nzgrid, ntubes))
         energy_diag%bpar_work = 0.
      end if
      if (write_energy_vmu) then
         if (.not. allocated(energy_diag%vmu_work)) then
            allocate (energy_diag%vmu_work(nvpa, nmu, kxkyz_lo%llim_proc:kxkyz_lo%ulim_proc))
            energy_diag%vmu_work = 0.
         end if
      end if

      ! The implicit-operator endpoint probes need their own g/field copies and
      ! save buffers for the borrowed time-advance scratch (g1/g2, gvmu) and
      ! the global vpa weights. Allocate them only when the diagnostic can
      ! actually probe an implicit operator (or the implicit hyper advancers).
      probe_active = (stream_implicit .and. include_parallel_streaming) .or. &
                     (mirror_implicit .and. include_mirror) .or. &
                     (collisions_implicit .and. include_collisions) .or. hyper_dissipation
      if (probe_active) then
         if (.not. allocated(energy_diag%g_probe)) then
            allocate (energy_diag%g_probe(naky, nakx, -nzgrid:nzgrid, ntubes, vmu_lo%llim_proc:vmu_lo%ulim_proc))
            energy_diag%g_probe = 0.
         end if
         if (.not. allocated(energy_diag%h_mid)) then
            allocate (energy_diag%h_mid(naky, nakx, -nzgrid:nzgrid, ntubes, vmu_lo%llim_proc:vmu_lo%ulim_proc))
            energy_diag%h_mid = 0.
         end if
         if (.not. allocated(energy_diag%phi_probe)) then
            allocate (energy_diag%phi_probe(naky, nakx, -nzgrid:nzgrid, ntubes))
            energy_diag%phi_probe = 0.
         end if
         if (.not. allocated(energy_diag%apar_probe)) then
            allocate (energy_diag%apar_probe(naky, nakx, -nzgrid:nzgrid, ntubes))
            energy_diag%apar_probe = 0.
         end if
         if (.not. allocated(energy_diag%bpar_probe)) then
            allocate (energy_diag%bpar_probe(naky, nakx, -nzgrid:nzgrid, ntubes))
            energy_diag%bpar_probe = 0.
         end if
         if (.not. allocated(energy_diag%wgts_vpa_save)) then
            allocate (energy_diag%wgts_vpa_save(nvpa))
            energy_diag%wgts_vpa_save = 0.
         end if
      end if

      ! The streaming/drifts/drive lump reconstruction needs three owned
      ! increment arrays and the solver phi for the diagnostic's QN cross-check.
      if (drifts_implicit .and. stream_implicit .and. include_parallel_streaming) then
         if (.not. allocated(energy_diag%dg_stream_work)) then
            allocate (energy_diag%dg_stream_work(naky, nakx, -nzgrid:nzgrid, ntubes, vmu_lo%llim_proc:vmu_lo%ulim_proc))
            energy_diag%dg_stream_work = 0.
         end if
         if (.not. allocated(energy_diag%dg_drift_work)) then
            allocate (energy_diag%dg_drift_work(naky, nakx, -nzgrid:nzgrid, ntubes, vmu_lo%llim_proc:vmu_lo%ulim_proc))
            energy_diag%dg_drift_work = 0.
         end if
         if (.not. allocated(energy_diag%dg_drive_work)) then
            allocate (energy_diag%dg_drive_work(naky, nakx, -nzgrid:nzgrid, ntubes, vmu_lo%llim_proc:vmu_lo%ulim_proc))
            energy_diag%dg_drive_work = 0.
         end if
         if (.not. allocated(energy_diag%phi_solver_work)) then
            allocate (energy_diag%phi_solver_work(naky, nakx, -nzgrid:nzgrid, ntubes))
            energy_diag%phi_solver_work = 0.
         end if
      end if
      energy_diag%lump_residual = 0.
      energy_diag%lump_sum_error = 0.
      energy_diag%phi_solver_difference = 0.

      ! The kxkyz-representation per-mode arrays are only needed when
      ! write_energy_kxkyz is on; the scalar energies are computed independently.
      if (write_energy_kxkyz) then
      if (.not. allocated(energy_diag%particle_energy_kxkyz)) allocate (energy_diag%particle_energy_kxkyz(naky, nakx, -nzgrid:nzgrid, ntubes, nspec))
      if (.not. allocated(energy_diag%dedt_proj_kxkyz)) allocate (energy_diag%dedt_proj_kxkyz(naky, nakx, -nzgrid:nzgrid, ntubes, nspec))
      if (.not. allocated(energy_diag%drive_kxkyz)) allocate (energy_diag%drive_kxkyz(naky, nakx, -nzgrid:nzgrid, ntubes, nspec))
      if (.not. allocated(energy_diag%coll_kxkyz)) allocate (energy_diag%coll_kxkyz(naky, nakx, -nzgrid:nzgrid, ntubes, nspec))
      if (.not. allocated(energy_diag%diss_vpa_kxkyz)) allocate (energy_diag%diss_vpa_kxkyz(naky, nakx, -nzgrid:nzgrid, ntubes, nspec))
      if (.not. allocated(energy_diag%diss_zed_kxkyz)) allocate (energy_diag%diss_zed_kxkyz(naky, nakx, -nzgrid:nzgrid, ntubes, nspec))
      if (.not. allocated(energy_diag%diss_perp_kxkyz)) allocate (energy_diag%diss_perp_kxkyz(naky, nakx, -nzgrid:nzgrid, ntubes, nspec))
      if (.not. allocated(energy_diag%nonlinearity_kxkyz)) allocate (energy_diag%nonlinearity_kxkyz(naky, nakx, -nzgrid:nzgrid, ntubes, nspec))
      if (.not. allocated(energy_diag%streaming_kxkyz)) allocate (energy_diag%streaming_kxkyz(naky, nakx, -nzgrid:nzgrid, ntubes, nspec))
      if (.not. allocated(energy_diag%mirror_kxkyz)) allocate (energy_diag%mirror_kxkyz(naky, nakx, -nzgrid:nzgrid, ntubes, nspec))
      if (.not. allocated(energy_diag%drifts_kxkyz)) allocate (energy_diag%drifts_kxkyz(naky, nakx, -nzgrid:nzgrid, ntubes, nspec))
      if (.not. allocated(energy_diag%field_energy_kxkyz)) allocate (energy_diag%field_energy_kxkyz(naky, nakx, -nzgrid:nzgrid, ntubes, 1))
      end if

      ! The real-space arrays are only needed when write_energy_xy is on.
      if (write_energy_xy) then
         if (.not. allocated(energy_diag%field_energy_xy_z)) then
            allocate (energy_diag%field_energy_xy_z(nx, ny, -nzgrid:nzgrid, ntubes))
            energy_diag%field_energy_xy_z = 0.
         end if
         if (.not. allocated(energy_diag%particle_energy_xy_z)) then
            allocate (energy_diag%particle_energy_xy_z(nx, ny, -nzgrid:nzgrid, ntubes, nspec))
            energy_diag%particle_energy_xy_z = 0.
         end if
         if (.not. allocated(energy_diag%dedt_proj_xy_z)) then
            allocate (energy_diag%dedt_proj_xy_z(nx, ny, -nzgrid:nzgrid, ntubes, nspec))
            energy_diag%dedt_proj_xy_z = 0.
         end if
         if (.not. allocated(energy_diag%drive_xy_z)) then
            allocate (energy_diag%drive_xy_z(nx, ny, -nzgrid:nzgrid, ntubes, nspec))
            energy_diag%drive_xy_z = 0.
         end if
         if (.not. allocated(energy_diag%coll_xy_z)) then
            allocate (energy_diag%coll_xy_z(nx, ny, -nzgrid:nzgrid, ntubes, nspec))
            energy_diag%coll_xy_z = 0.
         end if
         if (.not. allocated(energy_diag%diss_vpa_xy_z)) then
            allocate (energy_diag%diss_vpa_xy_z(nx, ny, -nzgrid:nzgrid, ntubes, nspec))
            energy_diag%diss_vpa_xy_z = 0.
         end if
         if (.not. allocated(energy_diag%diss_zed_xy_z)) then
            allocate (energy_diag%diss_zed_xy_z(nx, ny, -nzgrid:nzgrid, ntubes, nspec))
            energy_diag%diss_zed_xy_z = 0.
         end if
         if (.not. allocated(energy_diag%diss_perp_xy_z)) then
            allocate (energy_diag%diss_perp_xy_z(nx, ny, -nzgrid:nzgrid, ntubes, nspec))
            energy_diag%diss_perp_xy_z = 0.
         end if
         if (.not. allocated(energy_diag%nonlinearity_xy_z)) then
            allocate (energy_diag%nonlinearity_xy_z(nx, ny, -nzgrid:nzgrid, ntubes, nspec))
            energy_diag%nonlinearity_xy_z = 0.
         end if
         if (.not. allocated(energy_diag%streaming_xy_z)) then
            allocate (energy_diag%streaming_xy_z(nx, ny, -nzgrid:nzgrid, ntubes, nspec))
            energy_diag%streaming_xy_z = 0.
         end if
         if (.not. allocated(energy_diag%mirror_xy_z)) then
            allocate (energy_diag%mirror_xy_z(nx, ny, -nzgrid:nzgrid, ntubes, nspec))
            energy_diag%mirror_xy_z = 0.
         end if
         if (.not. allocated(energy_diag%drifts_xy_z)) then
            allocate (energy_diag%drifts_xy_z(nx, ny, -nzgrid:nzgrid, ntubes, nspec))
            energy_diag%drifts_xy_z = 0.
         end if
      end if

      if (write_energy_vmu) then
         if (.not. allocated(energy_diag%particle_energy_vmu)) allocate (energy_diag%particle_energy_vmu(nvpa, nmu, nspec))
         if (.not. allocated(energy_diag%dedt_proj_vmu)) allocate (energy_diag%dedt_proj_vmu(nvpa, nmu, nspec))
         if (.not. allocated(energy_diag%drive_vmu)) allocate (energy_diag%drive_vmu(nvpa, nmu, nspec))
         if (.not. allocated(energy_diag%coll_vmu)) allocate (energy_diag%coll_vmu(nvpa, nmu, nspec))
         if (.not. allocated(energy_diag%diss_vpa_vmu)) allocate (energy_diag%diss_vpa_vmu(nvpa, nmu, nspec))
         if (.not. allocated(energy_diag%diss_zed_vmu)) allocate (energy_diag%diss_zed_vmu(nvpa, nmu, nspec))
         if (.not. allocated(energy_diag%diss_perp_vmu)) allocate (energy_diag%diss_perp_vmu(nvpa, nmu, nspec))
         if (.not. allocated(energy_diag%nonlinearity_vmu)) allocate (energy_diag%nonlinearity_vmu(nvpa, nmu, nspec))
         if (.not. allocated(energy_diag%streaming_vmu)) allocate (energy_diag%streaming_vmu(nvpa, nmu, nspec))
         if (.not. allocated(energy_diag%mirror_vmu)) allocate (energy_diag%mirror_vmu(nvpa, nmu, nspec))
         if (.not. allocated(energy_diag%drifts_vmu)) allocate (energy_diag%drifts_vmu(nvpa, nmu, nspec))
         if (.not. allocated(energy_diag%field_energy_vmu)) allocate (energy_diag%field_energy_vmu(nvpa, nmu, 1))
         if (.not. allocated(energy_diag%field_energy_vmu_dummy)) allocate (energy_diag%field_energy_vmu_dummy(nvpa, nmu, 1))
      end if

      energy_diag%particle_energy_sum = 0.
      energy_diag%field_energy_sum = 0.
      energy_diag%total_energy_sum = 0.
      energy_diag%dedt_proj_sum = 0.
      energy_diag%dedt_particle_sum = 0.
      energy_diag%dedt_field_sum = 0.
      energy_diag%dedt_total_sum = 0.
      energy_diag%drive_sum = 0.
      energy_diag%coll_sum = 0.
      energy_diag%diss_vpa_sum = 0.
      energy_diag%diss_zed_sum = 0.
      energy_diag%diss_perp_sum = 0.
      energy_diag%nonlinearity_sum = 0.
      energy_diag%streaming_sum = 0.
      energy_diag%mirror_sum = 0.
      energy_diag%drifts_sum = 0.
      energy_diag%last_particle_energy = 0.
      energy_diag%last_field_energy = 0.
      energy_diag%last_total_energy = 0.
      energy_diag%last_time = -1.0
      energy_diag%first_energy_call = .true.

      ! On a restart, reconstruct the P_g and E_chi baseline from the restored
      ! g and phi so that the first post-restart derivative is a genuine finite
      ! difference from tstart instead of (H - 0)/(t + 1). The diagnostic uses
      ! the same default velocity weights as the field solve; it does not
      ! switch <wgts_vpa>.
      if (restart) then
         energy_diag%factor_spec = spec%dens * spec%temp
         energy_diag%g_work = gnew
         energy_diag%phi_work = phi
         energy_diag%bpar_work = 0.
         if (allocated(energy_diag%particle_energy_kxkyz)) then
            call project_energy_term(energy_diag%g_work, energy_diag%g_work, energy_diag%factor_spec, energy_diag%energy_spec, &
                                           energy_diag%particle_energy_sum, energy_diag%particle_energy_kxkyz)
         else
            call project_energy_term(energy_diag%g_work, energy_diag%g_work, energy_diag%factor_spec, energy_diag%energy_spec, &
                                           energy_diag%particle_energy_sum)
         end if
         if (allocated(energy_diag%field_energy_kxkyz)) then
            call get_field_energy(energy_diag%phi_work, energy_diag%field_energy_sum, .false., vmu_dummy, .false., &
                                  field_energy_kxkyz=energy_diag%field_energy_kxkyz)
         else
            call get_field_energy(energy_diag%phi_work, energy_diag%field_energy_sum, .false., vmu_dummy, .false.)
         end if
         energy_diag%last_particle_energy = energy_diag%particle_energy_sum
         energy_diag%last_field_energy = energy_diag%field_energy_sum
         energy_diag%last_total_energy = energy_diag%particle_energy_sum + energy_diag%field_energy_sum
         energy_diag%last_time = tstart
         energy_diag%first_energy_call = .false.
      end if

   end subroutine init_energy_diagnostic

   !> Compute one GKE RHS energy term on the (ky,kx,zed,tube,species) grid.
   !>
   !> Projects < term * h* / F0 >, integrated over velocity space. The per-mode
   !> array (term_kxkyz) stores 0.5*mode_fac(ky)*Re[factor*velocity_integral]
   !> WITHOUT the dVolume weight; the per-species scalars (sum_spec) apply
   !> dVolume/volume_total. For the term columns the caller passes
   !> factor_spec = 2*dens*temp, so the stored result is the full-rate
   !> h-kernel projection (h,L_i g)_K = 2 P_i. See the module header.
   !>
   !> When <write_xy> is true, the true real-space density of the term is also
   !> accumulated in <term_xy_z>: the local product term(x,y) * h*(x,y), summed
   !> over the local vmu slices with the same velocity weights. This requires
   !> transforming BOTH amplitudes; transforming term_kxkyz instead would give
   !> an autocorrelation, not a local density. There is no mode_fac in real
   !> space (the full +-ky transform already counts both signs), leaving the
   !> single 0.5 that matches the per-mode convention above.
   subroutine get_one_energy_term_kxkyz(h, term, factor_spec, sum_spec, sum_total, term_kxkyz, &
                                        write_xy, term_xy_z)
      use mp, only: proc0, sum_allreduce
      use parallelisation_layouts, only: vmu_lo
      use parallelisation_layouts, only: iv_idx, imu_idx, is_idx
      use grids_species, only: nspec
      use grids_z, only: nzgrid, ntubes
      use grids_velocity, only: maxwell_vpa, maxwell_mu, maxwell_fac
      use grids_velocity, only: wgts_mu, wgts_vpa
      use calculations_volume_averages, only: mode_fac
      use grids_kxky, only: naky, nakx, nx, ny
      use geometry, only: dVolume
      use calculations_volume_averages, only: volume_total

      implicit none
      complex, dimension(:, :, -nzgrid:, :, vmu_lo%llim_proc:), intent(in) :: h, term

      real, dimension(nspec), intent(in) :: factor_spec
      real, dimension(nspec), intent(out) :: sum_spec
      real, intent(out) :: sum_total
      real, dimension(:, :, -nzgrid:, :, :), intent(out), optional :: term_kxkyz
      logical, intent(in), optional :: write_xy
      real, dimension(:, :, -nzgrid:, :, :), intent(out), optional :: term_xy_z

      integer :: ivmu, imu, iv, iz, it, is, ia, ikx, iky
      logical :: do_xy
      real, dimension(ny, nx) :: h_xy, term_xy

      do_xy = .false.
      if (present(write_xy) .and. present(term_xy_z)) do_xy = write_xy

      sum_spec = 0.
      if (present(term_kxkyz)) term_kxkyz = 0.
      energy_diag%mode_velocity_integral = 0.
      sum_total = 0.
      energy_diag%product_work = 0.
      if (do_xy) term_xy_z = 0.

      ia = 1
      do ivmu = vmu_lo%llim_proc, vmu_lo%ulim_proc
         iv = iv_idx(vmu_lo, ivmu)
         imu = imu_idx(vmu_lo, ivmu)
         is = is_idx(vmu_lo, ivmu)
         do iz = -nzgrid, nzgrid
            energy_diag%product_work(:, :, iz, :, ivmu) = term(:, :, iz, :, ivmu) * conjg(h(:, :, iz, :, ivmu)) &
                                    / (maxwell_fac(is) * maxwell_vpa(iv, is) * maxwell_mu(ia, iz, imu, is))
            energy_diag%mode_velocity_integral(:, :, iz, :, is) = energy_diag%mode_velocity_integral(:, :, iz, :, is) + &
                                                          wgts_mu(ia, iz, imu) * wgts_vpa(iv) * energy_diag%product_work(:, :, iz, :, ivmu)
            if (do_xy) then
               do it = 1, ntubes
                  call transform_kxky_to_xy(h(:, :, iz, it, ivmu), h_xy)
                  call transform_kxky_to_xy(term(:, :, iz, it, ivmu), term_xy)
                  term_xy_z(:, :, iz, it, is) = term_xy_z(:, :, iz, it, is) + &
                     transpose(0.5 * factor_spec(is) * wgts_vpa(iv) * wgts_mu(ia, iz, imu) &
                        / (maxwell_fac(is) * maxwell_vpa(iv, is) * maxwell_mu(ia, iz, imu, is)) &
                        * term_xy * h_xy)
               end do
            end if
         end do
      end do

      if (present(term_kxkyz)) then
         call sum_allreduce(energy_diag%mode_velocity_integral)
         if (do_xy) call sum_allreduce(term_xy_z)

         if (proc0) then
            do is = 1, nspec
               do it = 1, ntubes
                  do iz = -nzgrid, nzgrid
                     do ikx = 1, nakx
                        do iky = 1, naky
                           ! 0.5*mode_fac(ky): count the +-ky pair once (mode_fac=2
                           ! for ky!=0 gives 0.5*2=1; mode_fac=1 for ky=0 gives 0.5).
                           term_kxkyz(iky, ikx, iz, it, is) = 0.5 * mode_fac(iky) * (real(factor_spec(is) * energy_diag%mode_velocity_integral(iky, ikx, iz, it, is)))
                           sum_spec(is) = sum_spec(is) + term_kxkyz(iky, ikx, iz, it, is) * dVolume(ia, ikx, iz)
                        end do
                     end do
                  end do
               end do
               sum_spec(is) = sum_spec(is) / volume_total
               sum_total = sum_total + sum_spec(is)
            end do
         end if
      else
         ! No per-mode output requested: sum the local velocity integral into
         ! the scalar and reduce only the scalar, not the full complex array.
         do is = 1, nspec
            do it = 1, ntubes
               do iz = -nzgrid, nzgrid
                  do ikx = 1, nakx
                     do iky = 1, naky
                        sum_spec(is) = sum_spec(is) + 0.5 * mode_fac(iky) * &
                           real(factor_spec(is) * energy_diag%mode_velocity_integral(iky, ikx, iz, it, is)) * dVolume(ia, ikx, iz)
                     end do
                  end do
               end do
            end do
            sum_spec(is) = sum_spec(is) / volume_total
         end do
         call sum_allreduce(sum_spec)
         sum_total = sum(sum_spec)
         if (do_xy) call sum_allreduce(term_xy_z)
      end if
      energy_diag%product_work = 0.

   end subroutine get_one_energy_term_kxkyz

   !> Wrapper around get_one_energy_term_kxkyz that allows the per-mode and
   !> real-space outputs to be absent. The optional arrays are allocatable so
   !> callers can pass an unallocated component; the wrapper then selects the
   !> scalar-only path without the caller needing a branch per term.
   subroutine project_energy_term(h, term, factor_spec, sum_spec, sum_total, &
                                  term_kxkyz, write_xy, term_xy_z)

      use parallelisation_layouts, only: vmu_lo
      use grids_species, only: nspec
      use grids_z, only: nzgrid

      implicit none

      complex, dimension(:, :, -nzgrid:, :, vmu_lo%llim_proc:), intent(in) :: h, term
      real, dimension(nspec), intent(in) :: factor_spec
      real, dimension(nspec), intent(out) :: sum_spec
      real, intent(out) :: sum_total
      real, dimension(:, :, :, :, :), allocatable, intent(inout), optional :: term_kxkyz
      logical, intent(in), optional :: write_xy
      real, dimension(:, :, :, :, :), allocatable, intent(inout), optional :: term_xy_z

      logical :: do_xy
      logical :: use_kxkyz

      do_xy = .false.
      if (present(write_xy) .and. present(term_xy_z)) then
         do_xy = write_xy .and. allocated(term_xy_z)
      end if
      use_kxkyz = .false.
      if (present(term_kxkyz)) use_kxkyz = allocated(term_kxkyz)

      if (use_kxkyz) then
         if (do_xy) then
            call get_one_energy_term_kxkyz(h, term, factor_spec, sum_spec, sum_total, term_kxkyz, do_xy, term_xy_z)
         else
            call get_one_energy_term_kxkyz(h, term, factor_spec, sum_spec, sum_total, term_kxkyz)
         end if
      else
         if (do_xy) then
            call get_one_energy_term_kxkyz(h, term, factor_spec, sum_spec, sum_total, write_xy=do_xy, term_xy_z=term_xy_z)
         else
            call get_one_energy_term_kxkyz(h, term, factor_spec, sum_spec, sum_total)
         end if
      end if

   end subroutine project_energy_term

   !> Compute one GKE RHS energy term on the (vpa,mu,species) grid.
   !> Same as get_one_energy_term_kxkyz but the spatial integral is done in the
   !> vmu representation (scatter to vmu, integrate over (vpa,mu) with the bmag
   !> factor from the 2*pi*B_0/m_nu Jacobian). As in the kxkyz routine, the
   !> caller passes 2*dens*temp for term columns to get the full-rate
   !> projection.
   subroutine get_one_energy_term_vmu(h, term, factor_spec, term_vmu)
      use mp, only: proc0, sum_allreduce
      use parallelisation_layouts, only: kxkyz_lo
      use parallelisation_layouts, only: is_idx, ikx_idx, iky_idx, iz_idx, it_idx
      use parallelisation_layouts, only: vmu_lo
      use parallelisation_layouts, only: iv_idx, imu_idx, is_idx
      use grids_species, only: nspec
      use grids_z, only: ntubes, nzgrid
      use grids_velocity, only: maxwell_vpa, maxwell_mu, maxwell_fac
      use grids_velocity, only: nvpa, nmu

      use calculations_volume_averages, only: mode_fac
      use geometry, only: dVolume, bmag
      use calculations_volume_averages, only: volume_total

      use redistribute, only: scatter
      use initialise_redistribute, only: kxkyz2vmu

      implicit none
      complex, dimension(:, :, -nzgrid:, :, vmu_lo%llim_proc:), intent(in) :: h, term

      real, dimension(nspec), intent(in) :: factor_spec

      real, dimension(:, :, :), intent(out) :: term_vmu

      integer :: ivmu, imu, iv, is
      integer :: ikxkyz, iz, it, ia, ikx, iky

      term_vmu = 0.
      energy_diag%vmu_spatial_integral = 0.
      energy_diag%product_work = 0.
      energy_diag%vmu_work = 0.

      ia = 1

      do ivmu = vmu_lo%llim_proc, vmu_lo%ulim_proc
         iv = iv_idx(vmu_lo, ivmu)
         imu = imu_idx(vmu_lo, ivmu)
         is = is_idx(vmu_lo, ivmu)
         do it = 1, ntubes
            do iz = -nzgrid, nzgrid
               energy_diag%product_work(:, :, iz, it, ivmu) = term(:, :, iz, it, ivmu) * conjg(h(:, :, iz, it, ivmu))
            end do
         end do
      end do

      call scatter(kxkyz2vmu, energy_diag%product_work, energy_diag%vmu_work)

      do ikxkyz = kxkyz_lo%llim_proc, kxkyz_lo%ulim_proc
         is = is_idx(kxkyz_lo, ikxkyz)
         ikx = ikx_idx(kxkyz_lo, ikxkyz)
         iky = iky_idx(kxkyz_lo, ikxkyz)
         iz = iz_idx(kxkyz_lo, ikxkyz)
         it = it_idx(kxkyz_lo, ikxkyz)
         do imu = 1, nmu
            do iv = 1, nvpa
               ! The vmu integral carries the explicit bmag (= B_0) factor from the
               ! 2*pi*B_0/m_nu Jacobian; the kxkyz/ASCII form instead folds B_0 into
               ! the velocity weight wgts_mu = 2*bmag*wgts_mu_bare. Both give the same
               ! total P_g: 0.5*mode_fac*2*bmag (kxkyz, with the 0.5 from the +-ky
               ! convention) equals mode_fac*bmag (vmu).
               energy_diag%vmu_spatial_integral(iv, imu, is) = energy_diag%vmu_spatial_integral(iv, imu, is) + mode_fac(iky) * bmag(ia, iz) * &
               factor_spec(is) * energy_diag%vmu_work(iv, imu, ikxkyz) * dVolume(ia, ikx, iz) / (maxwell_fac(is) * maxwell_vpa(iv, is) * maxwell_mu(ia, iz, imu, is))
            end do
         end do
      end do

      energy_diag%vmu_spatial_integral = energy_diag%vmu_spatial_integral / volume_total
      call sum_allreduce(energy_diag%vmu_spatial_integral)

      if (proc0) then
         do is = 1, nspec
            do imu = 1, nmu
               do iv = 1, nvpa
                  term_vmu(iv, imu, is) = real(energy_diag%vmu_spatial_integral(iv, imu, is))
               end do
            end do
         end do
      end if

      energy_diag%product_work = 0.
      energy_diag%vmu_work = 0.

   end subroutine get_one_energy_term_vmu

   !> Transform a (ky,kx) Fourier slice to real space (y,x) using the same
   !> unnormalised FFTW transforms as the rest of the code. The output is
   !> Nx*Ny times the normalised inverse transform; callers that need the
   !> volume-average scalar must apply 1/(nx*ny) themselves.
   subroutine transform_kxky_to_xy(f_kxky, f_xy)

      use calculations_kxky, only: swap_kxky
      use calculations_transforms, only: transform_ky2y, transform_kx2x
      use grids_kxky, only: naky, nakx, naky_all, ikx_max, nx, ny

      implicit none

      complex, dimension(naky, nakx), intent(in) :: f_kxky
      real, dimension(ny, nx), intent(out) :: f_xy

      complex, dimension(naky_all, ikx_max) :: f_swap
      complex, dimension(ny, ikx_max) :: f_ykx

      call swap_kxky(f_kxky, f_swap)
      call transform_ky2y(f_swap, f_ykx)
      call transform_kx2x(f_ykx, f_xy)

   end subroutine transform_kxky_to_xy

   !> Calculate the electrostatic field energy E_chi = sum_k 0.5*mode_fac*dVolume*lambda*|phi_k|^2.
   !> lambda = denominator_fields is the k-dependent quasineutrality coefficient
   !> (1-Gamma_0 for kinetic species; already includes the Boltzmann efac for
   !> adiabatic electrons).
   !>
   !> field_energy_kxkyz stores the per-mode value WITHOUT the dVolume weight;
   !> the scalar applies dVolume/volume_total (see the module header).
   subroutine get_field_energy(phi, field_energy_sum, write_vmu, field_energy_vmu, &
                               write_energy_xy, field_energy_xy_z, field_energy_kxkyz)

      use mp, only: proc0
      use arrays, only: denominator_fields, efac
      use grids_kxky, only: naky, nakx, nx, ny, naky_all, ikx_max, zonal_mode
      use grids_z, only: nzgrid, ntubes
      use grids_velocity, only: nvpa, nmu
      use grids_species, only: spec, has_electron_species
      use grids_species, only: adiabatic_option_switch, adiabatic_option_fieldlineavg
      use calculations_volume_averages, only: mode_fac
      use geometry, only: dVolume, dl_over_b
      use calculations_volume_averages, only: volume_total

      implicit none
      complex, dimension(:, :, -nzgrid:, :), intent(in) :: phi
      real, intent(out) :: field_energy_sum
      logical, intent(in) :: write_vmu
      real, dimension(:, :, :), intent(out) :: field_energy_vmu
      logical, intent(in) :: write_energy_xy
      real, dimension(:, :, -nzgrid:, :), intent(out), optional :: field_energy_xy_z
      real, dimension(:, :, -nzgrid:, :, :), intent(out), optional :: field_energy_kxkyz

      integer :: ikx, iky, iz, it, ia
      real :: tmp
      complex :: phi_w, aphi
      logical :: mbr_zonal
      complex, dimension(naky, nakx) :: am_phi
      real, dimension(ny, nx) :: phi_xy, am_phi_xy

      ia = 1
      field_energy_sum = 0.
      if (present(field_energy_kxkyz)) field_energy_kxkyz = 0.
      if (write_vmu) field_energy_vmu = 0.

      ! The MBR correction to the zonal field-solve operator is active exactly
      ! when the field solve adds it: adiabatic electrons with the
      ! field-line-average response and a zonal mode. For the main field solve
      ! skip_fsa_local is false.
      mbr_zonal = .not. has_electron_species(spec) .and. &
                  adiabatic_option_switch == adiabatic_option_fieldlineavg .and. zonal_mode(1)

      do ikx = 1, nakx
         do iky = 1, naky
            do iz = -nzgrid, nzgrid
               do it = 1, ntubes
                  ! Per-mode value is stored WITHOUT the volume weight; the
                  ! weight is applied only to the scalar below. For the zonal
                  ! row under MBR use (A phi)_z = lambda phi_z - efac <phi>_w;
                  ! otherwise A phi = lambda phi.
                  if (mbr_zonal .and. iky == 1) then
                     phi_w = sum(dl_over_b(ia, :) * phi(1, ikx, :, it))
                     aphi = denominator_fields(iky, ikx, iz) * phi(iky, ikx, iz, it) - efac * phi_w
                  else
                     aphi = denominator_fields(iky, ikx, iz) * phi(iky, ikx, iz, it)
                  end if
                  tmp = 0.5 * mode_fac(iky) * real(conjg(phi(iky, ikx, iz, it)) * aphi)
                  if (present(field_energy_kxkyz)) field_energy_kxkyz(iky, ikx, iz, it, 1) = tmp
                  field_energy_sum = field_energy_sum + tmp * dVolume(ia, ikx, iz)
               end do
            end do
         end do
      end do

      field_energy_sum = field_energy_sum / volume_total

      if (write_energy_xy .and. proc0 .and. present(field_energy_xy_z)) then
         do it = 1, ntubes
            do iz = -nzgrid, nzgrid
               am_phi = denominator_fields(:, :, iz) * phi(:, :, iz, it)
               if (mbr_zonal) then
                  do ikx = 1, nakx
                     phi_w = sum(dl_over_b(ia, :) * phi(1, ikx, :, it))
                     am_phi(1, ikx) = am_phi(1, ikx) - efac * phi_w
                  end do
               end if
               call transform_kxky_to_xy(phi(:, :, iz, it), phi_xy)
               call transform_kxky_to_xy(am_phi, am_phi_xy)
               ! Stored unfolded: no dVolume/volume_total and no 1/(nx*ny).
               field_energy_xy_z(:, :, iz, it) = transpose(0.5 * phi_xy * am_phi_xy)
            end do
         end do
      end if

      if (write_vmu) field_energy_vmu(:, :, 1) = field_energy_sum

   end subroutine get_field_energy

   !> Endpoint probe of one active implicit time-advance operator.
   !>
   !> Applies <S_op> once to the diagnostic-owned g_work with the current
   !> code_dt, solves the diagnostic's own discrete QN for the post-step
   !> potential, and projects the exact midpoint change
   !>
   !>     dW_op = (h_mid, Delta g)_K,   Delta g = S_op(g_a) - g_a.
   !>
   !> The result is the full-rate h-kernel term column in the same units as
   !> the explicit columns. All borrowed module state (g1/g2, gvmu,
   !> fields_updated, wgts_vpa) is saved and restored; the diagnostic does not
   !> leave any probe state in the simulation.
   !>
   !> op_id: 1 = implicit streaming (+ implicit drifts/drive lump)
   !>        2 = implicit mirror
   !>        3 = implicit collisions
   !>        4 = hyp_vpa increment (midpoint h)
   !>        5 = hyp_zed increment (midpoint h)
   !>        6 = hyp_perp increment (midpoint h)
   subroutine probe_implicit_operator(op_id, sum_spec, sum_total, term_kxkyz, term_vmu, term_xy_z, write_xy)

      use mp, only: proc0, max_allreduce
      use grids_time, only: code_dt
      use grids_species, only: nspec
      use parameters_physics, only: fphi
      use parameters_numerical, only: drifts_implicit
      use grids_velocity, only: wgts_vpa
      use field_equations, only: advance_fields, fields_updated
      use calculations_tofrom_ghf, only: g_to_h
      use gk_implicit_terms, only: advance_implicit_terms
      use gk_mirror, only: advance_mirror_implicit
      use dissipation_and_collisions, only: advance_collisions_implicit
      use dissipation_hyper, only: advance_hyper_dissipation, advance_hyper_zed, advance_hyper_vpa
      use timers, only: time_implicit_advance, time_field_solve, time_mirror, time_collisions

      implicit none

      integer, intent(in) :: op_id
      real, dimension(nspec), intent(out) :: sum_spec
      real, intent(out) :: sum_total
      real, dimension(:, :, :, :, :), allocatable, intent(inout), optional :: term_kxkyz
      real, dimension(:, :, :), allocatable, intent(inout), optional :: term_vmu
      real, dimension(:, :, :, :, :), allocatable, intent(inout), optional :: term_xy_z
      logical, intent(in), optional :: write_xy

      real, dimension(nspec) :: factor_rate_spec
      logical :: saved_fields_updated
      real, dimension(2, 3) :: saved_time_implicit_advance
      real, dimension(2, 5) :: saved_time_field_solve
      real, dimension(2, 2) :: saved_time_mirror, saved_time_collisions

      !-------------------------------------------------------------------------

      ! The probes borrow fields_updated and the global vpa weights. Save their
      ! incoming state and restore it before returning. g1/g2 are scratch arrays
      ! (advance_implicit_terms and the FFS diagnostics set them before use),
      ! and gvmu is scattered before every use (advance_fields, mirror and
      ! collision routines); neither carries state across time steps.
      saved_fields_updated = fields_updated
      fields_updated = .false.
      energy_diag%wgts_vpa_save = wgts_vpa
      saved_time_implicit_advance = time_implicit_advance
      saved_time_field_solve = time_field_solve
      saved_time_mirror = time_mirror
      saved_time_collisions = time_collisions

      select case (op_id)
      case (1)
         energy_diag%g_probe = energy_diag%g_work
         energy_diag%phi_probe = energy_diag%phi_work
         energy_diag%apar_probe = energy_diag%apar_work
         energy_diag%bpar_probe = energy_diag%bpar_work
         call advance_implicit_terms(energy_diag%g_probe, energy_diag%phi_probe, &
                                    energy_diag%apar_probe, energy_diag%bpar_probe)
         ! Keep the response-matrix phi for the diagnostic QN cross-check.
         if (drifts_implicit .and. allocated(energy_diag%phi_solver_work)) &
            energy_diag%phi_solver_work = energy_diag%phi_probe
      case (2)
         energy_diag%g_probe = energy_diag%g_work
         energy_diag%apar_probe = energy_diag%apar_work
         call advance_mirror_implicit(.false., energy_diag%g_probe, energy_diag%apar_probe)
      case (3)
         energy_diag%g_probe = energy_diag%g_work
         energy_diag%phi_probe = energy_diag%phi_work
         energy_diag%apar_probe = energy_diag%apar_work
         energy_diag%bpar_probe = energy_diag%bpar_work
         call advance_collisions_implicit(.false., energy_diag%phi_probe, energy_diag%apar_probe, &
                                         energy_diag%bpar_probe, energy_diag%g_probe)
      case (4)
         energy_diag%g_probe = energy_diag%g_work
         energy_diag%g_increment_work = 0.
         call advance_hyper_vpa(energy_diag%g_probe, energy_diag%g_increment_work)
         energy_diag%g_probe = energy_diag%g_probe + energy_diag%g_increment_work
      case (5)
         energy_diag%g_probe = energy_diag%g_work
         energy_diag%g_increment_work = 0.
         call advance_hyper_zed(energy_diag%g_probe, energy_diag%g_increment_work)
         energy_diag%g_probe = energy_diag%g_probe + energy_diag%g_increment_work
      case (6)
         energy_diag%g_probe = energy_diag%g_work
         call advance_hyper_dissipation(energy_diag%g_probe)
      case default
         error stop 'probe_implicit_operator: unknown op_id'
      end select

      ! QN field of g_b with the diagnostic's own field solve. advance_fields
      ! returns early when fields_updated is true, so clear it first.
      energy_diag%phi_probe = 0.
      energy_diag%apar_probe = energy_diag%apar_work
      energy_diag%bpar_probe = energy_diag%bpar_work
      fields_updated = .false.
      call advance_fields(energy_diag%g_probe, energy_diag%phi_probe, energy_diag%apar_probe, &
                         energy_diag%bpar_probe, dist='g')

      ! Cross-check the response-matrix phi against the diagnostic's QN phi.
      if (drifts_implicit .and. allocated(energy_diag%phi_solver_work)) then
         energy_diag%phi_solver_difference = &
            maxval(abs(energy_diag%phi_solver_work - energy_diag%phi_probe)) / &
            max(maxval(abs(energy_diag%phi_solver_work)), 1.0e-30)
         call max_allreduce(energy_diag%phi_solver_difference)
      end if

      ! Midpoint state; h_mid = (g_a+g_b)/2 + a(phi_mid) with the same discrete QN.
      energy_diag%h_mid = 0.5 * (energy_diag%g_work + energy_diag%g_probe)
      energy_diag%phi_probe = 0.5 * (energy_diag%phi_work + energy_diag%phi_probe)
      energy_diag%bpar_probe = 0.5 * (energy_diag%bpar_work + energy_diag%bpar_probe)
      call g_to_h(energy_diag%h_mid, energy_diag%phi_probe, energy_diag%bpar_probe, fphi)

      energy_diag%g_increment_work = (energy_diag%g_probe - energy_diag%g_work) / code_dt
      factor_rate_spec = 2.0 * energy_diag%factor_spec
      call project_energy_term(energy_diag%h_mid, energy_diag%g_increment_work, factor_rate_spec, &
                               sum_spec, sum_total, term_kxkyz, write_xy, term_xy_z)
      if (present(term_vmu)) then
         if (allocated(term_vmu)) call get_one_energy_term_vmu(energy_diag%h_mid, energy_diag%g_increment_work, &
                                                               factor_rate_spec, term_vmu)
      end if

      ! Restore the borrowed module state and keep the probe time out of the
      ! implicit-advance and field-solve timers.
      wgts_vpa = energy_diag%wgts_vpa_save
      fields_updated = saved_fields_updated
      time_implicit_advance = saved_time_implicit_advance
      time_field_solve = saved_time_field_solve
      time_mirror = saved_time_mirror
      time_collisions = saved_time_collisions

   end subroutine probe_implicit_operator

   !> Project one of the reconstructed implicit-term increments Delta g_i
   !> with the already computed midpoint h_mid, in full-rate units.
   subroutine project_probe_delta(delta, sum_spec, sum_total, term_kxkyz, term_vmu, term_xy_z, write_xy)

      use grids_time, only: code_dt
      use grids_species, only: nspec

      implicit none

      complex, dimension(:, :, :, :, :), intent(inout) :: delta
      real, dimension(nspec), intent(out) :: sum_spec
      real, intent(out) :: sum_total
      real, dimension(:, :, :, :, :), allocatable, intent(inout), optional :: term_kxkyz
      real, dimension(:, :, :), allocatable, intent(inout), optional :: term_vmu
      real, dimension(:, :, :, :, :), allocatable, intent(inout), optional :: term_xy_z
      logical, intent(in), optional :: write_xy

      real, dimension(nspec) :: factor_rate_spec

      !-------------------------------------------------------------------------

      delta = delta / code_dt
      factor_rate_spec = 2.0 * energy_diag%factor_spec
      call project_energy_term(energy_diag%h_mid, delta, factor_rate_spec, sum_spec, sum_total, &
                               term_kxkyz, write_xy, term_xy_z)
      if (present(term_vmu)) then
         if (allocated(term_vmu)) call get_one_energy_term_vmu(energy_diag%h_mid, delta, factor_rate_spec, term_vmu)
      end if

   end subroutine project_probe_delta

   !> Split the implicit streaming/drifts/drive lump by reusing the diagnostic's
   !> probe and save buffers. The three term-zeroed/full solves use the same
   !> response matrix and sweep; the output arrays themselves serve as the
   !> solve buffers.
   subroutine reconstruct_implicit_lump(g_a, phi_a, apar_a, bpar_a, g_full, &
                                        dg_stream, dg_drift, dg_drive, residual)

      use mp, only: max_allreduce
      use parallelisation_layouts, only: vmu_lo, kxkyz_lo
      use grids_z, only: nzgrid, ntubes
      use grids_kxky, only: naky, nakx, nalpha
      use grids_velocity, only: nvpa, nmu
      use arrays, only: wstar, wdriftx_g, wdrifty_g, wdriftx_phi, wdrifty_phi
      use field_equations, only: fields_updated
      use gk_implicit_terms, only: advance_implicit_terms
      use timers, only: time_implicit_advance, time_field_solve

      implicit none

      complex, dimension(:, :, -nzgrid:, :, vmu_lo%llim_proc:), intent(in) :: g_a, g_full
      complex, dimension(:, :, -nzgrid:, :), intent(in) :: phi_a, apar_a, bpar_a
      complex, dimension(:, :, -nzgrid:, :, vmu_lo%llim_proc:), intent(out) :: dg_stream, dg_drift, dg_drive
      real, intent(out) :: residual

      real, dimension(:, :, :), allocatable :: wxg_save, wyg_save, wxp_save, wyp_save, ws_save
      real, dimension(2, 3) :: saved_time_implicit_advance
      real, dimension(2, 5) :: saved_time_field_solve
      logical :: fields_save

      !--------------------------------------------------------------

      allocate (wxg_save(nalpha, -nzgrid:nzgrid, vmu_lo%llim_proc:vmu_lo%ulim_alloc))
      allocate (wyg_save(nalpha, -nzgrid:nzgrid, vmu_lo%llim_proc:vmu_lo%ulim_alloc))
      allocate (wxp_save(nalpha, -nzgrid:nzgrid, vmu_lo%llim_proc:vmu_lo%ulim_alloc))
      allocate (wyp_save(nalpha, -nzgrid:nzgrid, vmu_lo%llim_proc:vmu_lo%ulim_alloc))
      allocate (ws_save(nalpha, -nzgrid:nzgrid, vmu_lo%llim_proc:vmu_lo%ulim_alloc))
      wxg_save = wdriftx_g
      wyg_save = wdrifty_g
      wxp_save = wdriftx_phi
      wyp_save = wdrifty_phi
      ws_save = wstar
      fields_save = fields_updated
      saved_time_implicit_advance = time_implicit_advance
      saved_time_field_solve = time_field_solve

      ! Streaming only: zero the drift coefficients and wstar. The dg_stream
      ! array is the solve buffer and then holds S_stream(g_a).
      wdriftx_g = 0.
      wdrifty_g = 0.
      wdriftx_phi = 0.
      wdrifty_phi = 0.
      wstar = 0.
      dg_stream = g_a
      energy_diag%phi_probe = phi_a
      energy_diag%apar_probe = apar_a
      energy_diag%bpar_probe = bpar_a
      fields_updated = .false.
      call advance_implicit_terms(dg_stream, energy_diag%phi_probe, energy_diag%apar_probe, energy_diag%bpar_probe)

      ! Streaming + drifts: restore the drift coefficients, keep wstar zero.
      wdriftx_g = wxg_save
      wdrifty_g = wyg_save
      wdriftx_phi = wxp_save
      wdrifty_phi = wyp_save
      wstar = 0.
      dg_drift = g_a
      energy_diag%phi_probe = phi_a
      energy_diag%apar_probe = apar_a
      energy_diag%bpar_probe = bpar_a
      fields_updated = .false.
      call advance_implicit_terms(dg_drift, energy_diag%phi_probe, energy_diag%apar_probe, energy_diag%bpar_probe)

      ! Restore the borrowed state.
      wdriftx_g = wxg_save
      wdrifty_g = wyg_save
      wdriftx_phi = wxp_save
      wdrifty_phi = wyp_save
      wstar = ws_save
      fields_updated = fields_save
      time_implicit_advance = saved_time_implicit_advance
      time_field_solve = saved_time_field_solve

      dg_drive = g_full - dg_drift
      dg_drift = dg_drift - dg_stream
      dg_stream = dg_stream - g_a
      residual = maxval(abs(dg_stream + dg_drift + dg_drive - (g_full - g_a))) / &
                 max(maxval(abs(g_full - g_a)), 1.0e-30)
      call max_allreduce(residual)

      deallocate (wxg_save, wyg_save, wxp_save, wyp_save, ws_save)

   end subroutine reconstruct_implicit_lump

   !> Calculate the full free-energy closure at the current time step.
   !>
   !> Arguments:
   !>   g_in         - full distribution at t_n (pristine copy; used for P_g) [in]
   !>   phi_in       - electrostatic potential at t_n [in]
   !>   apar_in      - parallel vector potential (EM deferred) [in]
   !>   bpar_in      - parallel magnetic fluctuation (EM deferred) [in]
   !>   istep        - current time step (for the ExB nonlinearity restart flag)
   !>   energy_unit  - ascii unit number for the combined .energy file
   !>   write_energy_vmu - if .true., also compute the vmu-representation terms
   subroutine get_free_energy(g_in, phi_in, apar_in, bpar_in, istep, energy_unit, write_energy_vmu, write_energy_xy)

      use file_utils, only: flush_output_file
      use mp, only: proc0, sum_allreduce
      use parallelisation_layouts, only: vmu_lo
      use parallelisation_layouts, only: iv_idx, imu_idx, is_idx
      use grids_species, only: spec, nspec
      use grids_z, only: nzgrid, ntubes
      use grids_velocity, only: nmu, nvpa
      use grids_velocity, only: wgts_vpa, wgts_mu, maxwell_fac, maxwell_vpa, maxwell_mu
      use parameters_physics, only: fphi
      use calculations_tofrom_ghf, only: g_to_h
      use grids_kxky, only: naky, nakx, nx, ny, naky_all, ikx_max, akx
      use grids_time, only: code_time, code_dt
      use parameters_physics, only: include_nonlinear
      use dissipation_hyper, only: hyp_perp, advance_hyper_dissipation, advance_hyper_zed, advance_hyper_vpa, hyp_vpa, hyp_zed
      use gyrokinetic_equation_explicit, only: advance_wdrift_and_wstar_explicit_flux_tube
      use gk_parallel_streaming, only: advance_parallel_streaming_explicit
      use gk_mirror, only: advance_mirror_explicit
      use gk_ExB_nonlinearity, only: advance_ExB_nonlinearity
      use dissipation_and_collisions, only: advance_collisions_explicit, include_collisions, collisions_implicit, hyper_dissipation
      use parameters_physics, only: include_mirror
      use parameters_physics, only: include_parallel_streaming
      use parameters_physics, only: include_drive, include_apar
      use parameters_numerical, only: stream_implicit, mirror_implicit, drifts_implicit
      use parameters_physics, only: xdriftknob, ydriftknob
      use job_manage, only: time_message
      use timers, only: time_energy_terms
      use debug_flags, only: energy_diagnostics_debug

      implicit none

      complex, dimension(:, :, -nzgrid:, :, vmu_lo%llim_proc:), intent(in) :: g_in
      complex, dimension(:, :, -nzgrid:, :), intent(in) :: phi_in
      complex, dimension(:, :, -nzgrid:, :), intent(in) :: apar_in
      complex, dimension(:, :, -nzgrid:, :), intent(in) :: bpar_in

      integer, intent(in) :: istep
      integer, intent(in) :: energy_unit
      logical, intent(in) :: write_energy_vmu
      logical, intent(in) :: write_energy_xy

      integer :: ivmu, imu, iv, iz, it, is, ia, ikx, iky
      real :: particle_energy
      real :: dedt_proj_sum
      real :: drive_sum, coll_sum, diss_vpa_sum, diss_zed_sum, diss_perp_sum
      real :: nonlinearity_sum, streaming_sum, mirror_sum, drifts_sum
      real :: heat_sources_sum, total_energy
      real :: lump_sum
      real, dimension(nspec) :: factor_rate_spec
      real, dimension(ny, nx) :: g_xy
      logical :: restart_time_step
      logical :: add_wdrifty, add_wdriftx
      logical :: do_hyp_vpa, do_hyp_zed, do_hyp_perp

      ! Gate the drive, drifts and hyper terms exactly like the GKE advance:
      ! drive on include_drive, drifts on the drift knobs (including the
      ! all-kx-zero condition), and hyper on hyper_dissipation plus the
      ! corresponding switch. The fused drift+drive routine applies the same
      ! internal guards; the outer gate just avoids work when a term is off.

      restart_time_step = .false.
      ia = 1

      ! Read the hyper switches only when hyper dissipation was initialised.
      ! hyp_vpa/hyp_zed/hyp_perp are not set when hyper_dissipation is false.
      do_hyp_vpa = .false.
      do_hyp_zed = .false.
      do_hyp_perp = .false.
      if (hyper_dissipation) then
         do_hyp_vpa = hyp_vpa
         do_hyp_zed = hyp_zed
         do_hyp_perp = hyp_perp
      end if

      !--------------------------------------------------------------------
      ! Zero all outputs
      !--------------------------------------------------------------------
      if (allocated(energy_diag%particle_energy_kxkyz)) then
         energy_diag%particle_energy_kxkyz = 0.
         energy_diag%dedt_proj_kxkyz = 0.
         energy_diag%drive_kxkyz = 0.
         energy_diag%coll_kxkyz = 0.
         energy_diag%diss_vpa_kxkyz = 0.
         energy_diag%diss_zed_kxkyz = 0.
         energy_diag%diss_perp_kxkyz = 0.
         energy_diag%nonlinearity_kxkyz = 0.
         energy_diag%streaming_kxkyz = 0.
         energy_diag%mirror_kxkyz = 0.
         energy_diag%drifts_kxkyz = 0.
      end if
      if (write_energy_xy) then
         energy_diag%field_energy_xy_z = 0.
         energy_diag%particle_energy_xy_z = 0.
         energy_diag%dedt_proj_xy_z = 0.
         energy_diag%drive_xy_z = 0.
         energy_diag%coll_xy_z = 0.
         energy_diag%diss_vpa_xy_z = 0.
         energy_diag%diss_zed_xy_z = 0.
         energy_diag%diss_perp_xy_z = 0.
         energy_diag%nonlinearity_xy_z = 0.
         energy_diag%streaming_xy_z = 0.
         energy_diag%mirror_xy_z = 0.
         energy_diag%drifts_xy_z = 0.
      end if
      if (write_energy_vmu) then
         energy_diag%particle_energy_vmu = 0.
         energy_diag%dedt_proj_vmu = 0.
         energy_diag%drive_vmu = 0.
         energy_diag%coll_vmu = 0.
         energy_diag%diss_vpa_vmu = 0.
         energy_diag%diss_zed_vmu = 0.
         energy_diag%diss_perp_vmu = 0.
         energy_diag%nonlinearity_vmu = 0.
         energy_diag%streaming_vmu = 0.
         energy_diag%mirror_vmu = 0.
         energy_diag%drifts_vmu = 0.
      end if

      particle_energy = 0.
      dedt_proj_sum = 0.
      drive_sum = 0.
      coll_sum = 0.
      diss_vpa_sum = 0.
      diss_zed_sum = 0.
      diss_perp_sum = 0.
      nonlinearity_sum = 0.
      streaming_sum = 0.
      mirror_sum = 0.
      drifts_sum = 0.
      heat_sources_sum = 0.
      total_energy = 0.

      ! Work on diagnostic-owned copies: the diagnostic must not mutate the
      ! simulation arrays (gnew, phi, bpar) or the time-advance scratch.
      energy_diag%g_work = g_in
      energy_diag%phi_work = phi_in
      energy_diag%apar_work = 0.
      if (include_apar) energy_diag%apar_work = apar_in
      energy_diag%bpar_work = bpar_in
      energy_diag%h_work = energy_diag%g_work
      call g_to_h(energy_diag%h_work, energy_diag%phi_work, energy_diag%bpar_work, fphi)

      associate (h => energy_diag%h_work, g => energy_diag%g_work, &
                 phi => energy_diag%phi_work, mod_bpar => energy_diag%bpar_work, &
                 term_rhs => energy_diag%rhs_work)

      ! FLAG - electrostatic for now
      if (fphi > epsilon(0.0)) then

         !--------------------------------------------------------------------
         ! Particle energy P_g(t_n) = project(g,g) = 0.5 * <g* | g>
         !--------------------------------------------------------------------
         energy_diag%factor_spec = spec%dens * spec%temp
         call project_energy_term(g, g, energy_diag%factor_spec, energy_diag%energy_spec, particle_energy, energy_diag%particle_energy_kxkyz)

         if (write_energy_vmu) then
            call get_one_energy_term_vmu(g, g, energy_diag%factor_spec, energy_diag%particle_energy_vmu)
         end if

         ! Real-space particle-energy density (unfolded: no dVolume/volume_total
         ! and no 1/(nx*ny)). Each rank handles its local vmu slices, then the
         ! density is summed over all ranks.
         if (write_energy_xy) then
            do ivmu = vmu_lo%llim_proc, vmu_lo%ulim_proc
               iv = iv_idx(vmu_lo, ivmu)
               imu = imu_idx(vmu_lo, ivmu)
               is = is_idx(vmu_lo, ivmu)
               do it = 1, ntubes
                  do iz = -nzgrid, nzgrid
                     call transform_kxky_to_xy(g(:, :, iz, it, ivmu), g_xy)
                     ! 0.5 = the 0.5 free-energy norm; the full +-ky transform
                     ! already counts both signs.
                     energy_diag%particle_energy_xy_z(:, :, iz, it, is) = &
                        energy_diag%particle_energy_xy_z(:, :, iz, it, is) + &
                        transpose(0.5 * energy_diag%factor_spec(is) &
                           * wgts_vpa(iv) * wgts_mu(ia, iz, imu) &
                           / (maxwell_fac(is) * maxwell_vpa(iv, is) * maxwell_mu(ia, iz, imu, is)) &
                           * g_xy**2)
                  end do
               end do
            end do
            call sum_allreduce(energy_diag%particle_energy_xy_z)
         end if

         ! Field energy E_chi (electrostatic) and total W_total = P_g + E_chi
         if (write_energy_xy) then
            if (allocated(energy_diag%field_energy_kxkyz)) then
               call get_field_energy(phi, energy_diag%field_energy_sum, write_energy_vmu, energy_diag%field_energy_vmu, &
                                     write_energy_xy, energy_diag%field_energy_xy_z, energy_diag%field_energy_kxkyz)
            else
               call get_field_energy(phi, energy_diag%field_energy_sum, write_energy_vmu, energy_diag%field_energy_vmu, &
                                     write_energy_xy, energy_diag%field_energy_xy_z)
            end if
         else
            if (allocated(energy_diag%field_energy_kxkyz)) then
               call get_field_energy(phi, energy_diag%field_energy_sum, write_energy_vmu, energy_diag%field_energy_vmu, &
                                     .false., field_energy_kxkyz=energy_diag%field_energy_kxkyz)
            else
               call get_field_energy(phi, energy_diag%field_energy_sum, write_energy_vmu, energy_diag%field_energy_vmu, .false.)
            end if
         end if
         total_energy = particle_energy + energy_diag%field_energy_sum
         energy_diag%particle_energy_sum = particle_energy
         energy_diag%total_energy_sum = total_energy

         ! The projection routines return P_i = 0.5 (h,L_i g)_K. The term
         ! columns store the full physical rate 2 P_i = (h,L_i g)_K, so the
         ! term calls use twice the energy prefactor.
         factor_rate_spec = 2.0 * energy_diag%factor_spec

         !--------------------------------------------------------------------
         ! col 9: drive (project the wstar rate onto h)
         !--------------------------------------------------------------------
         if (energy_diagnostics_debug) call time_message(.false., time_energy_terms(:, 1), 'energy drive')
         ! With drifts_implicit the drive is part of the implicit streaming
         ! solve (wstar in add_drifts_contribution_phi) and is reported there.
         if (include_drive .and. .not. drifts_implicit) then
            term_rhs = 0.
            call advance_wdrift_and_wstar_explicit_flux_tube(energy_diag%g_work, phi, energy_diag%apar_work, &
                                                             mod_bpar, term_rhs, term='drive', time_it=.false.)
            term_rhs = term_rhs / code_dt
            call project_energy_term(h, term_rhs, factor_rate_spec, energy_diag%drive_spec, drive_sum, &
                                           energy_diag%drive_kxkyz, write_energy_xy, energy_diag%drive_xy_z)
            if (write_energy_vmu) call get_one_energy_term_vmu(h, term_rhs, factor_rate_spec, energy_diag%drive_vmu)
         else
            drive_sum = 0.
            energy_diag%drive_spec = 0.
         end if
         if (energy_diagnostics_debug) call time_message(.false., time_energy_terms(:, 1), 'energy drive')

         !--------------------------------------------------------------------
         ! col 11: collisions
         !--------------------------------------------------------------------
         if (energy_diagnostics_debug) call time_message(.false., time_energy_terms(:, 2), 'energy collisions')
         if (include_collisions) then
            if (collisions_implicit) then
               call probe_implicit_operator(3, energy_diag%coll_spec, coll_sum, &
                                            energy_diag%coll_kxkyz, energy_diag%coll_vmu, &
                                            energy_diag%coll_xy_z, write_energy_xy)
            else
               term_rhs = 0.
               call advance_collisions_explicit(g, phi, mod_bpar, term_rhs)
               term_rhs = term_rhs / code_dt
               call project_energy_term(h, term_rhs, factor_rate_spec, energy_diag%coll_spec, coll_sum, &
                                              energy_diag%coll_kxkyz, write_energy_xy, energy_diag%coll_xy_z)
               if (write_energy_vmu) call get_one_energy_term_vmu(h, term_rhs, factor_rate_spec, energy_diag%coll_vmu)
            end if
         else
            coll_sum = 0.
            energy_diag%coll_spec = 0.
         end if
         if (energy_diagnostics_debug) call time_message(.false., time_energy_terms(:, 2), 'energy collisions')

         !--------------------------------------------------------------------
         ! col 12: hyp_v (parallel-velocity hyperdiffusion)
         !--------------------------------------------------------------------
         if (energy_diagnostics_debug) call time_message(.false., time_energy_terms(:, 3), 'energy diss_vpa')
         if (do_hyp_vpa) then
            call probe_implicit_operator(4, energy_diag%diss_vpa_spec, diss_vpa_sum, &
                                         energy_diag%diss_vpa_kxkyz, energy_diag%diss_vpa_vmu, &
                                         energy_diag%diss_vpa_xy_z, write_energy_xy)
         else
            diss_vpa_sum = 0.
            energy_diag%diss_vpa_spec = 0.
         end if
         if (energy_diagnostics_debug) call time_message(.false., time_energy_terms(:, 3), 'energy diss_vpa')

         !--------------------------------------------------------------------
         ! col 13: hyp_z (z hyperdiffusion)
         !--------------------------------------------------------------------
         if (energy_diagnostics_debug) call time_message(.false., time_energy_terms(:, 4), 'energy diss_zed')
         if (do_hyp_zed) then
            call probe_implicit_operator(5, energy_diag%diss_zed_spec, diss_zed_sum, &
                                         energy_diag%diss_zed_kxkyz, energy_diag%diss_zed_vmu, &
                                         energy_diag%diss_zed_xy_z, write_energy_xy)
         else
            diss_zed_sum = 0.
            energy_diag%diss_zed_spec = 0.
         end if
         if (energy_diagnostics_debug) call time_message(.false., time_energy_terms(:, 4), 'energy diss_zed')

         !--------------------------------------------------------------------
         ! col 14: hyp_x/y (perpendicular hyperdiffusion)
         !--------------------------------------------------------------------
         if (energy_diagnostics_debug) call time_message(.false., time_energy_terms(:, 5), 'energy diss_perp')
         if (do_hyp_perp) then
            ! The perpendicular hyper advance is multiplicative (g -> g/D);
            ! probe it on the owned copy and use the midpoint h.
            call probe_implicit_operator(6, energy_diag%diss_perp_spec, diss_perp_sum, &
                                         energy_diag%diss_perp_kxkyz, energy_diag%diss_perp_vmu, &
                                         energy_diag%diss_perp_xy_z, write_energy_xy)
         else
            diss_perp_sum = 0.
            energy_diag%diss_perp_spec = 0.
         end if
         if (energy_diagnostics_debug) call time_message(.false., time_energy_terms(:, 5), 'energy diss_perp')

         !--------------------------------------------------------------------
         ! col 18: nonlinearity
         !--------------------------------------------------------------------
         if (energy_diagnostics_debug) call time_message(.false., time_energy_terms(:, 6), 'energy nonlinearity')
         if (include_nonlinear) then
            term_rhs = 0.
            call advance_ExB_nonlinearity(g, term_rhs, restart_time_step, istep, phi, mod_bpar, adjust_time_step=.false.)
            term_rhs = term_rhs / code_dt
            call project_energy_term(h, term_rhs, factor_rate_spec, energy_diag%nonlinearity_spec, nonlinearity_sum, &
                                           energy_diag%nonlinearity_kxkyz, write_energy_xy, energy_diag%nonlinearity_xy_z)
            if (write_energy_vmu) call get_one_energy_term_vmu(h, term_rhs, factor_rate_spec, energy_diag%nonlinearity_vmu)
         else
            nonlinearity_sum = 0.
            energy_diag%nonlinearity_spec = 0.
         end if
         if (energy_diagnostics_debug) call time_message(.false., time_energy_terms(:, 6), 'energy nonlinearity')

         !--------------------------------------------------------------------
         ! col 16: parallel streaming term
         !--------------------------------------------------------------------
         if (energy_diagnostics_debug) call time_message(.false., time_energy_terms(:, 7), 'energy streaming')
         if (include_parallel_streaming) then
            if (stream_implicit) then
               ! Probe the full implicit solve (lump). With drifts_implicit the
               ! lump is split below using reconstruct_implicit_lump.
               call probe_implicit_operator(1, energy_diag%streaming_spec, streaming_sum, &
                                            energy_diag%streaming_kxkyz, energy_diag%streaming_vmu, &
                                            energy_diag%streaming_xy_z, write_energy_xy)
               if (drifts_implicit) then
                  lump_sum = streaming_sum
                  call reconstruct_implicit_lump(energy_diag%g_work, energy_diag%phi_work, &
                                                 energy_diag%apar_work, energy_diag%bpar_work, &
                                                 energy_diag%g_probe, energy_diag%dg_stream_work, &
                                                 energy_diag%dg_drift_work, energy_diag%dg_drive_work, &
                                                 energy_diag%lump_residual)
                  call project_probe_delta(energy_diag%dg_stream_work, energy_diag%streaming_spec, streaming_sum, &
                                           energy_diag%streaming_kxkyz, energy_diag%streaming_vmu, &
                                           energy_diag%streaming_xy_z, write_energy_xy)
                  call project_probe_delta(energy_diag%dg_drift_work, energy_diag%drifts_spec, drifts_sum, &
                                           energy_diag%drifts_kxkyz, energy_diag%drifts_vmu, &
                                           energy_diag%drifts_xy_z, write_energy_xy)
                  call project_probe_delta(energy_diag%dg_drive_work, energy_diag%drive_spec, drive_sum, &
                                           energy_diag%drive_kxkyz, energy_diag%drive_vmu, &
                                           energy_diag%drive_xy_z, write_energy_xy)
                  energy_diag%lump_sum_error = abs(streaming_sum + drifts_sum + drive_sum - lump_sum) / &
                                               max(abs(lump_sum), 1.0e-30)
                  if (energy_diagnostics_debug) then
                     write (*, '(A,3(ES16.8E3,1X))') 'IMPLICIT_LUMP residual/sum/dphi ', &
                        energy_diag%lump_residual, energy_diag%lump_sum_error, energy_diag%phi_solver_difference
                  end if
               end if
            else
               term_rhs = 0.
               call advance_parallel_streaming_explicit(g, phi, mod_bpar, term_rhs)
               term_rhs = term_rhs / code_dt
               call project_energy_term(h, term_rhs, factor_rate_spec, energy_diag%streaming_spec, streaming_sum, &
                                              energy_diag%streaming_kxkyz, write_energy_xy, energy_diag%streaming_xy_z)
               if (write_energy_vmu) call get_one_energy_term_vmu(h, term_rhs, factor_rate_spec, energy_diag%streaming_vmu)
            end if
         else
            streaming_sum = 0.
            energy_diag%streaming_spec = 0.
         end if
         if (energy_diagnostics_debug) call time_message(.false., time_energy_terms(:, 7), 'energy streaming')

         !--------------------------------------------------------------------
         ! col 17: mirror term
         !--------------------------------------------------------------------
         if (energy_diagnostics_debug) call time_message(.false., time_energy_terms(:, 8), 'energy mirror')
         if (include_mirror) then
            if (mirror_implicit) then
               call probe_implicit_operator(2, energy_diag%mirror_spec, mirror_sum, &
                                            energy_diag%mirror_kxkyz, energy_diag%mirror_vmu, &
                                            energy_diag%mirror_xy_z, write_energy_xy)
            else
               term_rhs = 0.
               call advance_mirror_explicit(g, term_rhs)
               term_rhs = term_rhs / code_dt
               call project_energy_term(h, term_rhs, factor_rate_spec, energy_diag%mirror_spec, mirror_sum, &
                                              energy_diag%mirror_kxkyz, write_energy_xy, energy_diag%mirror_xy_z)
               if (write_energy_vmu) call get_one_energy_term_vmu(h, term_rhs, factor_rate_spec, energy_diag%mirror_vmu)
            end if
         else
            mirror_sum = 0.
            energy_diag%mirror_spec = 0.
         end if
         if (energy_diagnostics_debug) call time_message(.false., time_energy_terms(:, 8), 'energy mirror')

         !--------------------------------------------------------------------
         ! col 15: drifts. The drift projection is computed directly; the
         ! projection identity closes because dedt_projected is the sum of all
         ! term columns, not because drifts is a remainder. Guarded on the drift
         ! knobs (matching the GKE advance), not just the master flags.
         !--------------------------------------------------------------------
         if (energy_diagnostics_debug) call time_message(.false., time_energy_terms(:, 9), 'energy drifts')
         add_wdrifty = abs(ydriftknob) > epsilon(0.0)
         add_wdriftx = abs(xdriftknob) > epsilon(0.0) .and. maxval(abs(akx)) > epsilon(0.0)
         ! With drifts_implicit the drift column was filled by the lump split
         ! in the streaming block above. Otherwise project the explicit drift
         ! operator here.
         if (drifts_implicit) then
            ! drifts_sum and energy_diag%drifts_spec are set by the split
         else if (add_wdrifty .or. add_wdriftx) then
            term_rhs = 0.
            call advance_wdrift_and_wstar_explicit_flux_tube(energy_diag%g_work, phi, energy_diag%apar_work, &
                                                             mod_bpar, term_rhs, term='drift', time_it=.false.)
            term_rhs = term_rhs / code_dt
            call project_energy_term(h, term_rhs, factor_rate_spec, energy_diag%drifts_spec, drifts_sum, &
                                           energy_diag%drifts_kxkyz, write_energy_xy, energy_diag%drifts_xy_z)
            if (write_energy_vmu) call get_one_energy_term_vmu(h, term_rhs, factor_rate_spec, energy_diag%drifts_vmu)
         else
            drifts_sum = 0.
            energy_diag%drifts_spec = 0.
         end if
         if (energy_diagnostics_debug) call time_message(.false., time_energy_terms(:, 9), 'energy drifts')

         !--------------------------------------------------------------------
         ! col 8: dedt_projected = <h | RHS(t_n)>_K = sum of the full-rate
         ! per-term columns (col 10 heat_sources = 0 in the flux-tube limit).
         ! This is a projection identity, not a closure claim.
         !--------------------------------------------------------------------
         dedt_proj_sum = drive_sum + heat_sources_sum + coll_sum + diss_vpa_sum + diss_zed_sum + diss_perp_sum + &
                          nonlinearity_sum + streaming_sum + mirror_sum + drifts_sum
         energy_diag%dedt_proj_sum = dedt_proj_sum

         ! Per-species dedt_projected = sum of per-species term projections
         energy_diag%dedt_proj_spec = energy_diag%drive_spec + energy_diag%coll_spec + energy_diag%diss_vpa_spec + &
                                      energy_diag%diss_zed_spec + energy_diag%diss_perp_spec + energy_diag%nonlinearity_spec + &
                                      energy_diag%streaming_spec + energy_diag%mirror_spec + energy_diag%drifts_spec

         ! Per-mode dedt_projected = sum of per-mode term projections
         if (allocated(energy_diag%dedt_proj_kxkyz)) then
            energy_diag%dedt_proj_kxkyz = energy_diag%drive_kxkyz + energy_diag%coll_kxkyz + energy_diag%diss_vpa_kxkyz + &
                                          energy_diag%diss_zed_kxkyz + energy_diag%diss_perp_kxkyz + energy_diag%nonlinearity_kxkyz + &
                                          energy_diag%streaming_kxkyz + energy_diag%mirror_kxkyz + energy_diag%drifts_kxkyz
         end if
         ! The same identity is linear, so the real-space map of dH/dt is the
         ! sum of the term maps. No extra transforms are needed.
         if (write_energy_xy) then
            energy_diag%dedt_proj_xy_z = energy_diag%drive_xy_z + energy_diag%coll_xy_z + &
               energy_diag%diss_vpa_xy_z + energy_diag%diss_zed_xy_z + energy_diag%diss_perp_xy_z + &
               energy_diag%nonlinearity_xy_z + energy_diag%streaming_xy_z + energy_diag%mirror_xy_z + &
               energy_diag%drifts_xy_z
         end if
         if (write_energy_vmu) then
            energy_diag%dedt_proj_vmu = energy_diag%drive_vmu + energy_diag%coll_vmu + energy_diag%diss_vpa_vmu + &
                                        energy_diag%diss_zed_vmu + energy_diag%diss_perp_vmu + energy_diag%nonlinearity_vmu + &
                                        energy_diag%streaming_vmu + energy_diag%mirror_vmu + energy_diag%drifts_vmu
         end if

      end if

      end associate

      !--------------------------------------------------------------------
      ! Exact two-level change of W_total = P_g + E_chi, kept SEPARATE from
      ! dedt_projected. The exact rate dedt_total = dW_total/dt and the endpoint
      ! projection dedt_projected = <h|RHS> agree only to O(dt) on a fully
      ! explicit deck; this is not a round-off closure and no implicit-term
      ! closure is claimed.
      !
      ! The first row has no previous state: write zero exact derivatives and
      ! seed the baseline. On a restart the baseline is seeded in
      ! init_energy_diagnostic from tstart, so the first post-restart row is a
      ! genuine finite difference (or zero if it is still at tstart).
      !--------------------------------------------------------------------
      if (energy_diag%first_energy_call) then
         energy_diag%dedt_particle_sum = 0.
         energy_diag%dedt_field_sum = 0.
         energy_diag%dedt_total_sum = 0.
         energy_diag%last_particle_energy = particle_energy
         energy_diag%last_field_energy = energy_diag%field_energy_sum
         energy_diag%last_total_energy = total_energy
         energy_diag%last_time = code_time
         energy_diag%first_energy_call = .false.
      else if (code_time - energy_diag%last_time > 1.0e-12) then
         energy_diag%dedt_particle_sum = (particle_energy - energy_diag%last_particle_energy) / (code_time - energy_diag%last_time)
         energy_diag%dedt_field_sum = (energy_diag%field_energy_sum - energy_diag%last_field_energy) / (code_time - energy_diag%last_time)
         energy_diag%dedt_total_sum = energy_diag%dedt_particle_sum + energy_diag%dedt_field_sum
         energy_diag%last_particle_energy = particle_energy
         energy_diag%last_field_energy = energy_diag%field_energy_sum
         energy_diag%last_total_energy = total_energy
         energy_diag%last_time = code_time
      else
         ! Restart baseline row at tstart: no interval has elapsed yet.
         energy_diag%dedt_particle_sum = 0.
         energy_diag%dedt_field_sum = 0.
         energy_diag%dedt_total_sum = 0.
      end if

      !--------------------------------------------------------------------
      ! ASCII output: 18 columns
      !   time, particle_energy, field_energy, total_energy, dedt_particle,
      !   dedt_field, dedt_total, dedt_projected, drive, heat_sources,
      !   collisions, diss_vpa, diss_zed, diss_perp, drifts, streaming,
      !   mirror, nonlinearity
      !
      ! particle_energy = P_g, field_energy = E_chi, total_energy = W_total.
      ! dedt_total is the exact two-level change of W_total. dedt_projected and
      ! every term column are full-rate h-kernel projections (h,L_i g)_K; they
      ! agree with dedt_total only to O(dt) on a fully explicit deck.
      !--------------------------------------------------------------------
      if (proc0) then
         write (energy_unit, '(18e20.8E3)') code_time, particle_energy, energy_diag%field_energy_sum, total_energy, &
            energy_diag%dedt_particle_sum, energy_diag%dedt_field_sum, energy_diag%dedt_total_sum, dedt_proj_sum, &
            drive_sum, heat_sources_sum, coll_sum, diss_vpa_sum, diss_zed_sum, &
            diss_perp_sum, drifts_sum, streaming_sum, mirror_sum, nonlinearity_sum
         call flush_output_file(energy_unit)
      end if

      ! Per-species ascii files (optional)
      if (proc0 .and. allocated(energy_diag%energy_species_units)) then
         do is = 1, nspec
            write (energy_diag%energy_species_units(is), '(12e15.6E3)') &
               code_time, energy_diag%energy_spec(is), energy_diag%dedt_proj_spec(is), &
               energy_diag%drive_spec(is), energy_diag%coll_spec(is), &
               energy_diag%diss_vpa_spec(is), energy_diag%diss_zed_spec(is), &
               energy_diag%diss_perp_spec(is), energy_diag%nonlinearity_spec(is), &
               energy_diag%streaming_spec(is), energy_diag%mirror_spec(is), &
               energy_diag%drifts_spec(is)
         end do
         do is = 1, nspec
            call flush_output_file(energy_diag%energy_species_units(is))
         end do
      end if

   end subroutine get_free_energy

   !> Finalise the free-energy diagnostic: deallocate arrays and close files.
   subroutine finish_energy_diagnostic
      implicit none

      if (allocated(energy_diag%energy_spec)) deallocate (energy_diag%energy_spec)
      if (allocated(energy_diag%dedt_proj_spec)) deallocate (energy_diag%dedt_proj_spec)
      if (allocated(energy_diag%drive_spec)) deallocate (energy_diag%drive_spec)
      if (allocated(energy_diag%coll_spec)) deallocate (energy_diag%coll_spec)
      if (allocated(energy_diag%diss_vpa_spec)) deallocate (energy_diag%diss_vpa_spec)
      if (allocated(energy_diag%diss_zed_spec)) deallocate (energy_diag%diss_zed_spec)
      if (allocated(energy_diag%diss_perp_spec)) deallocate (energy_diag%diss_perp_spec)
      if (allocated(energy_diag%nonlinearity_spec)) deallocate (energy_diag%nonlinearity_spec)
      if (allocated(energy_diag%streaming_spec)) deallocate (energy_diag%streaming_spec)
      if (allocated(energy_diag%mirror_spec)) deallocate (energy_diag%mirror_spec)
      if (allocated(energy_diag%drifts_spec)) deallocate (energy_diag%drifts_spec)
      if (allocated(energy_diag%factor_spec)) deallocate (energy_diag%factor_spec)

      if (allocated(energy_diag%particle_energy_kxkyz)) deallocate (energy_diag%particle_energy_kxkyz)
      if (allocated(energy_diag%dedt_proj_kxkyz)) deallocate (energy_diag%dedt_proj_kxkyz)
      if (allocated(energy_diag%drive_kxkyz)) deallocate (energy_diag%drive_kxkyz)
      if (allocated(energy_diag%coll_kxkyz)) deallocate (energy_diag%coll_kxkyz)
      if (allocated(energy_diag%diss_vpa_kxkyz)) deallocate (energy_diag%diss_vpa_kxkyz)
      if (allocated(energy_diag%diss_zed_kxkyz)) deallocate (energy_diag%diss_zed_kxkyz)
      if (allocated(energy_diag%diss_perp_kxkyz)) deallocate (energy_diag%diss_perp_kxkyz)
      if (allocated(energy_diag%nonlinearity_kxkyz)) deallocate (energy_diag%nonlinearity_kxkyz)
      if (allocated(energy_diag%streaming_kxkyz)) deallocate (energy_diag%streaming_kxkyz)
      if (allocated(energy_diag%mirror_kxkyz)) deallocate (energy_diag%mirror_kxkyz)
      if (allocated(energy_diag%drifts_kxkyz)) deallocate (energy_diag%drifts_kxkyz)
      if (allocated(energy_diag%field_energy_kxkyz)) deallocate (energy_diag%field_energy_kxkyz)
      if (allocated(energy_diag%field_energy_xy_z)) deallocate (energy_diag%field_energy_xy_z)
      if (allocated(energy_diag%particle_energy_xy_z)) deallocate (energy_diag%particle_energy_xy_z)
      if (allocated(energy_diag%dedt_proj_xy_z)) deallocate (energy_diag%dedt_proj_xy_z)
      if (allocated(energy_diag%drive_xy_z)) deallocate (energy_diag%drive_xy_z)
      if (allocated(energy_diag%coll_xy_z)) deallocate (energy_diag%coll_xy_z)
      if (allocated(energy_diag%diss_vpa_xy_z)) deallocate (energy_diag%diss_vpa_xy_z)
      if (allocated(energy_diag%diss_zed_xy_z)) deallocate (energy_diag%diss_zed_xy_z)
      if (allocated(energy_diag%diss_perp_xy_z)) deallocate (energy_diag%diss_perp_xy_z)
      if (allocated(energy_diag%nonlinearity_xy_z)) deallocate (energy_diag%nonlinearity_xy_z)
      if (allocated(energy_diag%streaming_xy_z)) deallocate (energy_diag%streaming_xy_z)
      if (allocated(energy_diag%mirror_xy_z)) deallocate (energy_diag%mirror_xy_z)
      if (allocated(energy_diag%drifts_xy_z)) deallocate (energy_diag%drifts_xy_z)

      if (allocated(energy_diag%particle_energy_vmu)) deallocate (energy_diag%particle_energy_vmu)
      if (allocated(energy_diag%dedt_proj_vmu)) deallocate (energy_diag%dedt_proj_vmu)
      if (allocated(energy_diag%drive_vmu)) deallocate (energy_diag%drive_vmu)
      if (allocated(energy_diag%coll_vmu)) deallocate (energy_diag%coll_vmu)
      if (allocated(energy_diag%diss_vpa_vmu)) deallocate (energy_diag%diss_vpa_vmu)
      if (allocated(energy_diag%diss_zed_vmu)) deallocate (energy_diag%diss_zed_vmu)
      if (allocated(energy_diag%diss_perp_vmu)) deallocate (energy_diag%diss_perp_vmu)
      if (allocated(energy_diag%nonlinearity_vmu)) deallocate (energy_diag%nonlinearity_vmu)
      if (allocated(energy_diag%streaming_vmu)) deallocate (energy_diag%streaming_vmu)
      if (allocated(energy_diag%mirror_vmu)) deallocate (energy_diag%mirror_vmu)
      if (allocated(energy_diag%drifts_vmu)) deallocate (energy_diag%drifts_vmu)
      if (allocated(energy_diag%field_energy_vmu)) deallocate (energy_diag%field_energy_vmu)
      if (allocated(energy_diag%field_energy_vmu_dummy)) deallocate (energy_diag%field_energy_vmu_dummy)

      if (allocated(energy_diag%mode_velocity_integral)) deallocate (energy_diag%mode_velocity_integral)
      if (allocated(energy_diag%vmu_spatial_integral)) deallocate (energy_diag%vmu_spatial_integral)

      if (allocated(energy_diag%g_probe)) deallocate (energy_diag%g_probe)
      if (allocated(energy_diag%h_mid)) deallocate (energy_diag%h_mid)
      if (allocated(energy_diag%phi_probe)) deallocate (energy_diag%phi_probe)
      if (allocated(energy_diag%apar_probe)) deallocate (energy_diag%apar_probe)
      if (allocated(energy_diag%bpar_probe)) deallocate (energy_diag%bpar_probe)
      if (allocated(energy_diag%wgts_vpa_save)) deallocate (energy_diag%wgts_vpa_save)
      if (allocated(energy_diag%dg_stream_work)) deallocate (energy_diag%dg_stream_work)
      if (allocated(energy_diag%dg_drift_work)) deallocate (energy_diag%dg_drift_work)
      if (allocated(energy_diag%dg_drive_work)) deallocate (energy_diag%dg_drive_work)
      if (allocated(energy_diag%phi_solver_work)) deallocate (energy_diag%phi_solver_work)

      if (allocated(energy_diag%energy_species_units)) deallocate (energy_diag%energy_species_units)
      if (allocated(energy_diag%energy_species_labels)) deallocate (energy_diag%energy_species_labels)

   end subroutine finish_energy_diagnostic

end module diagnostics_energy
