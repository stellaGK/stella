!###############################################################################
!################## EXPLICIT TERMS OF THE GYROKINETIC EQUATION #################
!###############################################################################
! 
! This module adds the explicit gyrokinetic terms to the right-hand-side of the 
! gyrokinetic equation, in order to advance the distribution function in time.
! 
! First advance the distribution function <g> in time using the gyrokinetic equation.
! Next, advance the fields (electrostatic potential <phi>, as well as the electromagnetic
! fields <apar> and <bpar>) in time using the quasi-neutrality condition.
! 
!###############################################################################
module gyrokinetic_equation_explicit

   ! Load debug flags
   use debug_flags, only: debug => time_advance_debug

   implicit none

   ! RK6-4 tableau weights (six stages; b5 = 0). The final weight is adjusted
   ! to 1 - (b1+b2+b3+b4+b5) so that the weights sum to one; see
   ! advance_explicit_rk64. They are named parameters so that the consistency
   ! condition is explicit and can be unit-tested.
   real, parameter :: rk64_b1 = -0.15108371
   real, parameter :: rk64_b2 = 0.7538468
   real, parameter :: rk64_b3 = -0.3601660
   real, parameter :: rk64_b4 = 0.5269677
   real, parameter :: rk64_b5 = 0.0
   real, parameter :: rk64_b6 = 0.23043521

   ! Make routines available to stella.f90
   public :: advance_distribution_function_using_explicit_gyrokinetic_terms
   public :: enforce_parallel_boundary_conditions
   public :: advance_wdrift_and_wstar_explicit_flux_tube

   private

contains

   !****************************************************************************
   !                       EXPLICIT TIME ADVANCE SUBROUTINES
   !****************************************************************************
   ! Advance the guiding center distribution equation <g> in k-space in time using 
   ! the gyrokinetic equation. Specifically, the distribution function <g> is updated 
   ! based on all of the terms in the GKE that are advanced explicitly in time.
   !****************************************************************************
   subroutine advance_distribution_function_using_explicit_gyrokinetic_terms(g, restart_time_step, istep)

      ! Parallelisation
      use mp, only: proc0
      use job_manage, only: time_message
      use parallelisation_layouts, only: vmu_lo, iv_idx
      use timers, only: time_gke
      
      ! Fields
      use parameters_physics, only: include_apar
      use arrays_fields, only: phi, apar, bpar
      use field_equations, only: advance_fields
      
      ! Grids
      use grids_z, only: nzgrid

      ! Calculations
      use calculations_tofrom_ghf, only: gbar_to_g
      
      ! Numerical time advance schemes
      use parameters_numerical, only: explicit_algorithm_switch
      use parameters_numerical, only: explicit_algorithm_rk3
      use parameters_numerical, only: explicit_algorithm_rk2
      use parameters_numerical, only: explicit_algorithm_rk4
      use parameters_numerical, only: explicit_algorithm_euler
      use parameters_numerical, only: explicit_algorithm_ssp32
      use parameters_numerical, only: explicit_algorithm_ssp42
      use parameters_numerical, only: explicit_algorithm_ssp52
      use parameters_numerical, only: explicit_algorithm_ssp43
      use parameters_numerical, only: explicit_algorithm_ssp93
      use parameters_numerical, only: explicit_algorithm_rk64

      implicit none

      ! Arguments
      complex, dimension(:, :, -nzgrid:, :, vmu_lo%llim_proc:), intent(in out) :: g
      logical, intent(in out) :: restart_time_step
      integer, intent(in) :: istep

      ! Local variables
      integer :: ivmu

      !-------------------------------------------------------------------------

      ! Start the timer for the explicit part of the solve
      if (proc0) call time_message(.false., time_gke(:, 8), ' explicit')
      
      ! If the fields are not already updated, then update them
      if (include_apar) then
         call advance_fields(g, phi, apar, bpar, dist='g')
      end if

      ! Incoming distribution function is g = h - (Z F0/T) (J0 phi + 4 mu (T/Z) (J1/gamma) bpar)
      ! If <include_apar> = T, convert from g to gbar = g + Z F0/T (2J0 vpa vth apar), as gbar appears in time derivatives
      if (include_apar) then
         call gbar_to_g(g, apar, -1.0)
      end if

      ! Use a numerical time advance scheme to advance the distribution function
      ! in time, based on the explicit terms in the gyrokinetic equation. 
      ! Choose between Forward Euler, the classical Runge-Kutta schemes
      ! (RK2/RK3/RK4), the strong-stability-preserving Shu-Osher SSP schemes
      ! (SSP(3,2), SSP(4,2), SSP(5,2), SSP(4,3), SSP(9,3)) and the six-stage,
      ! fourth-order RK6-4 scheme. The 3rd-order Runge-Kutta scheme is the
      ! default option.
      select case (explicit_algorithm_switch)
      case (explicit_algorithm_euler)
         call advance_explicit_euler(g, restart_time_step, istep)
      case (explicit_algorithm_rk2)
         call advance_explicit_rk2(g, restart_time_step, istep)
      case (explicit_algorithm_rk3)
         call advance_explicit_rk3(g, restart_time_step, istep)
      case (explicit_algorithm_rk4)
         call advance_explicit_rk4(g, restart_time_step, istep)
      case (explicit_algorithm_ssp32)
         call advance_explicit_ssp32(g, restart_time_step, istep)
      case (explicit_algorithm_ssp42)
         call advance_explicit_ssp42(g, restart_time_step, istep)
      case (explicit_algorithm_ssp52)
         call advance_explicit_ssp52(g, restart_time_step, istep)
      case (explicit_algorithm_ssp43)
         call advance_explicit_ssp43(g, restart_time_step, istep)
      case (explicit_algorithm_ssp93)
         call advance_explicit_ssp93(g, restart_time_step, istep)
      case (explicit_algorithm_rk64)
         call advance_explicit_rk64(g, restart_time_step, istep)
      end select

      ! Re-impose the twist-and-shift chain joins on the updated distribution function
      do ivmu = vmu_lo%llim_proc, vmu_lo%ulim_proc
         call enforce_chain_joins(g(:, :, :, :, ivmu), end_of_step=.true.)
      end do

      ! If the fields are not already updated, then update them
      if (include_apar) then
         call advance_fields(g, phi, apar, bpar, dist='gbar')
      end if
      
      ! Later, the implicit solve will use <g> rather than <gbar> to advance the 
      ! distribution function in time. Therefore, convert <gbar> to <g> again
      if (include_apar) then
         call gbar_to_g(g, apar, 1.0)
      end if

      ! Enforce periodicity for periodic (including zonal) modes
      call enforce_periodicity(g)

      ! Stop the timer for the explicit part of the solve
      if (proc0) call time_message(.false., time_gke(:, 8), ' explicit')

   end subroutine advance_distribution_function_using_explicit_gyrokinetic_terms
   
   !****************************************************************************
   !                NEEDED FOR ALL EXPLICIT TIME ADVANCE SUBROUTINES
   !****************************************************************************
   ! solve_gyrokinetic_equation_explicit accepts as argument pdf, the guiding center distribution function in k-space,
   ! and returns rhs_ky, the right-hand side of the gyrokinetic equation in k-space;
   ! i.e., if dg/dt = r, then rhs_ky = r*dt;
   ! note that if include_apar = T, then the input pdf is actually gbar = g + (Ze/T)*(vpa/c)*<Apar>*F0
   !****************************************************************************
   subroutine add_explicit_gyrokinetic_terms(pdf, rhs_ky, restart_time_step, istep)

      ! Parallelisation
      use job_manage, only: time_message
      use multibox, only: add_multibox_krook
      use parallelisation_layouts, only: vmu_lo
      use calculations_transforms, only: transform_y2ky

      ! Fields
      use arrays_fields, only: phi, apar, bpar
      
      ! Distribution function
      use arrays_distribution_function, only: phi_gyro
      
      ! Calculations
      use arrays_gyro_averages, only: j0_ffs
      use calculations_gyro_averages, only: gyro_average
      use calculations_kxky, only: swap_kxky_back
      use calculations_tofrom_ghf, only: gbar_to_g 

      ! Physics flags
      use parameters_physics, only: include_parallel_nonlinearity
      use parameters_physics, only: include_parallel_streaming
      use parameters_physics, only: include_mirror
      use parameters_physics, only: include_apar, include_bpar
      use parameters_physics, only: include_nonlinear
      use parameters_physics, only: full_flux_surface
      use parameters_physics, only: radial_variation
      use parameters_physics, only: xdriftknob, ydriftknob
      use dissipation_and_collisions, only: include_collisions
      use dissipation_and_collisions, only: hyper_dissipation
      use gk_flow_shear, only: g_exb
      
      ! Krook source
      use parameters_multibox, only: include_multibox_krook
      use gk_sources, only: source_option_switch
      use gk_sources, only: source_option_krook
      use gk_sources, only: add_krook_operator
      
      ! Numerical schemes
      use parameters_numerical, only: stream_implicit
      use parameters_numerical, only: mirror_implicit
      use parameters_numerical, only: drifts_implicit
      use dissipation_and_collisions, only: advance_collisions_explicit
      use dissipation_and_collisions, only: collisions_implicit

      ! Grids
      use grids_z, only: nzgrid, ntubes
      use grids_kxky, only: zonal_mode, akx
      use grids_kxky, only: ikx_max, ny, naky_all
      
      ! Routines to add terms to the gyrokinetic equation
      use gk_parallel_streaming, only: advance_parallel_streaming_explicit
      use gk_mirror, only: advance_mirror_explicit
      use gk_flow_shear, only: advance_parallel_flow_shear
      use gk_drive, only: advance_wstar_explicit_ffs
      use gk_magnetic_drift, only: advance_wdriftx_explicit, advance_wdrifty_explicit
      use gk_parallel_nonlinearity, only: advance_parallel_nonlinearity
      use gk_radial_variation, only: advance_radial_variation
      use gk_ExB_nonlinearity, only: advance_ExB_nonlinearity
      use field_equations_radialvariation, only: get_radial_correction
      use field_equations, only: advance_fields
      use field_equations, only: fields_updated

      implicit none

      ! Arguments
      complex, dimension(:, :, -nzgrid:, :, vmu_lo%llim_proc:), intent(in out) :: pdf
      complex, dimension(:, :, -nzgrid:, :, vmu_lo%llim_proc:), intent(out), target :: rhs_ky
      logical, intent(out) :: restart_time_step
      integer, intent(in) :: istep

      ! Local variables
      complex, dimension(:, :, :, :, :), allocatable, target :: rhs_y
      complex, dimension(:, :, :, :, :), pointer :: rhs
      complex, dimension(:, :), allocatable :: rhs_ky_swap
      integer :: iz, it, ivmu

      !-------------------------------------------------------------------------

      ! Re-impose the twist-and-shift chain joins and the periodicity of the periodic
      ! (including zonal) modes on the input of every Runge-Kutta stage
      do ivmu = vmu_lo%llim_proc, vmu_lo%ulim_proc
         call enforce_chain_joins(pdf(:, :, :, :, ivmu))
      end do
      call enforce_periodicity(pdf)

      ! Initialise the right-hand-side of the gyrokinetic equation to zero
      rhs_ky = 0.

      ! If full_flux_surface = .true., then initially obtain the RHS of the GKE in alpha-space;
      ! We will later inverse Fourier transform to get RHS in k_alpha-space
      if (full_flux_surface) then
         ! rhs_ky will always be needed as the array returned by the subroutine,
         ! but intermediate array rhs_y (RHS of gke in alpha-space) only needed for full_flux_surface = .true.
         allocate (rhs_y(ny, ikx_max, -nzgrid:nzgrid, ntubes, vmu_lo%llim_proc:vmu_lo%ulim_alloc))
         rhs_y = 0.
         ! rhs is array referred to for both flux tube and full-flux-surface simulations;
         ! for full-flux-surface it should point to rhs_y
         rhs => rhs_y
      else
         ! rhs is array referred to for both flux tube and full-flux-surface simulations;
         ! for flux tube it should point to rhs_ky
         rhs => rhs_ky
      end if

      ! Start with g in k-space and (ky,kx,z) local
      ! obtain fields corresponding to g
      if (debug) write (*, *) 'time_advance::advance_stella::advance_explicit::solve_gyrokinetic_equation_explicit::advance_fields'

      ! If advancing apar, then gbar is evolved in time rather than g
      if (include_apar) then
         call advance_fields(pdf, phi, apar, bpar, dist='gbar')

         ! Convert from gbar to g = h - (Z F0/T)( J0 phi + 4 mu (T/Z) (J1/gamma) bpar),
         ! as all terms on RHS of GKE use g rather than gbar
         call gbar_to_g(pdf, apar, 1.0)
      else
         call advance_fields(pdf, phi, apar, bpar, dist='g')
      end if

      ! The fields are obtained locally in (kx,z), so also re-impose the chain joins on the fields
      call enforce_chain_joins(phi)
      if (include_apar) call enforce_chain_joins(apar)
      if (include_bpar) call enforce_chain_joins(bpar)

      if (radial_variation) call get_radial_correction(pdf, phi, dist='gbar')

      ! Obtain the gyro-average of the electrostatic potential phi and store in phi_gyro;
      ! this can be a particularly costly operation when simulating a full flux surface
      ! due to the coupling of different k-alphas inherent in the gyro-average;
      ! calculate once here to avoid repeated calculation later
      ! TODO-GA : can this be spec up??
      if (full_flux_surface) call gyro_average(phi, phi_gyro, j0_ffs)

      !! INSERT TEST HERE TO SEE IF dg/dy, dg/dx, d<phi>/dy, d<phi>/dx WILL BE NEEDED
      !! IF SO, PRE-COMPUTE ONCE HERE

      ! Default is to continue with same time step size.
      ! if estimated CFL condition for nonlinear terms is violated
      ! then restart_time_step will be set to .true.
      restart_time_step = .false.
      
      ! Calculate and add ExB nonlinearity to RHS of GK eqn
      ! do this first, as the CFL condition may require a change in time step
      ! and thus recomputation of mirror, wdrift, wstar, and parstream
      if (debug) write (*, *) 'time_advance::advance_stella::advance_explicit::solve_gyrokinetic_equation_explicit::advance_ExB_nonlinearity'
      if (include_nonlinear) call advance_ExB_nonlinearity(pdf, rhs, restart_time_step, istep)

      ! Include contribution from the parallel nonlinearity (aka turbulent acceleration)
      if (include_parallel_nonlinearity .and. .not. restart_time_step) &
         call advance_parallel_nonlinearity(pdf, rhs, restart_time_step)

      if (.not. restart_time_step) then

         ! Include contribution from perp flow shear in the parallel component of the toroidal flow
         if ((g_exb**2) > epsilon(0.0)) call advance_parallel_flow_shear(rhs)

         ! Calculate and add mirror term to RHS of GK eqn
         if (include_mirror .and. .not. mirror_implicit) then
            if (debug) write (*, *) 'time_advance::advance_stella::advance_explicit::solve_gyrokinetic_equation_explicit::advance_mirror_explicit'
            call advance_mirror_explicit(pdf, rhs)
         end if

         if (.not. drifts_implicit .and. .not. full_flux_surface) then
            ! Calculate and add the magnetic drift terms and the omega_* term to RHS of GK eqn,
            ! in one loop over the (vpa,mu,s) points
            if (debug) write (*, *) 'time_advance::advance_stella::advance_explicit::solve_gyrokinetic_equation_explicit::advance_wdrift_and_wstar_explicit_flux_tube'
            call advance_wdrift_and_wstar_explicit_flux_tube(pdf, phi, apar, bpar, rhs)
         else if (.not. drifts_implicit) then
            ! Calculate and add alpha-component of magnetic drift term to RHS of GK eqn
            if (debug) write (*, *) 'time_advance::advance_stella::advance_explicit::solve_gyrokinetic_equation_explicit::advance_wdrifty_explicit'
            if (abs(ydriftknob) > epsilon(0.0)) then
               call advance_wdrifty_explicit(pdf, rhs)
            end if

            ! Calculate and add psi-component of magnetic drift term to RHS of GK eqn
            if (debug) write (*, *) 'time_advance::advance_stella::advance_explicit::solve_gyrokinetic_equation_explicit::advance_wdriftx_explicit'
            if (abs(xdriftknob) > epsilon(0.0)) then
               call advance_wdriftx_explicit(pdf, rhs)
            end if
            
            ! Calculate and add omega_* term to RHS of GK eqn
            if (debug) write (*, *) 'time_advance::advance_stella::advance_explicit::solve_gyrokinetic_equation_explicit::advance_wstar_explicit_ffs'
            call advance_wstar_explicit_ffs(rhs)
         end if

         ! Calculate and add contribution from collisions to RHS of GK eqn
         if (include_collisions .and. .not. collisions_implicit) call advance_collisions_explicit(pdf, phi, bpar, rhs)

         ! Calculate and add parallel streaming term to RHS of GK eqn
         if (include_parallel_streaming .and. (.not. stream_implicit)) then
            if (debug) write (*, *) 'time_advance::advance_stella::advance_explicit::solve_gyrokinetic_equation_explicit::advance_parallel_streaming_explicit'
            call advance_parallel_streaming_explicit(pdf, phi, bpar, rhs)
         end if
         
         if (hyper_dissipation) then
            call advance_hyper_explicit(pdf, rhs)
         end if

         ! If simulating a full flux surface (flux annulus), all terms to this point have been calculated
         ! in real-space in alpha (y); transform to kalpha (ky) space before adding to RHS of GKE.
         ! NB: it may be that for fully explicit calculation, this transform can be eliminated with additional code changes
         if (full_flux_surface) then
            if (debug) write (*, *) 'time_advance::advance_stella::advance_explicit::solve_gyrokinetic_equation_explicit::transform_y2ky'
            allocate (rhs_ky_swap(naky_all, ikx_max))
            it = 1
            do ivmu = vmu_lo%llim_proc, vmu_lo%ulim_proc
               do iz = -nzgrid, nzgrid
                  call transform_y2ky(rhs_y(:, :, iz, it, ivmu), rhs_ky_swap)
                  call swap_kxky_back(rhs_ky_swap, rhs_ky(:, :, iz, it, ivmu))
               end do
               ! ensure that the kx=ky=0 mode is zeroed out
               if (zonal_mode(1) .and. akx(1) < epsilon(0.)) then
                  rhs_ky(1, 1, :, it, ivmu) = 0.0
               end if
            end do
            deallocate (rhs_ky_swap)
         end if

         if (radial_variation) call advance_radial_variation(pdf, rhs)

         if (source_option_switch == source_option_krook) call add_krook_operator(pdf, rhs)

         if (include_multibox_krook) call add_multibox_krook(pdf, rhs)

      end if

      ! if advancing apar, need to convert input pdf back from g to gbar
      if (include_apar) call gbar_to_g(pdf, apar, -1.0)

      fields_updated = .false.

      if (allocated(rhs_y)) deallocate (rhs_y)
      nullify (rhs)

   end subroutine add_explicit_gyrokinetic_terms

   !****************************************************************************
   !                  ADVANCE MAGNETIC DRIFTS AND DRIVE (FLUX TUBE)
   !****************************************************************************
   ! Add the y- and x-components of the magnetic drift term and the drive term to
   ! the RHS of the GK equation for a flux tube, in one loop over the (vpa,mu,s)
   ! points, so that dg/dy, <dphi/dy>, dg/dx, ... are only stored for one ivmu point.
   ! Every element of <gout> gets the terms added in the same order as when the
   ! terms were added one after the other over all ivmu points:
   !     wdrifty_g * dg/dy + wdrifty_phi * <dphi/dy> + wdrifty_bpar * <dbpar/dy>
   !   + wdriftx_g * dg/dx + wdriftx_phi * <dphi/dx> + wdriftx_bpar * <dbpar/dx>
   !   + wstar * d<chi>_theta/dy
   ! where <dbpar/dy> and <dbpar/dx> are gyro-averaged with J1/a, and the drive term
   ! - i omega_{*,k,s} J_0 ϕ_k = <wstar> * i ky J_0 chi_k is calculated with get_dchidy,
   ! with chi = fphi * phi - 2 vpa sqrt(T/m) apar (plus the bpar part).
   ! The whole loop is timed under time_gke(:,4), so for a flux tube the
   ! 'magnetic drift y' timing includes the x-component and the drive term.
   ! The optional term='both'/'drive'/'drift' and time_it arguments let the
   ! free-energy diagnostic evaluate the drive and drift projections separately
   ! without changing the solver path.
   !****************************************************************************
   subroutine advance_wdrift_and_wstar_explicit_flux_tube(g, phi, apar, bpar, gout, term, time_it)

      ! Parallelisation
      use mp, only: proc0
      use job_manage, only: time_message
      use parallelisation_layouts, only: vmu_lo
      use timers, only: time_gke

      ! Data arrays
      use arrays, only: wdrifty_g, wdrifty_phi, wdrifty_bpar
      use arrays, only: wdriftx_g, wdriftx_phi, wdriftx_bpar
      use arrays, only: wstar

      ! Flags
      use parameters_physics, only: include_bpar
      use parameters_physics, only: xdriftknob, ydriftknob

      ! Grids
      use grids_z, only: nzgrid, ntubes
      use grids_kxky, only: naky, nakx, akx

      ! Calculations
      use calculations_gyro_averages, only: gyro_average, gyro_average_j1
      use calculations_kxky_derivatives, only: get_dgdy, get_dgdx, get_dchidy
      use calculations_add_explicit_terms, only: add_explicit_term

      implicit none

      ! Arguments
      complex, dimension(:, :, -nzgrid:, :, vmu_lo%llim_proc:), intent(in) :: g
      complex, dimension(:, :, -nzgrid:, :), intent(in) :: phi, apar, bpar
      complex, dimension(:, :, -nzgrid:, :, vmu_lo%llim_proc:), intent(in out) :: gout
      character(len=*), intent(in), optional :: term
      logical, intent(in), optional :: time_it

      ! Local variables
      integer :: ivmu
      logical :: add_wdrifty, add_wdriftx
      logical :: add_drive, add_drift, do_timing
      complex, dimension(:, :, :, :), allocatable :: g0k, dphidy, dbpardy, dphidx, dbpardx

      !-------------------------------------------------------------------------

      add_drive = .true.
      add_drift = .true.
      do_timing = .true.
      if (present(term)) then
         select case (trim(term))
         case ('both')
            continue
         case ('drive')
            add_drift = .false.
         case ('drift')
            add_drive = .false.
         case default
            error stop 'advance_wdrift_and_wstar_explicit_flux_tube: term must be both, drive or drift'
         end select
      end if
      if (present(time_it)) do_timing = time_it

      ! Start timing the time advance due to the magnetic drifts and the driving gradients
      if (do_timing .and. proc0) call time_message(.false., time_gke(:, 4), ' dgdy advance')

      ! The x-component is also skipped if all kx are zero, since then wdriftx * kx = 0
      add_wdrifty = abs(ydriftknob) > epsilon(0.0)
      add_wdriftx = abs(xdriftknob) > epsilon(0.0) .and. .not. maxval(abs(akx)) < epsilon(0.)

      ! <g0k> holds one term at a single ivmu point; the field derivatives are independent of ivmu
      allocate (g0k(naky, nakx, -nzgrid:nzgrid, ntubes))
      allocate (dphidy(naky, nakx, -nzgrid:nzgrid, ntubes))
      allocate (dbpardy(naky, nakx, -nzgrid:nzgrid, ntubes))
      allocate (dphidx(naky, nakx, -nzgrid:nzgrid, ntubes))
      allocate (dbpardx(naky, nakx, -nzgrid:nzgrid, ntubes))

      ! Calculate dphi/dy, dbpar/dy, dphi/dx and dbpar/dx in (ky,kx) space
      if (add_drift) then
         if (add_wdrifty) call get_dgdy(phi, dphidy)
         if (add_wdrifty .and. include_bpar) call get_dgdy(bpar, dbpardy)
         if (add_wdriftx) call get_dgdx(phi, dphidx)
         if (add_wdriftx .and. include_bpar) call get_dgdx(bpar, dbpardx)
      end if

      ! Iterate over the (mu,vpa,s) points
      do ivmu = vmu_lo%llim_proc, vmu_lo%ulim_proc

         ! Add vM . grad y dg/dy, vM . grad y d<phi>/dy and vM . grad y (4 mu d<bpar>/dy)
         if (add_drift .and. add_wdrifty) then
            call get_dgdy(g(:, :, :, :, ivmu), g0k)
            call add_explicit_term(ivmu, g0k, wdrifty_g(1, :, :), gout)
            call gyro_average(dphidy, ivmu, g0k)
            call add_explicit_term(ivmu, g0k, wdrifty_phi(1, :, :), gout)
            if (include_bpar) then
               call gyro_average_j1(dbpardy, ivmu, g0k)
               call add_explicit_term(ivmu, g0k, wdrifty_bpar(1, :, :), gout)
            end if
         end if

         ! Add vM . grad x dg/dx, vM . grad x d<phi>/dx and vM . grad x (4 mu d<bpar>/dx)
         if (add_drift .and. add_wdriftx) then
            call get_dgdx(g(:, :, :, :, ivmu), g0k)
            call add_explicit_term(ivmu, g0k, wdriftx_g(1, :, :), gout)
            call gyro_average(dphidx, ivmu, g0k)
            call add_explicit_term(ivmu, g0k, wdriftx_phi(1, :, :), gout)
            if (include_bpar) then
               call gyro_average_j1(dbpardx, ivmu, g0k)
               call add_explicit_term(ivmu, g0k, wdriftx_bpar(1, :, :), gout)
            end if
         end if

         ! Add the drive term <wstar> * d<chi>_theta/dy
         if (add_drive) then
            call get_dchidy(ivmu, phi, apar, bpar, g0k)
            call add_explicit_term(ivmu, g0k, wstar(1, :, :), gout)
         end if

      end do

      deallocate (g0k, dphidy, dbpardy, dphidx, dbpardx)

      ! Stop timing the time advance due to the magnetic drifts and the driving gradients
      if (do_timing .and. proc0) call time_message(.false., time_gke(:, 4), ' dgdy advance')

   end subroutine advance_wdrift_and_wstar_explicit_flux_tube

   !****************************************************************************
   !                                      Title
   !****************************************************************************
   subroutine advance_hyper_explicit(gin, gout)

      use parallelisation_layouts, only: vmu_lo
      use grids_z, only: nzgrid, ntubes
      use grids_kxky, only: naky, nakx
      use dissipation_hyper, only: advance_hyper_vpa, advance_hyper_zed
      use dissipation_hyper, only: hyp_zed, hyp_vpa

      implicit none
      
      ! Arguments
      complex, dimension(:, :, -nzgrid:, :, vmu_lo%llim_proc:), intent(in) :: gin
      complex, dimension(:, :, -nzgrid:, :, vmu_lo%llim_proc:), intent(in out) :: gout

      ! Local variables
      complex, dimension(:, :, :, :, :), allocatable :: dg

      !-------------------------------------------------------------------------

      allocate (dg(naky, nakx, -nzgrid:nzgrid, ntubes, vmu_lo%llim_proc:vmu_lo%ulim_alloc)); dg = 0.0

      if (hyp_zed) then
         call advance_hyper_zed(gin, dg)
         gout = gout + dg
      end if
      if (hyp_vpa) then
         call advance_hyper_vpa(gin, dg)
         gout = gout + dg
      end if
      deallocate (dg)
      
   end subroutine advance_hyper_explicit
   
   
!###############################################################################
!######################## EXPLICIT TIME ADVANCE SCHEMES ########################
!###############################################################################

   !****************************************************************************
   !                        EXPLICIT EULER TIME ADVANCE SUBROUTINE
   !****************************************************************************
   ! Uses forward Euler to advance one time step.
   !****************************************************************************
   subroutine advance_explicit_euler(g, restart_time_step, istep)
   
      ! Parallelisation
      use parallelisation_layouts, only: vmu_lo
      use gk_radial_variation, only: mb_communicate
      use parameters_multibox, only: rk_step

      ! Distribution function
      use arrays_distribution_function, only: g0
      
      ! Grids
      use grids_z, only: nzgrid

      implicit none

      ! Arguments
      complex, dimension(:, :, -nzgrid:, :, vmu_lo%llim_proc:), intent(in out) :: g
      logical, intent(in out) :: restart_time_step
      integer, intent(in) :: istep

      !-------------------------------------------------------------------------

      ! <rk_step> is only true if running in multibox mode
      if (rk_step) call mb_communicate(g)

      ! Store the distribution function
      g0 = g

      ! Calculate the right-hand-side of the gyrokinetic equation and store it in <g>
      call add_explicit_gyrokinetic_terms(g0, g, restart_time_step, istep)

      ! Add the right-hand-side of the gyrokinetic equation to <g0>
      g = g0 + g

   end subroutine advance_explicit_euler

   !****************************************************************************
   !                         EXPLICIT RK2 TIME ADVANCE SUBROUTINE
   !****************************************************************************
   ! Uses strong stability-preserving rk2 to advance one time step.
   !****************************************************************************
   subroutine advance_explicit_rk2(g, restart_time_step, istep)
   
      ! Parallelisation
      use parallelisation_layouts, only: vmu_lo
      use parameters_multibox, only: rk_step
      use gk_radial_variation, only: mb_communicate
      
      ! Distribution function
      use arrays_distribution_function, only: g0, g1

      ! Grids
      use grids_z, only: nzgrid

      implicit none

      ! Arguments
      complex, dimension(:, :, -nzgrid:, :, vmu_lo%llim_proc:), intent(in out) :: g
      logical, intent(in out) :: restart_time_step
      integer, intent(in) :: istep

      ! Local variables
      integer :: counter

      !-------------------------------------------------------------------------

      ! <rk_step> is only true if running in multibox mode
      if (rk_step) call mb_communicate(g)

      ! Store the distribution function
      g0 = g
      
      ! Count the iterations
      counter = 1

      ! SSP rk2 algorithm to advance explicit part of code
      ! if GK equation written as dg/dt = rhs - vpar . grad h,
      ! add_explicit_gyrokinetic_terms returns rhs*dt
      do while (counter <= 2)
      
         ! Second order Runge-Kutta Scheme
         select case (counter)
         case (1)
            call add_explicit_gyrokinetic_terms(g0, g1, restart_time_step, istep)
         case (2)
            g1 = g0 + g1
            if (rk_step) call mb_communicate(g1)
            call add_explicit_gyrokinetic_terms(g1, g, restart_time_step, istep)
         end select
         
         ! If the code_dt is reset, we need to quit this loop and restart the timestep again
         ! Otherwise increase the <counter> that keeps track of the iterations
         if (restart_time_step) then 
            counter = 10
         else
            counter = counter + 1
         end if
         
      end do

      ! This is g at intermediate time level
      g = 0.5 * g0 + 0.5 * (g1 + g)

   end subroutine advance_explicit_rk2

   !****************************************************************************
   !                         EXPLICIT RK3 TIME ADVANCE SUBROUTINE
   !****************************************************************************
   ! Uses strong stability-preserving rk3 to advance one time step.
   !****************************************************************************
   subroutine advance_explicit_rk3(g, restart_time_step, istep)
   
      ! Parallelisation
      use parallelisation_layouts, only: vmu_lo
      use parameters_multibox, only: rk_step
      use gk_radial_variation, only: mb_communicate

      ! Distribution function
      use arrays_distribution_function, only: g0, g1, g2
      
      ! Grids
      use grids_z, only: nzgrid

      implicit none

      ! Arguments
      complex, dimension(:, :, -nzgrid:, :, vmu_lo%llim_proc:), intent(in out) :: g
      logical, intent(in out) :: restart_time_step
      integer, intent(in) :: istep

      ! Local variables
      integer :: counter

      !-------------------------------------------------------------------------

      ! rk_STEP = false unless in multibox mode
      if (rk_step) call mb_communicate(g)

      ! Store the distribution function
      g0 = g
      
      ! Count the iterations
      counter = 1

      ! SSP rk3 algorithm (Shu & Osher 1988) to advance explicit part of code
      ! if GK equation written as dg/dt = rhs - vpar . grad h,
      ! add_explicit_gyrokinetic_terms returns rhs*dt
      !     g1 = g0 + dt*rhs(g0)
      !     g2 = 3/4 g0 + 1/4 (g1 + dt*rhs(g1))
      !     g^{n+1} = 1/3 g0 + 2/3 (g2 + dt*rhs(g2))
      do while (counter <= 3)
      
         ! Third order Runge-Kutta Scheme
         select case (counter)
         case (1)
            call add_explicit_gyrokinetic_terms(g0, g1, restart_time_step, istep)
         case (2)
            g1 = g0 + g1
            if (rk_step) call mb_communicate(g1)
            call add_explicit_gyrokinetic_terms(g1, g2, restart_time_step, istep)
         case (3)
            g2 = 0.75 * g0 + 0.25 * (g1 + g2)
            if (rk_step) call mb_communicate(g2)
            call add_explicit_gyrokinetic_terms(g2, g, restart_time_step, istep)
         end select
         
         ! If the code_dt is reset, we need to quit this loop and restart the timestep again
         ! Otherwise increase the <counter> that keeps track of the iterations
         if (restart_time_step) then
            counter = 10
         else
            counter = counter + 1
         end if
      end do

      ! This is g at intermediate time level
      g = g0 / 3. + 2. / 3. * (g2 + g)

   end subroutine advance_explicit_rk3

   !****************************************************************************
   !                         EXPLICIT RK4 TIME ADVANCE SUBROUTINE
   !****************************************************************************
   ! Uses rk4 to advance one time step.
   !****************************************************************************
   subroutine advance_explicit_rk4(g, restart_time_step, istep)
   
      ! Parallelisation
      use parallelisation_layouts, only: vmu_lo
      use parameters_multibox, only: rk_step
      use gk_radial_variation, only: mb_communicate

      ! Distribution function
      use arrays_distribution_function, only: g0, g1, g2, g3
      
      ! Grids
      use grids_z, only: nzgrid

      implicit none

      ! Arguments
      complex, dimension(:, :, -nzgrid:, :, vmu_lo%llim_proc:), intent(in out) :: g
      logical, intent(in out) :: restart_time_step
      integer, intent(in) :: istep

      ! Local variables
      integer :: counter

      !-------------------------------------------------------------------------

      ! rk_step is false unless in multibox mode
      if (rk_step) call mb_communicate(g)

      ! Store the distribution function
      g0 = g
      
      ! Count the iterations
      counter = 1

      ! RK4 algorithm to advance explicit part of code
      ! if GK equation written as dg/dt = rhs - vpar . grad h,
      ! add_explicit_gyrokinetic_terms returns rhs*dt
      do while (counter <= 4)
      
         ! Fourth order Runge-Kutta Scheme
         select case (counter)
         case (1)
            call add_explicit_gyrokinetic_terms(g0, g1, restart_time_step, istep)
         case (2)
            g3 = g0 + 0.5 * g1 ! g1 is h*k1
            if (rk_step) call mb_communicate(g3)
            call add_explicit_gyrokinetic_terms(g3, g2, restart_time_step, istep)
            g1 = g1 + 2.*g2
         case (3)
            g2 = g0 + 0.5 * g2 ! g2 is h*k2
            if (rk_step) call mb_communicate(g2)
            call add_explicit_gyrokinetic_terms(g2, g3, restart_time_step, istep)
            g1 = g1 + 2.*g3
         case (4)
            g3 = g0 + g3 ! g3 is h*k3
            if (rk_step) call mb_communicate(g3)
            call add_explicit_gyrokinetic_terms(g3, g, restart_time_step, istep)
            g1 = g1 + g
         end select
         
         ! If the code_dt is reset, we need to quit this loop and restart the timestep again
         ! Otherwise increase the <counter> that keeps track of the iterations
         if (restart_time_step) then
            counter = 10
         else
            counter = counter + 1
         end if
         
      end do

      ! This is g at intermediate time level
      g = g0 + g1 / 6.

   end subroutine advance_explicit_rk4

   !****************************************************************************
   !                     RE-IMPOSE THE TWIST-AND-SHIFT JOINS
   !****************************************************************************
   ! With linked boundary conditions, each join between two connected 2pi segments
   ! is stored twice: at z = +nzgrid in segment iseg-1 and at z = -nzgrid in segment iseg.
   ! The implicit streaming solve rewrites both copies from a single element of the
   ! extended zed grid every time step (<map_to_extended_zgrid> and <map_from_extended_zgrid>),
   ! but when parallel streaming is treated explicitly, the two copies are advanced
   ! independently and drift apart. Here we impose the same relation as
   ! <map_from_extended_zgrid>, g(iseg, -nzgrid) = g(iseg-1, +nzgrid) * <phase_shift>,
   ! keeping the copy in the later segment and overwriting the copy in the earlier one.
   ! With implicit streaming, the explicit terms can also leave the copies different at
   ! the end of a time step if the explicit part is done last (<flip_flop> = True). In that
   ! case, the joins are only re-imposed at the end of the explicit part, keeping the copy
   ! in the earlier segment, which is the one <map_to_extended_zgrid> uses.
   !****************************************************************************
   subroutine enforce_chain_joins(fld, end_of_step)

      use parameters_physics, only: full_flux_surface
      use parameters_numerical, only: stream_implicit
      use grids_z, only: nzgrid, ntubes
      use grids_z, only: boundary_option_switch
      use grids_z, only: boundary_option_linked, boundary_option_linked_stellarator
      use grids_kxky, only: naky
      use grids_extended_zgrid, only: neigen, nsegments, ikxmod, it_right
      use grids_extended_zgrid, only: periodic, phase_shift
      use grids_extended_zgrid, only: enforce_chain_copies
      use grids_kxky, only: non_twisting

      implicit none

      complex, dimension(:, :, -nzgrid:, :), intent(in out) :: fld
      logical, intent(in), optional :: end_of_step

      integer :: iky, ie, iseg, it, itmod
      logical :: last

      !-------------------------------------------------------------------------

      last = .false.
      if (present(end_of_step)) last = end_of_step

      ! Only needed for flux tubes with linked boundary conditions
      if (full_flux_surface) return

      ! Non-twisting flux tube: set the copies of the points of every chain from the points
      if (non_twisting) then
         if (stream_implicit .and. .not. last) return
         call enforce_chain_copies(fld)
         return
      end if
      if (boundary_option_switch /= boundary_option_linked .and. &
          boundary_option_switch /= boundary_option_linked_stellarator) return
      if (stream_implicit .and. .not. last) return

      do iky = 1, naky
         if (periodic(iky)) cycle
         do ie = 1, neigen(iky)
            do it = 1, ntubes
               itmod = it
               do iseg = 2, nsegments(ie, iky)
                  if (stream_implicit) then
                     fld(iky, ikxmod(iseg, ie, iky), -nzgrid, it_right(itmod)) = &
                        fld(iky, ikxmod(iseg - 1, ie, iky), nzgrid, itmod) * phase_shift(iky)
                  else
                     fld(iky, ikxmod(iseg - 1, ie, iky), nzgrid, itmod) = &
                        fld(iky, ikxmod(iseg, ie, iky), -nzgrid, it_right(itmod)) / phase_shift(iky)
                  end if
                  itmod = it_right(itmod)
               end do
            end do
         end do
      end do

   end subroutine enforce_chain_joins

   !****************************************************************************
   !                 ENFORCE THE PERIODICITY OF PERIODIC MODES
   !****************************************************************************
   ! Periodic modes (all modes with periodic boundary conditions, otherwise the
   ! zonal modes) store the point z = +-nzgrid twice. The copy at the end where
   ! the characteristic enters is overwritten by the copy at the other end.
   ! This is done at the end of the explicit time step and on the input of every
   ! Runge-Kutta stage: otherwise the stages evaluate the right-hand side on states
   ! whose two copies differ by O(dt) (e.g. the nonlinear term of a zonal mode differs
   ! at the two ends), which limits the explicit time advance to first order in dt.
   ! <stream_sign> > 0 corresponds to dz/dt < 0
   !****************************************************************************
   subroutine enforce_periodicity(pdf)

      use parallelisation_layouts, only: vmu_lo, iv_idx
      use grids_z, only: nzgrid
      use grids_kxky, only: naky
      use grids_extended_zgrid, only: periodic, phase_shift
      use gk_parallel_streaming, only: stream_sign

      implicit none

      complex, dimension(:, :, -nzgrid:, :, vmu_lo%llim_proc:), intent(in out) :: pdf

      integer :: iky, ivmu, iv, sgn

      !-------------------------------------------------------------------------

      do iky = 1, naky
         if (.not. periodic(iky)) cycle
         do ivmu = vmu_lo%llim_proc, vmu_lo%ulim_proc
            iv = iv_idx(vmu_lo, ivmu)
            sgn = stream_sign(iv)
            pdf(iky, :, sgn * nzgrid, :, ivmu) = pdf(iky, :, -sgn * nzgrid, :, ivmu) * phase_shift(iky)**(-sgn)
         end do
      end do

   end subroutine enforce_periodicity

   !****************************************************************************
   !                ENFORCE THE PARALLEL BOUNDARY CONDITIONS ON G
   !****************************************************************************
   ! Make the two copies of the twist-and-shift joins and of the end points of the
   ! periodic modes equal, as they are at the end of every time step. This is used
   ! for the initial distribution function, which does not satisfy these conditions
   ! (e.g. the default initialisation of linear runs). Otherwise the first stage of
   ! the first time step uses the fields of the inconsistent initial condition, a
   ! one-off error of O(dt), which limits the time advance to first order in dt.
   !****************************************************************************
   subroutine enforce_parallel_boundary_conditions(g)

      use parallelisation_layouts, only: vmu_lo
      use grids_z, only: nzgrid

      implicit none

      complex, dimension(:, :, -nzgrid:, :, vmu_lo%llim_proc:), intent(in out) :: g

      integer :: ivmu

      !-------------------------------------------------------------------------

      do ivmu = vmu_lo%llim_proc, vmu_lo%ulim_proc
         call enforce_chain_joins(g(:, :, :, :, ivmu), end_of_step=.true.)
      end do
      call enforce_periodicity(g)

   end subroutine enforce_parallel_boundary_conditions

   !****************************************************************************
   !                     SSP(3,2) STRONG STABILITY PRESERVING                   !
   !****************************************************************************
   ! Strong stability preserving Runge-Kutta (3,2) scheme to advance the
   ! explicit part of the gyrokinetic equation in time.
   !****************************************************************************
   subroutine advance_explicit_ssp32(g, restart_time_step, istep)

      ! Parallelisation
      use parallelisation_layouts, only: vmu_lo
      use parameters_multibox, only: rk_step
      use gk_radial_variation, only: mb_communicate

      ! Distribution function
      use arrays_distribution_function, only: g0, g1, g2

      ! Grids
      use grids_z, only: nzgrid

      implicit none

      ! Arguments
      complex, dimension(:, :, -nzgrid:, :, vmu_lo%llim_proc:), intent(in out) :: g
      logical, intent(in out) :: restart_time_step
      integer, intent(in) :: istep

      ! Local variables
      integer :: counter

      !-------------------------------------------------------------------------

      ! if CFL condition is violated by nonlinear term then must modify time step
      restart_time_step = .false.

      ! rk_step is false unless in multibox mode
      if (rk_step) call mb_communicate(g)

      ! Store the distribution function
      g0 = g

      ! Count the iterations
      counter = 1

      ! SSP RK3 algorithm to advance explicit part of code
      ! if GK equation written as dg/dt = rhs - vpar . grad h,
      ! add_explicit_gyrokinetic_terms returns rhs*dt
      do while (counter <= 3)
         select case (counter)
         case (1)
            call add_explicit_gyrokinetic_terms(g0, g1, restart_time_step, istep)
         case (2)
            ! g1 is h*k1
            g1 = g0 + g1 / 2.
            if (rk_step) call mb_communicate(g1)
            call add_explicit_gyrokinetic_terms(g1, g2, restart_time_step, istep)
         case (3)
            ! g2 is h*k2
            g2 = g1 + g2 / 2.
            if (rk_step) call mb_communicate(g2)
            call add_explicit_gyrokinetic_terms(g2, g, restart_time_step, istep)
         end select
         if (restart_time_step) then
            counter = 10
         else
            counter = counter + 1
         end if
      end do

      ! this is gbar at intermediate time level
      g = g0 / 3.+2./3.*g2 + g / 3.

   end subroutine advance_explicit_ssp32

   !****************************************************************************
   !                     SSP(4,2) STRONG STABILITY PRESERVING                   !
   !****************************************************************************
   ! Strong stability preserving Runge-Kutta (4,2) scheme to advance the
   ! explicit part of the gyrokinetic equation in time.
   !****************************************************************************
   subroutine advance_explicit_ssp42(g, restart_time_step, istep)

      ! Parallelisation
      use parallelisation_layouts, only: vmu_lo
      use parameters_multibox, only: rk_step
      use gk_radial_variation, only: mb_communicate

      ! Distribution function
      use arrays_distribution_function, only: g0, g1, g2, g3

      ! Grids
      use grids_z, only: nzgrid

      implicit none

      ! Arguments
      complex, dimension(:, :, -nzgrid:, :, vmu_lo%llim_proc:), intent(in out) :: g
      logical, intent(in out) :: restart_time_step
      integer, intent(in) :: istep

      ! Local variables
      integer :: counter

      !-------------------------------------------------------------------------

      ! if CFL condition is violated by nonlinear term then must modify time step
      restart_time_step = .false.

      ! rk_step is false unless in multibox mode
      if (rk_step) call mb_communicate(g)

      ! Store the distribution function
      g0 = g

      ! Count the iterations
      counter = 1

      ! SSP RK4(2) algorithm to advance explicit part of code
      ! if GK equation written as dg/dt = rhs - vpar . grad h,
      ! add_explicit_gyrokinetic_terms returns rhs*dt
      do while (counter <= 4)
         select case (counter)
         case (1)
            call add_explicit_gyrokinetic_terms(g0, g1, restart_time_step, istep)
         case (2)
            ! g1 is h*k1
            g1 = g0 + g1 / 3.
            if (rk_step) call mb_communicate(g1)
            call add_explicit_gyrokinetic_terms(g1, g2, restart_time_step, istep)
         case (3)
            ! g2 is h*k2
            g2 = g1 + g2 / 3.
            if (rk_step) call mb_communicate(g2)
            call add_explicit_gyrokinetic_terms(g2, g3, restart_time_step, istep)
         case (4)
            ! g3 is h*k3
            g3 = g2 + g3 / 3.
            if (rk_step) call mb_communicate(g3)
            call add_explicit_gyrokinetic_terms(g3, g, restart_time_step, istep)
         end select
         if (restart_time_step) then
            counter = 10
         else
            counter = counter + 1
         end if
      end do

      ! this is gbar at intermediate time level
      g = g0 / 4.+3./4.*g3 + g / 4.

   end subroutine advance_explicit_ssp42

   !****************************************************************************
   !                     SSP(5,2) STRONG STABILITY PRESERVING                   !
   !****************************************************************************
   ! Strong stability preserving Runge-Kutta (5,2) scheme to advance the
   ! explicit part of the gyrokinetic equation in time.
   !****************************************************************************
   subroutine advance_explicit_ssp52(g, restart_time_step, istep)

      ! Parallelisation
      use parallelisation_layouts, only: vmu_lo
      use parameters_multibox, only: rk_step
      use gk_radial_variation, only: mb_communicate

      ! Distribution function
      use arrays_distribution_function, only: g0, g1, g2, g3, g4

      ! Grids
      use grids_z, only: nzgrid

      implicit none

      ! Arguments
      complex, dimension(:, :, -nzgrid:, :, vmu_lo%llim_proc:), intent(in out) :: g
      logical, intent(in out) :: restart_time_step
      integer, intent(in) :: istep

      ! Local variables
      integer :: counter

      !-------------------------------------------------------------------------

      ! if CFL condition is violated by nonlinear term then must modify time step
      restart_time_step = .false.

      ! rk_step is false unless in multibox mode
      if (rk_step) call mb_communicate(g)

      ! Store the distribution function
      g0 = g

      ! Count the iterations
      counter = 1

      ! SSP RK5(2) algorithm to advance explicit part of code
      ! if GK equation written as dg/dt = rhs - vpar . grad h,
      ! add_explicit_gyrokinetic_terms returns rhs*dt
      do while (counter <= 5)
         select case (counter)
         case (1)
            call add_explicit_gyrokinetic_terms(g0, g1, restart_time_step, istep)
         case (2)
            ! g1 is h*k1
            g1 = g0 + g1 / 4.
            if (rk_step) call mb_communicate(g1)
            call add_explicit_gyrokinetic_terms(g1, g2, restart_time_step, istep)
         case (3)
            ! g2 is h*k2
            g2 = g1 + g2 / 4.
            if (rk_step) call mb_communicate(g2)
            call add_explicit_gyrokinetic_terms(g2, g3, restart_time_step, istep)
         case (4)
            ! g3 is h*k3
            g3 = g2 + g3 / 4.
            if (rk_step) call mb_communicate(g3)
            call add_explicit_gyrokinetic_terms(g3, g4, restart_time_step, istep)
         case (5)
            ! g4 is h*k4
            g4 = g3 + g4 / 4.
            if (rk_step) call mb_communicate(g4)
            call add_explicit_gyrokinetic_terms(g4, g, restart_time_step, istep)
         end select
         if (restart_time_step) then
            counter = 10
         else
            counter = counter + 1
         end if
      end do

      ! this is gbar at intermediate time level
      g = g0 / 5.+4./5.*g4 + g / 5.

   end subroutine advance_explicit_ssp52

   !****************************************************************************
   !                     SSP(4,3) STRONG STABILITY PRESERVING                   !
   !****************************************************************************
   ! Strong stability preserving Runge-Kutta (4,3) scheme to advance the
   ! explicit part of the gyrokinetic equation in time.
   !****************************************************************************
   subroutine advance_explicit_ssp43(g, restart_time_step, istep)

      ! Parallelisation
      use parallelisation_layouts, only: vmu_lo
      use parameters_multibox, only: rk_step
      use gk_radial_variation, only: mb_communicate

      ! Distribution function
      use arrays_distribution_function, only: g0, g1, g2, g3, g4

      ! Grids
      use grids_z, only: nzgrid

      implicit none

      ! Arguments
      complex, dimension(:, :, -nzgrid:, :, vmu_lo%llim_proc:), intent(in out) :: g
      logical, intent(in out) :: restart_time_step
      integer, intent(in) :: istep

      ! Local variables
      integer :: counter

      !-------------------------------------------------------------------------

      ! if CFL condition is violated by nonlinear term then must modify time step
      restart_time_step = .false.

      ! rk_step is false unless in multibox mode
      if (rk_step) call mb_communicate(g)

      ! Store the distribution function
      g0 = g

      ! Count the iterations
      counter = 1

      ! SSP RK4(3) algorithm to advance explicit part of code
      ! if GK equation written as dg/dt = rhs - vpar . grad h,
      ! add_explicit_gyrokinetic_terms returns rhs*dt
      do while (counter <= 4)
         select case (counter)
         case (1)
            call add_explicit_gyrokinetic_terms(g0, g4, restart_time_step, istep)
         case (2)
            ! g1 is h*k1
            g1 = g0 + 11./20.*g4
            if (rk_step) call mb_communicate(g1)
            call add_explicit_gyrokinetic_terms(g1, g2, restart_time_step, istep)
         case (3)
            ! g2 is h*k2
            g2 = 3./8.*g0 + 5./8.*(g1 + 11./20.*g2)
            if (rk_step) call mb_communicate(g2)
            call add_explicit_gyrokinetic_terms(g2, g3, restart_time_step, istep)
         case (4)
            ! g3 is h*k3
            g3 = 4./9.*g0 + 5./9.*(g2 + 11./20.*g3)
            if (rk_step) call mb_communicate(g3)
            call add_explicit_gyrokinetic_terms(g3, g, restart_time_step, istep)
         end select
         if (restart_time_step) then
            counter = 10
         else
            counter = counter + 1
         end if
      end do

      ! this is gbar at intermediate time level
      g = 111./1331.*g0 + 260./1331.*(g0 + 11./20.*g4) + 960./1331.*(g3 + 11./20.*g)

   end subroutine advance_explicit_ssp43

   !****************************************************************************
   !                     SSP(9,3) STRONG STABILITY PRESERVING                   !
   !****************************************************************************
   ! Strong stability preserving Runge-Kutta (9,3) scheme to advance the
   ! explicit part of the gyrokinetic equation in time.
   !****************************************************************************
   subroutine advance_explicit_ssp93(g, restart_time_step, istep)

      ! Parallelisation
      use parallelisation_layouts, only: vmu_lo
      use parameters_multibox, only: rk_step
      use gk_radial_variation, only: mb_communicate

      ! Distribution function
      use arrays_distribution_function, only: g0, g1, g2, g3, g4

      ! Grids
      use grids_z, only: nzgrid

      implicit none

      ! Arguments
      complex, dimension(:, :, -nzgrid:, :, vmu_lo%llim_proc:), intent(in out) :: g
      logical, intent(in out) :: restart_time_step
      integer, intent(in) :: istep

      ! Local variables
      integer :: counter

      !-------------------------------------------------------------------------

      ! if CFL condition is violated by nonlinear term then must modify time step
      restart_time_step = .false.

      ! rk_step is false unless in multibox mode
      if (rk_step) call mb_communicate(g)

      ! Store the distribution function
      g0 = g

      ! Count the iterations
      counter = 1

      ! Stage-array map for the nine stages below:
      !   g0 = g(t_n) (never overwritten)
      !   g3 = k1 (case 1)
      !   g1 = the current stage value
      !   g2 = the RHS output of the current stage (k2..k9)
      !   g4 = the stage after k2 (used again in case 7)
      ! SSP RK9(3) algorithm to advance explicit part of code
      ! if GK equation written as dg/dt = rhs - vpar . grad h,
      ! add_explicit_gyrokinetic_terms returns rhs*dt
      do while (counter <= 9)
         select case (counter)
         case (1)
            call add_explicit_gyrokinetic_terms(g0, g3, restart_time_step, istep)
            g1 = g0 + 1./6.*g3
         case (2)
            if (rk_step) call mb_communicate(g1)
            call add_explicit_gyrokinetic_terms(g1, g2, restart_time_step, istep)
            g4 = g1 + 1./6.*g2
         case (3)
            if (rk_step) call mb_communicate(g4)
            call add_explicit_gyrokinetic_terms(g4, g2, restart_time_step, istep)
            g1 = g4 + 1./6.*g2
         case (4)
            if (rk_step) call mb_communicate(g1)
            call add_explicit_gyrokinetic_terms(g1, g2, restart_time_step, istep)
            g1 = g1 + 1./6.*g2
         case (5)
            if (rk_step) call mb_communicate(g1)
            call add_explicit_gyrokinetic_terms(g1, g2, restart_time_step, istep)
            g1 = 1./5.*g0 + 4./5.*(g1 + 1./6.*g2)
         case (6)
            if (rk_step) call mb_communicate(g1)
            call add_explicit_gyrokinetic_terms(g1, g2, restart_time_step, istep)
            g1 = 1./4.*(g0 + 1./6.*g3) + 3./4.*(g1 + 1./6.*g2)
         case (7)
            if (rk_step) call mb_communicate(g1)
            call add_explicit_gyrokinetic_terms(g1, g2, restart_time_step, istep)
            g1 = 1./3.*g4 + 2./3.*(g1 + 1./6.*g2)
         case (8)
            if (rk_step) call mb_communicate(g1)
            call add_explicit_gyrokinetic_terms(g1, g2, restart_time_step, istep)
            g1 = g1 + 1./6.*g2
         case (9)
            if (rk_step) call mb_communicate(g1)
            call add_explicit_gyrokinetic_terms(g1, g2, restart_time_step, istep)
         end select
         if (restart_time_step) then
            counter = 10
         else
            counter = counter + 1
         end if
      end do

      ! this is gbar at intermediate time level
      g = g1 + 1./6.*g2

   end subroutine advance_explicit_ssp93

   !****************************************************************************
   !                       RK6-4 RUNGE-KUTTA SCHEME                             !
   !****************************************************************************
   ! Six-stage, fourth-order (RK4M / RK6-4) Runge-Kutta scheme to advance the
   ! explicit part of the gyrokinetic equation in time. See H. Doerk and
   ! F. Jenko, Comput. Phys. Commun. 185 (2014) 1938-1946,
   ! https://doi.org/10.1016/j.cpc.2014.03.024.
   !
   ! The tableau coefficients are the paper's values, given to 7-8 digits. The
   ! final weight is adjusted to 1 - (b1+b2+b3+b4+b5) = 0.23043521 so that the
   ! weights sum to one; with the paper's rounded value the weights summed to
   ! 0.99999989 and each step advanced by (1 - 1.1e-7) dt, which is not
   ! consistent. The scheme remains fourth order despite having six stages.
   !****************************************************************************
   subroutine advance_explicit_rk64(g, restart_time_step, istep)

      ! Parallelisation
      use parallelisation_layouts, only: vmu_lo
      use parameters_multibox, only: rk_step
      use gk_radial_variation, only: mb_communicate

      ! Distribution function
      use arrays_distribution_function, only: g0, g1, g2, g3

      ! Grids
      use grids_z, only: nzgrid

      implicit none

      ! Arguments
      complex, dimension(:, :, -nzgrid:, :, vmu_lo%llim_proc:), intent(in out) :: g
      logical, intent(in out) :: restart_time_step
      integer, intent(in) :: istep

      ! Local variables
      integer :: counter

      !-------------------------------------------------------------------------

      ! if CFL condition is violated by nonlinear term then must modify time step
      restart_time_step = .false.

      ! rk_step is false unless in multibox mode
      if (rk_step) call mb_communicate(g)

      ! Store the distribution function
      g0 = g

      ! Count the iterations
      counter = 1

      ! RK64 algorithm to advance explicit part of code
      ! see https://doi.org/10.1016/j.cpc.2014.03.024
      ! if GK equation written as dg/dt = rhs - vpar . grad h,
      ! add_explicit_gyrokinetic_terms returns rhs*dt
      do while (counter <= 6)
         select case (counter)
         case (1)
            call add_explicit_gyrokinetic_terms(g0, g1, restart_time_step, istep)
         case (2)
            ! g1 is h*k1
            g2 = g0 + 0.16791847 * g1
            if (rk_step) call mb_communicate(g2)
            call add_explicit_gyrokinetic_terms(g2, g3, restart_time_step, istep)
            g1 = rk64_b1 * g1 + rk64_b2 * g3
         case (3)
            ! g3 is h*k2
            g2 = g0 + 0.4829844 * g3
            if (rk_step) call mb_communicate(g2)
            call add_explicit_gyrokinetic_terms(g2, g3, restart_time_step, istep)
            g1 = g1 + rk64_b3 * g3
         case (4)
            ! g3 is h*k3
            g2 = g0 + 0.7054607 * g3
            if (rk_step) call mb_communicate(g2)
            call add_explicit_gyrokinetic_terms(g2, g3, restart_time_step, istep)
            g1 = g1 + rk64_b4 * g3
         case (5)
            ! g3 is h*k4
            g2 = g0 + 0.0929587 * g3
            if (rk_step) call mb_communicate(g2)
            call add_explicit_gyrokinetic_terms(g2, g3, restart_time_step, istep)
         case (6)
            ! g3 is h*k5
            g2 = g0 + 0.7621008 * g3
            if (rk_step) call mb_communicate(g2)
            call add_explicit_gyrokinetic_terms(g2, g3, restart_time_step, istep)
            g1 = g1 + rk64_b6 * g3
         end select

         ! If the code_dt is reset, we need to quit this loop and restart the timestep again
         ! Otherwise increase the <counter> that keeps track of the iterations
         if (restart_time_step) then
            counter = 10
         else
            counter = counter + 1
         end if

      end do

      ! This is g at intermediate time level
      g = g0 + g1

   end subroutine advance_explicit_rk64

end module gyrokinetic_equation_explicit
