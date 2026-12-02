! ================================================================================================================================================================================= !
! -------------------------------------------------------------- Evolves a specified MMS source term. --------------------------------------------------------- !​
! ================================================================================================================================================================================= !
 
module gk_neo_mms_source_term
 
   implicit none

   ! Make routines available to other modules. 
   public :: initialised_neo_mms_source_term
   public :: init_neo_mms_source_term, finish_neo_mms_source_term
   public :: advance_neo_mms_source_term_explicit
   public :: mms_stage_time

   private
   
   ! Only initialise once.
   logical :: initialised_neo_mms_source_term = .false.

   ! Time at which the source is evaluated. Set by the explicit RK drivers before each stage
   ! (code_time is only advanced once per full step, so it cannot be used inside the stages).
   real :: mms_stage_time = 0.0

   ! Period of the MMS time dependence: g_MS ~ sin(2 pi t / mms_tau). A long period keeps the RK3 time
   ! error of g_MS (~ (delt/tau)^2) well below the spatial error of the term being tested.
   real, parameter :: mms_tau = 20.0

   ! Which higher-order term the source is built for. MUST match mms_f1_profile in neoclassical_terms_neo::mms_overwrite:
   !   mms_test = 1 : magnetic-drift correction (F1 = vpa^2,                 mms_f1_profile = 1), as used for the wdrift tests
   !   mms_test = 2 : y-drive correction wstar1y (F1 = vpa^2 rho^2 cos^4(z/2), mms_f1_profile = 2)
   !   mms_test = 3 : x-drive correction wstar1x (F1 = vpa^2 rho^2 cos^4(z/2), mms_f1_profile = 2)
   !   mms_test = 4 : E_par mirror correction on h (H1 = vpa^2, Phi^1_0 = mms_phi0 sin(z), mms_f1_profile = 3)
   integer, parameter :: mms_test = 4

   ! Amplitude of Phi^1_0 = mms_phi0 sin(z) for mms_test = 4. MUST match mms_phi0 in neoclassical_terms_neo::mms_overwrite.
   real, parameter :: mms_phi0 = 0.1

   ! Time-independent (z, velocity) factors of the source. The time dependence is applied in
   ! advance_neo_mms_source_term_explicit, at the stage time, every time the RHS is built:
   !   S(t) = [ -i sin(2 pi t / tau) * neo_mms_source_term + sin(2 pi t / tau) * mms_source_sin
   !            + cos(2 pi t / tau) * mms_source_dgdt ] * code_dt
   ! neo_mms_source_term holds the (real) factor of the part cancelling a correction proportional to i k (drifts,
   ! drives; the factor -i is applied in the advance routine), mms_source_sin the part cancelling a REAL correction
   ! (the E_par mirror term, mms_test = 4), and mms_source_dgdt the part from dg_MS/dt.
   real, dimension(:, :, :), allocatable :: mms_source_dgdt
   real, dimension(:, :, :), allocatable :: mms_source_sin

contains

! ================================================================================================================================================================================= !
! -------------------------------------------------------------------- Initialise the neoclassical MMS source term. --------------------------------------------------------------- ! 
! ================================================================================================================================================================================= !

    subroutine init_neo_mms_source_term
        ! Parallelisation.
        use mp, only: mp_abort
        use parallelisation_layouts, only: vmu_lo, iv_idx, imu_idx, is_idx

        ! Grids.
        use grids_time, only: code_dt, code_time
        use grids_species, only: spec, nspec
        use grids_velocity, only: maxwell_vpa, maxwell_mu, maxwell_fac
        use grids_velocity, only: mu, vpa, nmu, nvpa, vperp2
        use grids_z, only: zed, nzgrid
        use grids_kxky, only: akx, aky, nalpha, zed0, theta0

        ! Geometry.
        use geometry, only: bmag
        use geometry, only: B_times_kappa_dot_gradx, B_times_gradB_dot_gradx
        use geometry, only: dydalpha, drhodpsi, clebsch_factor, gds23, B_times_gradB_dot_grady, geo_surf
        use geometry, only: dxdpsi, gds24, dbdzed, b_dot_gradz

        ! Neoclassical.
        use neoclassical_terms_neo, only: neo_vpa_fac

        ! Arrays.
        use arrays, only: neo_mms_source_term
        use arrays, only: initialised_neo_mms_source_term

        ! Constants.
        use constants, only: zi

        implicit none

        ! Local variables. 
        integer :: iz, iv, is, imu, ivmu
        real    :: pi = acos(-1.0)
        real    :: f
        ! y-drive test (mms_test = 2).
        real    :: rho0, c, s, A, dAdz, phi_fac
        real    :: F1, dF1drho, dF1dz, dF1dvpa
        real, dimension(nalpha) :: energy, w_rho, w_z, w_vpa
        ! x-drive test (mms_test = 3).
        real, dimension(nalpha) :: zed_fac
        real    :: vpa_fac
        ! E_par mirror test (mms_test = 4).
        real    :: P, dPdz, dhdvpa_fac

        ! Only intialise once.
        if (initialised_neo_mms_source_term) return
        initialised_neo_mms_source_term = .true.

        ! Allocate neo_mms_source_term = neo_mms_source_term[ialpha, iz, i[mu,vpa,s]].
        if (.not. allocated(neo_mms_source_term)) then
            allocate (neo_mms_source_term(nalpha, -nzgrid:nzgrid, vmu_lo%llim_proc:vmu_lo%ulim_alloc)); neo_mms_source_term = 0.0
        end if

        if (.not. allocated(mms_source_dgdt)) then
            allocate (mms_source_dgdt(nalpha, -nzgrid:nzgrid, vmu_lo%llim_proc:vmu_lo%ulim_alloc)); mms_source_dgdt = 0.0
        end if

        if (.not. allocated(mms_source_sin)) then
            allocate (mms_source_sin(nalpha, -nzgrid:nzgrid, vmu_lo%llim_proc:vmu_lo%ulim_alloc)); mms_source_sin = 0.0
        end if

        select case (mms_test)

        ! ====================================================================================================================== !
        ! mms_test = 1: magnetic-drift correction (unchanged from the passed wdrift tests).
        ! ====================================================================================================================== !
        case (1)

        ! Manufactured solution for the neo drift test (F1 = vpa^2, J0 = 0.5, adiabatic electrons, n = T = Z_i = 1):
        !   g_MS  = sin(2 pi t / tau) kx ky f(z) F0,
        !   Phi'  = (4/17) sin(2 pi t / tau) kx ky f(z),
        !   f(z)  = cos^4(z/2) [1 + sin(z)].
        ! (A global phase e^{i pi/4} on g_MS and Phi' changes nothing for a single ky > 0 mode, so it is omitted.)
        ! The neo drift correction of g_MS is (here with the x-drift arrays, as in the wdriftx test)
        !   i k (1/B) [b x (vpa^2 kappa + mu grad B)].grad(x) J0 Phi' F0 (1 - vpa^2)
        ! using (1 - vpa^2) = d_vpa F1 shorthand for F1 = vpa^2.
        ! The source S = dg_MS/dt - (correction) is split as
        !   S = -i sin(2 pi t / tau) * neo_mms_source_term + cos(2 pi t / tau) * mms_source_dgdt,
        ! with the time factors and the -i applied in advance_neo_mms_source_term_explicit.
        do ivmu = vmu_lo%llim_proc, vmu_lo%ulim_proc
            is = is_idx(vmu_lo, ivmu)
            imu = imu_idx(vmu_lo, ivmu)
            iv = iv_idx(vmu_lo, ivmu)

            do iz = -nzgrid, nzgrid
                ! Profile.
                f = cos(0.5 * zed(iz))**4 * (1.0 + sin(zed(iz)))

                ! Real factor of the part cancelling the neo drift correction (multiplies -i sin(2 pi t / tau)).
                neo_mms_source_term(:, iz, ivmu) = 2.0 / 17.0 * akx(1) &
                    * ( 1.0 - vpa(iv) * vpa(iv) ) &
                    * ( vpa(iv) * vpa(iv) * B_times_kappa_dot_gradx(:, iz) &
                      + mu(imu) * bmag(:, iz) * B_times_gradB_dot_gradx(:, iz) ) &
                    * maxwell_vpa(iv, is) * maxwell_mu(:, iz, imu, is) * maxwell_fac(is) &
                    * aky(1) * akx(1) * f

                ! Part from dg_MS/dt (multiplies cos(2 pi t / tau)): (2 pi / tau) kx ky f(z) F0.
                mms_source_dgdt(:, iz, ivmu) = 2.0 * pi / mms_tau &
                    * aky(1) * akx(1) * f &
                    * maxwell_vpa(iv, is) * maxwell_mu(:, iz, imu, is) * maxwell_fac(is)
            end do
        end do

        ! ====================================================================================================================== !
        ! mms_test = 2: y-drive correction (wstar1y), Eqs. 6.7-6.8.
        ! ====================================================================================================================== !
        case (2)

        ! Manufactured solution (J0 = 0.5, adiabatic electrons, n = T = Z_i = 1, one kinetic ion species):
        !   F1    = vpa^2 rho^2 A(z),   A(z) = cos^4(z/2),   rho = geo_surf%rhoc            (set by mms_overwrite, profile 2)
        !   g_MS  = sin(2 pi t / tau) kx ky f(z) F0,        f(z) = cos^4(z/2) [1 + sin(z)]
        !   Phi'  = 4 / (14 + 3 rho^2 A(z)) * sin(2 pi t / tau) kx ky f(z)
        ! The denominator follows from quasineutrality with the neoclassical factor (1 + F1 - dH1/dmu 0.5/B):
        !   D = (3/4) [1 + (1/2) rho^2 A(z)] + 1 = (14 + 3 rho^2 A(z)) / 8.
        !
        ! The y-drive correction added by advance_wstar1y_explicit is  i ky J0 Phi' * W * F0,  with
        !   W = 0.5 (dydalpha drhodpsi / C) [ dF1/drho - (fprim + tprim (E - 3/2)) F1 ]          (rho term; E = vpa^2 + 2 mu B)
        !     + 0.5 C dydalpha drhodpsi gds23 dF1/dz                                               (z term)
        !     - 0.5 mu B (B x grad B).grad(y)/B^3 dF1/dvpa / vpa                                   (vpa term)
        ! i.e. Eq. 6.7 written with stella's geometric arrays, C = clebsch_factor. The source S = dg_MS/dt - correction is
        !   S = -i sin(2 pi t / tau) * neo_mms_source_term + cos(2 pi t / tau) * mms_source_dgdt,
        !   neo_mms_source_term = ky * J0 * 4 / (14 + 3 rho^2 A) * kx ky f(z) * W * F0.
        rho0 = geo_surf%rhoc

        do ivmu = vmu_lo%llim_proc, vmu_lo%ulim_proc
            is = is_idx(vmu_lo, ivmu)
            imu = imu_idx(vmu_lo, ivmu)
            iv = iv_idx(vmu_lo, ivmu)

            do iz = -nzgrid, nzgrid
                ! Profiles.
                c = cos(0.5 * zed(iz))
                s = sin(0.5 * zed(iz))
                A = c**4
                dAdz = -2.0 * s * c**3
                f = A * (1.0 + sin(zed(iz)))

                ! Analytic F1 and its derivatives.
                F1      = vpa(iv)**2 * rho0**2 * A
                dF1drho = vpa(iv)**2 * 2.0 * rho0 * A
                dF1dz   = vpa(iv)**2 * rho0**2 * dAdz
                dF1dvpa = 2.0 * vpa(iv) * rho0**2 * A

                ! Self-consistent Phi' / [sin(2 pi t / tau) kx ky f(z)], times J0 = 0.5.
                phi_fac = 0.5 * 4.0 / (14.0 + 3.0 * rho0**2 * A)

                ! The three parts of W (for each alpha).
                energy = ( vpa(iv)**2 + vperp2(:, iz, imu) ) * ( spec(is)%temp_psi0 / spec(is)%temp )
                w_rho = 0.5 * dydalpha * drhodpsi / clebsch_factor &
                    * ( dF1drho - ( spec(is)%fprim + spec(is)%tprim * ( energy - 1.5 ) ) * F1 )
                w_z   = 0.5 * clebsch_factor * dydalpha * drhodpsi * gds23(:, iz) * dF1dz
                w_vpa = - 0.5 * mu(imu) * bmag(:, iz) * B_times_gradB_dot_grady(:, iz) * dF1dvpa / vpa(iv)

                ! Real factor of the part cancelling the y-drive correction (multiplies -i sin(2 pi t / tau)).
                neo_mms_source_term(:, iz, ivmu) = aky(1) * phi_fac * aky(1) * akx(1) * f &
                    * ( w_rho + w_z + w_vpa ) &
                    * maxwell_vpa(iv, is) * maxwell_mu(:, iz, imu, is) * maxwell_fac(is)

                ! Part from dg_MS/dt (multiplies cos(2 pi t / tau)): (2 pi / tau) kx ky f(z) F0.
                mms_source_dgdt(:, iz, ivmu) = 2.0 * pi / mms_tau &
                    * aky(1) * akx(1) * f &
                    * maxwell_vpa(iv, is) * maxwell_mu(:, iz, imu, is) * maxwell_fac(is)
            end do
        end do

        ! ====================================================================================================================== !
        ! mms_test = 3: x-drive correction (wstar1x), Eqs. 7.1-7.2.
        ! ====================================================================================================================== !
        case (3)

        ! Same manufactured solution as the y-drive test (mms_f1_profile = 2, so Phi' has the same z-dependent
        ! quasineutrality denominator):
        !   F1    = vpa^2 rho^2 A(z),   A(z) = cos^4(z/2),   rho = geo_surf%rhoc
        !   g_MS  = sin(2 pi t / tau) kx ky f(z) F0,        f(z) = cos^4(z/2) [1 + sin(z)]
        !   Phi'  = 4 / (14 + 3 rho^2 A(z)) * sin(2 pi t / tau) kx ky f(z)
        !
        ! The x-drive correction added by advance_wstar1x_explicit is  i kx J0 Phi' * W * F0,  with
        !   W = 0.5 C (dx/dpsi) rhoc gds24 / q * zed_fac            (z term)
        !     - 0.5 mu B (B x grad B).grad(x)/B^3 vpa_fac / vpa    (vpa term)
        ! where gds24 = [(grad rho.grad theta)(grad rho.grad alpha) - (grad alpha.grad theta)|grad rho|^2] (dpsi/drho)^2 q/(rho B^2)
        ! (geometry_miller), so 0.5 C (dx/dpsi) rhoc gds24 / q is the bracket coefficient of Eq. 7.1, and the F1 factors are
        ! the shorthands used by init_wstar1x (derivatives of F1 F0, divided by F0; phi = 0):
        !   zed_fac = dF1/dz   - 2 mu (dB/dz) F1          (= neo_zed_fac)
        !   vpa_fac = dF1/dvpa - 2 vpa F1                 (= neo_vpa_fac)
        ! The source S = dg_MS/dt - correction is
        !   S = -i sin(2 pi t / tau) * neo_mms_source_term + cos(2 pi t / tau) * mms_source_dgdt,
        !   neo_mms_source_term = kx * J0 * 4 / (14 + 3 rho^2 A) * kx ky f(z) * W * F0.
        rho0 = geo_surf%rhoc

        do ivmu = vmu_lo%llim_proc, vmu_lo%ulim_proc
            is = is_idx(vmu_lo, ivmu)
            imu = imu_idx(vmu_lo, ivmu)
            iv = iv_idx(vmu_lo, ivmu)

            do iz = -nzgrid, nzgrid
                ! Profiles.
                c = cos(0.5 * zed(iz))
                s = sin(0.5 * zed(iz))
                A = c**4
                dAdz = -2.0 * s * c**3
                f = A * (1.0 + sin(zed(iz)))

                ! Analytic F1 and its derivatives.
                F1      = vpa(iv)**2 * rho0**2 * A
                dF1dz   = vpa(iv)**2 * rho0**2 * dAdz
                dF1dvpa = 2.0 * vpa(iv) * rho0**2 * A

                ! Shorthand F1 factors (as neo_zed_fac and neo_vpa_fac with phi = 0).
                zed_fac = dF1dz - 2.0 * mu(imu) * dbdzed(:, iz) * F1
                vpa_fac = dF1dvpa - 2.0 * vpa(iv) * F1

                ! Self-consistent Phi' / [sin(2 pi t / tau) kx ky f(z)], times J0 = 0.5.
                phi_fac = 0.5 * 4.0 / (14.0 + 3.0 * rho0**2 * A)

                ! The two parts of W (for each alpha).
                w_z   = 0.5 * clebsch_factor * dxdpsi * geo_surf%rhoc * gds24(:, iz) * zed_fac / geo_surf%qinp
                w_vpa = - 0.5 * mu(imu) * bmag(:, iz) * B_times_gradB_dot_gradx(:, iz) * vpa_fac / vpa(iv)

                ! Real factor of the part cancelling the x-drive correction (multiplies -i sin(2 pi t / tau)).
                neo_mms_source_term(:, iz, ivmu) = akx(1) * phi_fac * aky(1) * akx(1) * f &
                    * ( w_z + w_vpa ) &
                    * maxwell_vpa(iv, is) * maxwell_mu(:, iz, imu, is) * maxwell_fac(is)

                ! Part from dg_MS/dt (multiplies cos(2 pi t / tau)): (2 pi / tau) kx ky f(z) F0.
                mms_source_dgdt(:, iz, ivmu) = 2.0 * pi / mms_tau &
                    * aky(1) * akx(1) * f &
                    * maxwell_vpa(iv, is) * maxwell_mu(:, iz, imu, is) * maxwell_fac(is)
            end do
        end do

        ! ====================================================================================================================== !
        ! mms_test = 4: E_par mirror correction acting on h (Chapter 3).
        ! ====================================================================================================================== !
        case (4)

        ! Manufactured solution (J0 = 0.5, one kinetic ion species with Z = T = n = 1, adiabatic electrons n_e/T_e = 1):
        !   H1    = vpa^2,   Phi^1_0 = P(z) = mms_phi0 sin(z),   so F1 = vpa^2 - P(z)          (set by mms_overwrite, profile 3)
        !   g_MS  = S(t, z) F0,      S = sin(2 pi t / tau) kx ky f(z),   f(z) = cos^4(z/2) [1 + sin(z)]
        ! Quasineutrality, with the ion factor (1 - 0.5 neo_mu_fac / B) = 1 + vpa^2 - P:
        !   D = (3/4) (3/2 - P) + 1 = (17 - 6 P) / 8,     Phi'_MS = 4 S / (17 - 6 P)
        ! h from g (calculations_tofrom_ghf, same factor):
        !   h_MS = g_MS + (Z/T) J0 Phi'_MS F0 (1 + vpa^2 - P) = S F0 [ 1 + 2 (1 + vpa^2 - P) / (17 - 6 P) ]
        !   dh_MS/dvpa |_mu = -2 vpa S F0 (17 - 8 P + 2 vpa^2) / (17 - 6 P)
        ! The mirror correction added by add_neo_mirror_term is  neo_mirror * dh/dvpa  with (gk_mirror.f90)
        !   neo_mirror / code_dt = 0.5 Z stm b_dot_gradz dP/dz,
        ! i.e. Eq. 3.1, (Z/2) vth b.grad(Phi^1_0) dh/dvpa. It is real, so the source S = dg_MS/dt - correction is
        !   S = cos(2 pi t / tau) * mms_source_dgdt + sin(2 pi t / tau) * mms_source_sin,
        !   mms_source_sin = - 0.5 Z stm b_dot_gradz dP/dz * [dh_MS/dvpa / sin(2 pi t / tau)].
        if (any(abs(spec%z - 1.0) > 1e-12) .or. any(abs(spec%temp - 1.0) > 1e-12) .or. any(abs(spec%dens - 1.0) > 1e-12)) &
            call mp_abort('init_neo_mms_source_term: mms_test = 4 assumes Z = T = n = 1 for the kinetic ions')

        do ivmu = vmu_lo%llim_proc, vmu_lo%ulim_proc
            is = is_idx(vmu_lo, ivmu)
            imu = imu_idx(vmu_lo, ivmu)
            iv = iv_idx(vmu_lo, ivmu)

            do iz = -nzgrid, nzgrid
                ! Profiles.
                f = cos(0.5 * zed(iz))**4 * (1.0 + sin(zed(iz)))
                P = mms_phi0 * sin(zed(iz))
                dPdz = mms_phi0 * cos(zed(iz))

                ! dh_MS/dvpa |_mu / [sin(2 pi t / tau) kx ky f(z) F0].
                dhdvpa_fac = - 2.0 * vpa(iv) * ( 17.0 - 8.0 * P + 2.0 * vpa(iv)**2 ) / ( 17.0 - 6.0 * P )

                ! Part cancelling the (real) mirror correction (multiplies sin(2 pi t / tau)).
                mms_source_sin(:, iz, ivmu) = - 0.5 * spec(is)%z * spec(is)%stm_psi0 * b_dot_gradz(:, iz) * dPdz &
                    * dhdvpa_fac * aky(1) * akx(1) * f &
                    * maxwell_vpa(iv, is) * maxwell_mu(:, iz, imu, is) * maxwell_fac(is)

                ! Part from dg_MS/dt (multiplies cos(2 pi t / tau)): (2 pi / tau) kx ky f(z) F0.
                mms_source_dgdt(:, iz, ivmu) = 2.0 * pi / mms_tau &
                    * aky(1) * akx(1) * f &
                    * maxwell_vpa(iv, is) * maxwell_mu(:, iz, imu, is) * maxwell_fac(is)
            end do
        end do

        case default
            call mp_abort('init_neo_mms_source_term: unknown mms_test')
        end select

    end subroutine init_neo_mms_source_term

! ================================================================================================================================================================================= !
! ------------------------------------------------------------------------- Advance the terms explicitly. ------------------------------------------------------------------------- ! 
! ================================================================================================================================================================================= !

    subroutine advance_neo_mms_source_term_explicit(gout)
        ! Parallelisation.
        use parallelisation_layouts, only: vmu_lo

        ! Data arrays.
        use arrays, only: neo_mms_source_term

        ! Grids. 
        use grids_z, only: nzgrid, ntubes
        use grids_kxky, only: naky, nakx

        ! Calculations.
        use calculations_add_explicit_terms, only: add_explicit_term

        ! Time.
        use grids_time, only: code_dt

        ! Constants.
        use constants, only: zi

        implicit none

        complex, dimension(:, :, -nzgrid:, :, vmu_lo%llim_proc:), intent(in out) :: gout        

        ! Local variables.
        complex, dimension(:, :, :, :, :), allocatable :: g0
        real, dimension(:, :), allocatable :: source_now
        real :: pi

        pi = acos(-1.0)

        ! Allocate temporary arrays.
        allocate(g0(naky, nakx, -nzgrid:nzgrid, ntubes, vmu_lo%llim_proc:vmu_lo%ulim_alloc))
        allocate(source_now(-nzgrid:nzgrid, vmu_lo%llim_proc:vmu_lo%ulim_alloc))

        ! Source at the current RK stage time, times the current time step
        ! (add_explicit_gyrokinetic_terms returns rhs*dt). The source is complex, so it is added in two
        ! parts, with the complex constant carried by g0 and the real (z, velocity) factor by source_now.

        ! dg_MS/dt part: real, prefactor 1.
        source_now = cos(2.0 * pi * mms_stage_time / mms_tau) * mms_source_dgdt(1, :, :) * code_dt
        g0 = 1.0
        call add_explicit_term(g0, source_now, gout)

        ! Part cancelling a tested neo correction proportional to i k (drifts, drives): prefactor -i.
        source_now = sin(2.0 * pi * mms_stage_time / mms_tau) * neo_mms_source_term(1, :, :) * code_dt
        g0 = -zi
        call add_explicit_term(g0, source_now, gout)

        ! Part cancelling a REAL tested neo correction (E_par mirror, mms_test = 4): prefactor 1.
        source_now = sin(2.0 * pi * mms_stage_time / mms_tau) * mms_source_sin(1, :, :) * code_dt
        g0 = 1.0
        call add_explicit_term(g0, source_now, gout)

        ! Deallocate temporary arrays.
        deallocate(g0)
        deallocate(source_now)

    end subroutine advance_neo_mms_source_term_explicit


! ================================================================================================================================================================================= !
! --------------------------------------------------------------------- Finish the mms source term. ------------------------------------------------------------------------------- ! 
! ================================================================================================================================================================================= !

    subroutine finish_neo_mms_source_term
        use arrays, only: neo_mms_source_term
        use arrays, only: initialised_neo_mms_source_term

        implicit none

        if (allocated(neo_mms_source_term)) deallocate (neo_mms_source_term)
        if (allocated(mms_source_dgdt)) deallocate (mms_source_dgdt)
        if (allocated(mms_source_sin)) deallocate (mms_source_sin)
        initialised_neo_mms_source_term = .false.

    end subroutine finish_neo_mms_source_term

! ================================================================================================================================================================================= !
! --------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- ! 
! ================================================================================================================================================================================= !

end module gk_neo_mms_source_term