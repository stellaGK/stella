Automated numerical tests for stella
====================================

Perform some simulations and check whether the time trace of the potential matches exactly.
 
 
 
 Valid changes which required to update the tests
 ------------------------------------------------
 On 24/07/2024 ginit_option = 'default' has been changed to ensure that the reality condition
 is applied correctly. As a result, the following tests need to be updated, because they use this initialization:
    test_4_gyrokinetic_equation/test_3b_initalization_options.py::test_whether_init_default_option_is_the_same 
    test_4_gyrokinetic_equation/test_4d_parallel_streaming_implicit.py::test_whether_parallel_streaming_implicit_evolves_correctly
    test_4_gyrokinetic_equation/test_4e_parallel_streaming_explicit.py::test_whether_parallel_streaming_explicit_evolves_correctly
    test_4_gyrokinetic_equation/test_4f_mirror_implicit.py::test_whether_mirror_implicit_evolves_correctly
    test_4_gyrokinetic_equation/test_4g_mirror_explicit.py::test_whether_mirror_explicit_evolves_correctly  
    test_4_gyrokinetic_equation/test_4h_magnetic_drifts_explicit.py::test_whether_magnetic_drifts_explicit_evolves_correctly  
    test_4_gyrokinetic_equation/test_4i_diamagnetic_drift_explicit.py::test_whether_diamagnetic_drift_explicit_evolves_correctly  
    test_4_gyrokinetic_equation/test_4j_drifts_implicit.py::test_whether_drifts_implicit_evolves_correctly 
    test_5_fluxtube/test_5a_miller_linear_and_nonlinear.py::test_whether_miller_linear_evolves_correctly  

 On 14/11/2026 test 4f (test_4f_parallel_nonlinearity.py, parallel_nonlinearity.in) has been added, the first test of the parallel nonlinearity with rhostar > 0 (before, only test_all_flags2.in of test 5 switched it on, with rhostar = 0, where the term vanishes). It compares the full state and the parallel flow, relative to its own size, with the expected output, and checks that only the parallel nonlinearity drives a parallel flow from the initial noise. The two bugs of the parallel nonlinearity fixed in November 2026 change the parallel flow of this test by 1023% and 11%, and both make it fail.

 On 14/11/2026 the expected output of test 3 and of test 6a (miller_nonlinear .out.nc and .fluxes) has been recreated for the toroidal angular momentum flux of Miller geometry, which now uses R(z) instead of the constant major radius; only vflux changed.

 On 20/11/2026 a second input file has been added to test 4f, parallel_nonlinearity_curvature.in, with betaprim = 0.5 and the y-drift switched on, so that the curvature term of the advection speed of the parallel nonlinearity (vpa*mu*par_nl_curv, uniform in (x,y)) is tested as well. Until 20/11/2026 this term was added to every Fourier mode, i.e. as a spike at x = y = 0, which changes the parallel flow of this test by 1.8% and makes it fail.

 On 24/11/2026 test 4g (test_4g_implicit_collisions_without_other_implicit_terms.py, collisions_dougherty_only.in) has been added. It runs a zonal mode with only Dougherty collisions (without momentum conservation) and the y drift, starting from a parallel flow, with implicit and with explicit collisions, and checks that the collisions damp the parallel flow (by 18% at t = 2) and that both agree. Until 24/11/2026, fully_explicit = .true. (mirror term, parallel streaming and drifts all explicit) skipped the implicit Dougherty collisions, so the parallel flow stayed constant and the test fails.

 On 09/11/2026 the density moment of the energy-exchange terms (l = 0, j >= 1) of the Fokker-Planck field-particle part is removed on the velocity grid, so that these terms no longer create density (for electrons colliding with ions they created as much density as energy, and the growth rate ran away at large collisionality). The expected output of the three field-particle inputs of test 3 has been recreated (collisions_fokker_planck_fieldpart.in, collisions_fokker_planck_fieldpart_adiabatic.in, collisions_fokker_planck_fieldpart_drift_kinetic.in); these use very coarse velocity grids (nvgrid = 4), so their potential changed by 3-9%. Test 4e checks that collisions alone conserve the density and do not drive the potential.

 On 10/11/2026 the implicit solve of the Fokker-Planck test-particle operator with kinetic electrons removes the density error of the solve (unless density_conservation = .true.), keeping the density change of the finite-Larmor-radius term of the operator, by adding a multiple of a Maxwellian without energy moment: on the default non-uniform mu grid the solve changed the electron density by about 1e-5 per time step, which quasineutrality amplifies by 1/(k_perp rho_i)^2, so that collisions alone were unstable. The expected output of the two implicit Fokker-Planck inputs of test 3 with kinetic electrons has been recreated (collisions_fokker_planck_implicit.in, collisions_fokker_planck_fieldpart.in); the explicit input and the inputs with adiabatic electrons are unchanged.

 On 03/12/2026 test 4l (test_4l_rh_initial_condition.py, init_rh.in) has been added. The 'rh' initialisation now takes den0, upar0 and temp0 in <initialise_distribution_rh> (density, parallel-flow and temperature pieces of the seed, defaults 1, 0, 0; the flow piece is 2 vpa upar0, without the factor of i of the 'maxwellian' seed, so that the zonal seed is real), and the seed is now multiplied by refac + i*imfac, which were read but never used before. With the defaults the seed is unchanged. The test checks that the default seed has density but no parallel flow, that a flow-only seed has a real parallel flow but no density, temperature or potential, and that (refac, imfac) = (0, 1) multiplies the seed by i for kx >= 0. In box mode the amplitude refac + i*imfac is conjugated for kx < 0, so that the zonal seed satisfies the reality condition g(-kx) = conj(g(kx)), which the test also checks.

 On 03/12/2026 test 4m (test_4m_range_grid_theta0.py) has been added. It checks that the range grid gives theta0 = kx / (shat * ky) for every mode, for positive and negative shear, when <theta0_min> and <theta0_max> are given in the input file. Until 03/12/2026 that branch used the input <theta0_min> as the offset for every ky instead of akx_min / (shat * ky), and reversed the kx order for negative shear, so theta0 was wrong for every ky but the first (shat > 0) and for every ky (shat < 0). theta0 enters the hyperdissipation and the momentum-flux diagnostics, so range runs that set theta0_min and theta0_max change; no existing test does so, and no expected output changed.

 On 03/12/2026 flip_flop has become .true. by default with adiabatic electrons (not in fully explicit or full-flux-surface simulations, and not with kinetic electrons). The expected output of the three inputs of test 3 with adiabatic electrons and implicit terms has been recreated (adiabatic_electrons.in, collisions_fokker_planck_fieldpart_adiabatic.in, collisions_fokker_planck_fieldpart_drift_kinetic.in); their potential changed by about 4e-6 relative to its maximum.

 On 03/12/2026 test 2b checks the new inputs npoloidal_turns and ntoroidal_turns of the VMEC geometry: ntoroidal_turns = 1 gives the geometry of nfield_periods = 5 for W7-X, npoloidal_turns = 1 spans 2*pi*|q| in zeta, and stella stops when more than one length is set.

 On 03/12/2026 zed_equal_arc has become .true. by default for VMEC and GVEC. The VMEC inputs of tests 2b, 5b, 5c and 5e did not set it, and now set zed_equal_arc = .false., so that they keep the geometry of their expected output (test 2b compares with a reference geometry of 2024, and tests 5b, 5c and 5e test the boundary conditions and input flags rather than the parallel coordinate); test 2c tests both choices. No expected output changed.

 On 03/12/2026 test 9a checks that stella stops when a simulation is restarted with another geometry (an elongated instead of a circular flux surface), since the restart files only contain the distribution function.

 On 17/12/2026 the J_m with odd m of the Fokker-Planck field-particle part of negatively charged species have changed sign, so that the m-th harmonic between species a and b carries sign(Z_a Z_b)^m, as the gyration of a species follows the sign of its charge (before, the perpendicular momentum exchanged between electrons and ions had the wrong sign). The expected output of collisions_fokker_planck_fieldpart.in (test 3) has been recreated, the only expected output that changed; its potential changed by 3e-6 (weak collisions, vnew_ref = 0.01, 50 steps). Test 4e now also runs its collisions-only input with the finite-Larmor-radius terms at k_y rho = 0.3: |phi|^2 changes by 0.5%, and by 6.5% before the fix.
