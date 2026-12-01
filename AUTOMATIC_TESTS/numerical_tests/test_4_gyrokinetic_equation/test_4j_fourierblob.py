################################################################################
#                    'fourierblob' initialization option                       #
################################################################################
# Regression and unit tests for the dedicated &initialise_distribution_fourierblob
# namelist and its automatic width guards:
#
#   init_fourierblob_singlekx.in : nakx = 1, akx = 0 (automatic sigma_x guard)
#   init_fourierblob_zonal.in    : naky = 1, aky = 0 (automatic sigma_y guard)
#   init_fourierblob_sigma.in    : user-supplied absolute sigma_x/y/z
#   init_fourierblob_odd.in      : oddparity = .true.
#
# With all gyrokinetic terms switched off the potential does not evolve, so the
# t = 0 potential fully characterises the initialization. The regression cases
# are compared with their stored expected output; the extra tests check the
# namelist semantics (user widths override the automatic values) and the odd
# parity (phi(z = 0) = 0 and phi(z) = -phi(-z)).
################################################################################

# Python modules
import pathlib
import numpy as np
import xarray as xr
import pytest

# Package to run stella
module_path = str(pathlib.Path(__file__).parent.parent.parent / 'run_local_stella_simulation.py')
with open(module_path, 'r') as file: exec(file.read())

CASES = [
    'init_fourierblob_singlekx.in',
    'init_fourierblob_zonal.in',
    'init_fourierblob_sigma.in',
    'init_fourierblob_odd.in',
]


#-------------------------------------------------------------------------------
#                           Get the stella version                             #
#-------------------------------------------------------------------------------
@pytest.fixture(scope="session")
def stella_version(pytestconfig):
    return pytestconfig.getoption("stella_version")


#-------------------------------------------------------------------------------
#                Regression: reproduce the stored t = 0 potential              #
#-------------------------------------------------------------------------------
@pytest.mark.parametrize('input_file', CASES, ids=[c.replace('.in', '') for c in CASES])
def test_fourierblob_regression(input_file, tmp_path, stella_version):

    run_data = run_local_stella_simulation(input_file, tmp_path, stella_version)
    compare_local_potential_with_expected_potential(run_data=run_data, error=False)
    print(f'  -->  The fourierblob initialization reproduces the expected potential ({input_file}).')
    return


#-------------------------------------------------------------------------------
#          User-supplied widths must override the automatic widths             #
#-------------------------------------------------------------------------------
def test_fourierblob_user_sigmas_override_automatic(tmp_path, stella_version):

    # Default automatic widths (same box grid as the sigma deck)
    run_local_stella_simulation('init_fourierblob.in', tmp_path, stella_version)
    with xr.open_dataset(tmp_path / 'init_fourierblob.out.nc') as netcdf:
        phi2_default = np.asarray(netcdf['phi2'].values, dtype=float)

    # User-supplied sigma_x/y/z
    run_local_stella_simulation('init_fourierblob_sigma.in', tmp_path, stella_version)
    with xr.open_dataset(tmp_path / 'init_fourierblob_sigma.out.nc') as netcdf:
        phi2_sigma = np.asarray(netcdf['phi2'].values, dtype=float)

    assert np.all(np.isfinite(phi2_sigma)), 'non-finite potential with user-supplied widths'
    assert not np.allclose(phi2_default, phi2_sigma, rtol=1e-3, atol=0.0), (
        'The &initialise_distribution_fourierblob sigma_x/y/z values did not change the blob; '
        'the automatic widths are being used instead.')
    print('  -->  User-supplied fourierblob widths override the automatic widths.')
    return


#-------------------------------------------------------------------------------
#                    oddparity = .true.: odd in zed about 0                     #
#-------------------------------------------------------------------------------
def test_fourierblob_oddparity(tmp_path, stella_version):

    run_local_stella_simulation('init_fourierblob_odd.in', tmp_path, stella_version)

    with xr.open_dataset(tmp_path / 'init_fourierblob_odd.out.nc') as netcdf:
        assert 'phi_vs_t' in netcdf, 'the oddparity test needs phi_vs_t (write_all_potential = .true.)'
        phi = np.asarray(netcdf['phi_vs_t'].values, dtype=float)   # (t, tube, zed, kx, ky, ri)
        zed = np.asarray(netcdf['zed'].values, dtype=float)

    potential = phi[..., 0] + 1j * phi[..., 1]
    scale = np.max(np.abs(potential))
    assert scale > 0.0, 'the odd-parity blob is identically zero'

    # zed = 0
    iz0 = int(np.argmin(np.abs(zed)))
    assert abs(zed[iz0]) < 1e-12, 'the zed grid does not contain zed = 0'
    midplane = np.max(np.abs(potential[:, :, iz0, :, :]))
    assert midplane <= 1e-10 * scale, (
        f'oddparity: |phi(z=0)| = {midplane:.3e} is not zero (scale {scale:.3e})')

    # phi(z) = -phi(-z)
    nz = potential.shape[2]
    antisymmetry = np.max(np.abs(potential[:, :, :nz, :, :] + potential[:, :, ::-1, :, :]))
    assert antisymmetry <= 1e-4 * scale, (
        f'oddparity: max|phi(z)+phi(-z)| = {antisymmetry:.3e} (scale {scale:.3e})')

    print('  -->  oddparity = .true. gives phi(z=0) = 0 and phi(z) = -phi(-z).')
    return
