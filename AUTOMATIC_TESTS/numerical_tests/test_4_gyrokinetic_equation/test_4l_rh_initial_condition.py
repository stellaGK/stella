
################################################################################
#              Check the Rosenbluth-Hinton (rh) initial condition              #
################################################################################
# initialise_distribution_option = 'rh' seeds the zonal modes (iky = 1) with
#
#    g = Z * phiinit * kperp2/2 * (refac + i*imfac)
#        * [ den0 + upar0 * 2 vpa + temp0 * (vpa^2 + vperp2 - 3/2) ] * F0
#
# The defaults (den0 = 1, upar0 = temp0 = 0, refac = 1, imfac = 0) give the
# original pure-density seed. These tests check properties that hold exactly
# on the discrete grids, so no expected output file is needed:
#
#    1. The default seed carries density but no parallel flow.
#    2. A flow-only seed (den0 = 0, upar0 = 1) carries a real parallel flow
#       (no factor of i, so the zonal seed satisfies the reality condition),
#       but no density, temperature or potential, since its vpa integrals are odd.
#    3. (refac, imfac) = (0, 1) multiplies the whole seed by i.
#
# All gyrokinetic terms are switched off in init_rh.in, and only t = 0 is used.
################################################################################

# Python modules
import pytest
import os
import pathlib
import numpy as np
import xarray as xr

# Package to run stella
module_path = str(pathlib.Path(__file__).parent.parent.parent / 'run_local_stella_simulation.py')
with open(module_path, 'r') as file: exec(file.read())

#-------------------------------------------------------------------------------
#                           Get the stella version                             #
#-------------------------------------------------------------------------------
@pytest.fixture(scope="session")
def stella_version(pytestconfig):
    return pytestconfig.getoption("stella_version")

#-------------------------------------------------------------------------------
#                               Helper routines                                #
#-------------------------------------------------------------------------------
def run_rh_seed(tmp_path, stella_version, name, **rh_parameters):
    '''Run init_rh.in with the given <initialise_distribution_rh> parameters and
    return the complex potential, density and parallel flow at t = 0.'''

    # Write the input file with the requested <initialise_distribution_rh> namelist
    run_dir = tmp_path / name
    run_dir.mkdir()
    namelist = '&initialise_distribution_rh\n'
    namelist += ''.join(f'  {key} = {value}\n' for key, value in rh_parameters.items())
    text = (get_stella_expected_run_directory() / 'init_rh.in').read_text()
    text = text.replace('&initialise_distribution_rh\n/', namelist + '/')
    (run_dir / 'init_rh.in').write_text(text)

    # Run stella inside of <run_dir>
    os.chdir(run_dir)
    run_stella(get_stella_path(stella_version), 'init_rh.in')

    # Read the complex fields at t = 0 (the last dimension is the real/imaginary part)
    with xr.open_dataset(run_dir / 'init_rh.out.nc') as netcdf:
        to_complex = lambda name: netcdf[name].isel(t=0).values[..., 0] + 1j * netcdf[name].isel(t=0).values[..., 1]
        return {name: to_complex(name) for name in ['phi_vs_t', 'density', 'upar', 'temperature']}

#-------------------------------------------------------------------------------
#                 The default seed is a pure density perturbation              #
#-------------------------------------------------------------------------------
def test_rh_default_seed_has_density_but_no_flow(tmp_path, stella_version):

    seed = run_rh_seed(tmp_path, stella_version, 'default')
    scale = np.max(np.abs(seed['density']))
    assert scale > 0, 'The default rh seed has no density perturbation.'
    assert np.max(np.abs(seed['phi_vs_t'])) > 0, 'The default rh seed has no potential.'
    assert np.max(np.abs(seed['upar'])) < 1e-10 * scale, 'The default rh seed carries a parallel flow.'
    print('  -->  The default rh seed is a pure density perturbation.')

#-------------------------------------------------------------------------------
#         A flow-only seed has parallel flow but no density or potential       #
#-------------------------------------------------------------------------------
def test_rh_flow_seed_has_flow_but_no_density(tmp_path, stella_version):

    seed = run_rh_seed(tmp_path, stella_version, 'flow', den0=0.0, upar0=1.0, temp0=0.0)
    scale = np.max(np.abs(seed['upar']))
    assert scale > 0, 'The rh seed with upar0 = 1 has no parallel flow.'
    assert np.max(np.abs(seed['upar'].imag)) < 1e-10 * scale, 'The parallel flow of the rh seed is not real.'
    for name in ['phi_vs_t', 'density', 'temperature']:
        assert np.max(np.abs(seed[name])) < 1e-10 * scale, f'The flow-only rh seed has a non-zero {name}.'
    print('  -->  The flow-only rh seed carries a real parallel flow only.')

#-------------------------------------------------------------------------------
#                  refac and imfac multiply the whole seed                     #
#-------------------------------------------------------------------------------
def test_rh_refac_imfac_multiply_the_seed(tmp_path, stella_version):

    reference = run_rh_seed(tmp_path, stella_version, 'real', refac=1.0, imfac=0.0, temp0=0.5)
    rotated = run_rh_seed(tmp_path, stella_version, 'imaginary', refac=0.0, imfac=1.0, temp0=0.5)
    for name in ['phi_vs_t', 'density', 'temperature']:
        assert np.allclose(rotated[name], 1j * reference[name], rtol=1e-10, atol=1e-14 * np.max(np.abs(reference[name]))), \
            f'(refac, imfac) = (0, 1) does not multiply {name} by i.'
    print('  -->  refac and imfac multiply the rh seed as expected.')
