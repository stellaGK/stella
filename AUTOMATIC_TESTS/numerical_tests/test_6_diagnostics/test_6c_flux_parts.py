################################################################################
#         Check the contributions of phi, A_par and B_par to the fluxes        #
################################################################################
# Electromagnetic flux tubes write the particle and heat flux of each species
# split into the contributions of phi, A_par and B_par to the NetCDF file:
# pflux_phi_vs_s, pflux_apar_vs_s, pflux_bpar_vs_s, and qflux_* in the same way.
#   - Run the linear electromagnetic test of test 8 (EM_kxky_grid_box_linear.in,
#     with A_par and B_par) and check that the three contributions add up to
#     pflux_vs_s and qflux_vs_s, and that A_par and B_par contribute.
#   - Run the same input without A_par and B_par and check that the split
#     fluxes are not written.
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

# Global variables
input_filename = 'EM_kxky_grid_box_linear.in'
fields = ['phi', 'apar', 'bpar']

#-------------------------------------------------------------------------------
#                           Get the stella version                             #
#-------------------------------------------------------------------------------
@pytest.fixture(scope="session")
def stella_version(pytestconfig):
    return pytestconfig.getoption("stella_version")

#-------------------------------------------------------------------------------
def run_electromagnetic_test(tmp_path, stella_version, electromagnetic):
    '''Run the input file of test 8 (with or without A_par and B_par) and return its NetCDF data.'''
    text = (get_automatic_tests_directory() / 'numerical_tests' / 'test_8_electromagnetic' / input_filename).read_text()
    assert 'include_apar = .true.' in text and 'include_bpar = .true.' in text
    if not electromagnetic:
        text = text.replace('include_apar = .true.', 'include_apar = .false.').replace('include_bpar = .true.', 'include_bpar = .false.')
    (tmp_path / input_filename).write_text(text)
    os.chdir(tmp_path)
    run_stella(get_stella_path(stella_version), input_filename)
    with xr.open_dataset(tmp_path / input_filename.replace('.in', '.out.nc')) as data:
        return data.load()

#-------------------------------------------------------------------------------
#        Check that the contributions of the fields add up to the fluxes       #
#-------------------------------------------------------------------------------
def test_whether_flux_parts_add_up_to_the_fluxes(tmp_path, stella_version):
    if stella_version!='master': pytest.skip('Older stella versions do not write the contributions of the fields to the fluxes.')
    data = run_electromagnetic_test(tmp_path, stella_version, electromagnetic=True)
    for flux in ['pflux', 'qflux']:
        total = data[f'{flux}_vs_s'].values
        parts = {field: data[f'{flux}_{field}_vs_s'].values for field in fields}
        assert np.abs(total).max() > 0, f'The {flux} of the test is zero.'
        assert np.allclose(sum(parts.values()), total, rtol=1e-10, atol=1e-12 * np.abs(total).max()), \
            f'The contributions of phi, A_par and B_par do not add up to {flux}_vs_s.'
        for field in ['apar', 'bpar']:
            assert np.abs(parts[field]).max() > 1e-6 * np.abs(total).max(), f'{field} does not contribute to {flux}.'
    print('\n  -->  The contributions of phi, A_par and B_par add up to the particle and heat fluxes.')
    return

#-------------------------------------------------------------------------------
#         Check that electrostatic simulations do not write the parts          #
#-------------------------------------------------------------------------------
def test_whether_flux_parts_are_only_written_for_electromagnetic_simulations(tmp_path, stella_version):
    if stella_version!='master': pytest.skip('Older stella versions do not write the contributions of the fields to the fluxes.')
    data = run_electromagnetic_test(tmp_path, stella_version, electromagnetic=False)
    assert 'pflux_vs_s' in data.variables
    written = [f'{flux}_{field}_vs_s' for flux in ['pflux', 'qflux'] for field in fields if f'{flux}_{field}_vs_s' in data.variables]
    assert not written, f'The electrostatic simulation wrote {written}.'
    print('\n  -->  The contributions of the fields to the fluxes are only written for electromagnetic simulations.')
    return
