
################################################################################
#             Check the ballooning angles theta0 of the range grid             #
################################################################################
# In "range" mode the ballooning angle of every mode should be
# theta0 = kx / (shat * ky). When <theta0_min> and <theta0_max> are given in the
# input file, <akx_min> and <akx_max> are set from them at the first ky, and
# theta0 is rebuilt for every ky. Until 03/12/2026 both shear branches used the
# input <theta0_min> as the offset of every ky, instead of akx_min / (shat * ky),
# and the negative-shear branch also reversed the kx order, so theta0 was wrong
# for every ky but the first (shat > 0) and for every ky (shat < 0).
# (With <akx_min> and <akx_max> given instead, another branch is used, which
# was already correct.) Checked for both signs of shear, with two ky modes.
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
#                theta0 = kx / (shat * ky) for both signs of shear             #
#-------------------------------------------------------------------------------
@pytest.mark.parametrize('shat', [3.3594, -3.3594], ids=['positive_shear', 'negative_shear'])
def test_range_grid_theta0_is_kx_over_shat_ky(shat, tmp_path, stella_version):

    # Start from the range-grid test input, with a single time step, the requested
    # shear, theta0 instead of kx limits, and two ky modes
    input_filename = 'kxky_grid_ky1_rangekx_linear.in'
    text = (get_stella_expected_run_directory() / input_filename).read_text()
    replacements = {'  shat = 3.3594': f'  shat = {shat}', '  nstep = 10': '  nstep = 1',
                    '  aky_min = 1.0': '  aky_min = 0.5', '  naky = 1': '  naky = 2',
                    '  akx_max = 0.5': '  theta0_max = 1.0', '  akx_min = -2.5': '  theta0_min = -1.0'}
    for old, new in replacements.items():
        assert text.count(old) == 1, f'<{old}> not found once in {input_filename}.'
        text = text.replace(old, new)
    (tmp_path / 'range_theta0.in').write_text(text)

    # Run stella inside of <tmp_path>
    os.chdir(tmp_path)
    run_stella(get_stella_path(stella_version), 'range_theta0.in')

    # Compare theta0(ky, kx) with kx / (shat * ky)
    with xr.open_dataset(tmp_path / 'range_theta0.out.nc') as netcdf:
        kx, ky = netcdf['kx'].values, netcdf['ky'].values
        theta0 = netcdf['theta0'].transpose('ky', 'kx').values
    expected = kx[np.newaxis, :] / (shat * ky[:, np.newaxis])
    assert np.allclose(theta0, expected, rtol=1e-6), \
        f'theta0 does not equal kx / (shat * ky):\n{theta0}\nexpected\n{expected}'
    print(f'  -->  theta0 = kx / (shat * ky) on the range grid (shat = {shat}).')
