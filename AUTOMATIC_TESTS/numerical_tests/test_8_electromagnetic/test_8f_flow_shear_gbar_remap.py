################################################################################
#       Check the Hammett remap of gbar in electromagnetic flow shear          #
################################################################################
# With perpendicular flow shear (g_exb /= 0) the Hammett remap moves each k_y to
# the neighbouring k_x cell once its drifted k_x has passed half a cell. The
# coefficients of Ampere's law are taken at the new cell, so g, gbar and A_par
# cannot all stay unchanged and the remap has to choose which one it keeps:
#       &flow_shear
#         remap_gbar = .false.   ! keep g;    A_par jumps by k_perp,old^2/k_perp,new^2
#         remap_gbar = .true.    ! keep gbar; A_par stays nearly continuous
#       /
# Integrating the gyrokinetic equation across the remap gives Delta gbar = 0, so
# remap_gbar = .true. is the jump condition the equation itself asks for. In an
# exact sheared-slab test remap_gbar = .false. gives a 3500% error in A_par while
# remap_gbar = .true. gives 0.13% to 0.50%, converging with the k_x grid spacing.
# See DOCUMENTATION/flow_shear_gbar_remap.md for the derivation and the evidence.
#
# These tests check that
#   1. a short nonlinear run with 15 remaps reproduces its stored output;
#   2. remap_gbar = .true. changes A_par relative to remap_gbar = .false., so the
#      option acts on the quantity it is supposed to act on;
#   3. without A_par (gbar = g) the two options are identical, since
#      remap_flow_shear then takes the plain remap for both.
################################################################################

# Python modules
import pytest
import os, sys
import pathlib
import numpy as np
import xarray as xr

# Package to run stella
module_path = str(pathlib.Path(__file__).parent.parent.parent / 'run_local_stella_simulation.py')
with open(module_path, 'r') as file: exec(file.read())

# Input file, which has remap_gbar = .true. and include_apar = include_bpar = .true.
input_file = 'EM_flow_shear_remap_gbar.in'

# Turning off A_par and B_par makes gbar = g, so both remaps have to agree exactly
electrostatic = [('include_apar = .true.', 'include_apar = .false.'),
                 ('include_bpar = .true.', 'include_bpar = .false.')]

# Switching the option off recovers the original remap of g
remap_g = [('  remap_gbar = .true.', '  remap_gbar = .false.')]

#-------------------------------------------------------------------------------
#                           Get the stella version                             #
#-------------------------------------------------------------------------------
@pytest.fixture(scope="session")
def stella_version(pytestconfig):
    return pytestconfig.getoption("stella_version")

#-------------------------------------------------------------------------------
def run_with_replacements(parent, name, replacements, stella_version):
    ''' Run <input_file> in its own subfolder of <parent> with <replacements> applied,
    and return the path of the netcdf output file. '''
    folder = parent / name; folder.mkdir()
    path_input_file = copy_input_file(input_file, folder)
    text = open(path_input_file, 'r').read()
    for old, new in replacements:
        assert text.count(old) == 1, f'Expected "{old}" exactly once in {input_file}.'
        text = text.replace(old, new)
    open(path_input_file, 'w').write(text)
    os.chdir(folder)
    run_stella(get_stella_path(stella_version), input_file)
    return folder / input_file.replace('.in', '.out.nc')

#-------------------------------------------------------------------------------
#      Check that the gbar remap reproduces the stored phi, A_par and B_par     #
#-------------------------------------------------------------------------------
def test_whether_flow_shear_gbar_remap_reproduces_expected_output(tmp_path, stella_version):

    # This input file only exists for the current stella version
    if stella_version != 'master': pytest.skip('Only implemented for the master branch of stella.')

    # Run stella inside of <tmp_path> based on <input_file>
    run_local_stella_simulation(input_file, tmp_path, stella_version)

    # Compare the time traces of |phi|^2, |A_par|^2 and |B_par|^2 with the expected output
    local_netcdf_file = tmp_path / input_file.replace('.in', '.out.nc')
    expected_netcdf_file = get_stella_expected_run_directory() / f'EXPECTED_OUTPUT.{input_file.replace(".in", "")}.out.nc'
    compare_netcdf_quantities_normwise(local_netcdf_file, expected_netcdf_file,
                                       ['phi2', 'apar2', 'bpar2'])

    print('  -->  The Hammett remap of gbar reproduces the expected phi, A_par and B_par.')
    return

#-------------------------------------------------------------------------------
#        Check that remap_gbar = .true. changes A_par relative to .false.       #
#-------------------------------------------------------------------------------
def test_whether_flow_shear_gbar_remap_differs_from_remap_of_g(tmp_path, stella_version):

    if stella_version != 'master': pytest.skip('Only implemented for the master branch of stella.')

    # The same run with each option, from the same initial condition (rng_seed is fixed)
    netcdf_gbar = run_with_replacements(tmp_path, 'remap_gbar', [], stella_version)
    netcdf_g = run_with_replacements(tmp_path, 'remap_g', remap_g, stella_version)

    # The two remaps solve A_par differently at every remap, so A_par has to differ
    with xr.open_dataset(netcdf_gbar) as gbar, xr.open_dataset(netcdf_g) as g:
        assert np.allclose(gbar['t'], g['t']), 'The time axes do not match.'
        apar2_gbar = gbar['apar2'].values; apar2_g = g['apar2'].values
        scale = np.max(np.abs(apar2_g))
        difference = np.max(np.abs(apar2_gbar - apar2_g))
        assert np.isfinite(scale) and np.isfinite(difference) and scale > 0, \
            'The |A_par|^2 traces are not finite: the simulation is unstable.'
        print(f'    max|gbar - g|/max = {difference / scale:.3e}')
        assert difference > 1e-2 * scale, \
            f'remap_gbar = .true. should change |A_par|^2 relative to .false. ' \
            f'(relative difference {difference / scale:.1e}).'

    print('  -->  remap_gbar = .true. changes |A_par|^2 relative to remap_gbar = .false.')
    return

#-------------------------------------------------------------------------------
#          Check that both remaps agree when there is no A_par (gbar = g)       #
#-------------------------------------------------------------------------------
def test_whether_both_remaps_agree_without_apar(tmp_path, stella_version):

    if stella_version != 'master': pytest.skip('Only implemented for the master branch of stella.')

    # Without A_par, remap_flow_shear takes the plain remap whatever remap_gbar is set to
    netcdf_gbar = run_with_replacements(tmp_path, 'es_remap_gbar', electrostatic, stella_version)
    netcdf_g = run_with_replacements(tmp_path, 'es_remap_g', electrostatic + remap_g, stella_version)

    # Both runs take the same code path, so they have to agree bit for bit
    with xr.open_dataset(netcdf_gbar) as gbar, xr.open_dataset(netcdf_g) as g:
        assert np.array_equal(gbar['phi2'].values, g['phi2'].values), \
            'Without A_par, remap_gbar = .true. and .false. should give identical results.'

    print('  -->  Without A_par, remap_gbar = .true. and .false. give identical results.')
    return
