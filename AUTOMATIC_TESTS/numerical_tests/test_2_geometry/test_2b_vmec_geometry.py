################################################################################
#                            Check the VMEC geometry                           #
################################################################################
# Test all the geometry arrays when using a VMEC equilibrium.
# The expected output files were made in July 2024 with the old definitions of the geometry
# arrays (and the old sign of psi), which the compare_* functions convert to the current ones.
# Only their geometry is meant to match: the rest of EXPECTED_OUTPUT.vmec_geometry.out.nc
# (e.g. beta = vnew_ref = 0.01, phi2, omega) comes from the input and code of that time.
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

# Global variables 
vmec_filename = 'wout_w7x_kjm.nc'
input_filename = 'vmec_geometry.in'

#-------------------------------------------------------------------------------
#                           Get the stella version                             #
#-------------------------------------------------------------------------------
@pytest.fixture(scope="session")
def stella_version(pytestconfig):
    return pytestconfig.getoption("stella_version")
    
#-------------------------------------------------------------------------------
#                         Run local stella simulation                          #
#-------------------------------------------------------------------------------
@pytest.fixture(scope="module")
def stella_run(tmp_path_factory, stella_version):
    '''Run a local stella simulation, which is shared by all the tests in this 
    module, so that each test can also be run on its own.'''
    if stella_version!='master': pytest.skip('The VMEC geometry test has not been implemented for older stella versions.')
    tmp_path = tmp_path_factory.mktemp('vmec_geometry')
    return run_local_stella_simulation(input_filename, tmp_path, stella_version, vmec_filename)

#-------------------------------------------------------------------------------
#                    Check whether output files are present                    #
#-------------------------------------------------------------------------------
def test_whether_VMEC_output_files_are_present(stella_run, error=False):
    stella_local_run_directory = stella_run['tmp_path']
    
    # Gather the output files generated during the local stella run inside <tmp_path>
    local_files = os.listdir(stella_local_run_directory)
    
    # Create a list of the output files we expect when stella has been run 
    expected_files = ['vmec_geometry.vmec.geo', 'vmec_geometry.geometry']
    
    # Check whether all these output files are present
    for expected_file in expected_files:
        if not (expected_file in local_files):
            print(f'ERROR: The "{expected_file}" output file was not generated when running stella.'); error = True
            
    # The <pytest> module will check whether all <assert> statements are true,
    # if it runs into a statement which is false, the test will be labeled as
    # "Failed" and the string in the second argument of the <assert> statement 
    # will be printed to the command prompt as "AssertionError: <error message>"
    assert (not error), f'Some output files were not generated when running stella.'
    
    # The test will stop as soon as an <assert> error was triggered, hence we
    # will only reach this final line of code if the test ran successfully
    print(f'  -->  All the expected files (.vmec.geo, .geometry) are generated.')
    return 

#-------------------------------------------------------------------------------
#                     Check whether VMEC output files match                    #
#-------------------------------------------------------------------------------
def test_whether_vmec_output_files_are_correct(stella_run):
    stella_local_run_directory = stella_run['tmp_path']

    # Initialize
    geometry_files_match = True
    vmec_files_match = True 
    
    # File names 
    local_geometry_file = stella_local_run_directory / 'vmec_geometry.geometry' 
    expected_geometry_file = get_stella_expected_run_directory() / 'EXPECTED_OUTPUT.vmec_geometry.geometry'
    local_vmec_file = stella_local_run_directory / 'vmec_geometry.vmec.geo' 
    expected_vmec_file = get_stella_expected_run_directory() / 'EXPECTED_OUTPUT.vmec_geometry.vmec.geo'

    # Compare the *.geometry files
    compare_geometry_files(local_geometry_file, expected_geometry_file, error=False)
    compare_vmecgeo_files(local_vmec_file, expected_vmec_file, error=False)

    # If we made it here the test was run correctly 
    print(f'  -->  The geometry output file matches.')
    return
 
#-------------------------------------------------------------------------------
#              Check whether the data in the netcdf file matches               #
#-------------------------------------------------------------------------------
def test_whether_vmec_geometry_data_in_netcdf_file_is_correct(stella_run, error=False): 
    compare_geometry_in_netcdf_files(stella_run, error=False)
    print('  -->  All VMEC geometry data in the netcdf file matches the expected output.')
    return

#-------------------------------------------------------------------------------
#               Check whether stella stops without <nfield_periods>            #
#-------------------------------------------------------------------------------
def test_whether_vmec_geometry_stops_without_nfield_periods(tmp_path, stella_version):
    '''<nfield_periods> has no default: with nfield_periods <= 0 the parallel
    coordinate z = zeta*nfp/nfield_periods would run against zeta, so stella stops.'''
    if stella_version!='master': pytest.skip('This check has not been implemented for older stella versions.')

    # Write the input file of the VMEC geometry test without <nfield_periods>
    with open(get_stella_expected_run_directory() / input_filename, 'r') as file:
        lines = [line for line in file.readlines() if 'nfield_periods' not in line]
    with open(tmp_path / input_filename, 'w') as file:
        file.writelines(lines)
    copy_vmec_file(vmec_filename, tmp_path)

    # Run stella, which should stop with an error
    os.chdir(tmp_path)
    with pytest.raises(subprocess.CalledProcessError):
        run_stella(get_stella_path(stella_version), input_filename, nproc=1)
    print('  -->  stella stops when <nfield_periods> is not set for the VMEC geometry.')
    return

#-------------------------------------------------------------------------------
#      Check the phase shift of the periodic boundary condition (rhostar > 0)   #
#-------------------------------------------------------------------------------
def test_whether_vmec_phase_shift_depends_on_the_length_of_the_flux_tube(tmp_path, stella_version):
    '''With rhostar > 0, the ends of a periodic flux tube are connected with the phase
    exp(i ky phase_shift_angle), where -rhostar*phase_shift_angle = (dy/dalpha)*Delta alpha is the
    binormal distance between the field lines through its ends. With alpha = theta - iota*zeta,
    Delta alpha = iota*Delta zeta, with Delta zeta = 2*pi*nfield_periods/nfp the toroidal extent of
    the tube. Until 12/2026 stella used Delta zeta = 2*pi for every tube.'''
    if stella_version!='master': pytest.skip('This check has not been implemented for older stella versions.')
    rhostar = 0.01
    with xr.open_dataset(get_stella_expected_run_directory() / vmec_filename) as wout: nfp = int(wout['nfp'].values)

    # Run the VMEC geometry test with periodic boundary conditions and rhostar > 0 for two lengths of the flux tube
    text = (get_stella_expected_run_directory() / input_filename).read_text()
    for old, new in [("boundary_option = 'stellarator'", "boundary_option = 'periodic'"), ('nstep = 10', 'nstep = 2')]:
        assert old in text, f'{old} is not in {input_filename}.'
        text = text.replace(old, new)
    text += f'\n&physics_inputs\n  rhostar = {rhostar}\n/\n'
    copy_vmec_file(vmec_filename, tmp_path)
    os.chdir(tmp_path)
    phase_shift_angles = []
    for nfield_periods in [6.073867, 3.0]:
        (tmp_path / input_filename).write_text(text.replace('nfield_periods = 6.073867', f'nfield_periods = {nfield_periods}'))
        run_stella(get_stella_path(stella_version), input_filename, nproc=1)
        with xr.open_dataset(tmp_path / input_filename.replace('.in', '.out.nc')) as netcdf:
            phase_shift_angle, dydalpha, q = [float(netcdf[key].values) for key in ['phase_shift_angle', 'dydalpha', 'q']]
        expected = -dydalpha * (2 * np.pi * nfield_periods / nfp) / q / rhostar
        assert np.isclose(phase_shift_angle, expected, rtol=1e-6), \
            f'phase_shift_angle = {phase_shift_angle} for nfield_periods = {nfield_periods}, instead of -(dy/dalpha)*iota*Delta zeta/rhostar = {expected}.'
        phase_shift_angles.append(phase_shift_angle)
    print(f'  -->  The phase shift of the periodic boundary condition is {phase_shift_angles[0]:.2f} and {phase_shift_angles[1]:.2f} for 6.07 and 3 field periods.')
    return

#-------------------------------------------------------------------------------
#                   Check dB/dz along the field line (dbdzed)                   #
#-------------------------------------------------------------------------------
def test_whether_vmec_dbdzed_is_the_derivative_of_bmag(tmp_path, stella_version):
    '''<dbdzed> enters the mirror force, the parallel nonlinearity and the neoclassical terms. For
    VMEC it is calculated at every z from the Fourier series of B. Check it on the coarse z-grid of the
    VMEC geometry test (nzed = 24, i.e. four points per field period) against the derivative of
    <bmag> of the same flux tube on a fine z-grid (nzed = 480). Until 12/2026 <dbdzed> was the centred
    difference of <bmag> on the z-grid of stella, which missed up to 51% of dB/dz on this grid, and its
    periodic end points gave dB/dz = 0 at both ends of this tube instead of +-0.25.'''
    if stella_version!='master': pytest.skip('This check has not been implemented for older stella versions.')

    # Calculate only the geometry (one linear time step) on the coarse and on the fine z-grid
    text = (get_stella_expected_run_directory() / input_filename).read_text()
    for old, new in [('nstep = 10', 'nstep = 1'), ('include_nonlinear = .true.', 'include_nonlinear = .false.')]:
        assert old in text, f'{old} is not in {input_filename}.'
        text = text.replace(old, new)
    copy_vmec_file(vmec_filename, tmp_path)
    os.chdir(tmp_path)
    data = {}
    for nzed in [24, 480]:
        input_file = f'vmec_geometry_nzed{nzed}.in'
        (tmp_path / input_file).write_text(text.replace('nzed = 24', f'nzed = {nzed}'))
        run_stella(get_stella_path(stella_version), input_file, nproc=1)
        with xr.open_dataset(tmp_path / input_file.replace('.in', '.out.nc')) as netcdf:
            data[nzed] = {key: netcdf[key].values.squeeze() for key in ['zed', 'bmag', 'dbdzed']}

    # The centred difference of <bmag> on the fine grid, which is accurate to about 0.5% there
    reference = np.interp(data[24]['zed'], data[480]['zed'], np.gradient(data[480]['bmag'], data[480]['zed'], edge_order=2))
    error = np.max(np.abs(data[24]['dbdzed'] - reference)) / np.max(np.abs(reference))
    assert error < 0.02, f'<dbdzed> differs from the derivative of <bmag> by {100*error:.1f}% of max|dB/dz| on the coarse z-grid.'
    print(f'  -->  <dbdzed> on the coarse z-grid agrees with the derivative of <bmag> to {100*error:.2f}% of max|dB/dz|.')
    return
