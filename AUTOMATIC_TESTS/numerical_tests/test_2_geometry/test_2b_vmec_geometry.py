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
    '''The length of the flux tube has no default: without <nfield_periods>,
    <npoloidal_turns> or <ntoroidal_turns> the parallel coordinate
    z = zeta*nfp/nfield_periods would run against zeta, so stella stops.'''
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
#        Check the length of the flux tube in poloidal or toroidal turns       #
#-------------------------------------------------------------------------------
def run_vmec_geometry_with_length(tmp_path, stella_version, name, length_lines):
    '''Run the VMEC geometry test with <length_lines> instead of its <nfield_periods>
    line, and return the path of the netcdf file.'''
    run_directory = tmp_path / name
    run_directory.mkdir()
    with open(get_stella_expected_run_directory() / input_filename, 'r') as file:
        text = file.read()
    old_line = '  nfield_periods = 6.073867\n'
    assert text.count(old_line) == 1, f'<{old_line.strip()}> not found once in {input_filename}.'
    with open(run_directory / input_filename, 'w') as file:
        file.write(text.replace(old_line, ''.join(f'  {line}\n' for line in length_lines)))
    copy_vmec_file(vmec_filename, run_directory)
    os.chdir(run_directory)
    run_stella(get_stella_path(stella_version), input_filename, nproc=1)
    return run_directory / input_filename.replace('.in', '.out.nc')

def test_whether_vmec_geometry_stops_with_two_lengths(tmp_path, stella_version):
    '''Only one of <nfield_periods>, <npoloidal_turns> and <ntoroidal_turns> may be set.'''
    if stella_version!='master': pytest.skip('This check has not been implemented for older stella versions.')
    with pytest.raises(subprocess.CalledProcessError):
        run_vmec_geometry_with_length(tmp_path, stella_version, 'two_lengths', ['nfield_periods = 5.0', 'npoloidal_turns = 1.0'])
    print('  -->  stella stops when more than one length of the VMEC flux tube is set.')
    return

def test_whether_vmec_flux_tube_length_can_be_given_in_turns(tmp_path, stella_version):
    '''One toroidal turn is nfp field periods (nfp = 5 for W7-X), and one poloidal turn
    along the field line spans 2*pi*|q| in zeta.'''
    if stella_version!='master': pytest.skip('This check has not been implemented for older stella versions.')
    field_periods = run_vmec_geometry_with_length(tmp_path, stella_version, 'field_periods', ['nfield_periods = 5.0'])
    toroidal_turns = run_vmec_geometry_with_length(tmp_path, stella_version, 'toroidal_turns', ['ntoroidal_turns = 1.0'])
    poloidal_turns = run_vmec_geometry_with_length(tmp_path, stella_version, 'poloidal_turns', ['npoloidal_turns = 1.0'])
    with xr.open_dataset(field_periods) as reference, xr.open_dataset(toroidal_turns) as toroidal:
        for key in ['zeta', 'bmag', 'b_dot_gradz', 'grady_dot_grady', 'B_times_gradB_dot_grady']:
            assert np.array_equal(reference[key].values, toroidal[key].values), \
                f'ntoroidal_turns = 1 does not give the {key} of nfield_periods = nfp = 5.'
    with xr.open_dataset(poloidal_turns) as poloidal:
        zeta, q = poloidal['zeta'].values, float(poloidal['q'])
        assert np.isclose(zeta.max() - zeta.min(), 2 * np.pi * abs(q), rtol=1e-10), \
            f'npoloidal_turns = 1 spans {zeta.max() - zeta.min()} in zeta instead of 2*pi*|q| = {2 * np.pi * abs(q)}.'
    print('  -->  The length of the VMEC flux tube can be given in poloidal or toroidal turns.')
    return
