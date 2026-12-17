################################################################################
#                     Check whether stella runs correctly                      #
################################################################################
# Test whether the system is capable of running a stella simulation, and whether
# the correct output files are generated, and the correct quantities are found
# within the netcdf output file.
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
input_filename = 'miller_nonlinear_CBC.in'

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
def local_stella_run_directory(tmp_path_factory, stella_version):
    '''Run a local stella simulation in a temporary folder, which is shared by all
    the tests in this module, so that each test can also be run on its own.'''
    tmp_path = tmp_path_factory.mktemp('stella_run')
    run_local_stella_simulation(input_filename, tmp_path, stella_version)
    return tmp_path

def test_whether_we_can_run_a_local_stella_simulation(local_stella_run_directory):
    '''Check that the local stella simulation has written its netcdf file.'''
    assert (local_stella_run_directory / input_filename.replace('.in', '.out.nc')).exists(), 'stella did not write a netcdf file.'
    print('\n  -->  Successfully ran a local stella simulation.')
    return

#-------------------------------------------------------------------------------
#                    Check whether output files are present                    #
#-------------------------------------------------------------------------------
def test_whether_all_output_files_are_gerenated_when_running_stella(local_stella_run_directory, error=False):
    '''To ensure that stella ran correctly, check that all output files are generated.'''
    
    # Gather the output files generated during the local stella run inside <tmp_path>
    local_files = os.listdir(local_stella_run_directory)
    
    # Create a list of the output files we expect when stella has been run
    stem = input_filename.replace('.in','')
    expected_files = ['in', 'out.nc', 'geometry', 'fluxes', 'out', 'final_fields', 'species.input', 'error']
    expected_files = [stem+'.'+extension for extension in expected_files]
    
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
    print(f'  -->  All the expected files (.in, .geometry, .out.nc, .fluxes, .omega, ...) are generated.')
    return 
        
#-------------------------------------------------------------------------------
#         Check whether all quantities are present in the netcdf file          #
#-------------------------------------------------------------------------------
def test_whether_correct_quantities_are_present_in_netcdf_file(local_stella_run_directory, stella_version, error=False):
    '''Check whether the correct quantities are present in the netcdf output file.''' 
    
    # Find the netcdf output file which was generated during our local stella run
    local_netcdf_file = local_stella_run_directory / input_filename.replace('.in', '.out.nc')
    
    # Open the netcdf file, it's a nonlinear simulation so we won't have 'omega'
    with xr.open_dataset(local_netcdf_file) as local_netcdf:
        
        expected_dimensions = ['kx', 'ky', 'tube', 'zed', 'alpha', 'vpa', 'mu', 'species', 't', 'char10', 'char200', 'ri']
        expected_species = ['charge', 'mass', 'dens', 'temp', 'tprim', 'fprim', 'vnew', 'nu_ss', 'type_of_species']
        expected_geometry = ['bmag', 'b_dot_gradz', 'b_dot_gradz_avg', 'B_times_gradB_dot_grady', 'B_times_gradB_dot_gradx', \
        'B_times_kappa_dot_grady', 'B_times_kappa_dot_gradx', 'kperp2', \
        'grady_dot_grady', 'gradx_dot_grady', 'gradx_dot_gradx', 'grho', 'jacob', 'djacdrho', 'beta', 'q', 'shat', 'd2qdr2', 'drhodpsi', 'd2psidr2', 'jtwist']
        expected_diagnostics = ['t', 'phi2', 'phi_vs_t', 'phi2_vs_kxky', 'pflx_kxky', 'vflx_kxky', 'qflx_kxky', \
            'gvmus', 'gzvs', 'density', 'upar', 'temperature', 'spitzer2', 'phase_shift_angle']
        if stella_version=='master': 
            dist_extensions = ['_vs_vpamus', '_vs_zvpas', '_vs_zmus', '_vs_zvpamus']
            expected_diagnostics = ['t', 'phi2', 'apar2', 'bpar2']; 
            expected_diagnostics += [i+j for i in ['pflux', 'qflux', 'vflux'] for j in ['_vs_s', '_vs_kxkyzs']]
            expected_diagnostics += [i+j for i in ['g2', 'h2', 'f2', 'g2nozonal', 'h2nozonal', 'f2nozonal'] for j in dist_extensions]
            expected_diagnostics += ['g2_vs_zkykxs', 'h2_vs_zkykxs', 'f2_vs_zkykxs']
        elif stella_version=='0.71':
            expected_diagnostics = ['t', 'omega', 'phi2', 'apar2', 'bpar2', 'qflx', 'pflx', 'vflx', 'phi_vs_t', 'phi2_vs_kxky', \
               'pflx_vs_kxky', 'vflx_vs_kxky', 'qflx_vs_kxky', 'pflux_x', 'vflux_x', 'qflux_x', \
               'dens_x', 'upar_x', 'temp_x', 'pflx_kxky', 'vflx_kxky', 'qflx_kxky', 'gvmus', 'gzvs']
        elif stella_version=='0.7':
            expected_diagnostics.append('pflx_vs_kxky')
            expected_diagnostics.append('vflx_vs_kxky')
            expected_diagnostics.append('qflx_vs_kxky')
            expected_diagnostics.append('apar2')
            expected_diagnostics.append('bpar2') 
        elif stella_version=='0.6':
            pass
        elif stella_version=='0.5':
            expected_dimensions.remove('tube')
            expected_dimensions.remove('alpha')
            expected_dimensions.remove('species')
            expected_dimensions.remove('char10')
            expected_dimensions.remove('char200')
            expected_dimensions.remove('ri')
        else:
            pytest.fail(f'The stella version "{stella_version}" does not exist.')
        
        # Check whether all the dimensions are present in the netcdf file
        for key in expected_dimensions:
            if (key not in local_netcdf): print(f'ERROR: The quantity {key} could not be found in the netcdf file.'); error = True
        if not error: print(f'  -->  The netcdf file contains the following dimensions: {expected_dimensions}.')  
    
        # Check whether all the species information is present in the netcdf file
        for key in expected_species:
            if (key not in local_netcdf): print(f'ERROR: The quantity {key} could not be found in the netcdf file.'); error = True
        if not error: print(f'  -->  The netcdf file contains the following species information: {expected_species}.')
         
        # Check whether all the geometry data is present in the netcdf file 
        for key in expected_geometry:
            if (key not in local_netcdf): print(f'ERROR: The quantity {key} could not be found in the netcdf file.'); error = True
        if not error: print(f'  -->  The netcdf file contains the following geometry data: {expected_geometry}.')
        
        # Check whether all the diagnostics data is present in the netcdf file
        for key in expected_diagnostics:
            if (key not in local_netcdf): print(f'ERROR: The quantity {key} could not be found in the netcdf file.'); error = True
        if not error: print(f'  -->  The netcdf file contains the following diagnostics data: {expected_diagnostics}.')
            
        # The <pytest> module will check whether all <assert> statements are true,
        # if it runs into a statement which is false, the test will be labeled as
        # "Failed" and the string in the second argument of the <assert> statement 
        # will be printed to the command prompt as "AssertionError: <error message>"
        assert (not error), f'Some quantities were not found in the netcdf file.' 
        
        # The test will stop as soon as an <assert> error was triggered, hence we
        # will only reach this final line of code if the test ran successfully
        print(f'  -->  The netcdf file contains all the expected data.')
        
    return 
     
    

#-------------------------------------------------------------------------------
#          Check whether the simulation did not produce NaN or Inf values      #
#-------------------------------------------------------------------------------
def test_whether_netcdf_file_contains_only_finite_values(local_stella_run_directory, stella_version):
    '''The other tests in this module only check whether the output exists, so also check
    that the simulation itself is healthy, e.g. a division by zero for the (kx,ky) = (0,0)
    mode once turned all fields into NaN after the first time step.'''
    if stella_version != 'master': pytest.skip('Only checked for the master branch of stella.')
    local_netcdf_file = local_stella_run_directory / input_filename.replace('.in', '.out.nc')
    with xr.open_dataset(local_netcdf_file) as local_netcdf:
        keys = [key for key in local_netcdf.variables if local_netcdf[key].dtype.kind in 'fc']
        not_finite = [key for key in keys if not np.all(np.isfinite(local_netcdf[key].values))]
    assert not not_finite, f'The netcdf file contains NaN or Inf values in {not_finite}.'
    print(f'  -->  All {len(keys)} quantities in the netcdf file are finite.')
    return
