################################################################################
#          Check the time traces of the fields and the removed inputs          #
################################################################################
# <write_phi2_vs_time>, <write_apar2_vs_time> and <write_bpar2_vs_time> of the
# <diagnostics_potential> namelist switch phi2, apar2 and bpar2 in the NetCDF
# file on and off (before December 2026 they had no effect).
#   - Run the linear electromagnetic test of test 8 (EM_kxky_grid_box_linear.in)
#     with the defaults and check that phi2, apar2 and bpar2 are written.
#   - Run it with the three flags switched off, and with write_all_time_traces
#     = .false. (it is .true. by default and switches on every time trace), and
#     check that they are not written, while the other diagnostics are.
# Five inputs which stella read but never used were removed in December 2026:
#   - Check that stella stops on an input file that still sets them, and that
#     the input converter removes them.
################################################################################

# Python modules
import pytest
import os
import sys
import pathlib
import subprocess
import xarray as xr

# Package to run stella
module_path = str(pathlib.Path(__file__).parent.parent.parent / 'run_local_stella_simulation.py')
with open(module_path, 'r') as file: exec(file.read())

# The input converter
sys.path.insert(0, str(pathlib.Path(__file__).parent.parent.parent / 'convert_input_files'))
from convert_input_file import update_input_file

# Global variables
input_filename = 'EM_kxky_grid_box_linear.in'
time_traces = ['phi2', 'apar2', 'bpar2']
removed_inputs = {
    'numerical_algorithms': ['maxwellian_inside_zed_derivative = .false.', 'stream_matrix_inversion = .false.',
        'stream_iterative_implicit = .false.'],
    'z_boundary_condition': ['dkx_over_dky = -1.0'],
    'debug_flags': ['debug_test_gyro_average = .false.']}

#-------------------------------------------------------------------------------
#                           Get the stella version                             #
#-------------------------------------------------------------------------------
@pytest.fixture(scope="session")
def stella_version(pytestconfig):
    return pytestconfig.getoption("stella_version")

#-------------------------------------------------------------------------------
def read_electromagnetic_input():
    '''Read the input file of test 8, which writes all diagnostics of the potential.'''
    text = (get_automatic_tests_directory() / 'numerical_tests' / 'test_8_electromagnetic' / input_filename).read_text()
    assert 'include_apar = .true.' in text and 'include_bpar = .true.' in text
    assert '  write_all_potential = .true.\n' in text
    return text

#-------------------------------------------------------------------------------
def run(folder, filename, stella_version):
    os.chdir(folder)
    result = subprocess.run(['mpirun', '--oversubscribe', '-np', f'{read_nproc()}', get_stella_path(stella_version),
        filename], capture_output=True, text=True)
    return result.returncode, result.stdout + result.stderr, folder / filename.replace('.in', '.out.nc')

#-------------------------------------------------------------------------------
#        The time traces of phi, A_par and B_par are written by default        #
#-------------------------------------------------------------------------------
def test_whether_time_traces_are_written_by_default(tmp_path, stella_version):
    text = read_electromagnetic_input().replace('  write_all_potential = .true.\n', '')
    (tmp_path / input_filename).write_text(text)
    returncode, output, netcdf = run(tmp_path, input_filename, stella_version)
    assert returncode == 0, f'stella stopped:\n{output[-2000:]}'
    with xr.open_dataset(netcdf) as data:
        for key in time_traces:
            assert key in data.variables, f'{key} is not written with the default input.'
            assert len(data[key].values) == len(data['t'].values) and (data[key].values > 0).all()
    print('\n  -->  phi2, apar2 and bpar2 are written by default.')
    return

#-------------------------------------------------------------------------------
#            The time traces are not written when they are switched off        #
#-------------------------------------------------------------------------------
def test_whether_time_traces_can_be_switched_off(tmp_path, stella_version):
    if stella_version!='master': pytest.skip('Older stella versions always write phi2, apar2 and bpar2.')
    text = read_electromagnetic_input().replace('  write_all_potential = .true.\n', '  write_all_time_traces = .false.\n')
    text += '\n&diagnostics_potential\n  write_phi2_vs_time = .false.\n  write_apar2_vs_time = .false.\n' \
        + '  write_bpar2_vs_time = .false.\n  write_phi_vs_kxkyz = .true.\n/\n'
    (tmp_path / input_filename).write_text(text)
    returncode, output, netcdf = run(tmp_path, input_filename, stella_version)
    assert returncode == 0, f'stella stopped:\n{output[-2000:]}'
    with xr.open_dataset(netcdf) as data:
        written = [key for key in time_traces if key in data.variables]
        assert not written, f'{written} are written although they are switched off.'
        assert 'phi_vs_t' in data.variables and len(data['t'].values) > 1
    print('\n  -->  phi2, apar2 and bpar2 are not written when they are switched off.')
    return

#-------------------------------------------------------------------------------
#        stella stops on the removed inputs, and the converter removes them    #
#-------------------------------------------------------------------------------
def test_whether_removed_inputs_are_converted(tmp_path, stella_version):
    if stella_version!='master': pytest.skip('Older stella versions read the removed inputs.')
    text = read_electromagnetic_input()
    for namelist, lines in removed_inputs.items():
        assert f'&{namelist}\n' in text, f'The input file has no {namelist} namelist.'
        text = text.replace(f'&{namelist}\n', f'&{namelist}\n' + ''.join(f'  {line}\n' for line in lines))
    old_input = tmp_path / input_filename.replace('.in', '_old.in')
    old_input.write_text(text)

    # stella stops on every unknown namelist variable
    returncode, output, netcdf = run(tmp_path, old_input.name, stella_version)
    assert returncode != 0, 'stella ran with input variables that it no longer reads.'

    # The converted input file has none of them, and runs
    update_input_file(old_input)
    new_input = tmp_path / old_input.name.replace('.in', '_updated.in')
    new_text = new_input.read_text()
    for lines in removed_inputs.values():
        for line in lines:
            assert line.split(' =')[0] not in new_text, f'The converter did not remove {line}.'
    returncode, output, netcdf = run(tmp_path, new_input.name, stella_version)
    assert returncode == 0, f'stella stopped on the converted input file:\n{output[-2000:]}'
    print('\n  -->  stella stops on the removed inputs, and the input converter removes them.')
    return
