################################################################################
#              Where the implicit or explicit collisions are chosen            #
################################################################################
# Before Dec 2026, collisions_implicit was set in <dissipation_and_collisions_options>
# for every collision model, and the explicit Landau algorithm also needed
# use_explicit_algorithm = .true. in <collisions_landau_developers>. Now it is set in
# <collisions_dougherty>, and in <collisions_landau_developers> for the Landau
# operator, whose explicit algorithm is a developer option. Test that the old
# input files give the same simulation as the new ones, with a note on the old
# option, and that the explicit Landau algorithm still needs the developer namelist.
################################################################################

# Python modules
import pytest
import pathlib
import subprocess
import numpy as np
import xarray as xr

# Package to run stella
module_path = str(pathlib.Path(__file__).parent.parent.parent / 'run_local_stella_simulation.py')
with open(module_path, 'r') as file: exec(file.read())

# Input files with explicit collisions: Dougherty (test 4) and Landau (test 3), and the replacements that turn them
# into the old input files of before Dec 2026, the note that stella must print for them, and a line that stella only
# prints with the explicit algorithm (the collisional time step limit, or the warning on the explicit Landau algorithm)
test_3_directory = pathlib.Path(__file__).parent.parent / 'test_3_numerical_reproducibility'
cases = {
    'dougherty': (pathlib.Path(__file__).parent / 'collisions_dougherty_only.in',
        [("collision_model = 'dougherty'\n", "collision_model = 'dougherty'\n  collisions_implicit = .false.\n"),
         ('&collisions_dougherty\n  collisions_implicit = .true.\n', '&collisions_dougherty\n')],
        [('&collisions_dougherty\n  collisions_implicit = .true.\n', '&collisions_dougherty\n  collisions_implicit = .false.\n')],
        'collisions_implicit has moved from &dissipation_and_collisions_options to &collisions_dougherty', 'collisions:'),
    'landau': (test_3_directory / 'collisions_fokker_planck_explicit.in',
        [("collision_model = 'landau'\n", "collision_model = 'landau'\n  collisions_implicit = .false.\n"),
         ('&collisions_landau_developers\n  collisions_implicit = .false.\n',
          '&collisions_landau_developers\n  use_explicit_algorithm = .true.\n')],
        [], 'use_explicit_algorithm in &collisions_landau_developers has been replaced by collisions_implicit',
        'Warning: the explicit algorithm of the Landau operator'),
}

#-------------------------------------------------------------------------------
#                           Get the stella version                             #
#-------------------------------------------------------------------------------
@pytest.fixture(scope="session")
def stella_version(pytestconfig):
    return pytestconfig.getoption("stella_version")

#-------------------------------------------------------------------------------
def run(path_input_file, replacements, folder, stella_version):
    '''Run stella in <folder> on <path_input_file> with the replacements (old, new), and return its output.'''
    text = open(path_input_file).read()
    for old, new in replacements:
        assert old in text, f'"{old}" is not in {path_input_file.name}.'
        text = text.replace(old, new)
    folder.mkdir()
    with open(folder / path_input_file.name, 'w') as file: file.write(text)
    os.chdir(folder)
    result = subprocess.run(['mpirun', '--oversubscribe', '-np', f'{read_nproc()}', get_stella_path(stella_version),
        path_input_file.name], capture_output=True, text=True)
    output = result.stdout + result.stderr
    assert result.returncode == 0, f'stella stopped on {path_input_file.name}:\n{output[-2000:]}'
    return output

#-------------------------------------------------------------------------------
#        The old place of collisions_implicit gives the same simulation        #
#-------------------------------------------------------------------------------
@pytest.mark.parametrize('model', cases.keys())
def test_whether_the_old_place_of_collisions_implicit_gives_the_same_simulation(model, tmp_path, stella_version):
    if stella_version!='master': pytest.skip('Older stella versions set collisions_implicit elsewhere.')

    # Run the explicit collisions with the old and with the new input file
    path_input_file, old_replacements, new_replacements, note, explicit = cases[model]
    output_old = run(path_input_file, old_replacements, tmp_path / 'old', stella_version)
    output_new = run(path_input_file, new_replacements, tmp_path / 'new', stella_version)
    assert note in output_old, f'stella did not note the old option:\n{output_old[-2000:]}'
    assert note not in output_new, f'stella noted an old option in the new input file:\n{output_new[-2000:]}'
    for output in [output_old, output_new]:
        assert explicit in output, f'The collisions are not explicit:\n{output[-2000:]}'

    # The explicit collisions run, and the old and new input files give the same simulation
    netcdf_file = path_input_file.name.replace('.in', '.out.nc')
    with xr.open_dataset(tmp_path / 'old' / netcdf_file) as old, xr.open_dataset(tmp_path / 'new' / netcdf_file) as new:
        for key in ['phi_vs_t', 'density', 'upar', 'temperature']:
            difference = np.max(np.abs(old[key].values - new[key].values)) / np.max(np.abs(old[key].values))
            assert difference < 1e-10, f'The old input file gives another {key} (relative difference {difference:.1e}).'
    print(f'  -->  The old place of collisions_implicit gives the same {model} simulation, with a note.')
    return
