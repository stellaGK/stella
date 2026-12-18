################################################################################
#          The input converter and the options of the collisions               #
################################################################################
# The input converter (AUTOMATIC_TESTS/convert_input_files/convert_input_file.py)
# writes the option names of Dec 2026. Test that an input file with the old
# names (collision_model = 'fokker-planck', vnew_ref, &collisions_fokker_planck
# with fieldpart and cfac) converts to an input file that stella reads without
# notes on deprecated options and that gives the same simulation as the old file,
# that converting back (downgrade) turns nu_ee into vnew_ref, writes out the
# density and gradient of the quasineutral_species and the Z_eff of the species,
# and that collisions_implicit moves to the namelist of the collision model.
################################################################################

# Python modules
import pytest
import sys
import pathlib
import subprocess
import numpy as np
import xarray as xr

# Package to run stella
module_path = str(pathlib.Path(__file__).parent.parent.parent / 'run_local_stella_simulation.py')
with open(module_path, 'r') as file: exec(file.read())

# The input converter
sys.path.insert(0, str(pathlib.Path(__file__).parent.parent.parent / 'convert_input_files'))
from convert_input_file import update_input_file

# Input file: collisions only, ions and electrons, Landau operator (test 4e), and its options under the old names
input_filename = 'collisions_fokker_planck_conservation.in'
old_names = [("collision_model = 'landau'", "collision_model = 'fokker-planck'"), ('  nu_ref = 0.3\n', '  vnew_ref = 0.3\n'),
    ("&collisions_landau\n  field_part_model = 'hirshman-sigmar'\n  include_flr_terms = .false.\n/",
     '&collisions_fokker_planck\n  fieldpart = .true.\n  cfac = 0.0\n/')]

#-------------------------------------------------------------------------------
#                           Get the stella version                             #
#-------------------------------------------------------------------------------
@pytest.fixture(scope="session")
def stella_version(pytestconfig):
    return pytestconfig.getoption("stella_version")

#-------------------------------------------------------------------------------
def run(folder, filename, stella_version):
    os.chdir(folder)
    result = subprocess.run(['mpirun', '--oversubscribe', '-np', f'{read_nproc()}', get_stella_path(stella_version),
        filename], capture_output=True, text=True)
    output = result.stdout + result.stderr
    assert result.returncode == 0, f'stella stopped on {filename}:\n{output[-2000:]}'
    return output, folder / filename.replace('.in', '.out.nc')

#-------------------------------------------------------------------------------
#       An old input file converts to the new names and the same simulation    #
#-------------------------------------------------------------------------------
def test_whether_converted_collision_options_give_the_same_simulation(tmp_path, stella_version):
    if stella_version!='master': pytest.skip('Older stella versions do not have the new option names.')

    # The input file with the old names
    text = open(get_stella_expected_run_directory() / input_filename).read()
    for old, new in old_names:
        assert old in text, f'"{old}" is not in {input_filename}.'
        text = text.replace(old, new)
    old_input = tmp_path / input_filename.replace('.in', '_old.in')
    with open(old_input, 'w') as file: file.write(text)

    # Convert it, and run both
    update_input_file(old_input)
    new_input = tmp_path / old_input.name.replace('.in', '_updated.in')
    output_old, netcdf_old = run(tmp_path, old_input.name, stella_version)
    output_new, netcdf_new = run(tmp_path, new_input.name, stella_version)
    assert 'deprecated' in output_old and 'renamed' in output_old, 'stella did not note the old names.'
    assert 'deprecated' not in output_new and 'renamed' not in output_new, \
        f'The converted input file still has old names:\n{output_new[-2000:]}'

    # The same simulation
    with xr.open_dataset(netcdf_old) as old, xr.open_dataset(netcdf_new) as new:
        for key in ['phi_vs_t', 'density', 'upar', 'temperature']:
            difference = np.max(np.abs(old[key].values - new[key].values)) / np.max(np.abs(old[key].values))
            assert difference < 1e-10, f'The converted input file gives another {key} (relative difference {difference:.1e}).'
    print('  -->  The converted input file has the new names and gives the same simulation.')
    return

#-------------------------------------------------------------------------------
#               Converting back writes out the derived inputs                  #
#-------------------------------------------------------------------------------
def test_whether_downgraded_collision_options_are_correct(tmp_path):
    text = """&species_options
  nspec = 3
  quasineutral_species = 2
/
&species_parameters_1
  z = 1.0
  dens = 0.94
  fprim = 1.0
  type = 'ion'
/
&species_parameters_2
  z = -1.0
  mass = 0.0005446
  dens = 0.5
  fprim = 0.0
  type = 'electron'
/
&species_parameters_3
  z = 6.0
  mass = 12.0
  dens = 0.01
  fprim = 2.0
  type = 'ion'
/
&dissipation_and_collisions_options
  include_collisions = .true.
  collision_model = 'dougherty'
  nu_ee = 0.5
/
&collisions_dougherty
  include_electron_ion_collisions = .true.
/
"""
    new_input = tmp_path / 'new.in'
    with open(new_input, 'w') as file: file.write(text)
    old = update_input_file(new_input, downgrade=True)
    electrons = old['species_parameters_2']
    collisions = {**old.get('parameters', {}), **old.get('dissipation', {}), **old.get('species_knobs', {})}
    # Quasineutrality: n_e = 0.94 + 6 * 0.01 = 1.0, and n_e fprim_e = 0.94 * 1 + 6 * 0.01 * 2 = 1.06
    assert abs(electrons['dens'] - 1.0) < 1e-12, f"The electron density is {electrons['dens']}, not 1.0."
    assert abs(electrons['fprim'] - 1.06) < 1e-12, f"The electron fprim is {electrons['fprim']}, not 1.06."
    # vnew_ref = nu_ee sqrt(m_e) T_e^(3/2) / (n_e Z_e^4), with the electron density from quasineutrality
    assert abs(collisions['vnew_ref'] - 0.5 * 0.0005446**0.5) < 1e-12, f"vnew_ref is {collisions['vnew_ref']}."
    # Z_eff = sum_i n_i Z_i^2 / n_e = 0.94 + 36 * 0.01 = 1.3
    assert abs(collisions['zeff'] - 1.3) < 1e-12, f"zeff is {collisions['zeff']}, not 1.3."
    assert collisions['ecoll_zeff'] == True, 'include_electron_ion_collisions did not become ecoll_zeff.'
    print('  -->  Converting back gives vnew_ref, the quasineutral electron density and gradient, and Z_eff.')
    return

#-------------------------------------------------------------------------------
#        collisions_implicit moves to the namelist of the collision model      #
#-------------------------------------------------------------------------------
@pytest.mark.parametrize('model', ['dougherty', 'landau'])
def test_whether_collisions_implicit_moves_to_the_collision_model(model, tmp_path):
    '''collisions_implicit moved from <dissipation_and_collisions_options> to <collisions_dougherty>, or to
    <collisions_landau_developers> where it replaces use_explicit_algorithm, in Dec 2026; converting back restores it.'''
    developers = '&collisions_landau_developers\n  use_explicit_algorithm = .true.\n/\n' if model == 'landau' else ''
    text = f"""&dissipation_and_collisions_options
  include_collisions = .true.
  collision_model = '{model}'
  collisions_implicit = .false.
  nu_ref = 0.01
/
{developers}"""
    old_input = tmp_path / 'old.in'
    with open(old_input, 'w') as file: file.write(text)
    new = update_input_file(old_input)
    namelist = 'collisions_dougherty' if model == 'dougherty' else 'collisions_landau_developers'
    assert 'collisions_implicit' not in new['dissipation_and_collisions_options'], \
        'collisions_implicit is still in <dissipation_and_collisions_options>.'
    assert new[namelist] == {'collisions_implicit': False}, f'<{namelist}> is {new[namelist]}.'

    # Converting back puts it in the namelist of the dissipation options
    new_input = tmp_path / 'old_updated.in'
    old = update_input_file(new_input, downgrade=True)
    collisions = {**old.get('dissipation', {}), **old.get('dissipation_and_collisions_options', {})}
    assert collisions['collisions_implicit'] == False, 'Converting back lost collisions_implicit = .false.'
    print(f'  -->  collisions_implicit moves to <{namelist}> and back.')
    return
