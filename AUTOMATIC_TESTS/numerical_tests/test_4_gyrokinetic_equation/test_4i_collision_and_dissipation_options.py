################################################################################
#          Check the checks of the collision and dissipation options           #
################################################################################
# stella stops when the reference collision frequency is negative (vnew_ref < 0,
# its default, which is only replaced for species read from profiles), and warns
# when options are silently ignored: namelists of a collision model that is not
# used, or of hyper-dissipation when it is switched off, the collisions between
# different species with the Dougherty operator, ecoll_zeff with the Fokker-Planck
# operator, exact_conservation_algorithm without exact_conservation, and the
# factors on the ion collision frequencies with several ion species (impurities).
# The collision model is accepted in any case and with an underscore.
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

# Input file: collisions only, ions and electrons, Fokker-Planck operator (test 4e)
input_filename = 'collisions_fokker_planck_conservation.in'
end_dissipation = '  vnew_ref = 0.3\n/'
namelist_fokker_planck = '&collisions_fokker_planck\n  include_field_particle_part = .true.\n  include_flr_terms = .false.\n/'
impurity = "  type = 'electron'\n  z = -1.0\n/\n&species_parameters_3\n  dens = 0.01\n  fprim = 1.0\n  mass = 6.0\n" \
    "  temp = 1.0\n  tprim = 3.0\n  type = 'ion'\n  z = 6.0\n/"

# Inputs that must stop stella: replacements in the input file, and part of the message
stops = {
    'negative_vnew_ref': ([(end_dissipation, '  vnew_ref = -1.0\n/')], 'needs the reference collision frequency vnew_ref >= 0'),
    'unknown_collision_model': ([("collision_model = 'fokker-planck'", "collision_model = 'landau'")],
        'Unknown collision_model "landau"'),
}

# Inputs that must run with a warning: replacements in the input file, and part of the warning
warnings = {
    'unused_dougherty_namelist': ([(namelist_fokker_planck, namelist_fokker_planck
        + '\n&collisions_dougherty\n  momentum_conservation = .false.\n/')], 'the namelist &collisions_dougherty is ignored'),
    'unused_fokker_planck_namelists': ([("collision_model = 'fokker-planck'", "collision_model = 'dougherty'")],
        'the namelists &collisions_fokker_planck and &collisions_fokker_planck_developers are ignored'),
    'unused_hyper_dissipation_namelist': ([(namelist_fokker_planck, namelist_fokker_planck
        + '\n&hyper_dissipation\n  d_zed = 0.1\n/')], 'the namelist &hyper_dissipation is ignored'),
    'dougherty_with_several_species': ([("collision_model = 'fokker-planck'", "collision_model = 'dougherty'")],
        'the Dougherty operator only has collisions between particles of the same species'),
    'ecoll_zeff_with_fokker_planck': ([(end_dissipation, end_dissipation.replace('/', '  ecoll_zeff = .true.\n/'))],
        'the Fokker-Planck operator has no collisions between different species'),
    'exact_conservation_algorithm_without_exact_conservation': ([(namelist_fokker_planck, namelist_fokker_planck
        + "\n&collisions_fokker_planck_developers\n  exact_conservation_algorithm = 'block_products'\n/")],
        'exact_conservation_algorithm in &collisions_fokker_planck_developers is ignored'),
    'factors_on_ion_collisions_with_an_impurity': ([('nspec = 2', 'nspec = 3'), ("  type = 'electron'\n  z = -1.0\n/", impurity),
        (namelist_fokker_planck, namelist_fokker_planck.replace('/', '  scale_nu_ii = 0.5\n/'))],
        'scale_nu_ii, scale_nu_ie and scale_nu_ei act on every ion species, also on impurities'),
}

#-------------------------------------------------------------------------------
#                           Get the stella version                             #
#-------------------------------------------------------------------------------
@pytest.fixture(scope="session")
def stella_version(pytestconfig):
    return pytestconfig.getoption("stella_version")

#-------------------------------------------------------------------------------
def write_input_file(replacements, folder):
    '''Copy <input_filename> to <folder>, with the replacements (old, new) in the text.'''
    text = open(get_stella_expected_run_directory() / input_filename).read()
    for old, new in replacements:
        assert old in text, f'"{old}" is not in {input_filename}.'
        text = text.replace(old, new)
    with open(folder / input_filename, 'w') as file: file.write(text)

def run_stella_and_capture_output(stella_version, folder):
    os.chdir(folder)
    result = subprocess.run(['mpirun', '--oversubscribe', '-np', f'{read_nproc()}', get_stella_path(stella_version),
        input_filename], capture_output=True, text=True)
    return result.returncode, result.stdout + result.stderr

def relative_difference(netcdf_file_a, netcdf_file_b, key='phi_vs_t'):
    '''The largest difference of <key> between two simulations, relative to the largest value in the first. Two runs
    of the same input are identical on one thread; with several OpenMP threads they differ by about 1e-11 (the order of
    threaded sums, Nov 2026), so simulations count as the same below a relative difference of 1e-10.'''
    with xr.open_dataset(netcdf_file_a) as a, xr.open_dataset(netcdf_file_b) as b:
        return np.max(np.abs(a[key].values - b[key].values)) / np.max(np.abs(a[key].values))

#-------------------------------------------------------------------------------
#                  Combinations that must stop stella at the start             #
#-------------------------------------------------------------------------------
@pytest.mark.parametrize('case', stops.keys())
def test_whether_stella_stops_on_wrong_collision_options(case, tmp_path, stella_version):
    if stella_version!='master': pytest.skip('Older stella versions do not check these options.')
    replacements, message = stops[case]
    write_input_file(replacements, tmp_path)
    returncode, output = run_stella_and_capture_output(stella_version, tmp_path)
    assert returncode != 0, f'stella did not stop ({case}).'
    assert message in output, f'stella did not stop with the message "{message}" ({case}):\n{output[-2000:]}'
    print(f'  -->  stella stops ({case}).')
    return

#-------------------------------------------------------------------------------
#               Options that are ignored must give a warning                   #
#-------------------------------------------------------------------------------
@pytest.mark.parametrize('case', warnings.keys())
def test_whether_stella_warns_on_ignored_collision_options(case, tmp_path, stella_version):
    if stella_version!='master': pytest.skip('Older stella versions do not check these options.')
    replacements, message = warnings[case]
    write_input_file(replacements, tmp_path)
    returncode, output = run_stella_and_capture_output(stella_version, tmp_path)
    assert returncode == 0, f'stella stopped ({case}):\n{output[-2000:]}'
    assert message in output, f'stella did not warn with the message "{message}" ({case}):\n{output[-2000:]}'
    print(f'  -->  stella warns ({case}).')
    return

#-------------------------------------------------------------------------------
#            The collision model is accepted in any case and with '_'          #
#-------------------------------------------------------------------------------
def test_whether_the_collision_model_is_accepted_in_any_case(tmp_path, stella_version):
    if stella_version!='master': pytest.skip('Older stella versions only accept "fokker-planck".')
    netcdf_files = {}
    for name, model in [('lower_case', 'fokker-planck'), ('mixed_case', 'Fokker_Planck')]:
        folder = tmp_path / name; folder.mkdir()
        write_input_file([("collision_model = 'fokker-planck'", f"collision_model = '{model}'")], folder)
        returncode, output = run_stella_and_capture_output(stella_version, folder)
        assert returncode == 0, f'stella stopped with collision_model = "{model}":\n{output[-2000:]}'
        netcdf_files[name] = folder / input_filename.replace('.in', '.out.nc')
    assert relative_difference(netcdf_files['lower_case'], netcdf_files['mixed_case']) < 1e-10, \
        'collision_model = "Fokker_Planck" gives another simulation than "fokker-planck".'
    print('  -->  collision_model = "Fokker_Planck" gives the same simulation as "fokker-planck".')
    return
