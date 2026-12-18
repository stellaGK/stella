################################################################################
#          Check the checks of the collision and dissipation options           #
################################################################################
# stella stops with collisions unless exactly one of the collision frequencies
# nu_ref, nu_ii and nu_ee is given (or the species are read from profiles), when
# one of them is negative, and when nu_ii is given with several ion species;
# nu_ii, nu_ee and the old name vnew_ref of nu_ref give the same simulation as
# the equivalent nu_ref, and stella prints the collision frequencies. stella
# stops when the species are not quasineutral (unless allow_non_quasineutral =
# .true.), when zeff in <species_options> differs from the Z_eff of the species
# (unless allow_inconsistent_zeff = .true.), when the factors on the ion
# collision frequencies are changed with several ion species, and when the
# Dougherty operator is used with kinetic electrons without
# conservative_wgts_vpa; quasineutral_species computes the density and its
# derivatives of one species, and include_electron_ion_collisions in
# <collisions_dougherty> and zeff in <species_options> give the same simulation
# as their old names ecoll_zeff and zeff. It warns when options are silently
# ignored: namelists of a collision model that is not used, or of
# hyper-dissipation when it is switched off, the collisions between different
# species with the Dougherty operator, the old ecoll_zeff with the Landau
# operator and exact_conservation_algorithm without exact_conservation, and
# notes that the retired exact_field_particle_density is ignored.
# The collision model is accepted in any case and with an underscore, and its old
# name 'fokker-planck' gives the same simulation as 'landau'. The old
# names of the hyper-dissipation and Dougherty options (d_hyper, hyp_zed, hyp_vpa,
# vpa_operator, mu_operator) must give the same simulation as their new names, and
# include_perpendicular_hyper_dissipation = .false. the same as d_perp = 0; each
# of these settings must change the simulation.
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

# The Dougherty operator with kinetic electrons needs conservative_wgts_vpa = .true. (Dec 2026)
cwv = ('&velocity_grids\n', '&velocity_grids\n  conservative_wgts_vpa = .true.\n')

# Input file: collisions only, ions and electrons, Landau operator (test 4e)
input_filename = 'collisions_fokker_planck_conservation.in'
end_dissipation = '  nu_ref = 0.3\n/'
namelist_landau = "&collisions_landau\n  field_part_model = 'hirshman-sigmar'\n  include_flr_terms = .false.\n/"
impurity = "  type = 'electron'\n  z = -1.0\n/\n&species_parameters_3\n  dens = 0.01\n  fprim = 1.0\n  mass = 6.0\n" \
    "  temp = 1.0\n  tprim = 3.0\n  type = 'ion'\n  z = 6.0\n/"
# With the impurity (z = 6, dens = 0.01), the main ions have dens = 0.94 for quasineutrality
with_impurity = [('nspec = 2', 'nspec = 3'), ("  type = 'electron'\n  z = -1.0\n/", impurity),
    ('&species_parameters_1\n  dens = 1.0', '&species_parameters_1\n  dens = 0.94')]

# The collision frequency of <input_filename> given as nu_ref = 0.3, with the ions (mass 1) as the reference species,
# so that nu_ii = nu_ref and nu_ee = nu_ref/sqrt(m_e/m_i) (dens = temp = 1, |z| = 1)
mass_electrons = 0.0005446
def collision_frequency(option):
    return [(end_dissipation, f'  {option}\n/')]

# Hyper-dissipation in the input file, with the given options
def hyper(options):
    return [(end_dissipation, end_dissipation.replace('/', '  hyper_dissipation = .true.\n/')),
        (namelist_landau, namelist_landau + '\n&hyper_dissipation\n' + options + '/')]
dougherty = [("collision_model = 'landau'", "collision_model = 'dougherty'"), cwv, (namelist_landau, '')]

# Lines added to <species_options>
def species_options(lines):
    return [('nspec = 2', 'nspec = 2\n' + lines.rstrip('\n'))]

# The Dougherty operator with the given lines in <dissipation_and_collisions_options> and <collisions_dougherty>
def dougherty_with(dissipation_lines='', dougherty_lines=''):
    return dougherty + [(end_dissipation, end_dissipation.replace('/', dissipation_lines + '/')
        + ('\n&collisions_dougherty\n' + dougherty_lines + '/' if dougherty_lines else ''))]

# Inputs that must stop stella: replacements in the input file, and part of the message
stops = {
    'no_collision_frequency': ([(end_dissipation, '/')],
        'needs a collision frequency: set one of nu_ref, nu_ii or nu_ee'),
    'no_collision_frequency_at_its_default': (collision_frequency('nu_ref = -1.0'),
        'needs a collision frequency: set one of nu_ref, nu_ii or nu_ee'),
    'negative_collision_frequency': (collision_frequency('nu_ii = -0.5'), 'must not be negative'),
    'two_collision_frequencies': (collision_frequency('nu_ref = 0.3\n  nu_ee = 12.9'),
        'Only one of nu_ref, nu_ii and nu_ee can be set'),
    'old_and_new_name_of_nu_ref': (collision_frequency('nu_ref = 0.3\n  vnew_ref = 0.3'),
        'Both the deprecated option vnew_ref and its new name nu_ref are set'),
    'zeff_differs_from_the_species': (species_options('  zeff = 1.5\n'),
        'in &species_options differs from the Z_eff of the species'),
    'zeff_differs_from_the_species_with_an_impurity': ([(a, b.replace('nspec = 3', 'nspec = 3\n  zeff = 1.5'))
        if a == 'nspec = 2' else (a, b) for a, b in with_impurity], 'in &species_options differs from the Z_eff of the species'),
    'old_and_new_place_of_zeff': (dougherty_with('  ecoll_zeff = .true.\n  zeff = 1.0\n')
        + species_options('  zeff = 1.0\n'), 'Both the deprecated option zeff in &dissipation_and_collisions_options'),
    'old_and_new_name_of_ecoll_zeff': (dougherty_with('  ecoll_zeff = .true.\n',
        '  include_electron_ion_collisions = .true.\n'), 'Both the deprecated option ecoll_zeff'),
    'nu_ii_with_several_ion_species': (with_impurity + collision_frequency('nu_ii = 0.3'),
        'nu_ii in &dissipation_and_collisions_options is ambiguous with several ion species'),
    'not_quasineutral_in_the_density': ([('&species_parameters_1\n  dens = 1.0', '&species_parameters_1\n  dens = 0.9')],
        'The species are not quasineutral'),
    'not_quasineutral_in_the_density_gradient': ([('&species_parameters_1\n  dens = 1.0\n  fprim = 1.0',
        '&species_parameters_1\n  dens = 1.0\n  fprim = 2.0')], 'The species are not quasineutral'),
    'factors_on_ion_collisions_with_an_impurity': (with_impurity + [
        (namelist_landau, namelist_landau.replace('/', '  scale_nu_ii = 0.5\n/'))],
        'are not implemented for several ion species'),
    'not_quasineutral_in_d2ndr2': ([('&species_parameters_1\n  dens = 1.0\n', '&species_parameters_1\n  dens = 1.0\n  d2ndr2 = 1.0\n')],
        'The species are not quasineutral'),
    'adiabatic_electrons_not_quasineutral': ([('nspec = 2', 'nspec = 1'),
        (namelist_landau, namelist_landau + '\n&adiabatic_electron_response\n  nine = 0.9\n/')] + collision_frequency('nu_ref = 0.3'),
        'the adiabatic electrons have the density dens_1/nine'),
    'dougherty_with_kinetic_electrons_without_conservative_weights': ([("collision_model = 'landau'", "collision_model = 'dougherty'"),
        (namelist_landau, '')], 'The Dougherty operator with kinetic electrons needs conservative_wgts_vpa = .true.'),
    'nu_ee_without_kinetic_electrons': ([('nspec = 2', 'nspec = 1')] + collision_frequency('nu_ee = 12.9'),
        'nu_ee in &dissipation_and_collisions_options needs a kinetic electron species'),
    'unknown_collision_model': ([("collision_model = 'landau'", "collision_model = 'sugama'")],
        'Unknown collision_model "sugama"'),
    'old_and_new_name_of_d_perp': (hyper('  d_hyper = 0.1\n  d_perp = 0.2\n'),
        'Both the old option d_hyper and its new name d_perp are set'),
    'old_and_new_name_of_d_perp_at_its_default': (hyper('  D_hyper = 0.1\n  d_perp = 0.05\n'),
        'Both the old option d_hyper and its new name d_perp are set'),
}

# Pairs of inputs that must give the same simulation: the new names, and the old names or an equivalent setting;
# and a reference input without the setting, which must give another simulation
same_simulations = {
    'nu_ii_instead_of_nu_ref': ([], collision_frequency('nu_ii = 0.3'), collision_frequency('nu_ref = 0.1')),
    'nu_ee_instead_of_nu_ref': ([], collision_frequency(f'nu_ee = {0.3/mass_electrons**0.5!r}'),
        collision_frequency('nu_ref = 0.1')),
    'old_name_of_nu_ref': ([], collision_frequency('vnew_ref = 0.3'), collision_frequency('nu_ref = 0.1')),
    'quasineutral_species': ([], [('  dens = 1.0\n  fprim = 1.0\n  mass = 0.0005446', '  dens = 0.5\n  fprim = 0.0\n  mass = 0.0005446')]
        + species_options('  quasineutral_species = 2\n'), collision_frequency('nu_ref = 0.1')),
    'old_names_of_the_dougherty_electron_ion_collisions': (
        dougherty_with('', '  include_electron_ion_collisions = .true.\n'),
        dougherty_with('  ecoll_zeff = .true.\n  zeff = 1.0\n'), dougherty),
    'old_names_of_the_hyper_dissipation': (
        hyper('  d_perp = 0.5\n  include_zed_hyper_dissipation = .true.\n  include_vpa_hyper_dissipation = .true.\n'),
        hyper('  d_hyper = 0.5\n  hyp_zed = .true.\n  hyp_vpa = .true.\n'), hyper('')),
    'perpendicular_hyper_dissipation_switched_off': (
        hyper('  include_perpendicular_hyper_dissipation = .false.\n  include_vpa_hyper_dissipation = .true.\n'),
        hyper('  d_perp = 0.0\n  include_vpa_hyper_dissipation = .true.\n'),
        hyper('  include_vpa_hyper_dissipation = .true.\n')),
    'old_name_of_the_dougherty_mu_operator': (
        dougherty + [(end_dissipation, end_dissipation + '\n&collisions_dougherty\n  include_mu_operator = .false.\n/')],
        dougherty + [(end_dissipation, end_dissipation + '\n&collisions_dougherty\n  mu_operator = .false.\n/')], dougherty),
    'old_name_of_the_dougherty_vpa_operator': (
        dougherty + [(end_dissipation, end_dissipation + '\n&collisions_dougherty\n  include_vpa_operator = .false.\n/')],
        dougherty + [(end_dissipation, end_dissipation + '\n&collisions_dougherty\n  vpa_operator = .false.\n/')], dougherty),
}

# Inputs that must run with a warning: replacements in the input file, and part of the warning
retired = 'exact_field_particle_density (density_conservation_field before Nov 2026) is no longer used and is ignored'
warnings = {
    'collision_frequencies_are_printed': ([], 'nu_ee  = '),
    'not_quasineutral_allowed': ([('&species_parameters_1\n  dens = 1.0', '&species_parameters_1\n  dens = 0.9'),
        ('nspec = 2', 'nspec = 2\n  allow_non_quasineutral = .true.')], 'which allow_non_quasineutral = .true. allows'),
    'old_name_of_nu_ref': (collision_frequency('vnew_ref = 0.3'),
        'vnew_ref in &dissipation_and_collisions_options is deprecated: use nu_ref'),
    'unused_dougherty_namelist': ([(namelist_landau, namelist_landau
        + '\n&collisions_dougherty\n  momentum_conservation = .false.\n/')], 'the namelist &collisions_dougherty is ignored'),
    'unused_landau_namelists': ([("collision_model = 'landau'", "collision_model = 'dougherty'"), cwv],
        'the namelists &collisions_landau and &collisions_landau_developers are ignored'),
    'old_name_of_the_collision_model': ([("collision_model = 'landau'", "collision_model = 'fokker-planck'")],
        'collision_model = "fokker-planck" has been renamed "landau"'),
    'old_input_without_fieldpart': ([("collision_model = 'landau'", "collision_model = 'fokker-planck'"),
        (namelist_landau, '&collisions_fokker_planck\n  cfac = 0.0\n/')],
        'the field-particle part of the Landau operator is on by default since Nov 2026'),
    'unused_hyper_dissipation_namelist': ([(namelist_landau, namelist_landau
        + '\n&hyper_dissipation\n  d_zed = 0.1\n/')], 'the namelist &hyper_dissipation is ignored'),
    'dougherty_with_several_species': ([("collision_model = 'landau'", "collision_model = 'dougherty'"), cwv],
        'the Dougherty operator only has collisions between particles of the same species'),
    'ecoll_zeff_with_landau': ([(end_dissipation, end_dissipation.replace('/', '  ecoll_zeff = .true.\n/'))],
        'ecoll_zeff in &dissipation_and_collisions_options is ignored'),
    'inconsistent_zeff_allowed': (species_options('  zeff = 1.5\n  allow_inconsistent_zeff = .true.\n'),
        'which allow_inconsistent_zeff = .true. allows'),
    'zeff_of_the_species_with_an_impurity': ([(a, b.replace('nspec = 3', 'nspec = 3\n  zeff = 1.3'))
        if a == 'nspec = 2' else (a, b) for a, b in with_impurity], ' Z_eff =   1.3000E+00  (sum_i n_i Z_i^2 / n_e of the species)'),
    'old_place_of_zeff': (dougherty_with('  ecoll_zeff = .true.\n  zeff = 1.0\n'),
        'zeff in &dissipation_and_collisions_options is deprecated: use zeff in &species_options'),
    'quasineutral_species_is_printed': ([('  dens = 1.0\n  fprim = 1.0\n  mass = 0.0005446', '  dens = 0.5\n  fprim = 0.0\n  mass = 0.0005446')]
        + species_options('  quasineutral_species = 2\n'), 'Quasineutrality sets species 2: dens =   1.0000E+00, fprim =   1.0000E+00'),
    'old_name_of_ecoll_zeff': (dougherty_with('  ecoll_zeff = .true.\n'),
        'ecoll_zeff in &dissipation_and_collisions_options is deprecated: use include_electron_ion_collisions'),
    'zeff_of_the_species_is_printed': (dougherty_with('', '  include_electron_ion_collisions = .true.\n'),
        'Z_eff  =   1.0000E+00  (the Dougherty operator adds the electron-ion collisions'),
    'exact_conservation_algorithm_without_exact_conservation': ([(namelist_landau, namelist_landau
        + "\n&collisions_landau_developers\n  exact_conservation_algorithm = 'block_products'\n/")],
        'exact_conservation_algorithm in &collisions_landau_developers is ignored'),
    'scale_flr_terms_without_flr_terms': ([(namelist_landau, namelist_landau.replace('/', '  scale_flr_terms = 0.5\n/'))],
        'scale_flr_terms in &collisions_landau is ignored, since include_flr_terms = .false.'),
    'exact_conservation_algorithm_in_any_case': ([(namelist_landau, namelist_landau
        + "\n&collisions_landau_developers\n  exact_conservation_algorithm = 'Block-Products'\n/")],
        'exact_conservation_algorithm in &collisions_landau_developers is ignored'),
    'retired_exact_field_particle_density': ([(namelist_landau, namelist_landau
        + '\n&collisions_landau_developers\n  exact_field_particle_density = .true.\n/')], retired),
    'retired_density_conservation_field': ([(namelist_landau,
        '&collisions_fokker_planck\n  include_flr_terms = .false.\n  density_conservation_field = .true.\n/')], retired),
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
    models = ['landau', 'Landau', 'Fokker_Planck']
    for i, model in enumerate(models):
        # Number the folders, since 'landau' and 'Landau' are the same folder on macOS
        folder = tmp_path / f'model_{i}'; folder.mkdir()
        write_input_file([("collision_model = 'landau'", f"collision_model = '{model}'")], folder)
        returncode, output = run_stella_and_capture_output(stella_version, folder)
        assert returncode == 0, f'stella stopped with collision_model = "{model}":\n{output[-2000:]}'
        netcdf_files[model] = folder / input_filename.replace('.in', '.out.nc')
    for model in models[1:]:
        assert relative_difference(netcdf_files['landau'], netcdf_files[model]) < 1e-10, \
            f'collision_model = "{model}" gives another simulation than "landau".'
    print('  -->  collision_model = "Landau" and the old name "Fokker_Planck" give the same simulation as "landau".')
    return

#-------------------------------------------------------------------------------
#     The old names and equivalent settings give the same simulation          #
#-------------------------------------------------------------------------------
@pytest.mark.parametrize('case', same_simulations.keys())
def test_whether_renamed_dissipation_options_give_the_same_simulation(case, tmp_path, stella_version):
    if stella_version!='master': pytest.skip('Older stella versions do not have the new option names.')
    netcdf_files = []
    for i, replacements in enumerate(same_simulations[case]):
        folder = tmp_path / f'input_{i}'; folder.mkdir()
        write_input_file(replacements, folder)
        returncode, output = run_stella_and_capture_output(stella_version, folder)
        assert returncode == 0, f'stella stopped ({case}):\n{output[-2000:]}'
        netcdf_files.append(folder / input_filename.replace('.in', '.out.nc'))
    difference = relative_difference(netcdf_files[0], netcdf_files[1])
    assert difference < 1e-10, f'The two inputs differ ({case}; relative difference {difference:.1e}).'
    change = relative_difference(netcdf_files[2], netcdf_files[0])
    assert change > 1e-6, f'The setting does not change the simulation ({case}; relative difference {change:.1e}).'
    print(f'  -->  The two inputs give the same simulation, and another one than the reference ({case}).')
    return
