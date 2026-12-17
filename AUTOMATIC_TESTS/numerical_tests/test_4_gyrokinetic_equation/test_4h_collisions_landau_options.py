################################################################################
#                 Check the input options of the Landau operator               #
################################################################################
# The options of the Landau operator are read from <collisions_landau> (user
# options) and <collisions_landau_developers> (developer options). Before Nov 2026
# it was called the Fokker-Planck operator; the old namelists, and the old names
# (fieldpart, cfac, nuxfac, iiknob, no_j1l2, ...) in <collisions_fokker_planck>,
# are still accepted; test that they give exactly the same simulation as the new
# names, option by option, and that the option changes the simulation.
# Combinations that are not implemented, or that would silently do something
# else than asked, must stop stella.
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

# Input files: collisions only, with the field-particle part (test 4e), and with exact_conservation (test 4g)
input_conservation = 'collisions_fokker_planck_conservation.in'
input_exact = 'collisions_landau_exact_conservation.in'

# The <collisions_landau> namelist of <input_conservation>, and the start of the old namelist
namelist_conservation = "&collisions_landau\n  field_part_model = 'hirshman-sigmar'\n  include_flr_terms = .false.\n/"
old_namelist = '&collisions_fokker_planck\n'

# Each option with the lines of a reference run without the option under the new names (the lines of
# <collisions_landau> after field_part_model, and of <collisions_landau_developers>), the lines that the option adds
# to them, and all its lines under the old names (the lines of <collisions_fokker_planck> after fieldpart). The values
# differ from the defaults, so that an option that is ignored under both names is found; the j1-l2 term only exists
# with field_particle_lmax = 2, and the FLR factor only with the FLR terms
flr_off = '  include_flr_terms = .false.\n'
options = {
    'scale_nu_ii': ((flr_off, ''), ('  scale_nu_ii = 0.5\n', ''), '  cfac = 0.0\n  iiknob = 0.5\n  nvel_local = 64\n'),
    'scale_flr_terms': (('  include_flr_terms = .true.\n', ''), ('  scale_flr_terms = 0.5\n', ''), '  cfac = 0.5\n'),
    'include_j1_l2_term': ((flr_off, '  field_particle_lmax = 2\n'), ('', '  include_j1_l2_term = .false.\n'),
        '  cfac = 0.0\n  lmax = 2\n  no_j1l2 = .true.\n'),
    'spitzer_ei_factors': ((flr_off, ''),
        ('', '  spitzer_scale_energy_diffusion_ei = 0.0\n  spitzer_scale_pitch_angle_scattering_ei = 0.8\n'),
        '  cfac = 0.0\n  eiediffknob = 0.0\n  eideflknob = 0.8\n'),
    'field_particle_jmax': ((flr_off, ''), ('', '  field_particle_jmax = 2\n'), '  cfac = 0.0\n  jmax = 2\n'),
}

# Inputs that must stop stella: the input file, replacements in it, the number of processors, and part of the message
developers = '&collisions_landau_developers\n'
stops = {
    'explicit_algorithm_is_a_developer_option': (input_conservation,
        [("collision_model = 'landau'\n", "collision_model = 'landau'\n  collisions_implicit = .false.\n"),
         (namelist_conservation, "&collisions_landau\n  field_part_model = 'none'\n/")],
        None, 'is a developer option'),
    'collisions_implicit_differs_in_both_namelists': (input_conservation,
        [("collision_model = 'landau'\n", "collision_model = 'landau'\n  collisions_implicit = .true.\n"),
         (namelist_conservation, "&collisions_landau\n  field_part_model = 'none'\n  include_unlike_species_collisions = .false.\n/\n"
          + developers + '  collisions_implicit = .false.\n/')],
        None, 'collisions_implicit is set to different values in &dissipation_and_collisions_options and in '
        '&collisions_landau_developers'),
    'use_explicit_algorithm_and_collisions_implicit': (input_conservation,
        [(namelist_conservation, namelist_conservation + '\n' + developers
          + '  use_explicit_algorithm = .true.\n  collisions_implicit = .false.\n/')],
        None, 'Both the old option use_explicit_algorithm and its replacement collisions_implicit'),
    'explicit_algorithm_without_unlike_species_collisions': (input_conservation,
        [(namelist_conservation, "&collisions_landau\n  field_part_model = 'none'\n/\n"
          + developers + '  collisions_implicit = .false.\n/')],
        None, 'only has collisions between particles of the same species'),
    'explicit_algorithm_without_test_particle_part': (input_conservation,
        [(namelist_conservation, "&collisions_landau\n  field_part_model = 'none'\n"
          '  include_unlike_species_collisions = .false.\n/\n' + developers
          + '  collisions_implicit = .false.\n  include_test_particle_part = .false.\n/')],
        None, 'need the implicit algorithm'),
    'explicit_algorithm_with_spitzer_problem': (input_conservation,
        [(namelist_conservation, "&collisions_landau\n  field_part_model = 'none'\n"
          '  include_unlike_species_collisions = .false.\n/\n' + developers
          + '  collisions_implicit = .false.\n  spitzer_problem = .true.\n/')],
        None, 'need the implicit algorithm'),
    'explicit_algorithm_with_field_particle_part': (input_conservation,
        [(namelist_conservation, namelist_conservation.replace('/', '  include_unlike_species_collisions = .false.\n/')
          + '\n' + developers + '  collisions_implicit = .false.\n/')],
        None, 'is only implemented in the implicit algorithm'),
    'old_and_new_name': (input_conservation,
        [(namelist_conservation, old_namelist + '  include_flr_terms = .false.\n  cfac = 0.0\n/')],
        None, 'Both the deprecated option cfac'),
    'old_name_at_its_default_and_new_name': (input_conservation,
        [(namelist_conservation, old_namelist + '  include_flr_terms = .false.\n  iiknob = 1.0\n  scale_nu_ii = 0.5\n/')],
        None, 'Both the deprecated option iiknob'),
    'old_name_and_new_name_at_its_default': (input_conservation,
        [(namelist_conservation, old_namelist + '  include_flr_terms = .false.\n  vpa_operator = .false.\n/\n' + developers
          + '  include_vpa_derivatives = .true.\n/')],
        None, 'Both the deprecated option vpa_operator'),
    'old_and_new_name_of_the_field_particle_part': (input_conservation,
        [(namelist_conservation, old_namelist + '  include_field_particle_part = .false.\n  fieldpart = .false.\n/')],
        None, 'Both the deprecated option fieldpart'),
    'old_and_new_namelist': (input_conservation,
        [(namelist_conservation, namelist_conservation + '\n' + old_namelist + '  include_flr_terms = .false.\n/')],
        None, 'Both the old namelist &collisions_fokker_planck and its new name &collisions_landau'),
    'unknown_field_part_model': (input_conservation,
        [("field_part_model = 'hirshman-sigmar'", "field_part_model = 'exact'")],
        None, 'field_part_model in &collisions_landau must be'),
    'exact_conservation_in_both_namelists': (input_exact,
        [("&collisions_landau\n  field_part_model = 'hirshman-sigmar'\n", old_namelist + '  exact_conservation = .true.\n')],
        None, 'Both the deprecated option exact_conservation in &collisions_fokker_planck and its new name '
        'exact_conservation in &collisions_landau_developers'),
    'removed_advfield_coll': (input_conservation,
        [(namelist_conservation, old_namelist + '  advfield_coll = .false.\n/')],
        None, 'has been removed'),
    'vpa_derivatives_off_in_the_implicit_algorithm': (input_conservation,
        [(namelist_conservation, namelist_conservation + '\n' + developers + '  include_vpa_derivatives = .false.\n/')],
        None, 'include_vpa_derivatives = .false. is only implemented in the explicit'),
    'electron_ion_option_with_electrons_first': (input_conservation,
        [("  type = 'ion'", "  type = 'ION'"), ("  type = 'electron'", "  type = 'ion'"), ("  type = 'ION'", "  type = 'electron'"),
         (namelist_conservation, namelist_conservation + '\n' + developers + '  spitzer_scale_energy_diffusion_ei = 0.5\n/')],
        None, 'need the ions as species 1 and the electrons as species 2'),
    'exact_conservation_with_mixed_derivative_terms': (input_exact,
        [('  include_mixed_derivative_terms = .false.\n', '')], None, 'without the mixed-derivative terms'),
    'exact_conservation_without_conservative_weights': (input_exact,
        [('  conservative_wgts_vpa = .true.\n', '')], None, 'conservative vpa integration weights'),
    'exact_conservation_without_field_particle_part': (input_exact,
        [("field_part_model = 'hirshman-sigmar'", "field_part_model = 'none'")],
        None, 'needs the field-particle part'),
    'exact_conservation_with_lmax_2': (input_exact,
        [(developers, developers + '  field_particle_lmax = 2\n')],
        None, 'field_particle_lmax = field_particle_jmax = 1'),
    'exact_conservation_gauss_laguerre_on_several_processors': (input_exact,
        [('  equally_spaced_mu_grid = .true.\n', '')], 2, 'not MPI parallel'),
    'exact_conservation_with_collisions_in_one_direction': (input_exact,
        [('  include_flr_terms = .false.\n/', '  include_flr_terms = .false.\n  scale_nu_ie = 0.0\n/')],
        None, 'collisions between two species in both directions'),
    'unknown_exact_conservation_algorithm': (input_exact,
        [(developers, developers + "  exact_conservation_algorithm = 'blocks'\n")],
        None, 'exact_conservation_algorithm in &collisions_landau_developers must be'),
}

#-------------------------------------------------------------------------------
#                           Get the stella version                             #
#-------------------------------------------------------------------------------
@pytest.fixture(scope="session")
def stella_version(pytestconfig):
    return pytestconfig.getoption("stella_version")

#-------------------------------------------------------------------------------
def write_input_file(input_filename, replacements, folder):
    '''Copy <input_filename> to <folder>, with the replacements (old, new) in the text.'''
    text = open(get_stella_expected_run_directory() / input_filename).read()
    for old, new in replacements:
        assert old in text, f'"{old}" is not in {input_filename}.'
        text = text.replace(old, new)
    with open(folder / input_filename, 'w') as file: file.write(text)

#-------------------------------------------------------------------------------
#               The old names give the same simulation as the new names        #
#-------------------------------------------------------------------------------
@pytest.mark.parametrize('option', options.keys())
def test_whether_the_old_option_names_give_the_same_simulation(option, tmp_path, stella_version):
    if stella_version!='master': pytest.skip('Older stella versions do not have the new option names.')

    # Run the simulation with the reference lines (without the option), with its new name, with its old name, and with
    # its new name in the old namelists and collision_model = 'fokker-planck' (the options of Nov 2026, with
    # include_field_particle_part)
    (reference_user, reference_developer), (option_user, option_developer), old_options = options[option]
    namelists = lambda start, developer_namelist, user, developer: start + user + '/' \
        + ('\n' + developer_namelist + developer + '/' if developer else '')
    new_start = "&collisions_landau\n  field_part_model = 'hirshman-sigmar'\n"
    reference = namelists(new_start, developers, reference_user, reference_developer)
    new_names = namelists(new_start, developers, reference_user + option_user, reference_developer + option_developer)
    old_names = old_namelist + '  fieldpart = .true.\n' + old_options + '/'
    old_namelists = namelists(old_namelist + '  include_field_particle_part = .true.\n', '&collisions_fokker_planck_developers\n',
        reference_user + option_user, reference_developer + option_developer)
    netcdf_files = {}
    for names, replacements in [('reference', [(namelist_conservation, reference)]), ('new', [(namelist_conservation, new_names)]),
            ('old', [(namelist_conservation, old_names)]), ('old_namelists', [(namelist_conservation, old_namelists),
            ("collision_model = 'landau'", "collision_model = 'fokker-planck'")])]:
        folder = tmp_path / names; folder.mkdir()
        write_input_file(input_conservation, replacements, folder)
        os.chdir(folder)
        run_stella(get_stella_path(stella_version), input_conservation)
        netcdf_files[names] = folder / input_conservation.replace('.in', '.out.nc')

    # The option must change the simulation, and the potential, the moments and the distribution function must be the
    # same with the old name and in the old namelists. The collisions conserve the density, and the momentum and energy
    # summed over the species, so a wrong collision frequency or term shows in the distribution function, or in the
    # flow and temperature of each species (the e-i factors change the electron flow by order one, but g2 only by 1e-8).
    # They are identical on one thread; with several OpenMP threads, two runs of the same input differ by about 1e-11
    # (the order of threaded sums, Nov 2026), hence the tolerance; the option must change them by much more than that
    keys = ['phi_vs_t', 'density', 'upar', 'temperature', 'g2_vs_vpamus']
    relative_difference = lambda a, b, key: np.max(np.abs(a[key].values - b[key].values)) / np.max(np.abs(a[key].values))
    with xr.open_dataset(netcdf_files['reference']) as reference, xr.open_dataset(netcdf_files['new']) as new:
        change = max(relative_difference(reference, new, key) for key in keys)
        assert change > 1e-6, f'{option} does not change the simulation (relative difference {change:.1e}).'
        for names in ['old', 'old_namelists']:
            with xr.open_dataset(netcdf_files[names]) as old:
                for key in keys:
                    difference = relative_difference(new, old, key)
                    assert difference < 1e-10, f'{option} in the {names} gives another {key} (relative difference {difference:.1e}).'
    print(f'  -->  {option} changes the simulation, and the old name and the old namelists give the same simulation.')
    return

#-------------------------------------------------------------------------------
#                  Combinations that must stop stella at the start             #
#-------------------------------------------------------------------------------
@pytest.mark.parametrize('case', stops.keys())
def test_whether_stella_stops_on_wrong_landau_options(case, tmp_path, stella_version):
    if stella_version!='master': pytest.skip('Older stella versions do not check these options.')

    input_filename, replacements, nproc, message = stops[case]
    write_input_file(input_filename, replacements, tmp_path)
    os.chdir(tmp_path)
    nproc = nproc if nproc else read_nproc()
    result = subprocess.run(['mpirun', '--oversubscribe', '-np', f'{nproc}', get_stella_path(stella_version),
        input_filename], capture_output=True, text=True)
    output = result.stdout + result.stderr
    assert result.returncode != 0, f'stella did not stop ({case}).'
    assert message in output, f'stella did not stop with the message "{message}" ({case}):\n{output[-2000:]}'
    print(f'  -->  stella stops ({case}).')
    return
