################################################################################
#              The Landau operator with several ion species                    #
################################################################################
# Plasmas with main ions, an impurity and electrons, or with deuterium, tritium
# and electrons, have collisions between every pair of species. Test, with tests
# that have an exact answer, that:
#   - the order of the species in the input file does not change the simulation;
#   - splitting the ions into two identical species, each with half the density,
#     gives the same simulation as one species (D-T with T a copy of D);
#   - collisions alone conserve the density of every species and do not drive
#     the potential, with three species (as test 4e with two);
#   - exact_conservation conserves the momentum and energy summed over three
#     species to round-off (as test 4g with two).
# The first two use the collision test input with the gyrokinetic terms
# switched on, so that the potential evolves and depends on every species.
################################################################################

# Python modules
import pytest
import re
import pathlib
import numpy as np
import xarray as xr

# Package to run stella
module_path = str(pathlib.Path(__file__).parent.parent.parent / 'run_local_stella_simulation.py')
with open(module_path, 'r') as file: exec(file.read())

# Input files: collisions only (test 4e) and exact_conservation (test 4g), both with ions and electrons
input_collisions = 'collisions_fokker_planck_conservation.in'
input_exact = 'collisions_landau_exact_conservation.in'

# Species, in the units of the reference species (the main ions, mass 1)
def species(type, z, mass, dens):
    return dict(type=type, z=z, mass=mass, dens=dens, temp=1.0, fprim=1.0, tprim=3.0)
ions = species('ion', 1.0, 1.0, 1.0)
electrons = species('electron', -1.0, 0.0005446, 1.0)
carbon = species('ion', 6.0, 12.0, 0.01)

# The gyrokinetic terms of <input_collisions>, which are switched off there
terms = ['include_parallel_streaming', 'include_mirror', 'include_xdrift', 'include_ydrift', 'include_drive']

#-------------------------------------------------------------------------------
#                           Get the stella version                             #
#-------------------------------------------------------------------------------
@pytest.fixture(scope="session")
def stella_version(pytestconfig):
    return pytestconfig.getoption("stella_version")

#-------------------------------------------------------------------------------
def run(input_filename, species_list, folder, stella_version, gyrokinetic_terms=False):
    '''Run <input_filename> with the species of <species_list> instead of its own, and with the gyrokinetic terms
    switched on if <gyrokinetic_terms>; return the path of the NetCDF output.'''
    text = open(get_stella_expected_run_directory() / input_filename).read()
    blocks = [f'&species_options\n  nspec = {len(species_list)}\n/\n'] + [f'&species_parameters_{i}\n'
        + ''.join(f"  {key} = '{value}'\n" if key == 'type' else f'  {key} = {value!r}\n' for key, value in s.items())
        + '/\n' for i, s in enumerate(species_list, start=1)]
    first = text.index('&species_options')
    text = re.sub(r'&species_(options|parameters_\d+)\n.*?\n/\n', '', text, flags=re.S)
    text = text[:first] + ''.join(blocks) + text[first:]
    if gyrokinetic_terms:
        for term in terms:
            assert f'{term} = .false.' in text, f'{term} is not switched off in {input_filename}.'
            text = text.replace(f'{term} = .false.', f'{term} = .true.')
    folder.mkdir()
    with open(folder / input_filename, 'w') as file: file.write(text)
    os.chdir(folder)
    run_stella(get_stella_path(stella_version), input_filename)
    return folder / input_filename.replace('.in', '.out.nc')

def potential(netcdf_file):
    with xr.open_dataset(netcdf_file) as data: return data['phi_vs_t'].values

def relative_difference(a, b):
    return np.max(np.abs(a - b)) / np.max(np.abs(a))

#-------------------------------------------------------------------------------
#                  The order of the species does not matter                    #
#-------------------------------------------------------------------------------
def test_whether_the_order_of_the_species_does_not_matter(tmp_path, stella_version):
    if stella_version!='master': pytest.skip('Older stella versions do not check quasineutrality and Z_eff.')
    main_ions = dict(ions, dens=0.94)
    orders = {'ions_electrons_carbon': [main_ions, electrons, carbon], 'carbon_ions_electrons': [carbon, main_ions, electrons],
        'electrons_carbon_ions': [electrons, carbon, main_ions]}
    phi = {name: potential(run(input_collisions, order, tmp_path / name, stella_version, gyrokinetic_terms=True))
        for name, order in orders.items()}
    # The order of the species changes the order of the sums over the species, which gives round-off differences of
    # about 1e-10 (Dec 2026), hence the tolerance
    for name in list(orders)[1:]:
        difference = relative_difference(phi['ions_electrons_carbon'], phi[name])
        assert difference < 1e-8, f'The order {name} gives another potential (relative difference {difference:.1e}).'
    print('  -->  Every order of ions, electrons and carbon gives the same simulation.')
    return

#-------------------------------------------------------------------------------
#        Two identical ion species are the same as one (D-T with T = D)        #
#-------------------------------------------------------------------------------
def test_whether_two_identical_ion_species_are_the_same_as_one(tmp_path, stella_version):
    if stella_version!='master': pytest.skip('Older stella versions do not check quasineutrality and Z_eff.')
    half = dict(ions, dens=0.5)
    phi_one = potential(run(input_collisions, [ions, electrons], tmp_path / 'one', stella_version, gyrokinetic_terms=True))
    phi_two = potential(run(input_collisions, [half, electrons, half], tmp_path / 'two', stella_version, gyrokinetic_terms=True))
    # Splitting a species changes the order of the sums over the species, which gives round-off differences of about
    # 2e-10 (Dec 2026), hence the tolerance
    difference = relative_difference(phi_one, phi_two)
    assert difference < 1e-8, f'Two identical ion species differ from one (relative difference {difference:.1e}).'
    print('  -->  Two identical ion species with half the density give the same simulation as one.')
    return

#-------------------------------------------------------------------------------
#      Collisions alone conserve the density of every species (test 4e)        #
#-------------------------------------------------------------------------------
plasmas = {
    'ions_carbon_electrons': [dict(ions, dens=0.94), carbon, electrons],
    'deuterium_tritium_electrons': [dict(ions, dens=0.5), dict(ions, dens=0.5, mass=1.5), electrons],
}

@pytest.mark.parametrize('plasma', plasmas.keys())
def test_whether_collisions_conserve_density_with_several_species(plasma, tmp_path, stella_version):
    if stella_version!='master': pytest.skip('Older stella versions do not check quasineutrality and Z_eff.')
    netcdf_file = run(input_collisions, plasmas[plasma], tmp_path / plasma, stella_version)
    with xr.open_dataset(netcdf_file) as data:
        density = data['density'].values[..., 0] + 1j * data['density'].values[..., 1]
        for ispec in range(density.shape[1]):
            change = np.max(np.abs(density[:, ispec] - density[0, ispec])) / np.max(np.abs(density[0, ispec]))
            assert change < 1e-6, f'Collisions change the density of species {ispec+1} by {change:.2e} ({plasma}).'
        phi2 = data['phi2'].values
        growth = np.max(phi2) / phi2[0]
        assert growth < 1.01, f'Collisions alone make |phi|^2 grow by a factor {growth:.3f} ({plasma}).'
    print(f'  -->  The collisions conserve the density of every species ({plasma}).')
    return

#-------------------------------------------------------------------------------
#    exact_conservation conserves momentum and energy of three species (4g)    #
#-------------------------------------------------------------------------------
@pytest.mark.parametrize('plasma', plasmas.keys())
def test_whether_exact_conservation_conserves_momentum_and_energy_of_three_species(plasma, tmp_path, stella_version):
    if stella_version!='master': pytest.skip('Older stella versions do not have exact_conservation of momentum and energy.')
    netcdf_file = run(input_exact, plasmas[plasma], tmp_path / plasma, stella_version)
    with xr.open_dataset(netcdf_file) as data:
        complex_moment = lambda name: data[name].values[..., 0] + 1j * data[name].values[..., 1]
        dens, upar, temp = complex_moment('density'), complex_moment('upar'), complex_moment('temperature')
        shape = (1, -1, 1, 1, 1, 1)
        momentum_s = data['mass'].values.reshape(shape) * data['dens'].values.reshape(shape) * upar
        energy_s = 1.5 * (temp + data['temp'].values.reshape(shape) * dens)
        momentum, energy = momentum_s.sum(axis=1), energy_s.sum(axis=1)
        change_momentum = np.max(np.abs(momentum - momentum[0])) / np.max(np.abs(momentum_s))
        change_energy = np.max(np.abs(energy - energy[0])) / np.max(np.abs(energy_s))
        exchange = np.max(np.abs(momentum_s[:, 0] - momentum_s[0, 0])) / np.max(np.abs(momentum_s))
    print(f'  Changes ({plasma}): momentum {change_momentum:.1e}, energy {change_energy:.1e}; exchanged {exchange:.1e}')
    assert exchange > 1e-4, f'The collisions hardly exchange momentum ({exchange:.1e}): the test is empty ({plasma}).'
    assert change_momentum < 1e-11, f'exact_conservation changes the momentum by {change_momentum:.2e} ({plasma}).'
    assert change_energy < 1e-11, f'exact_conservation changes the energy by {change_energy:.2e} ({plasma}).'
    print(f'  -->  exact_conservation conserves the momentum and energy of the three species ({plasma}).')
    return
