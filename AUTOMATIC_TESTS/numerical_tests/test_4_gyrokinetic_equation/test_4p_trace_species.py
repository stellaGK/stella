################################################################################
#              A trace species must hardly change the simulation               #
################################################################################
# Adding a trace impurity (carbon, Z = 6, n_Z = 1e-8, with the main-ion density lowered to 1 - Z n_Z for
# quasineutrality) to ions and electrons must change the potential by about n_Z Z^2 ~ 4e-7, with and without
# collisions. The input is that of test 4e with all the linear gyrokinetic terms switched on, one mode with a small
# k_perp (aky = 0.01) and the default (maxwellian) initial condition. Before Dec 2026, the initial condition divided
# g_s by |Z_s|, so that the species started with different relative density perturbations and a net charge of
# -5 n_Z; quasineutrality turned it into a potential larger by 1/(k_perp rho_i)^2, and the trace impurity changed
# |phi|^2 by 0.4% at t = 0 and phi_vs_t by a relative 5e-4.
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

# Input file: ions and electrons, Landau operator (test 4e), here with the gyrokinetic terms switched on
input_filename = 'collisions_fokker_planck_conservation.in'
gyrokinetic_terms = [(f'{term} = .false.', f'{term} = .true.') for term in
    ['include_parallel_streaming', 'include_mirror', 'include_xdrift', 'include_ydrift', 'include_drive']]
trace_species = [('nspec = 2', 'nspec = 3'),
    ("  dens = 1.0\n  fprim = 1.0\n  mass = 1.0\n", "  dens = 0.99999994\n  fprim = 1.0\n  mass = 1.0\n"),
    ("  type = 'electron'\n  z = -1.0\n/", "  type = 'electron'\n  z = -1.0\n/\n&species_parameters_3\n  dens = 1e-8\n"
     "  fprim = 1.0\n  mass = 12.0\n  temp = 1.0\n  tprim = 3.0\n  type = 'ion'\n  z = 6.0\n/")]
without_collisions = [('include_collisions = .true.', 'include_collisions = .false.')]

#-------------------------------------------------------------------------------
#                           Get the stella version                             #
#-------------------------------------------------------------------------------
@pytest.fixture(scope="session")
def stella_version(pytestconfig):
    return pytestconfig.getoption("stella_version")

#-------------------------------------------------------------------------------
def run_stella(replacements, folder, stella_version):
    '''Run <input_filename> in <folder>, with the replacements (old, new) in the text, and return the output file.'''
    text = open(get_stella_expected_run_directory() / input_filename).read()
    for old, new in replacements:
        assert old in text, f'"{old}" is not in {input_filename}.'
        text = text.replace(old, new)
    folder.mkdir()
    with open(folder / input_filename, 'w') as file: file.write(text)
    os.chdir(folder)
    result = subprocess.run(['mpirun', '--oversubscribe', '-np', f'{read_nproc()}', get_stella_path(stella_version),
        input_filename], capture_output=True, text=True)
    assert result.returncode == 0, f'stella stopped:\n{(result.stdout + result.stderr)[-2000:]}'
    return folder / input_filename.replace('.in', '.out.nc')

#-------------------------------------------------------------------------------
#               A trace impurity hardly changes the potential                  #
#-------------------------------------------------------------------------------
@pytest.mark.parametrize('collisions', [False, True])
def test_whether_a_trace_species_hardly_changes_phi(collisions, tmp_path, stella_version):
    if stella_version!='master': pytest.skip('Older stella versions start with a net charge for species with |Z| > 1.')
    replacements = gyrokinetic_terms + ([] if collisions else without_collisions)
    netcdf_without = run_stella(replacements, tmp_path / 'without_trace', stella_version)
    netcdf_with = run_stella(replacements + trace_species, tmp_path / 'with_trace', stella_version)
    with xr.open_dataset(netcdf_without) as a, xr.open_dataset(netcdf_with) as b:
        phi_a, phi_b = a['phi_vs_t'].values, b['phi_vs_t'].values
        phi2_a, phi2_b = a['phi2'].values[0], b['phi2'].values[0]
    difference = np.max(np.abs(phi_a - phi_b)) / np.max(np.abs(phi_a))
    difference_t0 = abs(phi2_b / phi2_a - 1)
    assert difference_t0 < 1e-5, f'A trace impurity changes |phi|^2 at t = 0 by a relative {difference_t0:.1e}.'
    assert difference < 1e-5, f'A trace impurity changes phi_vs_t by a relative {difference:.1e} (collisions = {collisions}).'
    print(f'  -->  A trace impurity changes phi_vs_t by a relative {difference:.1e} (collisions = {collisions}).')
    return
