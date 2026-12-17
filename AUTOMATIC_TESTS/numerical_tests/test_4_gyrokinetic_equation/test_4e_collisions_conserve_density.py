################################################################################
#          Check that the Landau collision operator conserves density          #
################################################################################
# With only collisions switched on, the collision operator must conserve the
# density of every species, and it must not drive the potential. This is tested
# for ions and electrons with the real mass ratio at a large collision frequency,
# where the energy-exchange terms of the field-particle part of electrons
# colliding with ions used to create electron density, because part of these
# terms lies inside the first cells of the electron velocity grid. The potential
# then grew by a factor 6.5 by t = 0.5 with collisions only (Nov 2026).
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
input_filename = 'collisions_fokker_planck_conservation.in'

#-------------------------------------------------------------------------------
#                           Get the stella version                             #
#-------------------------------------------------------------------------------
@pytest.fixture(scope="session")
def stella_version(pytestconfig):
    return pytestconfig.getoption("stella_version")

#-------------------------------------------------------------------------------
#      Check that collisions conserve density and do not drive the potential   #
#-------------------------------------------------------------------------------
# The Dougherty operator on the same input (with conservative_wgts_vpa, which it needs with kinetic electrons), without
# and with the electron-ion collisions; before Dec 2026 it changed the electron density by about 7e-6 per step, which
# made |phi|^2 grow by a factor 3e4 by t = 0.5 (4e8 with the electron-ion collisions)
landau = "&collisions_landau\n  field_part_model = 'hirshman-sigmar'\n  include_flr_terms = .false.\n/"
dougherty = [("collision_model = 'landau'", "collision_model = 'dougherty'"), (landau, ''),
    ('&velocity_grids\n', '&velocity_grids\n  conservative_wgts_vpa = .true.\n')]
models = {'landau': [], 'dougherty': dougherty,
    'dougherty_with_electron_ion_collisions': [dougherty[0], (landau, '&collisions_dougherty\n  include_electron_ion_collisions = .true.\n/'), dougherty[2]]}

@pytest.mark.parametrize('model', models.keys())
def test_whether_fokker_planck_collisions_conserve_density(model, tmp_path, stella_version):
    if model != 'landau' and stella_version!='master': pytest.skip('Older stella versions do not conserve the density with the Dougherty operator.')

    # Run stella inside of <tmp_path> based on <input_filename>, with the collision model of <model>
    text = open(get_stella_expected_run_directory() / input_filename).read()
    for old, new in models[model]:
        assert old in text, f'"{old}" is not in {input_filename}.'
        text = text.replace(old, new, 1)
    with open(tmp_path / input_filename, 'w') as file: file.write(text)
    os.chdir(tmp_path)
    run_stella(get_stella_path(stella_version), input_filename)
    local_netcdf_file = tmp_path / input_filename.replace('.in','.out.nc')

    with xr.open_dataset(local_netcdf_file) as local_netcdf:

        # Density of every species on the (t, species, tube, z, kx, ky) grid
        density = local_netcdf['density'].data
        density = density[..., 0] + 1j * density[..., 1]
        for ispec in range(density.shape[1]):
            change = np.max(np.abs(density[:, ispec] - density[0, ispec])) / np.max(np.abs(density[0, ispec]))
            assert change < 1e-6, f'Collisions change the density of species {ispec+1} by {change:.2e} (relative, {model}).'

        # Collisions alone must not make the potential grow
        phi2 = local_netcdf['phi2'].data
        growth = np.max(phi2) / phi2[0]
        assert growth < 1.01, f'Collisions alone make |phi|^2 grow by a factor {growth:.3f} ({model}).'

    print(f'  -->  The collisions conserve density and do not drive the potential ({model}).')
    return
