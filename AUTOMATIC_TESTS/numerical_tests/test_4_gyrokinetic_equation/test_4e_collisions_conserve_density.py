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
# The same input with the finite-Larmor-radius terms (classical diffusion and the
# J_m terms of the field-particle part) at k_y rho = 0.3 checks that collisions
# alone hardly change the potential: momentum conservation between the species
# makes the classical particle flux ambipolar to leading order in (k_perp rho)^2.
# Until Dec 2026 the J_m with odd m of the electrons had the sign of the ions, so
# that the perpendicular momentum exchanged between electrons and ions had the
# wrong sign, and |phi|^2 decreased by 6.5% by t = 2 (0.5% with the fix).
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
def test_whether_fokker_planck_collisions_conserve_density(tmp_path, stella_version):

    # Run stella inside of <tmp_path> based on <input_filename>
    run_local_stella_simulation(input_filename, tmp_path, stella_version)
    local_netcdf_file = tmp_path / input_filename.replace('.in','.out.nc')

    with xr.open_dataset(local_netcdf_file) as local_netcdf:

        # Density of every species on the (t, species, tube, z, kx, ky) grid
        density = local_netcdf['density'].data
        density = density[..., 0] + 1j * density[..., 1]
        for ispec in range(density.shape[1]):
            change = np.max(np.abs(density[:, ispec] - density[0, ispec])) / np.max(np.abs(density[0, ispec]))
            assert change < 1e-6, f'Collisions change the density of species {ispec+1} by {change:.2e} (relative).'

        # Collisions alone must not make the potential grow
        phi2 = local_netcdf['phi2'].data
        growth = np.max(phi2) / phi2[0]
        assert growth < 1.01, f'Collisions alone make |phi|^2 grow by a factor {growth:.3f}.'

    print(f'  -->  The Landau collisions conserve density and do not drive the potential.')
    return

#-------------------------------------------------------------------------------
#    Check that collisions with finite-Larmor-radius terms keep the potential  #
#-------------------------------------------------------------------------------
def test_whether_fokker_planck_collisions_with_flr_terms_keep_the_potential(tmp_path, stella_version):
    if stella_version!='master': pytest.skip('This check has not been implemented for older stella versions.')

    # The input of the test above with the finite-Larmor-radius terms, k_y rho = 0.3 and t = 2
    text = (get_stella_expected_run_directory() / input_filename).read_text()
    for old, new in [('include_flr_terms = .false.', 'include_flr_terms = .true.'), ('aky_min = 0.01', 'aky_min = 0.3'),
                     ('aky_max = 0.01', 'aky_max = 0.3'), ('nstep = 50', 'nstep = 200')]:
        assert old in text, f'{old} is not in {input_filename}.'
        text = text.replace(old, new)
    (tmp_path / input_filename).write_text(text)
    os.chdir(tmp_path)
    run_stella(get_stella_path(stella_version), input_filename)

    # |phi|^2 changes by 0.5%, and by 6.5% with the wrong sign of the odd J_m of the electrons
    with xr.open_dataset(tmp_path / input_filename.replace('.in','.out.nc')) as local_netcdf:
        phi2 = local_netcdf['phi2'].data
    change = np.max(np.abs(phi2 / phi2[0] - 1))
    assert change < 0.02, f'Collisions with finite-Larmor-radius terms alone change |phi|^2 by {100*change:.1f}%.'

    print(f'  -->  With finite-Larmor-radius terms, collisions alone change |phi|^2 by only {100*change:.2f}%.')
    return
