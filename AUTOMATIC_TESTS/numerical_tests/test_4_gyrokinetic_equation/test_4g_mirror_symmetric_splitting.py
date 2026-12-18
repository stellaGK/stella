################################################################################
#     Check the zonal-flow response with kinetic electrons at a large time step     #
################################################################################
# A zonal mode (ky = 0, kx rho = 0.335) of the CBC with kinetic electrons is
# started from a potential that is uniform along the field line, and decays
# through the GAM to a residual. With delt = 0.05 on 16 points per poloidal turn,
# the electron parallel Courant number v_th,e dt/(q R0 dtheta) is about 5. With
# the mirror term advanced over the full time step before the implicit streaming
# (mirror_symmetric_splitting = .false., the default), this splitting makes the
# zonal potential grow: its mean over t = 50-75 is 0.1286, against 0.1206 for
# the converged time step. Advancing the mirror term in two half steps around the
# streaming (mirror_symmetric_splitting = .true.) gives 0.1198 at delt = 0.05.
#
# The reference 0.1206 was obtained with these inputs at delt = delt_max = 0.0125
# and mirror_symmetric_splitting = .true. (0.1219 with the option off), on 4
# processors (H. Thienpondt, November 2026).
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

# Mean of <phi>/<phi>(0) over t = 50-75 at the converged time step
converged_residual = 0.1206

#-------------------------------------------------------------------------------
#                           Get the stella version                             #
#-------------------------------------------------------------------------------
@pytest.fixture(scope="session")
def stella_version(pytestconfig):
    return pytestconfig.getoption("stella_version")

#-------------------------------------------------------------------------------
#                 Mean zonal potential over t = 50-75                          #
#-------------------------------------------------------------------------------
def mean_zonal_potential(tmp_path, input_filename):
    ''' <phi>/<phi>(0) averaged along the field line (with the Jacobian) and over t = 50-75. '''
    local_netcdf_file = tmp_path / input_filename.replace('.in','.out.nc')
    with xr.open_dataset(local_netcdf_file) as local_netcdf:
        time = local_netcdf['t'].data
        jacobian = local_netcdf['jacob'].data[:, 0]
        phi = local_netcdf['phi_vs_t'].data[:, 0, :, 0, 0, :]
        phi = phi[..., 0] + 1j * phi[..., 1]
        phi_average = np.sum(phi * jacobian, axis=1) / np.sum(jacobian)
        phi_average = (phi_average / phi_average[0]).real
        return np.mean(phi_average[(time >= 50) & (time < 75)])

#-------------------------------------------------------------------------------
#           Symmetric splitting: the converged residual at delt = 0.05         #
#-------------------------------------------------------------------------------
def test_whether_symmetric_mirror_splitting_gives_the_converged_zonal_flow(tmp_path, stella_version):

    input_filename = 'zonal_flow_mirror_splitting_on.in'
    run_local_stella_simulation(input_filename, tmp_path, stella_version)
    residual = mean_zonal_potential(tmp_path, input_filename)
    assert abs(residual - converged_residual) < 0.003, \
        f'With mirror_symmetric_splitting the zonal potential is {residual:.4f} at delt = 0.05, instead of {converged_residual}.'
    print(f'  -->  With mirror_symmetric_splitting the zonal potential is converged at delt = 0.05 ({residual:.4f}).')
    return

#-------------------------------------------------------------------------------
#        Old splitting: the zonal potential is too large at delt = 0.05        #
#-------------------------------------------------------------------------------
def test_whether_fixed_order_mirror_splitting_overestimates_the_zonal_flow(tmp_path, stella_version):

    input_filename = 'zonal_flow_mirror_splitting_off.in'
    run_local_stella_simulation(input_filename, tmp_path, stella_version)
    residual = mean_zonal_potential(tmp_path, input_filename)
    assert residual - converged_residual > 0.005, \
        f'Without mirror_symmetric_splitting the zonal potential is {residual:.4f} at delt = 0.05; it used to be 0.1286. ' + \
        'If the default splitting was changed on purpose, update or remove this test.'
    print(f'  -->  Without mirror_symmetric_splitting the zonal potential is too large at delt = 0.05 ({residual:.4f}).')
    return
