################################################################################
#  Check that the flow shear acts when no other term is treated implicitly    #
################################################################################
# The remap of the perpendicular flow shear is applied in the implicit part of the
# time step. Before December 2026 that part was skipped when the mirror term and the
# parallel streaming were both explicit (or switched off), unless implicit collisions
# or the hyper-dissipation were included, so the flow shear was never applied in such
# runs (found by Kira in stellaGK/stella#256). stella now advances the implicit step
# whenever it contains a term (include_implicit_step in parameters_numerical.f90).
# Here every term is switched off except the flow shear, and a Fourier blob centred
# at kx = 0 is followed in time. The Hammett remap moves each non-zonal ky by one kx
# cell every shift time, dkx/(ky*g_exb) = 0.1 for the smallest ky, so we check that:
#     - the zonal mode does not change;
#     - the peak of |phi|^2(kx) of the smallest ky has moved by round(t/0.1) = 3 kx
#       cells at t = 0.3, whereas it stayed at kx = 0 when the remap was skipped.
# The relevant parameters are:
#       &gyrokinetic_terms
#         include_parallel_streaming = .false.
#         include_mirror = .false.
#         include_xdrift = .false.
#         include_ydrift = .false.
#         include_drive = .false.
#         include_nonlinear = .false.
#       /
#       &flow_shear
#         prp_shear_enabled = .true.
#         hammett_flow_shear = .true.
#         g_exb = 10.0
#       /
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

# Input file with the perpendicular flow shear as the only term
input_file = 'flow_shear_only.in'

#-------------------------------------------------------------------------------
#                           Get the stella version                             #
#-------------------------------------------------------------------------------
@pytest.fixture(scope="session")
def stella_version(pytestconfig):
    return pytestconfig.getoption("stella_version")

#-------------------------------------------------------------------------------
#          Check that the flow shear moves the modes in kx over time           #
#-------------------------------------------------------------------------------
def test_whether_flow_shear_acts_without_implicit_terms(tmp_path, stella_version):
    if stella_version!='master': pytest.skip('This check has not been implemented for older stella versions.')

    # Run stella inside of <tmp_path>
    run_local_stella_simulation(input_file, tmp_path, stella_version)

    # Read |phi|^2(t, kx, ky), summed over z, with kx in increasing order
    with xr.open_dataset(tmp_path / input_file.replace('.in', '.out.nc')) as netcdf:
        phi = netcdf['phi_vs_t'].values
        kx, time = netcdf['kx'].values, netcdf['t'].values
    phi2 = (np.abs(phi[..., 0] + 1j * phi[..., 1])**2).sum(axis=(1, 2))[:, np.argsort(kx), :]

    # The zonal mode is not moved by the flow shear
    assert np.allclose(phi2[-1, :, 0], phi2[0, :, 0], rtol=1e-10, atol=0), 'The flow shear changed the zonal mode.'

    # The smallest ky moves by one kx cell every shift time, 0.1
    moved = int(np.argmax(phi2[-1, :, 1])) - int(np.argmax(phi2[0, :, 1]))
    expected = int(np.floor(time[-1] / 0.1 + 0.5))
    assert abs(moved) == expected, f'The peak of |phi|^2(kx) moved by {moved} kx cells by t = {time[-1]:.2f}, ' + \
        f'instead of {expected}: the flow shear is not applied when no other term is implicit.'

    print(f'  -->  Without implicit terms, the flow shear moves the smallest ky by {abs(moved)} kx cells by t = {time[-1]:.2f}.')
    return
