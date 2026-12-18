################################################################################
#                Check the damping at the ends of the chains                   #
################################################################################
# The damping at the ends of the chains of the extended z-grid (end_damping,
# dissipation_end_damping.f90) is checked against its definition, without
# expected output files:
#   - with every gyrokinetic term off, phi at every (kx, ky, z) of a chain of a
#     mode with ky > 0 must decrease by 1/(1 + dt nu f(d/w)) per time step, with
#     d the distance (in grid points) to the nearest end of the chain, w the width
#     of the damped region and f(x) = 1 - 2 x^2/(1 + x^4) for d < w (f = 0 inside),
#     while the zonal modes stay unchanged;
#   - with the adaptive rate, the sensor R(ky) that stella writes must equal the
#     ratio of the mean |phi|^2 at the ends (d < w) to the mean |phi|^2 just inside
#     them (w <= d < 2w), computed here from phi.
# The position of a point along its chain is found from the ballooning angle
# theta - theta0, with theta0 = kx/(shat ky), which is continuous along a chain.
################################################################################

# Python modules
import pathlib
import numpy as np
import xarray as xr

# Package to run stella
module_path = str(pathlib.Path(__file__).parent.parent.parent / 'run_local_stella_simulation.py')
with open(module_path, 'r') as file: exec(file.read())

#-------------------------------------------------------------------------------
#                           Get the stella version                             #
#-------------------------------------------------------------------------------
import pytest
@pytest.fixture(scope="session")
def stella_version(pytestconfig):
    return pytestconfig.getoption("stella_version")

#-------------------------------------------------------------------------------
#        Distance of every (z, kx) point to the nearest end of its chain       #
#-------------------------------------------------------------------------------
def chain_positions(z, kx, ky, shat, widthfrac=0.125):
    ''' Return d(z, kx), w(z, kx) and the chain index of every point for the mode ky > 0. '''
    th0 = kx / (shat * ky); dlink = 2 * np.pi * shat * ky
    chain_class = np.round((kx / dlink) % 1.0 * 1e6) % 1000000
    d = np.zeros((len(z), len(kx)), dtype=int); w = np.zeros_like(d); chain = np.zeros_like(d)
    for ic, c in enumerate(np.unique(chain_class)):
        ikx = np.where(chain_class == c)[0]
        ext = np.unique(np.round([z[iz] - th0[i] for i in ikx for iz in range(len(z))], 6))
        n = len(ext)
        for i in ikx:
            for iz in range(len(z)):
                k = np.searchsorted(ext, round(z[iz] - th0[i], 6))
                d[iz, i] = min(k, n - 1 - k); w[iz, i] = max(1, int(widthfrac * n)); chain[iz, i] = ic
    return d, w, chain

#-------------------------------------------------------------------------------
#               Fixed damping rate: decay of phi at every point                #
#-------------------------------------------------------------------------------
def test_whether_end_damping_decays_the_ends_of_the_chains(tmp_path, stella_version):

    # Run a local stella simulation
    input_filename = 'end_damping_fixed.in'
    run_local_stella_simulation(input_filename, tmp_path, stella_version)

    # Read phi(t, tube, z, kx, ky)
    with xr.open_dataset(tmp_path / input_filename.replace('.in', '.out.nc')) as data:
        t = data['t'].values; z = data['zed'].values; kx = data['kx'].values; ky = data['ky'].values
        phi = data['phi_vs_t'].values; phi = phi[..., 0] + 1j * phi[..., 1]
    dt = t[-1] - t[-2]; nu = 1.0; shat = 0.2
    # Points where phi is (numerically) zero have no meaningful ratio
    previous = np.abs(phi[-2, 0])
    ratio = np.abs(phi[-1, 0]) / np.where(previous > 1e-20 * previous.max(), previous, np.nan)

    # Compare with 1/(1 + dt nu f) at every point of the modes with ky > 0
    max_error = 0
    for iky in range(1, len(ky)):
        d, w, chain = chain_positions(z, kx, ky[iky], shat)
        x = d / w; f = np.where(d < w, 1 - 2 * x**2 / (1 + x**4), 0.)
        error = np.abs(ratio[:, :, iky] - 1 / (1 + dt * nu * f))
        max_error = max(max_error, np.nanmax(error))
    assert max_error < 1e-10, f'The damping at the ends of the chains differs from 1/(1 + dt nu f) by {max_error}.'
    assert np.nanmax(np.abs(ratio[:, :, 0] - 1)) < 1e-12, 'The zonal modes are damped by end_damping.'

    print(f'\n  -->  The ends of the chains are damped by exactly 1/(1 + dt nu f) per time step, the zonal modes are not.')
    return

#-------------------------------------------------------------------------------
#                    Adaptive damping rate: the sensor R(ky)                   #
#-------------------------------------------------------------------------------
def test_whether_end_damping_sensor_is_correct(tmp_path, stella_version):

    # Run a local stella simulation
    input_filename = 'end_damping_adaptive.in'
    run_local_stella_simulation(input_filename, tmp_path, stella_version)

    # Read phi(t, tube, z, kx, ky) and the sensor written by stella (time, rates, sensor)
    with xr.open_dataset(tmp_path / input_filename.replace('.in', '.out.nc')) as data:
        t = data['t'].values; z = data['zed'].values; kx = data['kx'].values; ky = data['ky'].values
        phi = data['phi_vs_t'].values; phi2 = np.abs(phi[-1, 0, ..., 0] + 1j * phi[-1, 0, ..., 1])**2
    lines = np.loadtxt(tmp_path / input_filename.replace('.in', '.end_damping'))
    row = lines[np.argmin(np.abs(lines[:, 0] - t[-1]))]; naky = len(ky)
    assert abs(row[0] - t[-1]) < 1e-4, 'The sensor was not written at the last time of the netCDF file.'
    sensor = row[1 + naky:1 + 2 * naky]

    # Compute the sensor from phi
    max_error = 0
    for iky in range(1, naky):
        d, w, chain = chain_positions(z, kx, ky[iky], 0.2)
        # Every point of a chain once: the shared end points of the 2pi segments have the same (d, chain)
        points = {}
        for iz in range(len(z)):
            for ikx in range(len(kx)): points[(chain[iz, ikx], d[iz, ikx], round(z[iz] - kx[ikx] / (0.2 * ky[iky]), 6))] = (phi2[iz, ikx, iky], d[iz, ikx], w[iz, ikx])
        values = np.array(list(points.values()))
        end = values[values[:, 1] < values[:, 2], 0]; inner = values[(values[:, 1] >= values[:, 2]) & (values[:, 1] < 2 * values[:, 2]), 0]
        expected = end.mean() / inner.mean()
        max_error = max(max_error, abs(sensor[iky] / expected - 1))
    assert max_error < 1e-3, f'The sensor of the adaptive end damping differs from the one computed from phi by {max_error}.'

    print(f'\n  -->  The sensor of the adaptive end damping agrees with |phi|^2 at the ends of the chains (relative difference {max_error:.1e}).')
    return
