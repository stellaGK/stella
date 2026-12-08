################################################################################
#             Free-energy closure regression test                               #
################################################################################
# Exercises the free-energy closure under several electron models and
# configurations, and checks the closure arithmetic and the NetCDF outputs.
#
# The closure writes an 18-column '.energy' ascii file:
#   time, particle_energy, field_energy, total_energy, dedt_particle,
#   dedt_field, dedt_total, dedt_projected, drive, heat_sources, collisions,
#   diss_vpa, diss_zed, diss_perp, drifts, streaming, mirror, nonlinearity
# where particle_energy = P_g = project(g,g), field_energy = E_chi,
# total_energy = W_total = P_g + E_chi, and the term columns are full-rate
# h-kernel projections (h,L_i g)_K. dedt_projected is their sum (a projection
# identity at t_n); dedt_total = dW_total/dt is the exact two-level change.
# They agree only to O(dt) on a fully explicit deck, and are reported separately.
#
# Cases (each run once, results cached):
#   kinetic         : linear, kinetic electrons (2 species)
#   adiabatic_nombt : linear, adiabatic electrons (periodic / no MBR)
#   adiabatic_mbt   : linear, adiabatic electrons (field-line average / MBR)
#   nonlinear       : nonlinear, adiabatic electrons (small box, implicit streaming/mirror)
#   nonlinear_explicit : nonlinear, adiabatic electrons, fully explicit, hyper off
#   xy              : box grid + write_energy_xy (term maps, double NetCDF)
#   mode_single_prec       : same as xy with energy_precision = 'single'
#   per_species     : kinetic + write_energy_species on
#   default_off     : write_energy off (diagnostic must be fully gated)
#   adiabatic_mbt_zonal : MBR + zonal mode -> E_chi uses the MBR field-solve operator
#   nonlinear_dtchange / _off : ExB CFL forces a time-step change; on/off must agree
#   exact_zero      : drive/drifts/streaming/mirror/hyper off (columns = 0)
#   ascii_only      : write_energy on, kxkyz/vmu NetCDF off
#
# Checks per physics case: ascii produced (18 cols), particle/field energy split,
# dedt_total finite-difference consistency, NetCDF closure vars, per-mode identity,
# and kxkyz / vmu cross-representation consistency (both match the ASCII column).
# Extra checks: per-species files, default-off gating, exact-zero guards,
# ASCII-only path.
################################################################################

# Python modules
import pytest
import os, sys, re
import pathlib
import subprocess
import numpy as np
import xarray as xr
import tempfile

# Package to run stella
module_path = str(pathlib.Path(__file__).parent.parent.parent / 'run_local_stella_simulation.py')
with open(module_path, 'r') as file: exec(file.read())

# (case name, input file, nstep, nspec, has_kxkyz_vmu_nc)
CASES = [
    ('kinetic',         'energy_closure.in',          10, 2, True),
    ('adiabatic_nombt', 'energy_adiabatic_nombt.in',  10, 1, True),
    ('adiabatic_mbt',   'energy_adiabatic_mbt.in',    10, 1, True),
    ('adiabatic_mbt_zonal', 'energy_adiabatic_mbt_zonal.in', 10, 1, True),
    ('nonlinear',       'energy_nonlinear.in',         8, 1, True),
    ('nonlinear_explicit', 'energy_nonlinear_explicit.in', 12, 1, False),
    ('xy',              'energy_xy.in',               10, 2, True),
    ('mode_single_prec',       'energy_single.in',           10, 2, True),
    ('hyper',           'energy_hyper.in',            10, 2, True),
    ('hyper_salpha',    'energy_hyper_salpha.in',     10, 2, True),
]

# Special-configuration cases (single-file inputs)
SPECIAL_FILES = {
    'per_species': 'energy_per_species.in',
    'default_off': 'energy_default_off.in',
    'exact_zero':  'energy_exact_zero.in',
    'ascii_only':  'energy_ascii_only.in',
    'xy_only':     'energy_xy_only.in',
    'nonlinear_dtchange': 'energy_nonlinear_dtchange.in',
    'nonlinear_dtchange_off': 'energy_nonlinear_dtchange_off.in',
    'implicit': 'energy_implicit.in',
    'implicit_off': 'energy_implicit_off.in',
    'implicit_collisions': 'energy_implicit_collisions.in',
    'implicit_collisions_off': 'energy_implicit_collisions_off.in',
    'implicit_flipflop': 'energy_implicit_flipflop.in',
    'implicit_flipflop_off': 'energy_implicit_flipflop_off.in',
    'implicit_drifts': 'energy_implicit_drifts.in',
    'implicit_drifts_off': 'energy_implicit_drifts_off.in',
    'implicit_driveoff_resolved': 'energy_implicit_driveoff_resolved.in',
    'collisions_resolved': 'energy_implicit_collisions_resolved.in',
    'collisions_resolved_noconserve': 'energy_implicit_collisions_resolved_noconserve.in',
    'collisions_resolved_explicit': 'energy_implicit_collisions_resolved_explicit.in',
    'collisions_explicit': 'energy_collisions_explicit.in',
    'collisions_explicit_off': 'energy_collisions_explicit_off.in',
}

# (on key, on file, off key, off file) pairs for the no-perturbation check.
NO_PERT_PAIRS = [
    ('kinetic', 'energy_closure.in', 'default_off', 'energy_default_off.in'),
    ('collisions_explicit', 'energy_collisions_explicit.in', 'collisions_explicit_off', 'energy_collisions_explicit_off.in'),
]

# Terms present in the time advance but absent from the budget: write_energy
# must be disabled with a warning for each.
GATE_TERMS = [
    ('energy_parallel_nonlinearity_gate.in', 'parallel nonlinearity'),
    ('energy_parallel_shear_gate.in', 'parallel flow shear'),
    ('energy_perp_shear_gate.in', 'the perpendicular flow-shear remap'),
    ('energy_krook_gate.in', 'the Krook source'),
    ('energy_projection_gate.in', 'the projection source'),
]
# The multibox Krook gate (use_dirichlet_bc with nu_krook_mb > 0) has no deck
# here: a flux-tube run with use_dirichlet_bc aborts at the end of the run
# ('free(): invalid size' in close_input_file_with_defaults) also with
# write_energy off, so the 'run completes' check cannot be made.

# (on key, on file, off key, off file) pairs for the write_energy on/off check.
IMPLICIT_PAIRS = [
    ('implicit', 'energy_implicit.in', 'implicit_off', 'energy_implicit_off.in'),
    ('implicit_collisions', 'energy_implicit_collisions.in', 'implicit_collisions_off', 'energy_implicit_collisions_off.in'),
    ('implicit_flipflop', 'energy_implicit_flipflop.in', 'implicit_flipflop_off', 'energy_implicit_flipflop_off.in'),
    ('implicit_drifts', 'energy_implicit_drifts.in', 'implicit_drifts_off', 'energy_implicit_drifts_off.in'),
]

# Strict fully explicit decks for the endpoint-gap check (d1: dt, d2: dt/2).
STRICT_ENDPOINT_FILES = {
    'explicit_d1': 'energy_closure_explicit.in',
    'explicit_d2': 'energy_closure_explicit_half.in',
}

# Fully explicit nonlinear decks for the recorded endpoint-gap check. Both use
# nwrite = 1 so dedt_total spans one time step; compare the common times.
NONLINEAR_ENDPOINT_FILES = {
    'nonlinear_explicit': 'energy_nonlinear_explicit.in',
    'nonlinear_explicit_half': 'energy_nonlinear_explicit_half.in',
}

# Cache of completed runs, shared across all tests
_run_cache = {}

#-------------------------------------------------------------------------------
#                           Get the stella version                             #
#-------------------------------------------------------------------------------
@pytest.fixture(scope="session")
def stella_version(pytestconfig):
    return pytestconfig.getoption("stella_version")

#-------------------------------------------------------------------------------
#                           Run a case once (cached)
#-------------------------------------------------------------------------------
def run_case(input_file, key, stella_version):
    if key in _run_cache:
        return _run_cache[key]
    stem = input_file.replace('.in', '')
    tmp_dir = pathlib.Path(tempfile.mkdtemp(prefix=f'energy_{key}_'))
    # Run the (short) energy cases on a single rank for determinism; the small
    # velocity grids can produce NaN under large-rank decompositions.
    run_local_stella_simulation(input_file, tmp_dir, stella_version, nproc=1)
    res = {
        'dir': tmp_dir,
        'energy': tmp_dir / f'{stem}.energy',
        'nc': tmp_dir / f'{stem}.out.nc',
    }
    _run_cache[key] = res
    return res

#-------------------------------------------------------------------------------
#       Run a case once (cached) and keep the captured stdout/stderr
#-------------------------------------------------------------------------------
def run_case_capture(input_file, key, stella_version):
    """Like run_case, but captures stdout/stderr and the `.out` trace.

    Used by the MBR-zonal gate test, which must check the warning printed by
    init_diagnostics. The run must succeed; otherwise subprocess raises.
    """
    if key in _run_cache:
        return _run_cache[key]
    stem = input_file.replace('.in', '')
    tmp_dir = pathlib.Path(tempfile.mkdtemp(prefix=f'energy_{key}_'))
    copy_input_file(input_file, tmp_dir)
    proc = subprocess.run(
        ['mpirun', '--oversubscribe', '-np', '1', str(get_stella_path(stella_version)), input_file],
        cwd=tmp_dir, capture_output=True, text=True, check=True)
    print(proc.stdout)
    res = {
        'dir': tmp_dir,
        'energy': tmp_dir / f'{stem}.energy',
        'nc': tmp_dir / f'{stem}.out.nc',
        'out': tmp_dir / f'{stem}.out',
        'stdout': proc.stdout,
        'stderr': proc.stderr,
    }
    _run_cache[key] = res
    return res

#-------------------------------------------------------------------------------
#       Run a generated (temporary) input text once, with captured stdout
#-------------------------------------------------------------------------------
def run_generated_case(text, key, stella_version):
    """Run a deck generated in a temp folder; used for the record-only implicit
    generated variants and resolution claims."""
    if key in _run_cache:
        return _run_cache[key]
    tmp_dir = pathlib.Path(tempfile.mkdtemp(prefix=f'energy_{key}_'))
    input_file = 'generated.in'
    (tmp_dir / input_file).write_text(text)
    proc = subprocess.run(
        ['mpirun', '--oversubscribe', '-np', '1', str(get_stella_path(stella_version)), input_file],
        cwd=tmp_dir, capture_output=True, text=True, check=True)
    print(proc.stdout)
    res = {
        'dir': tmp_dir,
        'energy': tmp_dir / 'generated.energy',
        'nc': tmp_dir / 'generated.out.nc',
        'out': tmp_dir / 'generated.out',
        'stdout': proc.stdout,
        'stderr': proc.stderr,
    }
    _run_cache[key] = res
    return res

#-------------------------------------------------------------------------------
#   Base checks applied to each physics case (parametrized)
#-------------------------------------------------------------------------------
@pytest.fixture(scope="module", params=CASES, ids=[c[0] for c in CASES])
def result(request, stella_version):
    name, f, nstep, nspec, has_nc = request.param
    res = run_case(f, name, stella_version)
    res['nstep'] = nstep
    res['nspec'] = nspec
    res['has_nc'] = has_nc
    res['name'] = name
    return res

#-------------------------------------------------------------------------------
def test_energy_ascii_file_produced(result):
    """'.energy' exists, is finite, and has 18 columns (and nstep+1 rows)."""
    energy = result['energy']
    assert energy.exists(), f'.energy file {energy} not produced.'
    data = np.loadtxt(energy, dtype='float', comments='#')
    assert data.ndim == 2, f'expected 2D data, got shape {data.shape}'
    nrows, ncols = data.shape
    assert ncols == 18, f'expected 18 columns, got {ncols}'
    assert nrows >= 2, f'expected >= 2 rows, got {nrows}'
    assert np.all(np.isfinite(data)), 'non-finite values in .energy file'

#-------------------------------------------------------------------------------
def test_energy_split(result):
    """particle_energy (col 2) and field_energy (col 3) are finite and >= 0, and
    total_energy (col 4) = particle_energy + field_energy."""
    data = np.loadtxt(result['energy'], dtype='float', comments='#')
    particle = data[:, 1]
    field = data[:, 2]
    total = data[:, 3]
    assert np.all(np.isfinite(particle)) and np.all(np.isfinite(field)) and np.all(np.isfinite(total))
    assert np.all(particle >= -1e-12), 'particle energy should be >= 0'
    assert np.all(field >= -1e-12), 'field energy should be >= 0'
    assert np.allclose(total, particle + field, atol=1e-12), 'total_energy != particle + field'

#-------------------------------------------------------------------------------
def test_dedt_total_is_separate(result):
    """col 7 (dedt_total) is the finite difference of (particle+field) between
    saved steps: dedt_total[t] = (H(t)-H(t-1))/(t(t)-t(t-1)). This is the actual
    two-level change, reported separately from the projection (col 8)."""
    data = np.loadtxt(result['energy'], dtype='float', comments='#')
    t = data[:, 0]
    H = data[:, 1] + data[:, 2]
    dedt_total = data[:, 6]
    assert np.all(np.isfinite(dedt_total))
    # skip the first (degenerate) startup row
    with np.errstate(divide='ignore', invalid='ignore'):
        fd = np.diff(H) / np.diff(t)
    assert np.allclose(fd, dedt_total[1:], rtol=1e-6, atol=1e-9), \
        f'dedt_total not a finite difference of H: max |fd-dd| = {np.max(np.abs(fd - dedt_total[1:]))}'

#-------------------------------------------------------------------------------
def test_first_row_derivatives_zero(result):
    """The t = tstart row has no previous state: dedt_particle, dedt_field and
    dedt_total (cols 5-7) are exactly zero and the energies are finite."""
    data = np.loadtxt(result['energy'], dtype='float', comments='#')
    assert np.all(np.isfinite(data[0, 1:4])), 'first row energies are not finite'
    assert np.allclose(data[0, 4:7], 0.0, rtol=0.0, atol=0.0), \
        f'first-row derivatives should be zero, got {data[0, 4:7]}'

#-------------------------------------------------------------------------------
def test_first_row_reference_totals(result):
    """Row 0 on energy_closure.in matches the reference g-form totals.

    P_g = project(g,g) = 5.2442726427e-05, E_chi = 1.7391798808e-05 and
    W_total = P_g + E_chi = 6.9834525235e-05 (reference run, default field-solve
    velocity weights, one rank). This catches the extra 0.5, the h -> g switch
    and any accidental conservative-weight switch.
    """
    if result['name'] != 'kinetic':
        pytest.skip('row-0 reference values are defined for energy_closure.in')
    data = np.loadtxt(result['energy'], dtype='float', comments='#')
    assert np.allclose(data[0, 1], 5.2442726427078935e-05, rtol=1e-7, atol=0.0), \
        f"P_g row 0 = {data[0, 1]:.17e}, expected 5.2442726427e-05"
    assert np.allclose(data[0, 2], 1.7391798807820068e-05, rtol=1e-7, atol=0.0), \
        f"E_chi row 0 = {data[0, 2]:.17e}, expected 1.7391798808e-05"
    assert np.allclose(data[0, 3], 6.9834525234898999e-05, rtol=1e-7, atol=0.0), \
        f"W_total row 0 = {data[0, 3]:.17e}, expected 6.9834525235e-05"

#-------------------------------------------------------------------------------
def test_explicit_endpoint_closure(stella_version):
    """Endpoint identity on the strict fully explicit deck.

    The term columns are full-rate h-kernel projections, so dedt_projected
    should match the exact dedt_total to O(dt). On the d1 deck (dt = 0.005)
    The strict explicit deck measures gap/dedt ~ 1.9%; halving dt should halve the gap.
    """
    gaps = {}
    for key, input_file in STRICT_ENDPOINT_FILES.items():
        res = run_case(input_file, key, stella_version)
        data = np.loadtxt(res['energy'], dtype='float', comments='#')
        assert np.isclose(data[-1, 0], 0.06, atol=1e-12), \
            f'{input_file}: final time {data[-1, 0]} != 0.06'
        dedt = data[-1, 6]       # exact two-level dW_total/dt
        projected = data[-1, 7]  # full-rate h-kernel term sum
        gap = dedt - projected
        assert dedt > 0.0, f'{input_file}: dedt_total <= 0'
        assert gap < 0.0, f'{input_file}: endpoint gap is not negative'
        assert abs(gap) / abs(dedt) < 0.05, \
            f'{input_file}: |gap|/dedt = {abs(gap)/abs(dedt):.3e} is too large'
        gaps[key] = gap
    ratio = gaps['explicit_d1'] / gaps['explicit_d2']
    assert 1.5 < ratio < 2.5, \
        f'endpoint gap does not halve with dt: d1/d2 = {ratio:.3f}'

#-------------------------------------------------------------------------------
def test_nonlinear_endpoint_columns(stella_version):
    """Fully explicit nonlinear decks: all columns finite, the projection
    identity holds, and the runtime flag is fully explicit.

    The endpoint gap (dedt_total - dedt_projected) and its ratio with dt are
    printed and recorded. The gap and its ratio are NOT asserted here.
    """
    data = {}
    for key, input_file in NONLINEAR_ENDPOINT_FILES.items():
        res = run_case(input_file, key, stella_version)
        stem = input_file.replace('.in', '')
        runtime = (res['dir'] / f'{stem}.input').read_text()
        assert 'fully_explicit = T' in runtime, \
            f'{input_file}: check_numerical_inputs did not set fully_explicit'
        a = np.loadtxt(res['energy'], comments='#')
        assert np.all(np.isfinite(a)), f'{input_file}: non-finite .energy value'
        assert np.allclose(a[:, 7], np.sum(a[:, 8:18], axis=1), atol=1e-12), \
            f'{input_file}: dedt_projected is not the sum of the term columns'
        data[key] = a

    d1 = data['nonlinear_explicit']
    d2 = data['nonlinear_explicit_half']
    common = []
    for i in range(1, len(d1)):
        t = d1[i, 0]
        j = int(np.argmin(np.abs(d2[:, 0] - t)))
        if abs(d2[j, 0] - t) < 1e-12:
            common.append((i, j))
    assert len(common) == 12, f'expected 12 common output times, got {len(common)}'
    i, j = common[-1]
    gap1 = d1[i, 6] - d1[i, 7]
    gap2 = d2[j, 6] - d2[j, 7]
    print(f'\n  nonlinear endpoint gap at t = {d1[i, 0]:.3f}:')
    print(f'    dt   : gap = {gap1:.6e}, gap/dedt_total = {gap1/d1[i, 6]:.6e}')
    print(f'    dt/2 : gap = {gap2:.6e}, gap/dedt_total = {gap2/d2[j, 6]:.6e}')
    print(f'    gap(dt)/gap(dt/2) = {gap1/gap2:.4f}')
    print(f'    max |nonlinearity| / |dedt_total|: '
          f'{max(np.max(np.abs(d1[1:, 17]) / np.maximum(np.abs(d1[1:, 6]), 1e-30)), np.max(np.abs(d2[1:, 17]) / np.maximum(np.abs(d2[1:, 6]), 1e-30))):.3e}')

#-------------------------------------------------------------------------------
def _changing_time_step_istep(stdout, label):
    """Return the istep of the first CHANGING TIME STEP line; fail if absent."""
    match = re.search(r'CHANGING TIME STEP: \(istep = (\d+)\)', stdout)
    assert match is not None, \
        f'{label}: no "CHANGING TIME STEP" in stdout; the on/off test would check nothing.\n' \
        f'{stdout[-2000:]}'
    return int(match.group(1))

#-------------------------------------------------------------------------------
def test_write_energy_across_time_step_change(stella_version):
    """write_energy on/off across a forced ExB CFL time-step change.

    Both runs must raise the time step at the same istep (otherwise the test
    checks nothing), and the full `.out` trace and |phi|^2 must be identical.
    """
    on = run_case_capture(SPECIAL_FILES['nonlinear_dtchange'], 'nonlinear_dtchange', stella_version)
    off = run_case_capture(SPECIAL_FILES['nonlinear_dtchange_off'], 'nonlinear_dtchange_off', stella_version)
    on_step = _changing_time_step_istep(on['stdout'], 'write_energy on')
    off_step = _changing_time_step_istep(off['stdout'], 'write_energy off')
    assert on_step == off_step, \
        f'the time step changed at different steps: on {on_step}, off {off_step}'
    assert on['energy'].exists(), 'write_energy on did not produce the .energy file'
    assert on['out'].read_bytes() == off['out'].read_bytes(), \
        'write_energy on/off changed the .out trace across a time-step change'
    a = np.loadtxt(on['out'], skiprows=2)
    b = np.loadtxt(off['out'], skiprows=2)
    assert np.array_equal(a[:, 2], b[:, 2]), \
        'write_energy on/off changed |phi|^2 across a time-step change'

#-------------------------------------------------------------------------------
#              Implicit solver-probe checks (record-only by default)
#-------------------------------------------------------------------------------
@pytest.mark.parametrize('on_key,on_file,off_key,off_file', IMPLICIT_PAIRS, ids=[p[0] for p in IMPLICIT_PAIRS])
def test_implicit_probe_does_not_change_simulation(on_key, on_file, off_key, off_file, stella_version):
    """write_energy on/off must not perturb implicit streaming/mirror,
    implicit collisions, or an implicit flip_flop run."""
    on = run_case(on_file, on_key, stella_version)
    off = run_case(off_file, off_key, stella_version)
    on_out = pathlib.Path(str(on['dir'])) / on_file.replace('.in', '.out')
    off_out = pathlib.Path(str(off['dir'])) / off_file.replace('.in', '.out')
    assert on_out.exists() and off_out.exists(), 'missing .out time traces'
    assert on_out.read_bytes() == off_out.read_bytes(), \
        f'write_energy on/off changed the .out trace ({on_file})'
    a = np.loadtxt(on_out, skiprows=2)
    b = np.loadtxt(off_out, skiprows=2)
    assert np.array_equal(a[:, 2], b[:, 2]), \
        f'write_energy on/off changed |phi|^2 ({on_file})'

#-------------------------------------------------------------------------------
def _implicit_deck_text():
    return (pathlib.Path(__file__).parent / 'energy_implicit.in').read_text()

#-------------------------------------------------------------------------------
def _run_implicit_variant(text, key, stella_version):
    res = run_generated_case(text, key, stella_version)
    a = np.loadtxt(res['energy'], comments='#')
    assert np.all(np.isfinite(a)), f'{key}: non-finite .energy value'
    assert np.allclose(a[:, 7], np.sum(a[:, 8:18], axis=1), atol=1e-12), \
        f'{key}: dedt_projected is not the sum of the term columns'
    return a

#-------------------------------------------------------------------------------
def test_implicit_drive_off_streaming_mirror_refinement(stella_version):
    """Drive-off implicit streaming+mirror: record the probe signs and the dt
    behaviour only. The probe is signed, so no sign/ratio assertion is made.
    The one confirmed claim is that |streaming+mirror|/W drops from nvgrid=3
    to nvgrid=6 on this deck.
    """
    base = _implicit_deck_text()

    def variant(key, dt, nstep, zed, nvgrid=None):
        text = base.replace('include_drive = .true.', 'include_drive = .false.')
        text = text.replace('nstep = 10', f'nstep = {nstep}')
        text = text.replace('delt = 0.01', f'delt = {dt}')
        text = text.replace('zed_upwind = 0.02', f'zed_upwind = {zed}')
        if nvgrid is not None:
            text = text.replace('nvgrid = 3', f'nvgrid = {nvgrid}')
        return _run_implicit_variant(text, key, stella_version)

    d1 = variant('implicit_review_d1', 0.005, 12, 0.02)
    d2 = variant('implicit_review_d2', 0.0025, 24, 0.02)
    z1 = variant('implicit_review_z1', 0.005, 12, 0.0)
    z2 = variant('implicit_review_z2', 0.0025, 24, 0.0)
    for label, a in (('dt', d1), ('dt/2', d2), ('zed0 dt', z1), ('zed0 dt/2', z2)):
        W = a[-1, 3]
        sum_probe = a[-1, 15] + a[-1, 16]
        print(f'  implicit drive-off {label:9s}: streaming/W = {a[-1,15]/W: .3e}, '
              f'mirror/W = {a[-1,16]/W: .3e}, sum/W = {sum_probe/W: .3e}, '
              f'dedt/W = {a[-1,6]/W: .3e}')
    # Confirmed resolution claim: the nvgrid=6 sum/W is smaller than nvgrid=3.
    hi = variant('implicit_review_nvgrid6', 0.005, 12, 0.02, nvgrid=6)
    def sum_norm(a):
        return abs(a[-1, 15] + a[-1, 16]) / abs(a[-1, 3])
    assert sum_norm(hi) < sum_norm(d1), \
        'streaming+mirror/W did not decrease from nvgrid 3 to 6'

#-------------------------------------------------------------------------------
def test_implicit_closure_gap_record(stella_version):
    """Drive-on implicit streaming+mirror: the endpoint closure is O(dt). The
    gap/dedt must stay below 10% at dt and halve with dt (loose band 1.4-2.6)."""
    base = _implicit_deck_text()
    d1 = _run_implicit_variant(base, 'implicit_closure_d1', stella_version)
    d2_text = base.replace('nstep = 10', 'nstep = 20').replace('delt = 0.01', 'delt = 0.005')
    d2 = _run_implicit_variant(d2_text, 'implicit_closure_d2', stella_version)
    gap1 = d1[-1, 6] - d1[-1, 7]
    gap2 = d2[-1, 6] - d2[-1, 7]
    rel1 = abs(gap1 / d1[-1, 6])
    rel2 = abs(gap2 / d2[-1, 6])
    ratio = gap1 / gap2
    print(f'  implicit closure dt: gap = {gap1:.6e}, gap/dedt = {gap1/d1[-1,6]:.6e}')
    print(f'  implicit closure dt/2: gap = {gap2:.6e}, gap/dedt = {gap2/d2[-1,6]:.6e}, '
          f'ratio = {ratio:.4f}')
    assert rel1 < 0.10, f'implicit closure gap/dedt = {rel1:.3e} is not below 10%'
    assert 1.4 <= ratio <= 2.6, f'implicit closure gap ratio {ratio:.3f} is outside [1.4, 2.6]'

#-------------------------------------------------------------------------------
def _trapezoid_gap(a, i):
    """Relative closure residual of row i with the trapezoid rule.

    dedt_total (col 7) is the backward difference of W over the output
    interval [t_{i-1}, t_i], i.e. the mean rate over that interval. The term
    columns are rates at one instant, so comparing with dedt_projected
    (col 8) at t_i alone is off by O(interval) even if every column is exact.
    The mean of dedt_projected at both ends matches the mean rate to second
    order, so the remaining residual measures the term columns themselves.
    """
    return (a[i, 6] - 0.5 * (a[i, 7] + a[i - 1, 7])) / a[i, 6]

#-------------------------------------------------------------------------------
def test_explicit_trapezoid_closure(stella_version):
    """Fully explicit decks close with the trapezoid rule, at second order.

    Linear (dt 0.005 / 0.0025, one step per row): measured 7.3e-4 / 1.6e-4,
    ratio 4.6. Nonlinear (same dt): 4.2e-6 / 1.0e-6, ratio 4.1. The endpoint
    gaps of the same rows are ~1.9% / 1.0% and ~0.19% / 0.095% (first order).
    """
    for label, files, bound in (('linear', STRICT_ENDPOINT_FILES, 2e-3),
                                ('nonlinear', NONLINEAR_ENDPOINT_FILES, 1e-4)):
        rel = []
        for key, input_file in files.items():
            a = np.loadtxt(run_case(input_file, key, stella_version)['energy'], comments='#')
            assert np.isclose(a[-1, 0], 0.06, atol=1e-12), f'{input_file}: final time {a[-1, 0]} != 0.06'
            rel.append(_trapezoid_gap(a, len(a) - 1))
        ratio = abs(rel[0] / rel[1])
        print(f'  {label} explicit trapezoid residual: dt = {rel[0]:+.3e}, dt/2 = {rel[1]:+.3e}, ratio = {ratio:.3f}')
        assert abs(rel[0]) < bound, f'{label}: trapezoid residual {rel[0]:.3e} >= {bound:.0e}'
        assert 3.0 <= ratio <= 6.0, f'{label}: trapezoid residual is not second order in dt (ratio {ratio:.3f})'

#-------------------------------------------------------------------------------
def test_implicit_trapezoid_closure(stella_version):
    """Implicit decks close with the trapezoid rule, at first order in dt.

    The output interval is kept at 0.01 (nwrite = 1, 2, 4 for dt = 0.01,
    0.005, 0.0025), so only dt changes. The remaining residual is the operator
    splitting: every probe starts from g^n. Measured: streaming + mirror
    -1.70% / -1.04% / -0.55%; with drifts_implicit -6.54% / -3.48% / -1.78%.
    """
    decks = {
        'implicit': ('energy_implicit.in', 0.03),
        'implicit_drifts': ('energy_implicit_drifts.in', 0.10),
    }
    for label, (input_file, bound) in decks.items():
        base = (pathlib.Path(__file__).parent / input_file).read_text()
        for token in ('nstep = 10', 'delt = 0.01', 'nwrite = 1'):
            assert token in base, f'{input_file}: "{token}" not found'
        rel = []
        for n, dt, nwrite in ((10, '0.01', 1), (20, '0.005', 2), (40, '0.0025', 4)):
            text = base.replace('nstep = 10', f'nstep = {n}').replace('delt = 0.01', f'delt = {dt}')
            text = text.replace('nwrite = 1', f'nwrite = {nwrite}')
            a = _run_implicit_variant(text, f'trapezoid_{label}_{n}', stella_version)
            assert np.isclose(a[-1, 0], 0.1, atol=1e-12), f'{label} dt={dt}: final time {a[-1, 0]} != 0.1'
            assert np.isclose(a[-1, 0] - a[-2, 0], 0.01, atol=1e-12), f'{label} dt={dt}: output interval is not 0.01'
            rel.append(_trapezoid_gap(a, len(a) - 1))
        ratios = [rel[0] / rel[1], rel[1] / rel[2]]
        print(f'  {label} trapezoid residual: ' + ' / '.join(f'{r:+.3e}' for r in rel) +
              f'; ratios {ratios[0]:.3f}, {ratios[1]:.3f}')
        assert abs(rel[0]) < bound, f'{label}: trapezoid residual {rel[0]:.3e} >= {bound}'
        for r in ratios:
            assert 1.4 <= r <= 2.6, f'{label}: trapezoid residual is not first order in dt (ratio {r:.3f})'

#-------------------------------------------------------------------------------
def test_implicit_driveoff_resolved_case(stella_version):
    """Drive-off implicit streaming+mirror on a resolved grid. In the continuum
    streaming+mirror conserves W; the coarse deck has a resolution-level
    remainder. The resolved deck must keep |streaming+mirror|/W and
    |dedt_total|/W below 2e-2 and improve on the coarse deck."""
    resolved = run_case(SPECIAL_FILES['implicit_driveoff_resolved'], 'implicit_driveoff_resolved', stella_version)
    a = np.loadtxt(resolved['energy'], comments='#')
    W = a[:, 3]
    sum_probe = a[:, 15] + a[:, 16]
    assert np.all(np.isfinite(a))
    assert np.allclose(a[:, 7], np.sum(a[:, 8:18], axis=1), atol=1e-12)
    assert np.max(np.abs(sum_probe[1:] / W[1:])) <= 2e-2, \
        f'resolved |streaming+mirror|/W = {np.max(np.abs(sum_probe[1:]/W[1:])):.3e} > 2e-2'
    assert np.max(np.abs(a[1:, 6] / W[1:])) <= 2e-2, \
        f'resolved |dedt_total|/W = {np.max(np.abs(a[1:, 6]/W[1:])):.3e} > 2e-2'

    coarse_text = _implicit_deck_text().replace('include_drive = .true.', 'include_drive = .false.')
    coarse_text = coarse_text.replace('nstep = 10', 'nstep = 12').replace('delt = 0.01', 'delt = 0.005')
    coarse = run_generated_case(coarse_text, 'implicit_driveoff_coarse', stella_version)
    b = np.loadtxt(coarse['energy'], comments='#')
    coarse_metric = np.max(np.abs((b[1:, 15] + b[1:, 16]) / b[1:, 3]))
    resolved_metric = np.max(np.abs(sum_probe[1:] / W[1:]))
    assert resolved_metric < coarse_metric, \
        f'resolved streaming+mirror/W ({resolved_metric:.3e}) is not below coarse ({coarse_metric:.3e})'
    print(f'  drive-off streaming+mirror/W: coarse = {coarse_metric:.3e}, '
          f'resolved = {resolved_metric:.3e}; resolved |dedt_total|/W = '
          f'{np.max(np.abs(a[1:,6]/W[1:])):.3e}')

#-------------------------------------------------------------------------------
def _parse_implicit_lump(stdout):
    vals = []
    for line in stdout.splitlines():
        if line.startswith('IMPLICIT_LUMP'):
            parts = line.split()
            vals.append((float(parts[-3]), float(parts[-2]), float(parts[-1])))
    assert vals, 'no IMPLICIT_LUMP lines in stdout'
    return vals

def _parse_implicit_split(stdout):
    vals = []
    for line in stdout.splitlines():
        if line.startswith('IMPLICIT_SPLIT'):
            parts = line.split()
            vals.append((float(parts[-2]), float(parts[-1])))
    assert vals, 'no IMPLICIT_SPLIT lines in stdout'
    return vals

#-------------------------------------------------------------------------------
def test_implicit_lump_reconstruction(stella_version):
    """With drifts_implicit the solved step is split into streaming, drifts and
    drive through the solver's own sweep (split_implicit_increment). The three
    increments must add up to the solver's actual g_b - g_a; this residual is
    not zero by construction, it tests the term-wise rhs parts, the forward
    implicit operator and the chain end points. The box variants contain
    zonal modes, i.e. periodic chains, also with zed_upwind = 0. The forward
    operator must invert the sweep (inverse check), and the three columns must
    add up to the full probe column. Metrics are printed under
    energy_diagnostics_debug. No sign assertion is made."""
    base = (pathlib.Path(__file__).parent / 'energy_implicit_drifts.in').read_text()
    base = base.replace('print_extra_info_to_terminal = .false.',
                        'print_extra_info_to_terminal = .false.\n  energy_diagnostics_debug = .true.')
    box = base.replace("&kxky_grid_option\n  grid_option = 'range'\n/",
                       "&kxky_grid_option\n  grid_option = 'box'\n/\n"
                       "&kxky_grid_box\n  jtwist = 3\n  nx = 4\n  ny = 6\n  y0 = 6\n/")
    assert box != base, 'box variant of energy_implicit_drifts.in was not generated'

    variants = {
        'implicit_lump_base': base,
        'implicit_lump_zed0': base.replace('zed_upwind = 0.02', 'zed_upwind = 0.0'),
        'implicit_lump_flipflop': base.replace('drifts_implicit = .true.',
                                                'drifts_implicit = .true.\n  flip_flop = .true.'),
        'implicit_lump_box': box,
        'implicit_lump_box_zed0': box.replace('zed_upwind = 0.02', 'zed_upwind = 0.0'),
    }
    for key, text in variants.items():
        res = run_generated_case(text, key, stella_version)
        lump = _parse_implicit_lump(res['stdout'])
        split = _parse_implicit_split(res['stdout'])
        a = np.loadtxt(res['energy'], comments='#')
        residual = max(v[0] for v in lump)
        phi_diff = max(v[2] for v in lump)
        inverse = max(v[1] for v in split)
        # the three split columns against the full probe column, relative to W
        rows = a[-len(lump):]
        sum_error = np.max(np.array([v[1] for v in lump]) *
                           np.abs(rows[:, 8] + rows[:, 14] + rows[:, 15]) / rows[:, 3])
        print(f'  {key}: residual = {residual:.3e}, inverse = {inverse:.3e}, '
              f'phi solver/QN = {phi_diff:.3e}, sum error/W = {sum_error:.3e}')
        assert residual <= 1e-10, f'{key}: split residual {residual:.3e} > 1e-10'
        assert inverse <= 1e-12, f'{key}: forward operator does not invert the sweep: {inverse:.3e}'
        assert phi_diff <= 1e-10, f'{key}: phi solver/QN difference {phi_diff:.3e} > 1e-10'
        assert sum_error <= 1e-12, f'{key}: split columns do not add up to the probe: {sum_error:.3e}'

#-------------------------------------------------------------------------------
def test_implicit_drifts_drive_off(stella_version):
    """With drifts_implicit the implicit drive is active even when
    include_drive is false; zeroing fprim/tprim is what makes the reconstructed
    drive column exactly zero."""
    base = (pathlib.Path(__file__).parent / 'energy_implicit_drifts.in').read_text()
    text = base.replace('include_drive = .true.', 'include_drive = .false.')
    text = text.replace('fprim = 1.0', 'fprim = 0.0').replace('tprim = 3.0', 'tprim = 0.0')
    res = run_generated_case(text, 'implicit_drifts_drive_off', stella_version)
    a = np.loadtxt(res['energy'], comments='#')
    assert np.all(a[:, 8] == 0.0), f'reconstructed drive is not zero: {a[:, 8]}'
    print(f'  drive-off drifts deck: drifts/W = {a[-1,14]/a[-1,3]:.3e}, '
          f'streaming/W = {a[-1,15]/a[-1,3]:.3e}')

#-------------------------------------------------------------------------------
def test_implicit_drifts_vs_explicit(stella_version):
    """The implicit drifts/drive split is compared with the fully explicit
    drift deck at small dt. The drive agrees to ~1.4% at the final row; the
    explicit drift column is essentially zero on this deck, so it is recorded,
    not asserted."""
    base = (pathlib.Path(__file__).parent / 'energy_implicit_drifts.in').read_text()
    small = base.replace('mirror_implicit = .true.', 'mirror_implicit = .false.')
    small = small.replace('nstep = 10', 'nstep = 24').replace('delt = 0.01', 'delt = 0.0025')
    explicit = small.replace('stream_implicit = .true.', 'stream_implicit = .false.')
    explicit = explicit.replace('drifts_implicit = .true.', 'drifts_implicit = .false.')
    imp = run_generated_case(small, 'implicit_drifts_small', stella_version)
    exp = run_generated_case(explicit, 'explicit_drifts_small', stella_version)
    a = np.loadtxt(imp['energy'], comments='#')
    b = np.loadtxt(exp['energy'], comments='#')
    assert np.allclose(a[:, 0], b[:, 0], atol=1e-12)
    drive_rel = abs(a[-1, 8] - b[-1, 8]) / max(abs(a[-1, 8]), 1e-30)
    assert drive_rel < 5e-2, f'implicit/explicit drive differ too much: {drive_rel:.3e}'
    print(f'  implicit drifts/W = {a[-1,14]/a[-1,3]:.3e}, drive/W = {a[-1,8]/a[-1,3]:.3e}; '
          f'explicit drifts/W = {b[-1,14]/b[-1,3]:.3e}, drive/W = {b[-1,8]/b[-1,3]:.3e}; '
          f'final drive rel diff = {drive_rel:.3e}')

#-------------------------------------------------------------------------------
def test_resolved_collision_probe(stella_version):
    """Resolved collisions-only deck (nmu=16, nvgrid=12): the probe must be
    dissipative with the conserving terms both on and off."""
    for key in ('collisions_resolved', 'collisions_resolved_noconserve'):
        res = run_case(SPECIAL_FILES[key], key, stella_version)
        a = np.loadtxt(res['energy'], comments='#')
        assert np.all(np.isfinite(a)), f'{key}: non-finite .energy value'
        assert np.allclose(a[:, 7], np.sum(a[:, 8:18], axis=1), atol=1e-12), \
            f'{key}: dedt_projected is not the sum of the term columns'
        assert np.all(a[:, 10] <= 0.0), \
            f'{key}: resolved collision probe is not dissipative: {a[:, 10]}'
        print(f'  {key}: final coll/W = {a[-1,10]/a[-1,3]:.3e}')

#-------------------------------------------------------------------------------
def test_implicit_explicit_collision_agreement(stella_version):
    """Resolved implicit and explicit collision columns agree to O(dt); the
    measured relative difference is ~1.5e-3, asserted with a loose 2e-2 band."""
    imp = run_case(SPECIAL_FILES['collisions_resolved'], 'collisions_resolved', stella_version)
    exp = run_case(SPECIAL_FILES['collisions_resolved_explicit'], 'collisions_resolved_explicit', stella_version)
    a = np.loadtxt(imp['energy'], comments='#')
    b = np.loadtxt(exp['energy'], comments='#')
    assert np.allclose(a[:, 0], b[:, 0], atol=1e-12), 'implicit/explicit times differ'
    rel = np.abs(a[:, 10] - b[:, 10]) / np.maximum(np.abs(a[:, 10]), 1e-30)
    assert np.max(rel) < 2e-2, f'collision implicit/explicit difference is too large: {np.max(rel):.3e}'
    print(f'  implicit/explicit collision max relative difference = {np.max(rel):.3e}')

#-------------------------------------------------------------------------------
def test_collision_nmu2_probe_record(stella_version):
    """The unresolved nmu=2 collision deck is kept for the no-perturbation
    pair. Record its (positive) probe column; do not assert a sign."""
    res = run_case(SPECIAL_FILES['implicit_collisions'], 'implicit_collisions', stella_version)
    a = np.loadtxt(res['energy'], comments='#')
    assert np.all(np.isfinite(a))
    print(f'  nmu=2 collision probe (recorded): final coll/W = {a[-1,10]/a[-1,3]:.3e}')

#-------------------------------------------------------------------------------
def test_netcdf_energy_variables(result):
    """The closure NetCDF variables are present, shaped and finite."""
    if not result['has_nc']:
        pytest.skip('NetCDF energy output not enabled for this case')
    ds = xr.open_dataset(result['nc'])
    kxkyz_vars = ['particle_energy_kxkyz', 'field_energy_kxkyz', 'dedt_projected_kxkyz',
                  'drive_kxkyz', 'collisions_kxkyz', 'diss_vpa_kxkyz', 'diss_zed_kxkyz',
                  'diss_perp_kxkyz', 'nonlinearity_kxkyz', 'streaming_kxkyz',
                  'mirror_kxkyz', 'drifts_kxkyz']
    for v in kxkyz_vars:
        assert v in ds.variables, f'NetCDF var {v} missing.'
        assert np.all(np.isfinite(ds[v].values)), f'NetCDF var {v} not finite.'

    vmu_vars = ['particle_energy_vmu', 'field_energy_vmu', 'dedt_projected_vmu',
                'drive_vmu', 'collisions_vmu', 'diss_vpa_vmu', 'diss_zed_vmu',
                'diss_perp_vmu', 'nonlinearity_vmu', 'streaming_vmu',
                'mirror_vmu', 'drifts_vmu']
    for v in vmu_vars:
        assert v in ds.variables, f'NetCDF var {v} missing.'
        assert np.all(np.isfinite(ds[v].values)), f'NetCDF var {v} not finite.'

    # Per-mode projection identity in the NetCDF (last saved step).
    dd = ds['dedt_projected_kxkyz'].values[-1]
    sm = (ds['drive_kxkyz'].values[-1] + ds['collisions_kxkyz'].values[-1] +
          ds['diss_vpa_kxkyz'].values[-1] + ds['diss_zed_kxkyz'].values[-1] +
          ds['diss_perp_kxkyz'].values[-1] + ds['nonlinearity_kxkyz'].values[-1] +
          ds['streaming_kxkyz'].values[-1] + ds['mirror_kxkyz'].values[-1] +
          ds['drifts_kxkyz'].values[-1])
    # The identity is exact in double precision. Single-precision storage
    # rounds each array independently, so the stored sum closes only to
    # ~1e-7 * max|term|.
    scale = np.max(np.abs(sm))
    atol = 2e-6 * scale if dd.dtype == np.float32 else 1e-12
    assert np.allclose(dd, sm, atol=atol), \
        f'per-mode projection identity fails: max diff = {np.max(np.abs(dd - sm))}'
    ds.close()

#-------------------------------------------------------------------------------
#                      Cross-representation consistency
#-------------------------------------------------------------------------------
def test_kxkyz_consistency(result):
    """Sum of per-mode particle_energy_kxkyz weighted by dVolume/volume_total equals
    the ASCII particle_energy (tight tolerance). In a flux tube there is one
    alpha (tube) but many ky harmonics, so all ky modes share the same volume
    element dVolume(alpha=0, kx, z)."""
    if not result['has_nc']:
        pytest.skip('NetCDF energy output not enabled for this case')
    ds = xr.open_dataset(result['nc'])
    # dVolume dims: (zed, kx, alpha); particle_energy_kxkyz dims: (t,spec,tube,zed,kx,ky)
    fe = ds['particle_energy_kxkyz'].values
    dv = ds['dVolume'].values
    nt, nspec, ntube, nz, nkx, nky = fe.shape
    vol = dv[:, 0, 0].sum()
    integ = np.zeros(nt)
    for t in range(nt):
        for s in range(nspec):
            for tu in range(ntube):
                for z in range(nz):
                    for kx in range(nkx):
                        for ky in range(nky):
                            integ[t] += fe[t, s, tu, z, kx, ky] * dv[z, kx, 0]
    integ /= vol
    data = np.loadtxt(result['energy'], dtype='float', comments='#')
    particle = data[:, 1]
    assert np.allclose(integ[1:], particle[1:], rtol=1e-4, atol=1e-12), \
        f'kxkyz-consistency fails: max rel = {np.max(np.abs(integ[1:] - particle[1:]) / np.abs(particle[1:]))}'
    ds.close()

#-------------------------------------------------------------------------------
def test_field_kxkyz_consistency(result):
    """Sum of per-mode field_energy_kxkyz weighted by dVolume/volume_total equals
    the ASCII field_energy (column 2). The per-mode array stores no volume weight;
    the weight is applied by the consumer (same convention as particle/term arrays
    and as qflux_vs_kxkyz)."""
    if not result['has_nc']:
        pytest.skip('NetCDF energy output not enabled for this case')
    ds = xr.open_dataset(result['nc'])
    # field_energy_kxkyz dims: (t, tube, zed, kx, ky); dVolume dims: (zed, kx, alpha)
    fe = ds['field_energy_kxkyz'].values
    dv = ds['dVolume'].values
    vol = dv[:, 0, 0].sum()
    w = dv[:, :, 0]                       # (zed, kx)
    integ = np.einsum('abcde,cd->ab', fe, w).sum(axis=1) / vol
    data = np.loadtxt(result['energy'], dtype='float', comments='#')
    field = data[:, 2]
    assert np.allclose(integ[1:], field[1:], rtol=1e-4, atol=1e-12), \
        f'field kxkyz-consistency fails: max rel = {np.max(np.abs(integ[1:] - field[1:]) / np.abs(field[1:]))}'
    ds.close()

#-------------------------------------------------------------------------------
def test_kxkyz_normalisation_attribute(result):
    """The NetCDF file records which per-mode normalisation the energy arrays use."""
    if not result['has_nc']:
        pytest.skip('NetCDF energy output not enabled for this case')
    ds = xr.open_dataset(result['nc'])
    assert 'energy_kxkyz_convention' in ds.attrs, \
        'missing global attribute energy_kxkyz_convention'
    assert ds.attrs['energy_kxkyz_convention'].startswith('flux_tube'), \
        f"unexpected convention: {ds.attrs['energy_kxkyz_convention']}"
    ds.close()

#-------------------------------------------------------------------------------
def test_vmu_consistency(result):
    """Sum of per-mode particle_energy_vmu weighted by wgts_mu_bare * wgts_vpa
    equals the ASCII particle_energy P_g. The diagnostic uses the same default
    field-solve <wgts_vpa> as the kxkyz projection; there is no separate
    conservative energy weight. Matches to ~1e-8 (round-off in double
    precision), confirming kxkyz and vmu give the same P_g."""
    if not result['has_nc']:
        pytest.skip('NetCDF energy output not enabled for this case')
    ds = xr.open_dataset(result['nc'])
    fv = ds['particle_energy_vmu'].values   # (nt, nspec, nmu, nvpa)
    wm = ds['wgts_mu_bare'].values      # (nmu,)
    assert 'wgts_vpa_energy' not in ds, \
        'legacy wgts_vpa_energy must not be written by the g-form diagnostic'
    assert 'wgts_vpa' in ds, 'missing the field-solve vpa weight'
    wv = ds['wgts_vpa'].values
    nt = fv.shape[0]
    integ = np.zeros(nt)
    for t in range(nt):
        for s in range(fv.shape[1]):
            integ[t] += np.sum(fv[t, s, :, :] * wm[:, None] * wv[None, :])
    data = np.loadtxt(result['energy'], dtype='float', comments='#')
    particle = data[:, 1]
    assert np.allclose(integ[1:], particle[1:], rtol=1e-4, atol=1e-12), \
        f'vmu-consistency fails: max rel = {np.max(np.abs(integ[1:] - particle[1:]) / np.abs(particle[1:]))}'
    ds.close()

#-------------------------------------------------------------------------------
def test_field_vmu_is_scalar_broadcast(result):
    """field_energy_vmu / field_energy_em_vmu are the scalar broadcast over
    (vpa,mu), i.e. a plotting convenience and NOT a velocity integrand (their
    velocity-weighted sum is the scalar times sum(wgts_vpa)*sum(wgts_mu_bare))."""
    if not result['has_nc']:
        pytest.skip('NetCDF energy output not enabled for this case')
    ds = xr.open_dataset(result['nc'])
    data = np.loadtxt(result['energy'], dtype='float', comments='#')
    fv = ds['field_energy_vmu'].values          # (t, mu, vpa)
    # Tolerances: the array may be float32 in the NetCDF (energy_precision =
    # 'single') and the ASCII columns are written with ~5 significant digits.
    assert np.allclose(fv, data[:, 2][:, None, None], rtol=1e-4, atol=1e-14), \
        'field_energy_vmu is not the scalar broadcast'
    if 'field_energy_em_vmu' in ds:
        fem = ds['field_energy_em_vmu'].values
        assert np.allclose(fem, data[:, 3][:, None, None], rtol=1e-4, atol=1e-14), \
            'field_energy_em_vmu is not the scalar broadcast'
    ds.close()

#-------------------------------------------------------------------------------
#                      Special-configuration checks
#-------------------------------------------------------------------------------
def test_per_species_output(stella_version):
    """Per-species files exist; the per-species particle energy sums to the ASCII
    combined particle energy; the field energy is NOT in the per-species files."""
    res = run_case(SPECIAL_FILES['per_species'], 'per_species', stella_version)
    # For the kinetic base (nspec=2) the labels are 'ion_1' and 'electron_1'.
    ion = pathlib.Path(str(res['dir'])) / 'energy_per_species.energy_species_ion_1'
    elec = pathlib.Path(str(res['dir'])) / 'energy_per_species.energy_species_electron_1'
    assert ion.exists() and elec.exists(), 'per-species files not produced.'
    di = np.loadtxt(ion, dtype='float', comments='#')
    de = np.loadtxt(elec, dtype='float', comments='#')
    # 12 columns: time, energy, dedt_proj, drive, coll, diss_vpa, diss_zed,
    #             diss_perp, nonlinearity, streaming, mirror, drifts
    assert di.shape[1] == 12 and de.shape[1] == 12
    comb = np.loadtxt(res['energy'], dtype='float', comments='#')
    # per-species particle energy (col 1) summed = combined particle_energy (col 1)
    assert np.allclose(di[:, 1] + de[:, 1], comb[:, 1], rtol=1e-3, atol=1e-12), \
        'per-species particle energy does not sum to combined'

#-------------------------------------------------------------------------------
def test_default_off_gating(stella_version):
    """write_energy=.false. -> no '.energy' file and no free-energy NetCDF vars."""
    res = run_case(SPECIAL_FILES['default_off'], 'default_off', stella_version)
    assert not res['energy'].exists(), '.energy file should not be produced when write_energy is off.'
    ds = xr.open_dataset(res['nc'])
    energy_vars = [v for v in ds.variables if 'energy' in v or v.startswith(('particle_', 'dedt_proj', 'drive_', 'diss_', 'streaming_', 'mirror_', 'drifts_', 'nonlinearity_', 'collisions_', 'field_'))]
    assert not any(('kxkyz' in v or 'vmu' in v) for v in energy_vars), \
        f'free-energy NetCDF vars leaked when off: {energy_vars}'
    ds.close()

#-------------------------------------------------------------------------------
@pytest.mark.parametrize('input_file,term', GATE_TERMS, ids=[g[0].replace('energy_', '').replace('_gate.in', '') for g in GATE_TERMS])
def test_missing_term_gating(input_file, term, stella_version):
    """A term in the time advance but absent from the budget disables the
    diagnostic with a warning, writes no .energy file or energy NetCDF
    variables, and the run completes."""
    res = run_case_capture(input_file, input_file.replace('.in', ''), stella_version)
    warning = f'WARNING: the free-energy diagnostic does not include {term}'
    assert warning in res['stdout'], \
        f'gate warning for {term!r} missing from stdout:\n{res["stdout"][-2000:]}'
    assert not res['energy'].exists(), \
        f'.energy file should not be produced for the {term} gate.'
    assert res['out'].exists(), 'the gated run did not write its .out time trace.'
    data = np.loadtxt(res['out'], skiprows=2)
    assert np.all(np.isfinite(data[:, 2])), 'the gated run produced a non-finite |phi|^2.'
    ds = xr.open_dataset(res['nc'])
    energy_vars = [v for v in ds.variables if 'energy' in v or v.startswith(('particle_', 'dedt_proj', 'drive_', 'diss_', 'streaming_', 'mirror_', 'drifts_', 'nonlinearity_', 'collisions_', 'field_'))]
    assert not any(('kxkyz' in v or 'vmu' in v) for v in energy_vars), \
        f'free-energy NetCDF vars leaked past the {term} gate: {energy_vars}'
    ds.close()

#-------------------------------------------------------------------------------
def test_zonal_mbr_implicit_probe_record(stella_version):
    """Zonal MBR with implicit streaming/mirror: the probe columns are recorded,
    not sign-asserted. The MBR field-energy correction is in E_chi; the total
    identity is checked by the same projection identity as every base case."""
    res = run_case('energy_adiabatic_mbt_zonal.in', 'adiabatic_mbt_zonal', stella_version)
    assert res['energy'].exists(), '.energy file not produced for zonal MBR.'
    a = np.loadtxt(res['energy'], comments='#')
    assert np.all(np.isfinite(a))
    assert np.allclose(a[:, 7], np.sum(a[:, 8:18], axis=1), atol=1e-12)
    W = a[-1, 3]
    print(f'  zonal MBR implicit: streaming/W = {a[-1,15]/W:.3e}, '
          f'mirror/W = {a[-1,16]/W:.3e}, W_total = {W:.6e}')

#-------------------------------------------------------------------------------
def test_zonal_mbr_explicit_endpoint_record(stella_version):
    """Fully explicit zonal MBR: record the endpoint gap at dt and dt/2. No
    dt-ratio assertion; only finiteness and the projection identity."""
    deck = (pathlib.Path(__file__).parent / 'energy_adiabatic_mbt_zonal.in').read_text()
    explicit = deck.replace("""  explicit_algorithm = 'rk2'
  fully_explicit = .true.
/""","""  explicit_algorithm = 'rk2'
  fully_explicit = .true.
  stream_implicit = .false.
  mirror_implicit = .false.
  drifts_implicit = .false.
/""")
    gaps = {}
    for key, dt, nstep in (('mbr_zonal_d1', 0.005, 12), ('mbr_zonal_d2', 0.0025, 24)):
        text = explicit.replace('nstep = 10', f'nstep = {nstep}').replace('delt = 0.01', f'delt = {dt}')
        res = run_generated_case(text, key, stella_version)
        a = np.loadtxt(res['energy'], comments='#')
        assert np.all(np.isfinite(a)), f'{key}: non-finite .energy value'
        assert np.allclose(a[:, 7], np.sum(a[:, 8:18], axis=1), atol=1e-12), \
            f'{key}: dedt_projected is not the sum of the term columns'
        gap = a[-1, 6] - a[-1, 7]
        gaps[key] = gap
        print(f'  {key}: t = {a[-1,0]:.3f}, gap = {gap:.6e}, '
              f'gap/dedt = {gap/a[-1,6]:.6e}')
    print(f'  zonal MBR endpoint gap ratio (recorded, not asserted) = '
          f'{gaps["mbr_zonal_d1"]/gaps["mbr_zonal_d2"]:.4f}')

#-------------------------------------------------------------------------------
@pytest.mark.parametrize('on_key,on_file,off_key,off_file', NO_PERT_PAIRS, ids=[p[0] for p in NO_PERT_PAIRS])
def test_write_energy_does_not_change_simulation(on_key, on_file, off_key, off_file, stella_version):
    """Turning the free-energy diagnostic on must not change the simulation.

    The off twin has no &diagnostics_energy namelist, so the two runs differ
    only in write_energy. The full `.out` time trace must be byte-identical,
    and the |phi|^2 column must match exactly. Covers kinetic/default_off and
    the explicit-collision pair; the nonlinear dt-change pair has its own test.
    """
    on = run_case(on_file, on_key, stella_version)
    off = run_case(off_file, off_key, stella_version)
    on_out = pathlib.Path(str(on['dir'])) / on_file.replace('.in', '.out')
    off_out = pathlib.Path(str(off['dir'])) / off_file.replace('.in', '.out')
    assert on_out.exists() and off_out.exists(), 'missing .out time traces'
    assert on_out.read_bytes() == off_out.read_bytes(), \
        f'write_energy on/off changed the .out time trace ({on_file})'

    a = np.loadtxt(on_out, skiprows=2)
    b = np.loadtxt(off_out, skiprows=2)
    assert np.array_equal(a[:, 2], b[:, 2]), \
        f'write_energy on/off changed |phi|^2 ({on_file})'

#-------------------------------------------------------------------------------
def test_hyper_terms_nonzero(result):
    """With hyper_dissipation, hyp_vpa, hyp_zed and D_hyper switched on, the
    diss_vpa/diss_zed/diss_perp columns (11-13) are nonzero and the projection
    identity still holds."""
    if result['name'] not in ('hyper', 'hyper_salpha'):
        pytest.skip('hyper terms are only switched on in the hyper cases')
    data = np.loadtxt(result['energy'], dtype='float', comments='#')
    for col, name in ((11, 'diss_vpa'), (12, 'diss_zed'), (13, 'diss_perp')):
        assert np.any(np.abs(data[:, col]) > 0.0), f'{name} is identically zero'
    assert np.allclose(data[:, 7], np.sum(data[:, 8:18], axis=1), atol=1e-12), \
        'projection identity does not close with the hyper terms on'

#-------------------------------------------------------------------------------
def test_hyper_salpha_uses_the_shared_ksqr_model(stella_version):
    """The two hyper decks differ only in use_physical_ksqr, so diss_perp must
    differ: the diagnostic has to use the same k_perp^2 model as the advance."""
    a = run_case('energy_hyper.in', 'hyper', stella_version)
    b = run_case('energy_hyper_salpha.in', 'hyper_salpha', stella_version)
    da = np.loadtxt(a['energy'], dtype='float', comments='#')
    db = np.loadtxt(b['energy'], dtype='float', comments='#')
    assert not np.allclose(da[:, 13], db[:, 13], rtol=1e-12, atol=0.0), \
        'diss_perp is identical for use_physical_ksqr true/false'

#-------------------------------------------------------------------------------
def test_exact_zero_guards(stella_version):
    """When drive/drifts/streaming/mirror/hyper are off, the corresponding term
    columns (cols 9..18) are exactly 0 and the projection identity still closes."""
    res = run_case(SPECIAL_FILES['exact_zero'], 'exact_zero', stella_version)
    data = np.loadtxt(res['energy'], dtype='float', comments='#')
    # cols 9..18 are the 10 term columns (drive...nonlinearity). The exact-change
    # columns (4..7) are not terms and need not be zero.
    assert np.all(data[:, 8:18] == 0.0), 'off term columns should be exactly zero.'
    # identity still closes
    assert np.allclose(data[:, 7], np.sum(data[:, 8:18], axis=1), atol=1e-12)

#-------------------------------------------------------------------------------
def test_ascii_only_path(stella_version):
    """write_energy on but kxkyz/vmu off -> '.energy' written, no energy NetCDF vars."""
    res = run_case(SPECIAL_FILES['ascii_only'], 'ascii_only', stella_version)
    assert res['energy'].exists(), '.energy file not produced.'
    data = np.loadtxt(res['energy'], dtype='float', comments='#')
    assert data.shape[1] == 18
    ds = xr.open_dataset(res['nc'])
    energy_vars = [v for v in ds.variables if 'kxkyz' in v or 'vmu' in v or 'particle_energy' in v or 'field_energy' in v]
    assert not energy_vars, f'free-energy NetCDF vars should be absent, got {energy_vars}'
    ds.close()


def test_xy_only_without_kxkyz(stella_version):
    """write_energy_xy on but kxkyz/vmu off -> only the real-space maps exist."""
    res = run_case(SPECIAL_FILES['xy_only'], 'xy_only', stella_version)
    assert res['energy'].exists(), '.energy file not produced.'
    data = np.loadtxt(res['energy'], dtype='float', comments='#')
    assert data.shape[1] == 18
    ds = xr.open_dataset(res['nc'])
    try:
        xy_vars = [v for v in ds.variables if v.endswith('_xy_z')]
        assert xy_vars, 'no real-space energy variables produced'
        for v in xy_vars:
            assert np.all(np.isfinite(ds[v].values)), f'non-finite values in {v}'
        assert not any(v.endswith(('_kxkyz', '_vmu')) for v in ds.variables), \
            'kxkyz/vmu energy variables should be absent when their switches are off'
    finally:
        ds.close()


#-------------------------------------------------------------------------------
def test_real_space_energy_density(result):
    """The unfolded real-space densities integrate back to the .energy columns.

    Requires the xy case (energy_xy.in). The stored arrays exclude dV/V and
    1/(nx*ny); those factors are applied here, exactly as in the Fortran
    runtime check.
    """
    if result['name'] not in ('xy', 'mode_single_prec'):
        pytest.skip('real-space energy output is only enabled in the xy cases')

    ds = xr.open_dataset(result['nc'])
    try:
        for name in ('field_energy_xy_z', 'particle_energy_xy_z', 'x', 'y', 'nx', 'ny'):
            assert name in ds.variables, f'NetCDF var {name} missing.'

        fxy = ds['field_energy_xy_z']
        pxy = ds['particle_energy_xy_z']
        assert set(fxy.dims) == {'x', 'y', 'zed', 'tube', 't'}
        assert set(pxy.dims) == {'x', 'y', 'zed', 'tube', 'species', 't'}

        nx = ds.sizes['x']
        ny = ds.sizes['y']
        dV = ds['dVolume'].isel(alpha=0, kx=0)  # (zed,); replicated over kx
        V = float(dV.sum())
        data = np.loadtxt(result['energy'], dtype='float', comments='#')
        assert fxy.sizes['t'] == data.shape[0], (
            f"t dimension {fxy.sizes['t']} != .energy rows {data.shape[0]}"
        )

        Hf = (fxy * dV).sum(dim=('x', 'y', 'zed', 'tube')) / (nx * ny * V)
        Hp = (pxy * dV).sum(dim=('x', 'y', 'zed', 'tube', 'species')) / (nx * ny * V)

        assert np.allclose(Hf.values, data[:, 2], rtol=1e-4, atol=1e-12), (
            f"field xy integral != .energy col 3: max rel err "
            f"{np.max(np.abs(Hf.values - data[:, 2])) / np.max(np.abs(data[:, 2]))}"
        )
        assert np.allclose(Hp.values, data[:, 1], rtol=1e-4, atol=1e-12), (
            f"particle xy integral != .energy col 2: max rel err "
            f"{np.max(np.abs(Hp.values - data[:, 1])) / np.max(np.abs(data[:, 1]))}"
        )
        # The field density is 0.5*Re[phi* Lambda phi] with a k-dependent
        # Lambda, so it is not guaranteed non-negative pointwise; its volume
        # integral is the invariant. The g-form particle density is a sum of
        # |g|^2 and must be non-negative.
        assert np.nanmin(pxy.values) >= -1e-12
    finally:
        ds.close()

#-------------------------------------------------------------------------------
#                     Real-space maps of the energy terms
#-------------------------------------------------------------------------------
REAL_SPACE_TERM_COLUMNS = {
    'drive_xy_z': 'drive',
    'collisions_xy_z': 'collisions',
    'diss_vpa_xy_z': 'diss_vpa',
    'diss_zed_xy_z': 'diss_zed',
    'diss_perp_xy_z': 'diss_perp',
    'nonlinearity_xy_z': 'nonlinearity',
    'streaming_xy_z': 'streaming',
    'mirror_xy_z': 'mirror',
    'drifts_xy_z': 'drifts',
}

def test_real_space_energy_terms(result):
    """Every term map integrates back to its .energy column.

    Each map is the local product Re[T(x,y) h*(x,y)] with the same velocity
    weights as the kxkyz array; it is NOT the IFFT of the per-mode array.
    """
    if result['name'] not in ('xy', 'mode_single_prec'):
        pytest.skip('real-space term maps are only enabled in the xy cases')

    ds = xr.open_dataset(result['nc'])
    try:
        data = np.loadtxt(result['energy'], dtype='float', comments='#')
        header = open(result['energy']).readline().split('#')[1].split()
        col = {name: i for i, name in enumerate(header)}
        nx = ds.sizes['x']
        ny = ds.sizes['y']
        dV = ds['dVolume'].isel(alpha=0, kx=0).values  # (zed,)
        V = float(dV.sum())
        w = dV[None, None, None, :, None, None]

        for var, cname in REAL_SPACE_TERM_COLUMNS.items():
            assert var in ds.variables, f'NetCDF var {var} missing.'
            var_da = ds[var]
            assert set(var_da.dims) == {'x', 'y', 'zed', 'tube', 'species', 't'}
            got = (var_da.values * w).sum(axis=(1, 2, 3, 4, 5)) / (nx * ny * V)
            want = data[:, col[cname]]
            # Some terms cancel strongly in the volume integral (e.g. drifts is
            # ~1e-21 while its local values are ~1e-4). The integral is then
            # only meaningful down to the round-off of the L1 norm of the map.
            l1 = (np.abs(var_da.values) * w).sum(axis=(1, 2, 3, 4, 5)) / (nx * ny * V)
            roundoff = 1e-5 if var_da.dtype == np.float32 else 1e-11
            atol = roundoff * np.max(l1)
            assert np.allclose(got[1:], want[1:], rtol=1e-4, atol=atol), \
                f'{var} integral != .energy column {cname}: ' \
                f'max abs diff {np.max(np.abs(got[1:] - want[1:]))}'

        # dH/dt is the sum of the term maps (linear identity, no extra FFTs).
        total = sum(ds[v].values for v in REAL_SPACE_TERM_COLUMNS)
        dedt = ds['dedt_projected_xy_z'].values
        scale = np.max(np.abs(total))
        assert np.allclose(dedt, total, rtol=1e-4, atol=1e-6 * scale), \
            'dedt_projected_xy_z is not the sum of the term maps'
    finally:
        ds.close()

#-------------------------------------------------------------------------------
def test_energy_precision(stella_version):
    """energy_precision selects the on-disk dtype, halves the file size and does
    not change the computed .energy columns."""
    double = run_case('energy_xy.in', 'xy', stella_version)
    single = run_case('energy_single.in', 'mode_single_prec', stella_version)

    dsd = xr.open_dataset(double['nc'])
    dss = xr.open_dataset(single['nc'])
    try:
        names = [v for v in dsd.variables if v.endswith(('_kxkyz', '_vmu', '_xy_z'))]
        assert names, 'no energy arrays found in the double-precision file'
        for v in names:
            assert dsd[v].dtype == np.float64, f'{v} should be float64'
        for v in dss.variables:
            if v.endswith(('_kxkyz', '_vmu', '_xy_z')):
                assert v in names, f'{v} missing from the double-precision file'
                assert dss[v].dtype == np.float32, f'{v} should be float32'
        assert dsd.attrs.get('energy_precision') == 'double'
        assert dss.attrs.get('energy_precision') == 'single'
    finally:
        dsd.close()
        dss.close()

    # The switch only affects storage: the ascii columns are bit-identical.
    a = np.loadtxt(double['energy'], dtype='float', comments='#')
    b = np.loadtxt(single['energy'], dtype='float', comments='#')
    assert np.array_equal(a, b), 'energy_precision changed the .energy columns'

    assert os.path.getsize(single['nc']) < 0.6 * os.path.getsize(double['nc']), \
        'single-precision file is not smaller than expected'
