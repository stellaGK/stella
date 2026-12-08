################################################################################
#        Free-energy diagnostic restart regression                              #
################################################################################
# Run a fully explicit linear deck for 20 steps continuously, then for
# 10 steps followed by a restart for another 10 steps. The restarted '.energy'
# file appends the post-restart rows; they must reproduce the continuous run
# in all 18 columns. The first appended row must be a genuine finite difference
# from the reconstructed tstart baseline, not (H - 0)/(t + 1).
#
# Both restart-file modes are covered:
#   - energy_restart.in        : save_many = .true.
#   - energy_restart_single.in : save_many = .false.
# The decks live in this folder and are based on energy_closure_explicit.in.
################################################################################

import pytest
import pathlib
import subprocess
import numpy as np

# Package to run stella
module_path = str(pathlib.Path(__file__).parent.parent.parent / 'run_local_stella_simulation.py')
with open(module_path, 'r') as file: exec(file.read())

RESTART_STEP = 10
NSTEP = 20
NCOL = 18
# The rows after the restart start at this index (row 0 is t = tstart).
FIRST_AFTER = RESTART_STEP + 1

# The print-aware tolerances: the .energy ASCII stores 8 significant digits.
RTOL = 1e-6
ATOL = 1e-11
# The expected post-restart derivative is formed from two printed energies;
# dividing their 8-digit quantization by dt needs a looser derivative band.
RTOL_DEDT = 1e-5
ATOL_DEDT = 1e-9


@pytest.fixture(scope='session')
def stella_version(pytestconfig):
    return pytestconfig.getoption('stella_version')


def run_stella_capture(folder, input_file, stella_version):
    '''Run stella in <folder> and capture stdout so the restart step is visible.'''
    proc = subprocess.run(
        ['mpirun', '--oversubscribe', '-np', '1', str(get_stella_path(stella_version)), input_file],
        cwd=folder, capture_output=True, text=True, check=True)
    print(proc.stdout)
    return proc.stdout


def first_time_step_printed(stdout):
    '''Return the first time-step number printed by stella's time table.'''
    for line in stdout.splitlines():
        values = line.split()
        if len(values) == 4 and values[0].isdigit():
            return int(values[0])
    pytest.fail('Could not find a time-step table in stella stdout.')


def write_input(folder, input_file, text):
    folder.mkdir(parents=True, exist_ok=True)
    (folder / input_file).write_text(text)
    return folder / input_file


@pytest.mark.parametrize('input_file', ['energy_restart.in', 'energy_restart_single.in'])
def test_energy_rows_across_restart(input_file, tmp_path, stella_version):
    if stella_version != 'master':
        pytest.skip('Only implemented for the master branch of stella.')

    deck = (pathlib.Path(__file__).parent / input_file).read_text()
    stem = input_file.replace('.in', '')
    continuous_dir = tmp_path / 'continuous'
    restarted_dir = tmp_path / 'restarted'

    # Continuous run: NSTEP steps, one output row per step.
    write_input(continuous_dir, input_file, deck)
    run_stella_capture(continuous_dir, input_file, stella_version)
    continuous = np.loadtxt(continuous_dir / f'{stem}.energy', comments='#')

    # First leg: stop half way and save the restart files.
    first_leg = deck.replace(f'nstep = {NSTEP}', f'nstep = {RESTART_STEP}')
    write_input(restarted_dir, input_file, first_leg)
    run_stella_capture(restarted_dir, input_file, stella_version)

    # Restart: read the distribution and delt, continue to NSTEP.
    restart = deck.replace("initialise_distribution_option = 'default'",
                           "initialise_distribution_option = 'many'")
    restart = restart.replace('&time_step\n  delt =',
                              "&time_step\n  delt_option = 'check_restart'\n  delt =")
    write_input(restarted_dir, input_file, restart)
    stdout = run_stella_capture(restarted_dir, input_file, stella_version)
    first_step = first_time_step_printed(stdout)
    assert first_step > 0, 'the second leg did not restart (it started at step 0)'
    assert first_step == RESTART_STEP + 1, \
        f'restart began at step {first_step}, expected {RESTART_STEP + 1}'

    restarted = np.loadtxt(restarted_dir / f'{stem}.energy', comments='#')
    assert continuous.shape == restarted.shape == (NSTEP + 1, NCOL), \
        f'unexpected .energy shapes: continuous {continuous.shape}, restarted {restarted.shape}'
    assert np.allclose(restarted[:, 0], continuous[:, 0], atol=1e-12), \
        'the .energy time columns do not match'

    # Rows before the restart are from the first leg and must also match.
    assert np.allclose(restarted[:FIRST_AFTER], continuous[:FIRST_AFTER],
                       rtol=RTOL, atol=ATOL), \
        'the .energy rows before the restart differ from the continuous run'
    # The decisive check: all rows from the first appended row onward.
    assert np.allclose(restarted[FIRST_AFTER:], continuous[FIRST_AFTER:],
                       rtol=RTOL, atol=ATOL), \
        'the .energy rows after the restart differ from the continuous run'

    # The first appended row must be a genuine finite difference from tstart,
    # not the old (H - 0)/(t + 1) startup value.
    i = FIRST_AFTER
    dt = continuous[i, 0] - continuous[i - 1, 0]
    expected = np.array([
        (continuous[i, 1] - continuous[i - 1, 1]) / dt,
        (continuous[i, 2] - continuous[i - 1, 2]) / dt,
        (continuous[i, 3] - continuous[i - 1, 3]) / dt])
    assert np.all(np.isfinite(restarted[i, 4:7])), \
        'the first post-restart derivatives are not finite'
    assert np.allclose(restarted[i, 4:7], expected, rtol=RTOL_DEDT, atol=ATOL_DEDT), \
        f'first post-restart derivatives {restarted[i, 4:7]} != finite difference {expected}'
    bogus = restarted[i, 3] / (restarted[i, 0] + 1.0)
    assert not np.isclose(restarted[i, 6], bogus, rtol=1e-8, atol=1e-12), \
        'first post-restart dedt_total still looks like (H - 0)/(t + 1)'

    # The per-species files are appended to on restart and must keep a single
    # header, with one row per output step like the continuous run.
    species_files = sorted(restarted_dir.glob(f'{stem}.energy_species_*'))
    assert species_files, 'the restarted run wrote no per-species energy files'
    for path in species_files:
        lines = path.read_text().splitlines()
        n_header = sum(1 for line in lines if line.startswith('#'))
        n_rows = sum(1 for line in lines if line.strip() and not line.startswith('#'))
        assert n_header == 3, f'{path.name} has {n_header} header lines after the restart, expected 3'
        assert n_rows == NSTEP + 1, f'{path.name} has {n_rows} rows after the restart, expected {NSTEP + 1}'
        assert all(line.startswith('#') for line in lines[:3]), \
            f'{path.name} does not start with its header'

    print(f'  {input_file}: restart at t = {continuous[RESTART_STEP, 0]:.4f}, '
          f'{NSTEP - RESTART_STEP} appended rows match; first appended dedt_total = '
          f'{restarted[i, 6]:.6e}, expected {expected[2]:.6e}')
