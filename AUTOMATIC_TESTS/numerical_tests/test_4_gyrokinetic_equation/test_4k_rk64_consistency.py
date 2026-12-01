################################################################################
#                    RK6-4 consistency (unit test)                             #
################################################################################
# The RK6-4 (RK4M) tableau of arXiv:1403.7402 lists its coefficients to 7-8
# digits. With the paper's rounded final weight the weights summed to
# 0.99999989, so every step advanced by (1 - 1.1e-7) dt: a dt-independent
# consistency error that no self-convergence test can see (it is identical at
# every dt and cancels in the difference between runs). The final weight is
# therefore adjusted to 1 - (b1+b2+b3+b4+b5).
#
# This test checks that consistency condition directly, by reading the named
# weights from the source. It is the guard for the 1e-7 floor; the numerical
# test_4h regression and test_4i cross-scheme consistency test cannot see it.
################################################################################

import pathlib
import re


WEIGHT_NAMES = ['rk64_b1', 'rk64_b2', 'rk64_b3', 'rk64_b4', 'rk64_b5', 'rk64_b6']


def _source_file():
    # test_4_gyrokinetic_equation -> numerical_tests -> AUTOMATIC_TESTS -> repo
    return (pathlib.Path(__file__).parents[3] / 'STELLA_CODE' / 'gyrokinetic_equation'
            / 'gyrokinetic_equation_explicit.f90')


def _read_weights():
    text = _source_file().read_text()
    weights = {}
    for name in WEIGHT_NAMES:
        match = re.search(rf'\b{name}\s*=\s*([-+0-9.eEdD]+)', text)
        assert match is not None, f'Could not find the RK6-4 weight <{name}> in {_source_file()}'
        weights[name] = float(match.group(1).replace('d', 'e').replace('D', 'E'))
    return text, weights


def test_rk64_weights_sum_to_one():
    """The RK6-4 weights must satisfy the consistency condition sum(b) = 1."""
    _, weights = _read_weights()
    total = sum(weights.values())
    print('RK6-4 weights:', {name: weights[name] for name in WEIGHT_NAMES})
    print(f'sum(b) = {total:.17g}')
    assert abs(total - 1.0) < 1e-12, (
        f'The RK6-4 weights sum to {total:.17g}, not 1. Each step would advance '
        f'by (1 + {total - 1.0:.3e}) dt, which is a dt-independent consistency '
        f'error. Set the last weight to 1 - (b1+b2+b3+b4+b5).')


def test_rk64_last_weight_is_adjusted():
    """The final weight must equal 1 minus the sum of the first five."""
    _, weights = _read_weights()
    expected = 1.0 - sum(weights[name] for name in WEIGHT_NAMES[:5])
    assert abs(weights['rk64_b6'] - expected) < 1e-10, (
        f"rk64_b6 = {weights['rk64_b6']:.10g}, but 1 - (b1+...+b5) = {expected:.10g}.")


def test_rk64_weights_are_used_by_the_scheme():
    """The named weights must actually drive the final RK6-4 update."""
    text, _ = _read_weights()
    for name in ['rk64_b1', 'rk64_b2', 'rk64_b3', 'rk64_b4', 'rk64_b6']:
        assert text.count(name) >= 2, f'<{name}> is defined but not used in advance_explicit_rk64.'
