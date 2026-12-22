"""Tests of log-space column density averages, sums, and saturation corrections."""
import numpy as np
import pytest

from pyND.absorption import correct_saturation, logmean, sum_components


@pytest.mark.parametrize('straight', [True, False])
def test_logmean_equal_values(straight):
    """The error in the mean of N equal measurements is sigma/sqrt(N)."""
    val, err = logmean([14.] * 4, [0.1] * 4, verbose=False, return_straight=straight)
    assert val == pytest.approx(14.)
    assert err == pytest.approx(0.05)


def test_logmean_straight_unequal_values():
    val, err = logmean([14., 14.3], [0.05, 0.1], verbose=False, return_straight=True)
    N = 10.**np.array([14., 14.3])
    sig = N * np.array([0.05, 0.1]) * np.log(10.)
    assert val == pytest.approx(np.log10(N.mean()))
    assert err == pytest.approx(np.hypot(*sig) / 2. / N.mean() / np.log(10.))


def test_sum_components():
    val, err = sum_components([14., 14.], [0.1, 0.1], printresults=False)
    assert val == pytest.approx(14.301, abs=1e-3)
    assert err == pytest.approx(0.1 / np.sqrt(2.), abs=1e-3)


def test_correct_saturation_warns_if_reversed(capsys):
    expected = correct_saturation([14., 14.05], [0.02, 0.03], printresults=False)
    assert capsys.readouterr().out == ''
    result = correct_saturation([14.05, 14.], [0.03, 0.02], printresults=False)
    assert 'difference is negative' in capsys.readouterr().out
    assert result == pytest.approx(expected)
