"""Tests of column density averages, sums, saturation corrections, and sensitivities."""
import astropy.units as u
import numpy as np
import pytest

from pyND.absorption import correct_saturation, logmean, sensitivity, sum_components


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


def _sensitivity(line, snr=50., fwhm=5., **kwargs):
    return sensitivity(line, snr, fwhm, return_results=True, **kwargs)


def test_sensitivity_known_line():
    _, wave, fval, ew, N = _sensitivity('CIV 1548', instrument='e140h')
    delta, lsf = 299792.458 / 228000., 299792.458 / 114000.
    expected = 3. * 5.e-6 * 1548.204 * np.sqrt(delta * np.hypot(5., lsf)) / 50.
    assert wave.to_value('AA') == pytest.approx(1548.204)
    assert ew.to_value('AA') == pytest.approx(expected, abs=1e-5)   # ~1 mA, not 0
    # Linear curve of growth
    assert N.to_value('cm-2') == pytest.approx(1.13e20 * expected / fval / 1548.204**2, rel=1e-2)


def test_sensitivity_unknown_name(capsys):
    assert _sensitivity('XX 1234') is None
    assert 'No line information' in capsys.readouterr().out


@pytest.mark.parametrize('wave_in', [1400., 1400. * u.angstrom, 140. * u.nm])
def test_sensitivity_wavelength_without_a_line(wave_in, capsys):
    _, wave, fval, ew, N = _sensitivity(wave_in)
    assert 'No f-value found' in capsys.readouterr().out
    assert wave.to_value('AA') == pytest.approx(1400.)
    assert ew.value > 0
    assert np.isnan(fval) and np.isnan(N.value)


def test_sensitivity_other_instrument(monkeypatch):
    expected = _sensitivity('CIV 1548', instrument='hires')
    lsf = 299792.458 / 45000.
    result = _sensitivity('CIV 1548', instrument='other', pixel_size=2., lsf_fwhm=lsf)
    assert result[4].value == pytest.approx(expected[4].value)
    # Prompts for anything that isn't given
    answers = iter(['2.', str(lsf)])
    monkeypatch.setattr('builtins.input', lambda prompt: next(answers))
    result = _sensitivity('CIV 1548', instrument='other')
    assert result[4].value == pytest.approx(expected[4].value)
