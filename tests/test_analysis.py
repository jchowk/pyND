"""Tests of covering factors, asymmetric errors, and solar abundances."""
import warnings

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.stats import skewnorm

from pyND.analysis import asymmetric_err_distribution, coveringfactor, solarabundance


# ---- coveringfactor
def test_coveringfactor_docstring_examples():
    np.testing.assert_allclose(coveringfactor(2, 50, quantiles=[0.16, 0.5, 0.84]),
                               [0.02708991, 0.05208753, 0.08837482], rtol=1e-6)
    np.testing.assert_allclose(coveringfactor(0, 48, confidenceRange=[0.8]),
                               [0.0021479, 0.01404628, 0.04590452], rtol=1e-5)


def test_coveringfactor_closed_form_for_no_hits():
    """With a flat prior and no hits in N trials, P(<f) = 1 - (1-f)^(N+1)."""
    assert coveringfactor(0, 48, quantiles=[0.9])[0] == pytest.approx(1. - 0.1**(1. / 49.))


def test_coveringfactor_integrates_binomial_likelihood():
    def likelihood(f):
        return f**7 * (1. - f)**5

    f84 = coveringfactor(7, 12, quantiles=[0.84])[0]
    assert quad(likelihood, 0, f84)[0] / quad(likelihood, 0, 1)[0] == pytest.approx(0.84)


@pytest.mark.parametrize('cr', [[0.68, 0.95], (0.68, 0.95), np.array([0.68, 0.95])])
def test_coveringfactor_confidence_ranges(cr):
    np.testing.assert_allclose(coveringfactor(5, 20, confidenceRange=cr),
                               coveringfactor(5, 20))


# ---- asymmetric_err_distribution
@pytest.mark.parametrize('scale', [1., 1.e-5, 1.e13])
@pytest.mark.parametrize('percentiles', [(9., 10., 11.2), (9., 10., 10.8), (9., 10., 11.)])
def test_asymmetric_err_matches_percentiles(percentiles, scale):
    p = np.array(percentiles) * scale
    with warnings.catch_warnings():
        warnings.simplefilter('error')
        samples, (mu, sigma, alpha) = asymmetric_err_distribution(*p, num_samples=50)
    assert len(samples) == 50
    np.testing.assert_allclose(skewnorm.ppf([0.16, 0.5, 0.84], alpha, loc=mu, scale=sigma),
                               p, atol=0.01 * scale)


def test_asymmetric_err_initial_guess_in_data_units():
    _, (mu, sigma, alpha) = asymmetric_err_distribution(9., 10., 11.2, x0=[10., 1., 2.])
    assert skewnorm.ppf(0.84, alpha, loc=mu, scale=sigma) == pytest.approx(11.2, abs=0.01)


def test_asymmetric_err_warns_if_too_asymmetric():
    with pytest.warns(UserWarning, match="doesn't match"):
        asymmetric_err_distribution(9., 10., 13.)


# ---- solarabundance
@pytest.mark.parametrize('elements', [
    ['O', 'Fe'], ('o', ' fe '), np.array(['O', 'Fe']), [8, 26], np.array([8, 26])])
def test_solarabundance_asplund2021(elements):
    np.testing.assert_allclose(solarabundance(elements), [8.69, 7.46])


@pytest.mark.parametrize('element', ['O', np.str_('O'), 8])
def test_solarabundance_single_element(element):
    abundance, err = solarabundance(element, error=True)
    assert (abundance[0], err[0]) == (8.69, 0.04)


def test_solarabundance_photospheric_and_meteoritic():
    assert solarabundance('S', photo=True)[0] == 7.12
    assert solarabundance('S', meteor=True)[0] == 7.15
    assert solarabundance('As')[0] == 2.30              # No photospheric value
    assert solarabundance('As', photo=True)[0] == -30.


def test_solarabundance_unknown_element():
    assert solarabundance('Xx')[0] == -30.
