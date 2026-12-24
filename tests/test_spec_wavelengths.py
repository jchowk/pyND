"""Tests of the air/vacuum wavelength conversions and rebin."""
import numpy as np
import pytest

from pyND.spec import air_to_vac, rebin, vac_to_air


@pytest.mark.parametrize('vacuum, air', [
    (4862.68, 4861.33),     # H-beta
    (5008.24, 5006.84),     # [O III]
    (6564.61, 6562.80),     # H-alpha
])
def test_known_lines(vacuum, air):
    assert vac_to_air(vacuum) == pytest.approx(air, abs=0.015)
    assert air_to_vac(air) == pytest.approx(vacuum, abs=0.015)


def test_round_trip():
    wave = np.linspace(2000., 25000., 500)
    np.testing.assert_allclose(air_to_vac(vac_to_air(wave)), wave, rtol=1e-7)


def test_rebin():
    """Averages groups of pixels, dropping an incomplete last group."""
    flux = np.arange(10.)
    np.testing.assert_allclose(rebin(flux, 3), [1., 4., 7.])
    np.testing.assert_allclose(rebin(flux, 5, estimator=np.sum), [10., 35.])
    np.testing.assert_allclose(rebin(np.array([flux, 2. * flux]), 3),
                               [[1., 4., 7.], [2., 8., 14.]])
