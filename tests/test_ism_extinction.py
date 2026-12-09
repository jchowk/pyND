"""
Regression tests for the Cardelli, Clayton & Mathis (1989, ApJ, 345, 245)
extinction curve in pyND.ism.

The band-by-band checks compare ccm_extinct() against ccm_filters(), whose
a, b coefficients are taken directly from CCM89 Table 3, so the two
implementations are independent.
"""
import numpy as np
import pytest

from pyND.ism import ccm_extinct, ccm_filters

# Effective wavelengths [Angstrom] used for CCM89 Table 3. U and B are
# matched only to ~1% because the tabulated values depend on the exact
# effective wavelength adopted.
BAND_WAVELENGTHS = {'U': 3650., 'B': 4400., 'V': 5500., 'R': 7000.,
                    'I': 9000., 'J': 12500., 'H': 16000., 'K': 22000.}


@pytest.mark.parametrize('rv', [2.5, 3.1, 5.0])
@pytest.mark.parametrize('band', list(BAND_WAVELENGTHS))
def test_matches_ccm_table3(band, rv):
    """A_lambda/A_V agrees with the CCM89 Table 3 broadband values."""
    expected = ccm_filters(av=1., rv=rv)[band][0]
    assert ccm_extinct(BAND_WAVELENGTHS[band], av=1., rv=rv) == pytest.approx(expected, rel=0.015)


def test_v_band_normalization():
    """By construction a(x)=1, b(x)~0 at x=1.82, so A_lambda = A_V at V."""
    assert ccm_extinct(1.e4 / 1.82, av=2.5) == pytest.approx(2.5, abs=1e-3)


@pytest.mark.parametrize('x_boundary', [1.1, 3.3, 5.9, 8.0])
def test_continuity_at_branch_boundaries(x_boundary):
    """The piecewise CCM fits join (nearly) continuously between regimes.

    The UV F_a coefficient error (-0.4473 instead of -0.04473) produced a
    jump of ~1.3 in A_lambda/A_V at x = 8 micron^-1.
    """
    eps = 1e-6
    below = ccm_extinct(1.e4 / (x_boundary - eps))
    above = ccm_extinct(1.e4 / (x_boundary + eps))
    assert below == pytest.approx(above, abs=0.01)


def test_fuv_value():
    """A(1300)/A_V for R_V=3.1 from CCM89 eqns 4a,b (x = 7.692 micron^-1)."""
    assert ccm_extinct(1300., rv=3.1) == pytest.approx(3.127, abs=0.002)


def test_array_matches_scalar():
    """Array input gives the same values as element-by-element scalar input.

    Previously, an element with no matching regime silently reused the
    coefficients of the preceding element.
    """
    lam = np.array([1300., 2175., 5500., 20000.])
    out = ccm_extinct(lam)
    assert isinstance(out, np.ndarray)
    assert out.shape == lam.shape
    np.testing.assert_allclose(out, [ccm_extinct(l) for l in lam])


def test_scalar_returns_float():
    assert isinstance(ccm_extinct(5500.), float)


def test_av_scaling():
    lam = [1500., 4400., 12500.]
    np.testing.assert_allclose(ccm_extinct(lam, av=3.), 3. * ccm_extinct(lam, av=1.))


@pytest.mark.parametrize('lam', [800., 4.e4])
def test_out_of_range_is_nan(lam):
    """Wavelengths outside 0.3 <= x <= 11 micron^-1 return NaN."""
    assert np.isnan(ccm_extinct(lam))
