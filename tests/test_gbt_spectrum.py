"""
Tests of GBTspec.columndensity and GBTspec.resample, including bad pixels
(single pixels are interpolated; longer gaps are not), and of the SIMBAD
coordinate lookup in GBTspec.from_ascii.
"""
import sys
from pathlib import Path

import numpy as np
import pytest
from astropy.table import Table

from pyND.gbt.GBTspec import GBTspec

ASCII_FILE = (Path(__file__).parent.parent / 'pyND' / 'gbt' / 'docs' / 'data' /
              'HS0033+4300_GBT.dat')

V = np.arange(-200., 201.)
TB = np.exp(-V**2 / 2. / 20.**2)
N_TRUE = 1.823e18 * 20. * np.sqrt(2. * np.pi)


@pytest.mark.parametrize('order', [1, -1])
def test_columndensity_either_velocity_order(order):
    N = GBTspec(V[::order], TB[::order]).columndensity()
    assert N == pytest.approx(N_TRUE, rel=1e-4)


@pytest.mark.parametrize('order', [1, -1])
def test_columndensity_partial_range_independent_of_order(order):
    use = (V >= -30) & (V < 10)
    N = GBTspec(V[::order], TB[::order]).columndensity(vel_range=[-30, 10])
    assert N == pytest.approx(1.823e18 * TB[use].sum())


@pytest.mark.parametrize('how', ['nan', 'mask'])
def test_columndensity_interpolates_single_pixel(how):
    Tb, mask = TB.copy(), np.zeros(len(V), dtype=bool)
    if how == 'nan':
        Tb[200] = np.nan
    else:
        Tb[200], mask[200] = 50., True
    with pytest.warns(UserWarning, match='Interpolated over 1'):
        N = GBTspec(V, Tb, mask=mask).columndensity()
    assert N == pytest.approx(N_TRUE, rel=1e-4)


def test_columndensity_long_gap_is_nan():
    mask = np.zeros(len(V), dtype=bool)
    mask[200:202] = True
    with pytest.warns(UserWarning, match='consecutive bad pixels'):
        assert np.isnan(GBTspec(V, TB, mask=mask).columndensity())


def test_columndensity_ignores_bad_pixels_outside_range(recwarn):
    Tb = TB.copy()
    Tb[:20] = np.nan
    assert GBTspec(V, Tb).columndensity() == pytest.approx(N_TRUE, rel=1e-4)
    assert len(recwarn) == 0


@pytest.mark.filterwarnings('ignore:NAN or INF in flux')
def test_resample_with_nans():
    Tb = TB.copy()
    Tb[200] = np.nan        # v = 0: interpolated
    Tb[250:253] = np.nan    # v = 50-52: too long
    s = GBTspec(V, Tb)
    new = np.arange(-150., 151.)
    s.resample(new)
    np.testing.assert_array_equal(s.velocity, new)
    np.testing.assert_array_equal(new[s.mask], [50., 51., 52.])
    np.testing.assert_array_equal(np.isnan(s.Tb), s.mask)
    np.testing.assert_allclose(s.Tb[~s.mask], TB[50:351][~s.mask], atol=2e-3)


def test_resample_propagates_mask_to_all_overlapping_pixels():
    mask = V == 10.
    s = GBTspec(V, TB, mask=mask)
    new = np.arange(-50.5, 50.)
    s.resample(new)
    np.testing.assert_array_equal(new[s.mask], [9.5, 10.5])


@pytest.mark.skipif(not ASCII_FILE.exists(), reason='bundled GBT test data not present')
@pytest.mark.parametrize('result, expected', [
    (Table({'ra': [9.0958], 'dec': [43.2777]}), (9.0958, 43.2777)),
    (Table({'RA': ['00 36 23.0'], 'DEC': ['+43 16 40']}), (9.09583, 43.27778)),
    (Table({'ra': [], 'dec': []}), (None, None)),   # astroquery >= 0.4.8, not found
    (None, (None, None)),                           # older astroquery, not found
])
def test_from_ascii_simbad_formats(monkeypatch, result, expected):
    class FakeSimbad:
        @staticmethod
        def query_object(name):
            return result

    # pyND.gbt.GBTspec resolves to the class, so get the module from sys.modules
    monkeypatch.setattr(sys.modules[GBTspec.__module__], 'Simbad', FakeSimbad)
    s = GBTspec.from_ascii(ASCII_FILE)
    if expected[0] is None:
        assert s.meta['RA'] is None
    else:
        assert (s.meta['RA'], s.meta['DEC']) == pytest.approx(expected, abs=1e-4)
