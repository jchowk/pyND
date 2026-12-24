"""Tests of the COS exposure time and orbit estimates."""
from pathlib import Path

import numpy as np
import pytest
from astropy.table import Table

from pyND.hst import cos
from pyND.hst.cos import calc_orbits


def test_exposure_times_match_table():
    table = Table.read(Path(cos.__file__).parent / 'cos_g130m_g160m_snr10.csv')
    _, _, t130, t160 = calc_orbits(np.array(table['FUV']))
    np.testing.assert_allclose(t130, table['tg130m'], atol=0.051)
    np.testing.assert_allclose(t160, table['tg160m'], atol=0.051)


def test_exposure_time_interpolated_in_log_and_scaled_by_snr():
    t130 = calc_orbits(18.25)[2]
    assert t130 == pytest.approx(np.sqrt(5016.0157 * 8063.1400), abs=0.051)
    assert calc_orbits(18.25, snr=20)[2] == pytest.approx(4. * t130, abs=0.5)


def test_nan_outside_of_table():
    with pytest.warns(UserWarning, match='only tabulated'):
        result = np.array(calc_orbits(np.array([14., 18., 21.])))
    np.testing.assert_array_equal(np.isnan(result), [[True, False, True]] * 4)


def test_default_visibility_is_54_minutes():
    assert calc_orbits(19.) == calc_orbits(19., torbit=54.)


@pytest.mark.parametrize('fuvmag', [16., 17., 18., 19.5])
def test_overheads_by_hand(fuvmag):
    """21 min in the first orbit, 4 min in later ones (G130M); 1 min to change
    gratings, then 6 min in each new orbit (G160M)."""
    n130, n160, t130, t160 = calc_orbits(fuvmag, torbit=54)
    minutes = t130 / 60. + 21.
    assert n130 == pytest.approx((minutes + 4. * (minutes // 54)) / 54., abs=0.051)
    minutes = t160 / 60.
    assert n160 == pytest.approx((minutes + 6. * (minutes // 54) + 1.) / 54., abs=0.051)


def test_arrays_match_scalars():
    mags = np.array([16., 18., 19.5])
    np.testing.assert_allclose(np.transpose(calc_orbits(mags)),
                               [calc_orbits(m) for m in mags])
