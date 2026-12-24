"""Tests of the COS exposure time and orbit estimates."""
import numpy as np
import pytest

from pyND.hst.cos import calc_orbits


def test_exposure_times_near_tabulated_values():
    _, _, t130, t160 = calc_orbits(18.)
    assert t130 == pytest.approx(5016., rel=0.02)
    assert t160 == pytest.approx(7106., rel=0.02)
    assert calc_orbits(18., snr=20)[2] == pytest.approx(4. * t130, abs=0.5)


@pytest.mark.parametrize('fuvmag', [16., 17., 18., 19.5])
def test_overheads_by_hand(fuvmag):
    """21 min in the first orbit, 4 min in later ones (G130M); 1 min to change
    gratings, then 6 min in each new orbit (G160M)."""
    n130, n160, t130, t160 = calc_orbits(fuvmag, torbit=50)
    minutes = t130 / 60. + 21.
    assert n130 == pytest.approx((minutes + 4. * (minutes // 50)) / 50., abs=0.051)
    minutes = t160 / 60.
    assert n160 == pytest.approx((minutes + 6. * (minutes // 50) + 1.) / 50., abs=0.051)


def test_arrays_match_scalars():
    mags = np.array([16., 18., 19.5])
    np.testing.assert_allclose(np.transpose(calc_orbits(mags)),
                               [calc_orbits(m) for m in mags])
