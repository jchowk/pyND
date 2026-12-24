"""Tests of the heliocentric to LSR velocity shift."""
import astropy.units as u
import numpy as np
import pytest
from astropy.coordinates import LSRK, SkyCoord

from pyND.ism.ism import lsrvel

SIGHTLINES = [(0., 0.), (56., 22.), (120., -45.), (236., -22.), (300., 70.)]


def test_apex_antiapex_and_perpendicular():
    assert float(lsrvel(56., 22., silent=True)) == pytest.approx(20.)
    assert float(lsrvel(236., -22., silent=True)) == pytest.approx(-20.)
    assert float(lsrvel(146., 0., silent=True)) == pytest.approx(0., abs=1e-10)
    assert float(lsrvel(53., 25., mihalas=True, silent=True)) == pytest.approx(16.5)


@pytest.mark.parametrize('l, b', SIGHTLINES)
def test_close_to_astropy_lsrk(l, b):
    """Differs by up to 0.27 km/s because the apex is rounded to (56, 22)."""
    c = SkyCoord(l, b, frame='galactic', unit='deg').icrs
    at_rest = SkyCoord(c.ra, c.dec, distance=1. * u.kpc, pm_ra_cosdec=0. * u.mas / u.yr,
                       pm_dec=0. * u.mas / u.yr, radial_velocity=0. * u.km / u.s)
    expected = at_rest.transform_to(LSRK()).radial_velocity.to_value('km/s')
    assert float(lsrvel(l, b, silent=True)) == pytest.approx(expected, abs=0.3)
    assert float(lsrvel(c.ra.deg, c.dec.deg, radec=True, silent=True)) == \
        pytest.approx(float(lsrvel(l, b, silent=True)))
