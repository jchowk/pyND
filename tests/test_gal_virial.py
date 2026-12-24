"""Tests of the virial overdensity and virial quantities."""
import numpy as np
import pytest
from astropy import constants as c
from astropy import cosmology
from astropy import units as u

from pyND.gal._virial import deltavir, find_rvT
from pyND.gal.halos import calc_r200, virial_radius


def test_deltavir_default_cosmology():
    assert deltavir(0.5) == deltavir(0.5, cosmo=cosmology.default_cosmology.get())


def test_deltavir_einstein_de_sitter():
    """Bryan & Norman (1998): 18 pi^2 for Omega = 1."""
    EdS = cosmology.FlatLambdaCDM(H0=70., Om0=1., Tcmb0=0.)
    assert deltavir(0., cosmo=EdS) == pytest.approx(18. * np.pi**2)


def test_find_rvT_matches_virial_radius():
    masses, z = np.array([1e11, 1e12]), [0., 1.]
    r = find_rvT(masses, z, cosmo=cosmology.Planck15).r
    assert r.shape == (2, 2)
    for i, m in enumerate(masses):
        for j, zz in enumerate(z):
            expected = virial_radius(np.log10(m), zz, BryanNorman=True)
            assert r[i, j].to_value('kpc') == pytest.approx(expected.to_value('kpc'), abs=0.01)


@pytest.mark.parametrize('z', [0., 0.5, 2.])
def test_r200_from_hubble_parameter(z):
    """M = 100 H^2 R^3 / G for an overdensity of 200 relative to critical."""
    H = cosmology.Planck15.H(z)
    expected = ((c.G * 1e12 * u.M_sun / (100. * H**2))**(1. / 3.)).to_value('kpc')
    assert calc_r200(12., z).to_value('kpc') == pytest.approx(expected)
    assert virial_radius(12., z).to_value('kpc') == pytest.approx(expected)


def test_virial_radius_mean_density():
    ratio = virial_radius(12., 0.5, rhocrit=False) / virial_radius(12., 0.5)
    assert float(ratio) == pytest.approx(cosmology.Planck15.Om(0.5)**(-1. / 3.))


def test_virial_radius_coshalos():
    """COS-Halos: Bryan & Norman overdensity with the WMAP9 cosmology."""
    expected = find_rvT(1e12, 0.2, cosmo=cosmology.WMAP9).r.to_value('kpc')
    assert virial_radius(12., 0.2, COSHalos=True).to_value('kpc') == pytest.approx(expected, abs=0.01)
