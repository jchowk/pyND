"""Tests of the virial overdensity and virial quantities."""
import numpy as np
import pytest
from astropy import cosmology

from pyND.gal._virial import deltavir, find_rvT
from pyND.gal.halos import virial_radius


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
