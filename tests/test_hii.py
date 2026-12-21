"""Test of direct line flux integration."""
import numpy as np
import pytest

from pyND.hii.hii import integrate_line_flux


def test_integrate_gaussian_line():
    wave = np.arange(6500., 6630., 0.5)
    flux = 10. * np.exp(-(wave - 6563.)**2 / 2. / 2.**2)
    total, err = integrate_line_flux(wave, flux, np.full_like(wave, 0.01), 6563., 15.)
    assert total == pytest.approx(10. * 2. * np.sqrt(2. * np.pi), rel=1e-3)
    assert err == pytest.approx(0.02 * total, rel=0.02)   # 2% systematic dominates
