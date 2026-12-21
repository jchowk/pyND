"""Tests of input handling in the stellar-to-halo mass relations."""
import numpy as np
import pytest

from pyND.gal.halos import smhm_behroozi, smhm_rodriguez, smhm_shan, smhm_tinker


def test_tinker_accepts_lists_and_scalars():
    from_list = smhm_tinker([10.5, 11., 9.], 0.5)
    np.testing.assert_allclose(from_list, smhm_tinker(np.array([10.5, 11., 9.]), 0.5))
    assert np.isnan(from_list[2])       # Outside of the fit domain
    assert smhm_tinker(11., 0.5) == pytest.approx(from_list[1])


def test_shan_beyond_z1_is_nan():
    assert np.isnan(smhm_shan(10.5, 1.5))
    out = smhm_shan([10.5, 10.5], [0.5, 1.5])
    assert np.isfinite(out[0]) and np.isnan(out[1])


@pytest.mark.parametrize('smhm', [smhm_behroozi, smhm_shan, smhm_rodriguez])
def test_single_redshift_with_integer_masses(smhm):
    """Integer masses must not truncate the redshift."""
    np.testing.assert_allclose(smhm([10, 11], 0.5), smhm([10., 11.], [0.5, 0.5]))
