"""
Tests of spec.resample: flux conservation, and treatment of NaN/inf pixels
(single pixels are interpolated; longer gaps are returned as fill_value).
"""
import numpy as np
import pytest

from pyND.spec import resample

pytestmark = pytest.mark.filterwarnings('ignore:NAN or INF in flux')

X = np.arange(0., 100.)
NEW = np.arange(10., 90.)


def test_flux_is_conserved():
    flux = np.exp(-(X - 50.)**2 / 2. / 5.**2)
    new = np.arange(10.3, 90., 2.7)
    assert np.sum(resample(new, X, flux)) * 2.7 == pytest.approx(flux.sum(), rel=1e-6)


@pytest.mark.parametrize('bad', [np.nan, np.inf])
@pytest.mark.parametrize('new', [NEW, np.arange(10.5, 90., 2.), np.arange(10.2, 90., 0.3)])
@pytest.mark.parametrize('order', [1, -1])
def test_single_bad_pixel_is_interpolated(bad, new, order):
    flux = 1. + 0.01 * X
    flux[50] = bad
    expected = resample(new, X, 1. + 0.01 * X)
    np.testing.assert_allclose(resample(new, X[::order], flux[::order]), expected)


def test_long_gap_is_nan_and_neighbors_are_untouched():
    flux = np.ones_like(X)
    flux[48:50] = np.nan
    out = resample(NEW, X, flux)
    np.testing.assert_array_equal(NEW[np.isnan(out)], [48., 49.])
    np.testing.assert_allclose(out[np.isfinite(out)], 1.)


def test_long_gap_uses_fill_value():
    flux = np.ones_like(X)
    flux[48:53] = np.nan
    out = resample(NEW, X, flux, fill_value=-99.)
    np.testing.assert_array_equal(NEW[out == -99.], np.arange(48., 53.))


def test_errors_flag_the_right_pixels():
    """A NaN pixel must not shift the flags of bad pixels that follow it."""
    flux, err = np.ones_like(X), np.full_like(X, 0.1)
    flux[50] = np.nan
    err[70] = 0.
    out, sig = resample(NEW, X, flux, err=err, do_sig=True)
    # First and last pixels are always flagged
    np.testing.assert_array_equal(NEW[sig == 0], [10., 50., 70., 89.])
    np.testing.assert_allclose(sig[sig > 0], 0.1)
    np.testing.assert_allclose(out, 1.)


def test_bad_pixel_flags_every_overlapping_new_pixel():
    err = np.full_like(X, 0.1)
    err[50] = 0.
    new = np.arange(40.125, 60., 0.25)
    sig = resample(new, X, np.ones_like(X), err=err, do_sig=True)[1]
    np.testing.assert_array_equal(new[1:-1][sig[1:-1] == 0],
                                  [49.625, 49.875, 50.125, 50.375])


def test_new_pixels_beyond_the_data_are_nan():
    new = np.arange(90.3, 105.)
    out = resample(new, X, np.ones_like(X))
    np.testing.assert_array_equal(np.isnan(out), new + 0.5 > 99.5)
    np.testing.assert_allclose(out[np.isfinite(out)], 1.)


def test_inputs_not_modified():
    flux, err = np.ones_like(X), np.full_like(X, 0.1)
    flux[50] = np.nan
    flux0, err0 = flux.copy(), err.copy()
    resample(NEW, X, flux, err=err, do_sig=True)
    np.testing.assert_array_equal(flux, flux0)
    np.testing.assert_array_equal(err, err0)


@pytest.mark.parametrize('fill_value', [None, 5.])
@pytest.mark.parametrize('new', [np.arange(48., 53.), np.arange(200., 210.)])
def test_grid_without_any_data_is_filled(new, fill_value):
    """New grid entirely within a gap, or entirely beyond the data."""
    flux = np.ones_like(X)
    flux[48:53] = np.nan
    out, sig = resample(new, X, flux, err=np.full_like(X, 0.1), do_sig=True,
                        fill_value=fill_value)
    np.testing.assert_array_equal(out, np.nan if fill_value is None else fill_value)
    np.testing.assert_array_equal(sig, 0.)
