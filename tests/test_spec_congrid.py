"""Tests of congrid, the equivalent of IDL's array resampling routine."""
import numpy as np
import pytest

from pyND.spec import congrid

METHODS = ['neighbour', 'nearest', 'linear', 'spline']


@pytest.mark.parametrize('method', METHODS)
@pytest.mark.parametrize('shape', [(8,), (6, 5), (4, 5, 6)])
def test_same_size_is_unchanged(method, shape):
    a = np.random.default_rng(1).normal(size=shape)
    np.testing.assert_allclose(congrid(a, shape, method=method), a, atol=1e-10)


@pytest.mark.parametrize('method', METHODS)
@pytest.mark.parametrize('centre', [True, False])
@pytest.mark.parametrize('minusone', [True, False])
@pytest.mark.parametrize('newdims', [(13, 9), (3, 2), (12, 2), (1, 1)])
def test_constant_array_stays_constant(method, centre, minusone, newdims):
    """Including at the edges when enlarging."""
    out = congrid(np.full((6, 5), 3.), newdims, method, centre, minusone)
    assert out.shape == newdims
    np.testing.assert_allclose(out, 3.)


def test_linear_by_hand():
    a = [1, 2, 3, 4]
    np.testing.assert_allclose(congrid(a, 8), [1., 1.25, 1.75, 2.25, 2.75, 3.25, 3.75, 4.])
    np.testing.assert_allclose(congrid(a, 2), [1.5, 3.5])
    np.testing.assert_allclose(congrid(a, 2, centre=False), [1., 3.])
    np.testing.assert_allclose(congrid(a, 7, centre=False, minusone=True),
                               [1., 1.5, 2., 2.5, 3., 3.5, 4.])


@pytest.mark.parametrize('method', ['neighbour', 'nearest'])
def test_nearest_enlarges_by_repeating_pixels(method):
    a = np.array([[1., 2.], [3., 4.]])
    np.testing.assert_array_equal(congrid(a, (4, 6), method=method),
                                  a.repeat(2, axis=0).repeat(3, axis=1))


@pytest.mark.parametrize('method', ['linear', 'spline'])
def test_each_axis_is_resampled_separately(method):
    x, y = np.arange(12.), np.arange(9.)
    plane = 2. * x[:, None] + 5. * y[None, :]
    expected = 2. * np.linspace(0., 11., 23)[:, None] + 5. * np.linspace(0., 8., 5)[None, :]
    out = congrid(plane, (23, 5), method=method, centre=False, minusone=True)
    if method == 'spline':
        # The spline assumes zero slope at the edges, so check only the middle.
        out, expected = out[8:-8, 2:3], expected[8:-8, 2:3]
    np.testing.assert_allclose(out, expected, atol=0.05 if method == 'spline' else 1e-10)


def test_spline_follows_smooth_curve():
    x = np.linspace(0., 2. * np.pi, 41)
    out = congrid(np.cos(x), 161, method='spline', centre=False, minusone=True)
    np.testing.assert_allclose(out, np.cos(np.linspace(0., 2. * np.pi, 161)), atol=1e-4)


def test_bad_input_returns_none(capsys):
    assert congrid(np.ones((3, 3)), (3,)) is None
    assert 'dimensions error' in capsys.readouterr().out
    assert congrid(np.ones(3), 3, method='cubic') is None
    assert 'Unrecognized interpolation' in capsys.readouterr().out
