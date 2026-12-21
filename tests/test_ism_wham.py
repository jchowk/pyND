"""Tests of the WHAM Sky Survey lookups against the survey's own pointings."""
from pathlib import Path

import numpy as np
import pytest
from astropy.io import fits

from pyND.ism import wham

DATA = Path(wham.__file__).parent / 'data'
SPECTRA = DATA / 'wham-ss-DR1-v161116-170316.fits.gz'
GRID = DATA / 'wham-ss-DR1-v161116-170316-int-grid.fits.gz'

pytestmark = pytest.mark.skipif(not (SPECTRA.exists() and GRID.exists()),
                                reason='WHAM data not present')


def test_intensity_map_matches_pointings():
    """The gridded map should reproduce the pointings it was interpolated from."""
    survey = fits.getdata(SPECTRA, 1)[::1000]
    grid = np.array([wham.get_intensity(float(l), float(b), silent=True)
                     for l, b in zip(survey['GAL-LON'], survey['GAL-LAT'])])
    ratio = grid / survey['INTEN']
    assert np.nanmedian(ratio) == pytest.approx(1., abs=0.05)
    assert np.nanmean(np.abs(ratio - 1.) < 0.25) > 0.8


def test_intensity_longitude_wrapping_and_poles():
    assert (wham.get_intensity(270., 10., silent=True) ==
            wham.get_intensity(-90., 10., silent=True))
    for l, b in [(180., 0.), (-180., 0.), (0., 90.), (360., -90.)]:
        wham.get_intensity(l, b, silent=True)


def test_spectrum_and_silent(capsys):
    vel, intensity, err = wham.get_spectrum(120., 30., silent=True)
    assert capsys.readouterr().out == ''
    assert len(vel) == len(intensity) == len(err)
    wham.get_spectrum(120., 30.)
    assert 'Pointing centered at' in capsys.readouterr().out
