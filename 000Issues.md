# pyND code review — known issues

Review date: 2026-12-08. Scope: package structure, test coverage, incomplete
modules, and correctness. Each item was found by reading the module, importing
every subpackage, running `pyflakes`, and calling the suspect functions in the
`main` environment (Python 3.13, NumPy 2, SciPy 1.16, astropy ≥ 6.1).

**Updated 2026-12-21:** items marked "Fixed 2026-12-21" below, with regression
tests.

**Overall (at the 2026-12-08 review):** every subpackage imports cleanly and the
test suite passes, but tests cover only `gbt` and `ism.ccm_extinct`. Several
functions crash when called, and one function gave silently wrong numbers until
PR #3.

---

## 1. Science errors (wrong numbers, no error raised)

### Fixed in PR #3 (commit `cdb05f0`)
- **`ism.ccm_extinct`** ([ism.py](pyND/ism/ism.py))
  - **UV F_a coefficient off by 10×:** it was −0.4473; CCM89 uses −0.04473.
    This affected only 1250 Å ≲ λ ≤ 1695 Å (5.9 ≤ x < 8 µm⁻¹), and the error
    grows toward shorter wavelengths. For R_V = 3.1, A(λ)/A_V was too low by
    53% at 1250 Å, 41% at 1300 Å, 22% at 1400 Å, 9% at 1500 Å and 2% at
    1600 Å. It was unaffected at λ ≥ 1695 Å and in the FUV branch below
    1250 Å.
  - **Optical polynomial a(y) wrong:** it used 0.17699y² and dropped the
    −0.50447y² term.
  - **No IR branch for x < 0.9 µm⁻¹:** a scalar input crashed; an array
    silently reused the previous element's coefficients.
  - **Prior FUV extinction corrections that used `ccm_extinct` should be
    revisited.**

### Fixed 2026-12-21
- **`spec.resample`** ([spec.py](pyND/spec/spec.py))
  - **Flux was too low next to NaN/inf pixels:** for a flat spectrum of 1, one
    NaN pixel gave 0.5 in two pixels, and five in a row gave 0.17 in six.
    Single bad pixels are now linearly interpolated; new pixels overlapping a
    longer gap are set to `fill_value` (NaN by default).
  - **Error flags were misplaced:** flags for bad-error pixels shifted by one
    pixel for each preceding NaN, and only one new pixel was flagged when
    several overlapped the bad one.
  - **Last pixel:** a new pixel straddling the red end of the data got a large
    negative flux. It is now `fill_value`.
  - **Previous results from `resample` on spectra with NaN pixels should be
    revisited.**
- **`GBTspec.columndensity`**
  - Descending velocities gave N(HI) with the wrong sign.
  - The mask was ignored. Single masked/NaN/inf pixels are now interpolated,
    with a warning; two or more in a row within the range return NaN, with a
    warning.
  - The pixel at the upper velocity limit was left out; both limits are now
    inclusive.
- **`absorption.logmean`:** the error on the "straight mean" was too large by a
  factor of N.
- **`gal.smhm_behroozi`, `smhm_shan`, `smhm_rodriguez` (and `smhm`):** integer
  stellar masses with a single redshift truncated the redshift to an integer
  (e.g., z = 0.5 → 0).

### Fixed 2026-12-24
- **`hst.cos.calc_orbits`:** orbit estimates were too low, by about 1 orbit in 7
  for G130M at FUV = 19.5 (for 50-minute orbits). Overheads in minutes were also divided by 60, the
  21-minute first-orbit overhead was never used, and the first reacquisition
  was skipped. The default visibility is now 54 minutes.
- **`hst.cos.exp_time_func`:** the 5th-order polynomial missed its own table by
  up to 13% for FUV < 17. It now interpolates log(time), and returns NaN outside
  the tabulated FUV = 15–20.
- **`absorption.sensitivity(return_results=True)`:** the EW limit was rounded to
  0.01 Å, so limits below 5 mÅ were returned as 0.

### Fixed 2026-12-24 (second round)
- **`analysis.solarabundance`:** returned −30 for every element if given a NumPy
  array of strings (or a table column) instead of a list.
- **`analysis.asymmetric_err_distribution`:** the fit depended on the units of the
  data (e.g., for values near 0.01 or 1e14 it stopped at the initial guess), and
  was poor for p84-p50 < p50-p16. It now also warns if the percentiles can't be
  matched.
- **`spec.vac_to_air`, `air_to_vac`:** were applied at any wavelength, shifting
  1550 Å by 0.6 Å and diverging near 1320 Å. Wavelengths below 2000 Å are now
  returned unchanged, following the usual convention.
- **`gal.smhm`, `smhm_rodriguez`:** the docstrings said M200c; the relation gives
  M_vir. The values are unchanged.

### Kept as is
- **`ism.lsrvel`:** the solar motion is toward (l, b) = (56, 22). astropy's LSRK
  frame uses 18h, +30° (B1900), or (56.2, 22.8), so the two differ by up to
  0.27 km/s.

### Still open
- **`gal.smhm_behroozi`:** check whether Behroozi+ (2010) gives M_vir rather than
  the M200c stated in the docstring.
- **`ism.ccm_filters`:** includes Hβ and Hα rows that aren't in CCM89
  Table 3. Their provenance should be documented.

---

## 2. Functions that crash when called

| Function / module | Failure |
|---|---|
| `hii.fit_lines_sherpa` | `output_table` is never defined; integrated fluxes are computed and thrown away. The [OII]3729 branch indexes `output_table[j-1]` by line index rather than table row. |
| `hii/hii_spec.py` | Half-written: `lilp` is undefined and the `@property` functions sit at module level, outside the class |

Unfinished code moved to the `development` branch (2026-12-24):
- `gbt/chdoppler.py`: partial IDL translation; about 30 undefined names
  (`baryvel`, `precess`, `_sys_dtor`, …).
- `gbt/veltovel.py`: undefined `light_speed`, `RADIO`, `OPTICAL`; duplicates
  `GBTspec.change_veldef`.
- `ism.kinedist`: marked "DO NOT USE". `dist`, `index` and `coords` are undefined,
  and its `rotcurve=False` argument hides the `rotcurve()` function.

Fixed 2026-12-21:
- `GBTspec.resample`: crashed on any spectrum with a NaN. It now shares
  `spec.resample`'s code.
- `import pyND.gbt`: failed on a clean install because `astroquery` wasn't a
  declared dependency.
- `pip install` failed on Linux: Poetry looked for a lowercase `pynd` folder. The
  package folder is now named explicitly in `pyproject.toml`.
- `GBTspec.from_ascii`: crashed with astroquery ≥ 0.4.8, which renamed SIMBAD's
  `RA`/`DEC` columns to `ra`/`dec` (in degrees), and returns an empty table for
  unknown objects.
- `ism.wham.get_spectrum`, `get_intensity`: broken import, swapped map axes, no
  longitude wrapping, and `silent` was ignored.
- `hii.integrate_line_flux`: used the removed `scipy.integrate.simps`.
- `gal.smhm_shan`: crashed at z > 1; now returns NaN there.
- `gal.smhm_tinker`: crashed on list and scalar inputs.
- `absorption.correct_saturation`: the reversed-lines warning was never printed.

Fixed 2026-12-24:
- `absorption.sensitivity`: crashed on unknown lines, on wavelengths that don't
  match a line, and with `instrument='other'`, which now also accepts
  `pixel_size` and `lsf_fwhm` instead of prompting.
- `hst.cos`: used `imp`, which Python 3.12 removed. `hst/` now has an
  `__init__.py`.
- `gal._virial.deltavir()`: crashed without a cosmology. The module also used
  astropy's deprecated `isiterable`.
- `spec.congrid`: every method crashed (Python 2 code). Enlarging an array also
  asked for points beyond its edges, which `linear` and `nearest` can't
  interpolate and `spline` filled with zeros; those now take the edge values.
- `absorption.get_line`, `get_fvals`, `sensitivity`: failed on a clean install
  because linetools needs `pkg_resources`, which setuptools 82 removed.
  pyND now supplies the one missing function while linetools loads
  (`absorption/_linelist.py`). Remove this once linetools stops using
  `pkg_resources`; a test will flag when that happens.

---

## 3. Tests

- Tests cover GBT VFRAME handling, the CCM extinction curve and, since
  2026-12-21, the fixes listed above (`gbt`, `spec.resample`, `absorption`,
  `gal.halos` input handling, `ism.wham`, `hii.integrate_line_flux`).
- Since the second round on 2026-12-24 they also cover `analysis`, `lsrvel`,
  the air/vacuum conversions, `rebin` and `virial_radius`.
- There is no coverage of `plotting`, and little of `hii`.
- The tests run on every pull request (`.github/workflows/tests.yml`, added
  2026-12-24).
- Good next candidate: `ism.rotcurve` against Clemens (1985).

---

## 4. Packaging and structure

- **Package size:** Poetry includes every tracked file under `pyND/` in the
  package. That's about 70 MB of WHAM FITS (`ism/data/`), the notebooks and
  images in `gal/Notebooks/` and `gbt/docs/`, a PDF, and test data. Consider
  moving notebooks and test data to `docs/`, and downloading and caching large
  survey data, for example with `astropy.utils.data.download_file`.
- **Abundance tables:**
  - `analysis/data/` has several overlapping tables (asplund2009, asplund2021,
    asplund, solarabundances, solarabundances_asplund20XX).
  - `solarabundance()` reads `solarabundances.fits` without saying which
    compilation it is.
  - The `best=` argument is unused.
- **Empty or missing `__init__.py`:**
  - `gal/__init__.py` contains only `#import .*`, so
    `from pyND.gal import smhm` fails.
  - `absorption/sim/` is an empty stub.
- **Root-level clutter:**
  - `FETCH_HEAD` is an empty file committed by accident.
  - `000EditableInstall` duplicates `Installation.md`.
  - `000ToDo` could become GitHub issues.
- **`pyproject.toml`:**
  - `python = ">=3.9"` is too low: `numpy>=2` needs at least 3.10, and 3.9 is
    end-of-life.
  - `license = "GPL"` should be an SPDX identifier, for example
    `GPL-3.0-or-later`.
  - There are no optional-dependency groups for `sherpa` (used by `hii`).
- **Leftover debug and interactive code:**
  - `import pdb` in `hii/hii.py`, `hii/hii_spec.py` and
    `ism/ism.py`.
  - Bare `except:` in `plotting/plotting.py` and `gbt/GBTspec.py`.
  - `input()` prompts inside library functions (`GBTspec.from_GBTIDL`,
    `absorption.sensitivity`).
