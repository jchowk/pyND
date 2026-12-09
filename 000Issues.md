# pyND code review — known issues

Review date: 2026-12-08. Scope: package structure, test coverage, incomplete
modules, and correctness. Each item was found by reading the module, importing
every subpackage, running `pyflakes`, and calling the suspect functions in the
`main` environment (Python 3.13, NumPy 2, SciPy 1.16, astropy ≥ 6.1).

**Overall:** every subpackage imports cleanly and the test suite passes, but
tests cover only `gbt` and `ism.ccm_extinct`. Several functions crash when
called, and one function gave silently wrong numbers until PR #3.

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

### Still open
- **`absorption.logmean`:** the error on the "straight mean" is
  `sqrt(Σσ²)`. It should be divided by N.
- **`gal.smhm` / `gal.smhm_rodriguez`:** the docstrings say they return
  log M200c, but Rodriguez-Puebla+ (2017) gives M_vir.
- **`gal.virial_radius` comment:** "Bryan & Norman (2008)" should be 1998.
- **`analysis.coveringfactor` docstring:** "at 60% confidence" should say 68%.
- **`ism.ccm_filters`:** includes Hβ and Hα rows that aren't in CCM89
  Table 3. Their provenance should be documented.

---

## 2. Functions that crash when called

| Function / module | Failure |
|---|---|
| `spec.congrid` (all methods) | Python 2 code: `[..] + range(..)`, `np.rank`, `range.append`. `neighbour` also fails on float indices. |
| `ism.wham.get_spectrum`, `get_intensity` | `import ism` → `ModuleNotFoundError` (should be a relative import) |
| `ism.wham.get_intensity` (also) | Indexes `[x, y]` on FITS data, which is `[y, x]`; no longitude wrapping |
| `ism.wham` (both functions) | `silent != None` is always true, so it always prints |
| `hst/cos.py` | `import imp` was removed in Python 3.12. The unused `over` term and the orbit-overhead arithmetic should also be checked. |
| `hii.integrate_line_flux` | `scipy.integrate.simps` was removed (use `simpson`) |
| `hii.fit_lines_sherpa` | `output_table` is never defined; integrated fluxes are computed and thrown away. The [OII]3729 branch indexes `output_table[j-1]` by line index rather than table row. |
| `hii/hii_spec.py` | Half-written: `lilp` is undefined and the `@property` functions sit at module level, outside the class |
| `gbt/chdoppler.py` | Partial IDL translation; about 30 undefined names (`baryvel`, `precess`, `_sys_dtor`, …) |
| `gbt/veltovel.py` | Undefined `light_speed`, `RADIO`, `OPTICAL`; duplicates `GBTspec.change_veldef` |
| `ism.kinedist` | Marked "DO NOT USE". `dist`, `index` and `coords` are undefined, and its `rotcurve=False` argument hides the `rotcurve()` function. |
| `gal.smhm_shan` | Any z > 1 → `UnboundLocalError` |
| `gal._virial.deltavir(cosmo=None)` | `cosmology.get_current()` no longer exists in astropy |
| `absorption.sensitivity` | An unknown line crashes (`NoneType` not subscriptable) before the "no f-value" branch. `instrument='other'` uses `input()` strings as numbers. |
| `absorption.correct_saturation` | `print, "..."` is IDL syntax, so the warning is never printed |
| `gal.smhm_tinker` | A list input fails on `logMstar <= ...`; needs `np.asarray` |

Lower-priority robustness issues:
- `spec.resample`: when the flux has NaN or inf pixels, the bad-pixel
  bookkeeping mixes filtered arrays (`var`) with unfiltered ones (`xxx`).
- `GBTspec.columndensity`: assumes ascending velocity and leaves out the
  upper-limit pixel.

---

## 3. Tests

- Tests exist only for GBT VFRAME handling (`tests/test_gbt_vframe.py`) and the
  CCM extinction curve (`tests/test_ism_extinction.py`, added in PR #3).
- There is no coverage of `absorption`, `analysis`, `spec`, `gal`, `plotting`
  or `hii`.
- `pytest` isn't declared as a dev dependency, and there's no CI workflow.
- Good next candidates:
  - The `coveringfactor` docstring examples
  - `air_to_vac` / `vac_to_air` round-trips
  - `sum_components` and `logmean` against hand calculations
  - `rebin` and `resample` flux conservation
  - `lsrvel` against astropy's LSR frame
  - `virial_radius` and `find_rvT` against their docstring values
  - `solarabundance` lookups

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
  - `hst/` has no `__init__.py`; it works only as a namespace package.
  - `absorption/sim/` is an empty stub.
- **Root-level clutter:**
  - `FETCH_HEAD` is an empty file committed by accident.
  - `000EditableInstall` duplicates `Installation.md`.
  - `000ToDo` could become GitHub issues.
- **`pyproject.toml`:**
  - `[tool.poetry.dev-dependencies]` is deprecated.
  - `python = ">=3.9"` is too low: `numpy>=2` needs at least 3.10, and 3.9 is
    end-of-life.
  - `license = "GPL"` should be an SPDX identifier, for example
    `GPL-3.0-or-later`.
  - There are no optional-dependency groups for `sherpa` (used by `hii`).
- **Leftover debug and interactive code:**
  - `import pdb` in `hii/hii.py`, `hii/hii_spec.py`, `gal/_virial.py` and
    `ism/ism.py`.
  - Bare `except:` in `plotting/plotting.py` and `gbt/GBTspec.py`.
  - `input()` prompts inside library functions (`GBTspec.from_GBTIDL`,
    `absorption.sensitivity`).
