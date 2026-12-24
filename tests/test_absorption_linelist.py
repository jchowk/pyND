"""
Tests that line lookups work whether or not pkg_resources is installed
(setuptools 82 removed it, but linetools <= 0.3.2 needs it). Each runs in a new
interpreter, since the workaround only acts when linetools is first imported.
"""
import subprocess
import sys

import pytest

HIDE_PKG_RESOURCES = """
import sys
class Hide:
    def find_spec(self, name, path=None, target=None):
        if name == 'pkg_resources':
            raise ModuleNotFoundError(name, name=name)
import importlib.util as util
_find_spec = util.find_spec
util.find_spec = lambda name, *a: None if name == 'pkg_resources' else _find_spec(name, *a)
sys.meta_path.insert(0, Hide())
"""

LOOKUP = """
import sys
from pyND.absorption import get_fvals, get_line
assert get_fvals('CIV 1548', wavelength=True) == (0.1899, 1548.204)
assert get_line('HI 1215')['name'] == 'HI 1215'
"""


def _run(code):
    result = subprocess.run([sys.executable, '-c', code], capture_output=True, text=True)
    assert result.returncode == 0, result.stderr


def test_lookup_with_installed_setuptools():
    _run(LOOKUP)


def test_lookup_without_pkg_resources():
    _run(HIDE_PKG_RESOURCES + LOOKUP + "assert 'pkg_resources' not in sys.modules\n")


def test_hidden_pkg_resources_breaks_linetools():
    """If this fails, linetools no longer needs the workaround: remove it."""
    with pytest.raises(AssertionError, match='pkg_resources'):
        _run(HIDE_PKG_RESOURCES + 'import linetools.lists.linelist\n')
