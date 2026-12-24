"""Import of linetools' LineList that doesn't depend on the setuptools version."""


def _import_LineList():
    """Return linetools' LineList class.

    linetools (0.3.2 and earlier) uses pkg_resources.resource_filename to find
    its data files, but setuptools 82 removed pkg_resources. If it's missing,
    provide a stand-in for that function only while linetools is imported.

    TODO: Replace with a direct import once linetools stops using pkg_resources.
    """
    import sys
    import types
    from importlib.util import find_spec

    if 'linetools.lists.linelist' in sys.modules or find_spec('pkg_resources'):
        from linetools.lists.linelist import LineList
        return LineList

    def resource_filename(package, resource):
        import os
        return os.path.join(os.path.dirname(sys.modules[package].__file__),
                            *resource.split('/'))

    stand_in = types.ModuleType('pkg_resources')
    stand_in.resource_filename = resource_filename

    sys.modules['pkg_resources'] = stand_in
    try:
        from linetools.lists.linelist import LineList
    finally:
        # Don't let other packages mistake this for the real pkg_resources.
        del sys.modules['pkg_resources']

    return LineList
