"""
SHEPHARD: 
Sequence-based Hierarchical and Extendable Platform for High-throughput Analysis of Region of Disorder

Authors: Garrett M. Ginell & Alex S. Holehouse
Contact: (g.ginell@wustl.edu)

Holehouse Lab - Washington University in St. Louis
"""
from __future__ import annotations

import os
from shephard.proteome import Proteome

# the names that make up the public interface of the top-level package. Note
# SHEPHARD ships a py.typed marker, and for a typed package type checkers 
# (e.g. Pylance/pyright, or mypy --strict) treat a name imported into 
# __init__ as private unless it is listed here, so without this 
# 'from shephard import Proteome' is reported as an error
__all__ = ['Proteome', 'get_data', 'get_version']


# declared up front because versioningit is a build-time dependency, so it is
# usually not installed where a type checker runs, and the version would then
# be of an unknown type
__version__: str

# Generate _version.py if missing and in the Read the Docs environment
if os.getenv("READTHEDOCS") == "True" and not os.path.isfile('../src/shephard/_version.py'):   
    import versioningit            
    __version__ = versioningit.get_version('../')
else:
    from ._version import __version__

def get_version() -> str:
    """
    Returns the installed version of SHEPHARD.

    Returns
    -------
    str
        The SHEPHARD version string (e.g. '0.2.5').

    """
    return __version__

_ROOT = os.path.abspath(os.path.dirname(__file__))
def get_data(path: str) -> str:
    """
    Returns the absolute path to a file (or directory) in the data directory
    that ships with SHEPHARD. This is mostly useful for getting hold of the
    bundled test data, e.g. ``shephard.get_data('test_data/testset_1.fasta')``.

    Note that this function simply builds the path; it does not check that
    the file exists.

    Parameters
    ----------
    path : str
        Path relative to the SHEPHARD data directory.

    Returns
    -------
    str
        Absolute path to the requested file or directory.

    """
    return os.path.join(_ROOT, 'data', path)


