"""
SHEPHARD: 
Sequence-based Hierarchical and Extendable Platform for High-throughput Analysis of Region of Disorder

Authors: Garrett M. Ginell & Alex S. Holehouse
Contact: (g.ginell@wustl.edu)

Holehouse Lab - Washington University in St. Louis
"""
import os
from shephard.proteome import Proteome


# Generate _version.py if missing and in the Read the Docs environment
if os.getenv("READTHEDOCS") == "True" and not os.path.isfile('../src/shephard/_version.py'):   
    import versioningit            
    __version__ = versioningit.get_version('../')
else:
    from ._version import __version__

def get_version():
    """
    Returns the installed version of SHEPHARD.

    Returns
    -------
    str
        The SHEPHARD version string (e.g. '0.2.5').

    """
    return __version__

_ROOT = os.path.abspath(os.path.dirname(__file__))
def get_data(path):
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


