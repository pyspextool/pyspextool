"""
PySpexTool is a package intended to contain core functionality and some
common tools needed for performing reduction for SpeX instrument in
Python.
"""

import logging
from importlib.metadata import PackageNotFoundError, version

# Version (must come before the subpackage imports, which may use it).
try:
    __version__ = version("pyspextool")
except PackageNotFoundError:  # package is not installed
    __version__ = "unknown"
    _version_missing = True
else:
    _version_missing = False

# Logger.  All pyspextool modules use "pyspextool" or "pyspextool.<module>"
# loggers, so configuring the "pyspextool" logger here controls them all.
# To see debug messages:  logging.getLogger("pyspextool").setLevel(logging.DEBUG)
logger = logging.getLogger("pyspextool")
if not logger.handlers:
    _handler = logging.StreamHandler()
    _handler.setFormatter(logging.Formatter("%(levelname)s: %(message)s"))
    logger.addHandler(_handler)
    logger.propagate = False  # avoid duplicate output via the root logger
logger.setLevel(logging.INFO)

if _version_missing:
    logger.warning(
        "pyspextool is not installed, so its version is unknown. "
        "Run `uv sync` (or `pip install -e .`) to install it."
    )

from . import extract 
from . import combine
from . import telluric
from . import merge
from pyspextool.setup_utils import pyspextool_setup
#import sys
#sys.ps1 = "pyspextool> "
