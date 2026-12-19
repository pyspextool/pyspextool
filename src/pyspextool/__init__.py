"""
PySpexTool is a package intended to contain core functionality and some
common tools needed for performing reduction for SpeX instrument in
Python.
"""

import logging
from importlib.metadata import PackageNotFoundError, version

from pyspextool import config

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
# Use set_log_level() (below) to change the level, e.g. set_log_level("debug").
logger = logging.getLogger("pyspextool")
if not logger.handlers:
    _handler = logging.StreamHandler()
    _handler.setFormatter(logging.Formatter("%(levelname)s: %(message)s"))
    logger.addHandler(_handler)
    logger.propagate = False  # avoid duplicate output via the root logger
logger.setLevel(logging.INFO)


def set_log_level(level):
    """
    Set the logging level for all of pyspextool.

    Parameters
    ----------
    level : str or int
        One of "debug", "info", "warning", "error", "critical" (case
        insensitive), or a `logging` level such as `logging.DEBUG`.

    Notes
    -----
    `pyspextool_setup(verbose=True)` is equivalent to "info",
    `verbose=False` to "warning", and `debug=True` to "debug".  Calling
    this after `pyspextool_setup` overrides that choice.
    """

    if isinstance(level, str):
        numeric = logging.getLevelName(level.upper())
        if not isinstance(numeric, int):
            raise ValueError(
                f"Unknown log level {level!r}; use debug, info, warning, "
                "error, or critical."
            )
        level = numeric

    logger.setLevel(level)

    # Let functions that re-apply the setup verbosity know to keep DEBUG.
    config.state["debug"] = level <= logging.DEBUG


if _version_missing:
    logger.warning(
        "pyspextool is not installed, so its version is unknown. "
        "Run `uv sync` (or `pip install -e .`) to install it."
    )

from . import combine, extract, merge, telluric
from pyspextool.setup_utils import pyspextool_setup

__all__ = [
    "__version__",
    "combine",
    "extract",
    "merge",
    "pyspextool_setup",
    "set_log_level",
    "telluric",
]
