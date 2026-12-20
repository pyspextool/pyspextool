import logging
import os
import shutil

import pytest

from pyspextool.pyspextoolerror import pySpextoolError
from pyspextool.setup_utils import pyspextool_setup

# Anchor to this file so the tests work from any working directory.
TEST_TOML_DIR = os.path.join(
    os.path.dirname(os.path.abspath(__file__)), "test_data", "toml"
)


# There are three cases.  1) The file exists and is correct,
# 2) the file exists but there is a typo inside, and 3) the file doesn't exist.


@pytest.fixture
def toml_dir(tmp_path):
    """An empty scratch directory for user toml files.

    Tests copy files into it, so nothing is ever written into the
    test_data submodule, even if a test fails part way through.
    """
    return str(tmp_path)


@pytest.fixture
def pyspextool_logger():
    """Restore the pyspextool logger's level and propagation after a test.

    pyspextool_setup() changes the logger level, and the logger does not
    propagate to the root logger (which is where caplog listens).
    """
    logger = logging.getLogger("pyspextool")
    level, propagate = logger.level, logger.propagate
    yield logger
    logger.setLevel(level)
    logger.propagate = propagate


def test_toml_good_user_file(toml_dir, pyspextool_logger):
    """Case 1: a correct user parameters.toml is accepted."""

    shutil.copy(
        os.path.join(TEST_TOML_DIR, "goodparameters.toml"),
        os.path.join(toml_dir, "parameters.toml"),
    )

    pyspextool_setup(instrument="spex", toml_path=toml_dir, verbose=False)


def test_toml_bad_user_file(toml_dir, pyspextool_logger):
    """Case 2: a user parameters.toml with a typo raises an error."""

    shutil.copy(
        os.path.join(TEST_TOML_DIR, "badparameters.toml"),
        os.path.join(toml_dir, "parameters.toml"),
    )

    with pytest.raises(pySpextoolError):
        pyspextool_setup(instrument="spex", toml_path=toml_dir, verbose=False)


def test_toml_no_user_file(toml_dir, pyspextool_logger, caplog):
    """Case 3: a missing user parameters.toml is fine and is logged."""

    # The pyspextool logger does not propagate, so let its records reach
    # caplog's handler on the root logger.
    pyspextool_logger.propagate = True

    # The message is logged at INFO while the toml files are loaded, which
    # happens *before* pyspextool_setup applies `verbose` to the logger.  So
    # the level left over from an earlier call (e.g. WARNING after a
    # verbose=False test) would suppress it.  Set the level explicitly.
    pyspextool_logger.setLevel(logging.INFO)

    pyspextool_setup(instrument="spex", toml_path=toml_dir, verbose=True)

    assert "There is no user toml file" in caplog.text
