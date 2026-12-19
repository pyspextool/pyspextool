from pyspextool.setup_utils import pyspextool_setup
import pytest
import os
import shutil
import logging
from pyspextool.pyspextoolerror import pySpextoolError

logger = logging.getLogger(__name__)

def test_toml(caplog):

    # Anchor to this file so the test works from any working directory.
    toml_path = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                             'test_data', 'toml')


# There are three cases.  1) The file exists and is correct, 
# 2) the file exists but there is a typo inside, and 3) the file doesn't exist.


# Case #1

    goodfile_path = os.path.join(toml_path, 'goodparameters.toml')
    userfile_path = os.path.join(toml_path, 'parameters.toml')

    shutil.copy(
        goodfile_path,
        userfile_path,
    )
    
    # Setup pyspextool
    pyspextool_setup(
        instrument='spex',
        toml_path=toml_path,
        verbose=False,
    )

# Case #2

    badfile_path = os.path.join(toml_path, 'badparameters.toml')
    userfile_path = os.path.join(toml_path, 'parameters.toml')

    shutil.copy(
        badfile_path,
        userfile_path,
    )


    with pytest.raises(pySpextoolError):
    
        # Setup pyspextool
        pyspextool_setup(
            instrument='spex',
            toml_path=toml_path,
            verbose=False,
        )

# Case #3.  I attempted to catch the log saying "there is no toml file"
# but there was some problems with capturing the log that I couldn't figure out.

    userfile_path = os.path.join(toml_path, 'parameters.toml')
    os.remove(userfile_path)


    pyspextool_setup(
        instrument='spex',
        toml_path=toml_path,
        verbose=False,
    )
    
