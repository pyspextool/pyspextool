"""Test read_telluric_file, which calls np.in1d (removed in numpy 2)."""
import os

import numpy as np
import pytest

import pyspextool
from pyspextool import config as setup
from pyspextool.io.read import read_hlines_file, read_telluric_file

# numpy 2.0 deprecated np.in1d (it still works, with a warning) and later
# versions removed it.  Make the warning an error so this test also fails
# on numpy 2.0.
pytestmark = pytest.mark.filterwarnings("error:.*in1d.*:DeprecationWarning")

INSTRUMENTS = os.path.join(os.path.dirname(pyspextool.__file__), "instruments")


def test_read_telluric_file_line_ids(monkeypatch):
    # The H I line list is found through this setting, which
    # pyspextool_setup() normally fills in.
    monkeypatch.setitem(setup.state, "package_path",
                        os.path.dirname(pyspextool.__file__))

    fullpath = os.path.join(INSTRUMENTS, "uspex", "ShortXD_telluric.dat")
    result = read_telluric_file(fullpath)

    waves, _, line_ids = read_hlines_file()
    fit_info = result["ew_scale_info"]

    assert len(fit_info["Order Numbers"]) == len(fit_info["Fits"])

    for fits_in_order in fit_info["Fits"]:
        for fit in fits_in_order:
            expected = waves[np.isin(line_ids, fit["Line IDs"])]

            assert len(fit["Lines"]) == len(fit["Line IDs"])
            np.testing.assert_array_equal(fit["Lines"], expected)
