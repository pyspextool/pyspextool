"""
Tests for code paths that used functions removed from numpy 2.

`np.in1d` and `np.row_stack` were replaced with `np.isin` and `np.vstack`.
These tests run those lines so that a removed function cannot go unnoticed.
"""
import os

import numpy as np
import pytest

import pyspextool
from pyspextool import config as setup
from pyspextool.extract.profiles import make_2d_profile
from pyspextool.extract.wavecal import mix_orders
from pyspextool.io.read import read_hlines_file, read_telluric_file
from pyspextool.pyspextoolerror import pySpextoolError

INSTRUMENTS = os.path.join(os.path.dirname(pyspextool.__file__), "instruments")


def _mix(orders_from_image1, orders_from_image2):
    """Run mix_orders on a small three-order image."""
    order_mask = np.array([[1, 1], [2, 2], [3, 3]])
    image1 = np.full((3, 2), 10.0)
    image2 = np.full((3, 2), 20.0)
    mask1 = np.zeros((3, 2), dtype=np.uint8)
    mask2 = np.ones((3, 2), dtype=np.uint8)

    return mix_orders(image1, mask1, image2, mask2, order_mask, [1, 2, 3],
                      orders_from_image1, orders_from_image2)


def test_mix_orders():
    image, mask = _mix([1, 3], [2])

    np.testing.assert_array_equal(image, [[10, 10], [20, 20], [10, 10]])
    np.testing.assert_array_equal(mask, [[0, 0], [1, 1], [0, 0]])


@pytest.mark.parametrize("from1, from2", [
    ([4], [2]),        # order in the first list does not exist
    ([1], [4]),        # order in the second list does not exist
    ([1, 2], [2]),     # order requested from both images
])
def test_mix_orders_rejects_bad_orders(from1, from2):
    with pytest.raises(pySpextoolError):
        _mix(from1, from2)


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


def _rectified_order():
    """A small rectified order: a Gaussian spatial profile at every wavelength."""
    angles = np.linspace(-5.0, 5.0, 41)
    wavelengths = np.linspace(2.0, 2.4, 30)
    profile = np.exp(-0.5 * (angles / 1.0) ** 2)
    image = np.outer(profile, np.ones(wavelengths.size))

    # A little noise: the robust fits in make_2d_profile fail on
    # perfectly noiseless data (zero scatter).
    image = image + np.random.default_rng(1).normal(0, 0.01, image.shape)

    return {"image": image, "angles": angles, "wavelengths": wavelengths}


def test_make_2d_profile():
    # The default (use_mean_profile=False) branch is the one that builds
    # the normalization map with np.vstack.
    order = _rectified_order()
    nangles, nwaves = order["image"].shape

    angles, model = make_2d_profile(order,
                                    trace_coefficients=np.array([[0.0]]),
                                    aperture_radii=np.array([2.0]),
                                    use_mean_profile=False)

    np.testing.assert_array_equal(angles, order["angles"])
    assert model.shape == (nangles, nwaves)
    assert np.all(np.isfinite(model))
