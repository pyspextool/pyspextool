"""Test make_2d_profile, which calls np.row_stack (removed in numpy 2)."""
import numpy as np
import pytest

from pyspextool.extract.core import make_2d_profile

# numpy 2.0 deprecated np.row_stack (it still works, with a warning) and
# later versions removed it.  Make the warning an error so this test also
# fails on numpy 2.0.
pytestmark = pytest.mark.filterwarnings(
    "error:.*row_stack.*:DeprecationWarning")


def _rectified_order():
    """A small rectified order: a Gaussian spatial profile at every wavelength."""
    angles = np.linspace(-5.0, 5.0, 41)
    wavelengths = np.linspace(2.0, 2.4, 30)
    profile = np.exp(-0.5 * (angles / 1.0) ** 2)
    image = np.outer(profile, np.ones(wavelengths.size))

    # A little noise: the robust fits in make_2d_profile fail on
    # perfectly noiseless data (zero scatter).
    image = image + np.random.default_rng(1).normal(0, 0.01, image.shape)

    return {"image": image,
            "variance": np.full(image.shape, 1e-4),
            "badpixel_mask": np.ones(image.shape, dtype=np.uint8),
            "angles": angles,
            "wavelengths": wavelengths}


def test_make_2d_profile():
    # The default (use_mean_profile=False) branch is the one that builds
    # the normalization map with np.row_stack.
    order = _rectified_order()
    nangles, nwaves = order["image"].shape

    angles, model = make_2d_profile(order,
                                    trace_coefficients=np.array([[0.0]]),
                                    aperture_radii=np.array([2.0]),
                                    use_mean_profile=False)

    np.testing.assert_array_equal(angles, order["angles"])
    assert model.shape == (nangles, nwaves)
    assert np.all(np.isfinite(model))
