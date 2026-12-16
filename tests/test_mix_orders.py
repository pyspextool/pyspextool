"""Test mix_orders, which calls np.in1d (removed in numpy 2)."""
import numpy as np
import pytest

from pyspextool.extract.core import mix_orders
from pyspextool.pyspextoolerror import pySpextoolError

# numpy 2.0 deprecated np.in1d (it still works, with a warning) and later
# versions removed it.  Make the warning an error so these tests also fail
# on numpy 2.0.
pytestmark = pytest.mark.filterwarnings("error:.*in1d.*:DeprecationWarning")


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
