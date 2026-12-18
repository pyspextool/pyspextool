import logging

import pyspextool  # noqa: F401  (importing the package configures the logger)


def test_parent_logger_configured():
    parent = logging.getLogger("pyspextool")
    assert parent.handlers
    assert parent.propagate is False


def test_parent_level_controls_children():
    parent = logging.getLogger("pyspextool")
    child = logging.getLogger("pyspextool.extract.make_flat")
    original = parent.level
    try:
        parent.setLevel(logging.ERROR)
        assert child.getEffectiveLevel() == logging.ERROR
        assert not child.isEnabledFor(logging.INFO)

        parent.setLevel(logging.DEBUG)
        assert child.isEnabledFor(logging.DEBUG)
    finally:
        parent.setLevel(original)
