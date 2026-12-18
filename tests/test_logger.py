import logging

import pytest

import pyspextool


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


def test_set_log_level():
    parent = logging.getLogger("pyspextool")
    original = parent.level
    try:
        pyspextool.set_log_level("debug")
        assert parent.level == logging.DEBUG
        pyspextool.set_log_level("WARNING")
        assert parent.level == logging.WARNING
        pyspextool.set_log_level(logging.ERROR)
        assert parent.level == logging.ERROR
        with pytest.raises(ValueError):
            pyspextool.set_log_level("loud")
    finally:
        parent.setLevel(original)
