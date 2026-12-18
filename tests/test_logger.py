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


@pytest.mark.parametrize(
    "kwargs, expected",
    [
        ({"verbose": False}, logging.WARNING),
        ({"verbose": True}, logging.INFO),
        ({"verbose": False, "debug": True}, logging.DEBUG),
        ({"debug": True}, logging.DEBUG),
    ],
)
def test_setup_levels(tmp_path, kwargs, expected):
    parent = logging.getLogger("pyspextool")
    original = parent.level
    try:
        pyspextool.pyspextool_setup(
            instrument="spex",
            raw_path=str(tmp_path),
            cal_path=str(tmp_path),
            proc_path=str(tmp_path),
            qa_path=str(tmp_path),
            qa_show=False,
            qa_write=False,
            **kwargs,
        )
        assert parent.level == expected
    finally:
        parent.setLevel(original)
        pyspextool.config.state["debug"] = False


def test_set_verbosity():
    from pyspextool.io.check import set_verbosity

    parent = logging.getLogger("pyspextool")
    original = parent.level
    try:
        pyspextool.config.state["debug"] = False
        set_verbosity(True)
        assert parent.level == logging.INFO
        set_verbosity(False)
        assert parent.level == logging.WARNING

        pyspextool.config.state["debug"] = True
        set_verbosity(True)
        assert parent.level == logging.DEBUG
        set_verbosity(False)
        assert parent.level == logging.DEBUG
    finally:
        parent.setLevel(original)
        pyspextool.config.state["debug"] = False


def test_check_qakeywords_verbose_none(tmp_path):
    from pyspextool.io.check import check_qakeywords

    parent = logging.getLogger("pyspextool")
    original = parent.level
    try:
        pyspextool.pyspextool_setup(
            instrument="spex",
            raw_path=str(tmp_path),
            cal_path=str(tmp_path),
            proc_path=str(tmp_path),
            qa_path=str(tmp_path),
            qa_show=False,
            qa_write=False,
            verbose=False,
        )
        assert check_qakeywords(verbose=None)["verbose"] is False
        assert parent.level == logging.WARNING
        assert check_qakeywords(verbose=True)["verbose"] is True
        assert parent.level == logging.INFO
    finally:
        parent.setLevel(original)
