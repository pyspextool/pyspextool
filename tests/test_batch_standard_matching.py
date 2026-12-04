import logging

import pandas as pd
import pytest

from pyspextool.batch import batch


@pytest.mark.parametrize(
    "standards, expected",
    [
        ([(20, "SXD", "single")], ("UNKOWN", "UNKOWN", "UNKOWN")),
        ([(20, "SXD", "single"), (30, "Prism", "other"), (31, "Prism", "other")],
         ("UNKOWN", "UNKOWN", "UNKOWN")),
        ([(30, "Prism", "other"), (31, "Prism", "other")],
         ("UNKOWN", "UNKOWN", "UNKOWN")),
        ([(20, "SXD", "near"), (21, "SXD", "near"),
          (40, "SXD", "far"), (41, "SXD", "far"),
          (30, "Prism", "other"), (31, "Prism", "other")],
         ("near", "A0V", "20-21")),
    ],
)
def test_write_driver_standard_matching(tmp_path, caplog, standards, expected):
    rows = []

    def add_frame(number, mode, name, target_type, airmass=1.0):
        rows.append({
            "FILE": f"spc{number:04d}.a.fits",
            "INSTRUMENT": "spex",
            "UT_DATE": "2020-01-01",
            "OBSERVER": "observer",
            "PROGRAM": "program",
            "MODE": mode,
            "TARGET_NAME": name,
            "TARGET_TYPE": target_type,
            "RA": "12:00:00",
            "DEC": "+20:00:00",
            "AIRMASS": airmass,
            "MJD": 59000.0,
            "LIT_SPT": "A0V",
            "LIT_BMAG": 1.0,
            "LIT_VMAG": 1.0,
        })

    for number, mode in [(1, "SXD"), (2, "SXD"), (3, "SXD"),
                         (5, "Prism"), (6, "Prism"), (7, "Prism")]:
        add_frame(number, mode, batch.FLAT_NAME, "calibration")
    add_frame(10, "SXD", "science", "target")
    for number, mode, name in standards:
        add_frame(number, mode, name, "standard", 2.0 if name == "far" else 1.0)

    driver = tmp_path / "driver.txt"
    with caplog.at_level(logging.WARNING, logger=batch.__name__):
        result = batch.writeDriver(
            pd.DataFrame(rows), str(driver), data_folder=str(tmp_path),
            options={key: str(tmp_path) for key in ("CALS_FOLDER", "PROC_FOLDER", "QA_FOLDER")},
            check=True, verbose=True,
        )

    target = result["TARGETS"]
    assert tuple(target[key][0] for key in ("STD_NAME", "STD_SPT", "STD_FILES")) == expected
    warnings = [record for record in caplog.records if "No usable flux standard sets" in record.message]
    assert bool(warnings) == (expected[0] == "UNKOWN")
    if warnings:
        assert warnings[0].name == batch.__name__
        assert "SXD" in warnings[0].message
