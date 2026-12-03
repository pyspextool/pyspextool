import numpy as np
import pytest
from astropy.io import fits

from pyspextool.io.convert_fits import convert_to_fits


@pytest.mark.parametrize(
    "options, suffix, ra, dec, expected_ra, expected_dec",
    [
        ({}, "_IRSA", "12:30:00", "-00:30:00", 187.5, -0.5),
        ({"irsa": True}, "_IRSA", "01:00:00", "+20:30:00", 15.0, 20.5),
        ({"irsa": False}, "", "23:59:00", "-45:30:00", 359.75, -45.5),
    ],
)
def test_convert_to_fits(tmp_path, options, suffix, ra, dec, expected_ra, expected_dec):
    header = fits.Header()
    header["OBJECT"] = "Example / target"
    header["AVE_DATE"] = "2024-01-02"
    header["RA"] = ra
    header["DEC"] = dec
    header["INSTR"] = "SpeX"
    header["INSTRUME"] = ""
    header["NAPS"] = 1
    header["NORDERS"] = 1
    header["ORDERS"] = "1"
    header["XUNITS"] = "um"
    header["YUNITS"] = "DN s-1"
    spectra = np.array([[[2., 1.], [20., 10.], [2., 1.], [0., 1.]]])
    input_file = tmp_path / "input.fits"
    fits.PrimaryHDU(data=spectra, header=header).writeto(input_file)
    original = input_file.read_bytes()

    convert_to_fits(str(input_file), str(tmp_path), **options)

    output_file = tmp_path / f"Example___target_2024Jan02{suffix}.fits"
    assert output_file.exists()
    assert input_file.read_bytes() == original
    with fits.open(output_file) as hdus:
        assert hdus[0].header["RA"] == pytest.approx(expected_ra)
        assert hdus[0].header["DEC"] == pytest.approx(expected_dec)
        assert hdus[0].header["INSTRUME"] == "SpeX"
        assert hdus[0].header["INSTR"] == "SpeX"
        assert hdus[1].header["EXTNAME"] == "SPECTRUM"
        np.testing.assert_array_equal(hdus[1].data["wavelength"], [1., 2.])
        np.testing.assert_array_equal(hdus[1].data["flux"], [10., 20.])


def test_convert_to_fits_missing_coordinates(tmp_path):
    header = fits.Header()
    header["OBJECT"] = "Unknown"
    header["AVE_DATE"] = "2024-01-02"
    header["RA"] = "nan"
    header["NAPS"] = 1
    header["NORDERS"] = 1
    header["ORDERS"] = "1"
    header["XUNITS"] = "um"
    header["YUNITS"] = "DN s-1"
    input_file = tmp_path / "input.fits"
    fits.PrimaryHDU(data=np.ones((1, 4, 2)), header=header).writeto(input_file)

    convert_to_fits(str(input_file), str(tmp_path))

    output_header = fits.getheader(tmp_path / "Unknown_2024Jan02_IRSA.fits")
    assert output_header["RA"] == "nan"
    assert "DEC" not in output_header
    assert "INSTRUME" not in output_header
