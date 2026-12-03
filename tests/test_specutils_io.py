from pathlib import Path

import astropy.units as u
import numpy as np
import pytest
from astropy.io import fits
from specutils import Spectrum, SpectrumList

import pyspextool.io.specutils  # noqa: F401
from pyspextool.pyspextoolerror import pySpextoolError


def write_spectra(path, data, orders, naps=1, yunits="DN s-1"):
    header = fits.Header()
    header["NORDERS"] = len(orders)
    header["ORDERS"] = ",".join(map(str, orders))
    header["NAPS"] = naps
    header["XUNITS"] = "um"
    header["YUNITS"] = yunits
    header["HISTORY"] = "Native pyspextool spectrum"
    fits.writeto(path, np.asarray(data, dtype=float), header)


def test_prism_spectrum(tmp_path):
    path = tmp_path / "prism.fits"
    data = [[[1, 2, 3, np.nan], [10, np.nan, 30, np.nan],
             [1, 2, 3, np.nan], [0, 2, 4, 0]]]
    write_spectra(path, data, [1])

    spectrum = Spectrum.read(path, format="pyspextool")
    assert spectrum.spectral_axis.unit == u.um
    assert spectrum.flux.unit == u.DN / u.s
    np.testing.assert_array_equal(spectrum.spectral_axis.value, [1, 2, 3])
    np.testing.assert_equal(spectrum.flux.value, [10, np.nan, 30])
    np.testing.assert_array_equal(spectrum.uncertainty.array, [1, 2, 3])
    np.testing.assert_array_equal(spectrum.mask, [False, True, True])
    np.testing.assert_array_equal(spectrum.meta["bitmask"], [0, 2, 4])
    assert spectrum.meta["order"] == 1
    assert spectrum.meta["aperture"] == 1
    assert "Native pyspextool spectrum" in spectrum.meta["header"]["HISTORY"]


def test_multiorder_and_apertures(tmp_path):
    path = tmp_path / "sxd.fits"
    data = [
        [[1, 2, 3], [11, 12, 13], [1, 1, 1], [0, 1, 0]],
        [[1.1, 2.1, np.nan], [21, 22, np.nan], [2, 2, np.nan], [0, 0, 0]],
        [[3, 4, np.nan], [31, 32, np.nan], [3, 3, np.nan], [0, 0, 0]],
        [[3.1, 4.1, 5.1], [41, 42, 43], [4, 4, 4], [0, 0, 8]],
    ]
    write_spectra(path, data, [5, 6], naps=2, yunits="erg s-1 cm-2 A-1")

    spectra = SpectrumList.read(path, format="pyspextool")
    assert len(spectra) == 4
    assert [(s.meta["order"], s.meta["aperture"]) for s in spectra] == [
        (5, 1), (5, 2), (6, 1), (6, 2)
    ]
    assert [len(s.flux) for s in spectra] == [3, 2, 2, 3]
    np.testing.assert_allclose(spectra[1].spectral_axis.value, [1.1, 2.1])
    np.testing.assert_array_equal(spectra[3].meta["bitmask"], [0, 0, 8])
    assert spectra[0].flux.unit == u.erg / u.s / u.cm**2 / u.AA
    with pytest.raises(ValueError, match="SpectrumList"):
        Spectrum.read(path, format="pyspextool")


@pytest.mark.parametrize(
    ("unit", "expected"),
    [("reflectance", u.dimensionless_unscaled),
     ("reflectance / DN s-1", u.s / u.DN),
     ("W m-2 um-1 / DN s-1", u.W / u.m**2 / u.um / (u.DN / u.s))],
)
def test_other_flux_units(tmp_path, unit, expected):
    path = tmp_path / "spectrum.fits"
    write_spectra(path, [[[1, 2], [3, 4], [1, 1], [0, 0]]], [1], yunits=unit)
    assert Spectrum.read(path, format="pyspextool").flux.unit == expected


def test_rejects_non_pyspextool_file(tmp_path):
    path = tmp_path / "other.fits"
    fits.writeto(path, np.ones((1, 4, 2)))
    with pytest.raises(pySpextoolError, match="not a pySpextool FITS file"):
        Spectrum.read(path, format="pyspextool")


@pytest.mark.parametrize(
    ("relative_path", "reader"),
    [
        ("spex-prism/proc/spectra0009.fits", Spectrum),
        ("spex-SXD/proc/spectra0640.fits", SpectrumList),
    ],
)
def test_processed_examples(relative_path, reader):
    path = Path(__file__).parent / "test_data" / "processed" / relative_path
    if not path.exists():
        pytest.skip("processed test_data submodule is not available")

    with fits.open(path) as hdul:
        data = hdul[0].data
        header = hdul[0].header
    result = reader.read(path, format="pyspextool")
    spectra = [result] if reader is Spectrum else result
    assert len(spectra) == header["NORDERS"] * header["NAPS"]
    for spectrum, array in zip(spectra, data):
        valid = np.isfinite(array[0])
        np.testing.assert_equal(spectrum.spectral_axis.value, array[0, valid])
        np.testing.assert_equal(spectrum.flux.value, array[1, valid])
        np.testing.assert_equal(spectrum.uncertainty.array, array[2, valid])
        np.testing.assert_equal(spectrum.meta["bitmask"], array[3, valid])
