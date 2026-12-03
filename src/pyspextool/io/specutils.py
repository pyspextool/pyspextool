"""Readers for native pyspextool spectral FITS files in specutils."""

import re

import astropy.units as u
import numpy as np
from astropy.nddata import StdDevUncertainty
from specutils import Spectrum, SpectrumList
from specutils.io.registers import data_loader

from pyspextool.io.read import read_spectra_fits


def _unit(value):
    if value == "reflectance":
        return u.dimensionless_unscaled
    # Spextool uses A for Angstrom, whereas Astropy interprets A as amperes.
    value = re.sub(r"\bA(?=-?\d|\b)", "Angstrom", value)
    if " / DN s-1" in value:
        numerator, _ = value.split(" / DN s-1", 1)
        return u.Unit(numerator) / (u.DN / u.s)
    return u.Unit(value)


def _read_spectra(filename):
    data, info = read_spectra_fits(str(filename))
    header = info["astropyheader"]
    norders, naps = info["norders"], info["napertures"]
    if data.ndim != 3 or data.shape[:2] != (norders * naps, 4):
        raise ValueError("Invalid pyspextool spectral array shape")

    wave_unit = _unit(header["XUNITS"])
    flux_unit = _unit(header["YUNITS"])
    spectra = SpectrumList()
    for index, array in enumerate(data):
        valid = np.isfinite(array[0])
        flags = array[3, valid].copy()
        spectrum = Spectrum(
            spectral_axis=array[0, valid] * wave_unit,
            flux=array[1, valid] * flux_unit,
            uncertainty=StdDevUncertainty(array[2, valid] * flux_unit),
            mask=(flags != 0) | ~np.isfinite(array[1, valid]),
            meta={
                "header": header.copy(),
                "order": info["orders"][index // naps],
                "aperture": index % naps + 1,
                "bitmask": flags,
            },
        )
        spectra.append(spectrum)
    return spectra


@data_loader("pyspextool", identifier=lambda *args, **kwargs: False,
             dtype=Spectrum, autogenerate_spectrumlist=False)
def read_spectrum(filename):
    """Read a single-order, single-aperture pyspextool FITS file."""
    spectra = _read_spectra(filename)
    if len(spectra) != 1:
        raise ValueError("Use SpectrumList.read for multiple orders or apertures")
    return spectra[0]


@data_loader("pyspextool", identifier=lambda *args, **kwargs: False,
             dtype=SpectrumList)
def read_spectrum_list(filename):
    """Read each order and aperture from a pyspextool FITS file."""
    return _read_spectra(filename)
