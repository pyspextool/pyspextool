from astropy.io import fits
import os
import logging

from pyspextool import config as setup
from pyspextool.telluric import config
from pyspextool.io import toml
from pyspextool.io.check import check_parameter
from pyspextool.io.fitsheader import get_headerinfo
from pyspextool.utils.units import get_latex_fluxdensity


def write_telluric_spectra(
    write_model_spectra: bool = False,
    verbose: bool = None,
    qa_show: bool = None,
    qa_showscale: float | int = None,
    qa_showblock: bool = None,
    qa_write: bool = None,
):
    """
    Write telluric-corrected spectra (pySpextool FITS format) to disk.

    Will write the telluric-corrected spectra to disk, and optionally 1) the
    telluric correction spectra and 2) the (Vega) model spectra.

    Parameters
    ----------
    write_model_spectra : {None, True, False}
        Set to None to default to the user or package .toml value.
        Set to True to write the modified (Vega) model to disk.
        Set to False to not write the modified (Vega) model to disk.

    verbose : {None, True, False}
        Set to None to default to the user or package .toml value.
        Set to True to report updates to the command line.
        Set to False to not report updates to the command line.

    qa_show : {None, True, False}
        Set to None to default to the user or package .toml value.
        Set to True to show a QA plot on the screen.
        Set to False to not show a QA plot on the screen.

    qa_write : {None, True, False}
        Set to None to default to the user or package .toml value.
        Set to True to write a QA plot to disk
        Set to False to not write a QA plot to disk.

    qa_showblock : {None, True, False}
        Set to None to default to the user or package .toml value.
        Set to True to block the screen QA plot.
        Set to False to not block the screen QA plot.

    qa_showscale : float or int, default None
        The scale factor by which to increase or decrease the default size of
        the plot window.  This does NOT affect plots written to disk.

        Set to None to default to the user or package .toml value.

    Returns
    -------
    dict
        `"write_telluric_spectra_telluric_spectra_fitsfile_fullpath"`: str
            The fullpath to the telluric correction spectrum FITS file.

        `"write_telluric_spectra_model_spectra_fitsfile_fullpath"`: str
            The fullpath to the model spectrum FITS file.


    Writes pyspextool FITS files to disk.

    """

    #
    # Do standard checks
    #

    # Check parameters

    # fmt: off

    check_parameter('write_telluric_spectra', 'write_model_spectra',
                    write_model_spectra, ['NoneType', 'bool'])

    check_parameter('write_telluric_spectra', 'verbose', 
                    verbose, ['NoneType','bool'])

    check_parameter('write_telluric_spectra', 'qa_show', 
                    qa_show, ['NoneType','bool'])

    check_parameter('write_telluric_spectra', 'qa_showscale', 
                    qa_showscale, ['NoneType','float','int'])

    check_parameter('write_telluric_spectra', 'qa_showblock', 
                    qa_showblock, ['NoneType','bool'])
        
    check_parameter('write_telluric_spectra', 'qa_write', 
                    qa_write, ['NoneType','bool'])

    # fmt: on

    # Check user inputs against defaults

    parms = toml.compare_user2toml(
        setup.state["toml_parameters"],
        {"setup.verbose": verbose},
        {"setup.qa_show": qa_show},
        {"setup.qa_write": qa_write},
        {"setup.qa_showscale": qa_showscale},
        {"setup.qa_showblock": qa_showblock},
        {
            "telluric.write_telluric_spectra.write_model_spectra": write_model_spectra
        },
    )

    #
    # Grab the standard's hdrinfo dictionary
    #

    std_hdrinfo = get_headerinfo(config.state["standard_astropyheader"])

    #
    # Write the (Vega) model to disk if requested.
    #

    output = {
        "write_telluric_spectra_model_spectra_fitsfile_fullpath": None,
        "write_telluric_spectra_telluric_spectra_fitsfile_fullpath": None,
    }

    if parms["write_model_spectra"] is True:
        # Create the header. Make a new hdrinfo dictionary using the standard
        # hdrinfo dictionary

        hdrinfo = {}

        hdrinfo["NORDERS"] = std_hdrinfo["NORDERS"]

        hdrinfo["ORDERS"] = std_hdrinfo["ORDERS"]

        hdrinfo["NAPS"] = std_hdrinfo["NAPS"]

        hdrinfo["MODULE"] = std_hdrinfo["MODULE"]

        hdrinfo["MODULE"][0] = "telluric"

        hdrinfo["VERSION"] = std_hdrinfo["VERSION"]

        filename = [
            config.state["telluric_outputfile_rootname"] + "_model.fits",
            " File name",
        ]
        hdrinfo["FILENAME"] = filename

        mag = float("{:.3f}".format(config.state["standard_bmag"]))
        hdrinfo["STD_BMAG"] = (mag, "Telluric standard B mag")

        mag = float("{:.3f}".format(config.state["standard_vmag"]))
        hdrinfo["STD_VMAG"] = (mag, "Telluric standard V mag")

        # Now deal with the units

        latex = get_latex_fluxdensity(config.state["correctedintensity_units"])

        hdrinfo["XUNITS"] = std_hdrinfo["XUNITS"]
        hdrinfo["YUNITS"] = std_hdrinfo["YUNITS"]
        hdrinfo["YUNITS"][0] = config.state["correctedintensity_units"]
        hdrinfo["LXUNITS"] = std_hdrinfo["LXUNITS"]
        hdrinfo["LYUNITS"] = std_hdrinfo["LYUNITS"]
        hdrinfo["LYUNITS"][0] = latex[0]
        hdrinfo["LXLABEL"] = std_hdrinfo["LXLABEL"]
        hdrinfo["LYLABEL"] = std_hdrinfo["LYLABEL"]
        hdrinfo["LYLABEL"][0] = latex[1]

        # Create the basic header

        phdu = fits.PrimaryHDU()
        newhdr = phdu.header

        # Add our keywords

        keys = list(hdrinfo.keys())

        for i in range(len(keys)):
            newhdr[keys[i]] = (hdrinfo[keys[i]][0], hdrinfo[keys[i]][1])

        #
        # Write the file out
        #

        full_path = os.path.join(
            setup.state["proc_path"],
            config.state["telluric_outputfile_rootname"] + "_model.fits",
        )

        output["write_telluric_spectra_model_spectra_fitsfile_fullpath"] = (
            full_path
        )

        fits.writeto(
            full_path, config.state["model_spectra"], newhdr, overwrite=True
        )

        logging.info(
            " Wrote file "
            + os.path.basename(full_path)
            + " to the proc directory."
        )

    #
    # Now create a header for the output filefile.
    #

    hdrinfo = {}

    hdrinfo["RA"] = std_hdrinfo["RA"]

    hdrinfo["DEC"] = std_hdrinfo["DEC"]

    hdrinfo["AVE_AM"] = std_hdrinfo["AVE_AM"]

    hdrinfo["MODE"] = std_hdrinfo["MODE"]

    hdrinfo["SLTW_ARC"] = std_hdrinfo["SLTW_ARC"]

    hdrinfo["NORDERS"] = std_hdrinfo["NORDERS"]

    hdrinfo["ORDERS"] = std_hdrinfo["ORDERS"]

    hdrinfo["NAPS"] = std_hdrinfo["NAPS"]

    hdrinfo["MODULE"] = std_hdrinfo["MODULE"]
    hdrinfo["MODULE"][0] = "telluric"

    hdrinfo["VERSION"] = std_hdrinfo["VERSION"]

    filename = [
        config.state["telluric_outputfile_rootname"] + ".fits",
        " File name",
    ]
    hdrinfo["FILENAME"] = filename

    mag = float("{:.3f}".format(config.state["standard_bmag"]))
    hdrinfo["STD_BMAG"] = (mag, "Telluric standard B mag")

    mag = float("{:.3f}".format(config.state["standard_vmag"]))
    hdrinfo["STD_VMAG"] = (mag, "Telluric standard V mag")

    value = [
        config.state["standardfile_fullname"],
        "Telluric standard input file",
    ]
    hdrinfo["TC_SFILE"] = value

    value = [config.state["standard_name"], "Telluric standard"]
    hdrinfo["TC_STDID"] = value

    value = [config.state["standard_sptype"], "Telluric standard spectral type"]
    hdrinfo["TC_STDST"] = value

    value = [
        int(config.state["standard_teff"]),
        "Telluric standard effective temperature (K)",
    ]
    hdrinfo["TC_STDT"] = value

    value = [
        float("{:.3f}".format(config.state["standard_bmag"])),
        "Telluric standard B mag",
    ]
    hdrinfo["TC_STDB"] = value

    value = [
        float("{:.3f}".format(config.state["standard_vmag"])),
        "Telluric standard V mag",
    ]
    hdrinfo["TC_STDV"] = value

    if "standard_rv" in list(config.state.keys()):
        value = [
            float("{:.2f}".format(config.state["standard_rv"])),
            "Telluric standard radial velocity (km s-1)",
        ]
        hdrinfo["TC_STDRV"] = value
    else:
        hdrinfo["TC_STDRV"] = [
            0.0,
            "Telluric standard radial velocity (km s-1)",
        ]

    type = [config.state["correction_type"], "Telluric correction type"]
    hdrinfo["TC_TYPE"] = type

    method = [config.state["telluric_method"], "Kernel creation method"]
    hdrinfo["TC_METH"] = method

    if method[0] == "deconvolution" and type[0] == "A0V":
        value = [
            float("{:.5f}".format(config.state["max_deviation"])),
            "Telluric maxmimum % deviation of Vega-data",
        ]
        hdrinfo["TC_MXDEV"] = value

        value = [
            float("{:.5f}".format(config.state["rms_deviation"])),
            "Telluric RMS deviation of Vega-data",
        ]
        hdrinfo["TC_RMS"] = value

    if method[0] == "IP" and config.state["pixel_shift_info"] is not None:
        value = [
            float("{:.5f}".format(config.state["model_pixelshift"])),
            " Telluric model shift (pixels)",
        ]
        hdrinfo["TC_MDSHT"] = value

    # Add units to the hdrinfo

    result = get_latex_fluxdensity(config.state["correctedintensity_units"])[0]

    hdrinfo["XUNITS"] = std_hdrinfo["XUNITS"]
    hdrinfo["YUNITS"] = std_hdrinfo["YUNITS"]
    hdrinfo["YUNITS"][0] = config.state["correctedintensity_units"]+" / DN s-1"

    hdrinfo["LXUNITS"] = std_hdrinfo["LXUNITS"]
    hdrinfo["LYUNITS"] = std_hdrinfo["LYUNITS"]
    hdrinfo["LYUNITS"][0] = result + " / DN s$^{-1}$"

    hdrinfo["LXLABEL"] = std_hdrinfo["LXLABEL"]
    hdrinfo["LYLABEL"] = std_hdrinfo["LYLABEL"]
    hdrinfo["LYLABEL"][0] = "Ratio (" + result + " / DN s$^{-1}$)"


    # Create the FITS header

    # Create the basic headers

    phdu = fits.PrimaryHDU()
    hdr = phdu.header

    # Add our keywords

    keys = list(hdrinfo.keys())

    for i in range(len(keys)):
        if keys[i] == "COMMENT":
            pass

        else:
            hdr[keys[i]] = (hdrinfo[keys[i]][0], hdrinfo[keys[i]][1])

    #
    # Write the file out
    #

    fullpath = os.path.join(
        setup.state["proc_path"],
        config.state["telluric_outputfile_rootname"] + ".fits",
    )

    output["write_telluric_spectra_telluric_spectra_fitsfile_fullpath"] = (
        fullpath
    )

    fits.writeto(fullpath, config.state["rawtc_spectra"], hdr, overwrite=True)

    logging.info(
        " Wrote file " + os.path.basename(fullpath) + " to the proc directory."
    )

    return output
