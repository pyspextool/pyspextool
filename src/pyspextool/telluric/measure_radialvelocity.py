from pyspextool import config as setup
from pyspextool.telluric import config
import logging
import numpy as np
import os

# from astropy.io import fits
# import matplotlib.pyplot as pl
from math import floor

from pyspextool.io.check import check_parameter
from pyspextool.io import toml
from pyspextool.utils.arrays import find_index
from pyspextool.telluric.core import measure_linerv
from pyspextool.pyspextoolerror import pySpextoolError


def measure_radialvelocity(
    nfwhm: int | float = None,
    resolving_power: bool | float | int = None,
    verbose: bool = None,
    qa_show: bool = None,
    qa_showscale: float | int = None,
    qa_showblock: bool = None,
    qa_write: bool = None,
):
    """
    To determine the radial velocity of the A0 V star using a model.

    Parameters
    ----------
    nfwhm : int, float, default None
        The number of FWHMs of the line to do the cross correlation
        Set to None to default to the user or package .toml value.

    resolving_power : int, float, NoneType
        If given, an attempt is made to smooth the model to the resolving
        power of the data before the cross correlation is run.
        The default is None and no smoothing is attempted.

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
        the plot window.  This does NOT affect plots written
        to disk.

        Set to None to default to the user or package .toml value.

    Returns
    -------
    dict
        `"measure_radialvelocity_qafile_fullpath"` : str, NoneType
            The full path the QA plot.

    """

    #
    # Check the load_done variable
    #

    if config.state["normalize_done"] is False:
        message = "Line has not been normalized.  Please run normalize_line.py."
        raise pySpextoolError(message)

    #
    # Do standard checks
    #

    # Check the parameters and keywords

    # fmt:off

    check_parameter('get_radialvelocity', 'nfwhm', 
                    nfwhm, ['float','int','NoneType'])

    check_parameter('get_radialvelocity', 'resolving_power', 
                    resolving_power, ['float','bool','NoneType'])

    check_parameter('get_radialvelocity', 'verbose', 
                    verbose, ['NoneType','bool'])

    check_parameter('get_radialvelocity', 'qa_show', 
                    qa_show, ['NoneType','bool'])

    check_parameter('get_radialvelocity', 'qa_showscale', 
                    qa_showscale, ['NoneType','float','int'])

    check_parameter('get_radialvelocity', 'qa_showblock', 
                    qa_showblock, ['NoneType','bool'])    

    check_parameter('get_radialvelocity', 'qa_write', 
                    qa_write, ['NoneType','bool'])


    # fmt:on

    # Check user inputs against defaults

    parms = toml.compare_user2toml(
        setup.state["toml_parameters"],
        {"setup.verbose": verbose},
        {"setup.qa_show": qa_show},
        {"setup.qa_write": qa_write},
        {"setup.qa_showscale": qa_showscale},
        {"setup.qa_showblock": qa_showblock},
        {"telluric.measure_radialvelocity.nfwhm": nfwhm},
    )

    #
    # Log the action and setup outout
    #

    logging.info(" Computing radial velocity.")

    #
    # Determine the wavelength window over which to measure the radial velocity
    #

    config.state['measure_radialvelocity_nfwhm'] = parms["nfwhm"]

    wrange = config.state["normalizedline_fwhm"] * parms["nfwhm"]

    window = np.array(
        [
            config.state["normalizedline_linecenter"] - wrange / 2.0,
            config.state["normalizedline_linecenter"] + wrange / 2.0,
        ]
    )

    # Now ensure the range doesn't go beyond what is available.

    wavelength = config.state["normalizedline_wavelengths"]

    window[0] = max(window[0], np.nanmin(wavelength))
    window[1] = min(window[1], np.nanmax(wavelength))

    config.state["deconvolution_rvwindow"] = window

    #
    # Smooth model to approximate resolving power of line
    #

    # Figure out resolving power at the wavelength in question

    if resolving_power is None:
        delta = wavelength - np.roll(wavelength, floor(config.state["slitw_pix"]))
        resolving_powers = wavelength / delta

        idx = floor(find_index(wavelength, config.state["normalizedline_linecenter"]))
        resolving_power = floor(resolving_powers[idx])

    if resolving_power is not False:
        #

        # Find the dispersion of the Vega model at this wavelength

        idx = int(
            find_index(
                config.state["vega_wavelength"],
                config.state["normalizedline_linecenter"],
            )
        )

        model_dispersion = (
            config.state["vega_wavelength"][idx]
            - config.state["vega_wavelength"][idx - 1]
        )

        # Determine the number of pixels for the resolving power.

        fwhm_kernel = int(
            config.state["normalizedline_linecenter"]
            / resolving_power
            / model_dispersion
        )

        # Create a Gaussian kernel

        npixels_kernel = fwhm_kernel * 5
        if npixels_kernel % 2 == 0:
            npixels_kernel += 1

        x = np.arange(npixels_kernel) - npixels_kernel // 2

        sigma = fwhm_kernel / 2.354

        gaussian = np.exp(-((x / sigma) ** 2) / 2)
        gaussian /= np.sum(gaussian)

        model = np.convolve(
            config.state["vega_normalized_fluxdensity"], gaussian, mode="same"
        )

    else:
        model = config.state["vega_normalized_fluxdensity"]

    #
    # Get QA set up
    #

    output = {"measure_radialvelocity_qafile_fullpath": None}

    xlabel = config.state["latex_xlabel"]
    title = (
        config.state["standard_name"]
        + ", "
        + config.state["instrument_mode"]
        + " Order "
        + str(config.state["deconvolution_line_order"])
    )

    if parms["qa_show"] is True:
        # Build the qashow_info dictionary.

        figure_size = (
            setup.plots["portrait_size"][0] * parms["qa_showscale"],
            setup.plots["portrait_size"][1] * parms["qa_showscale"],
        )

        font_size = setup.plots["font_size"] * parms["qa_showscale"]

        qashow_info = {
            "plot_number": setup.plots["radial_velocity"],
            "figure_size": figure_size,
            "font_size": font_size,
            "spectrum_linewidth": setup.plots["zoomspectrum_linewidth"],
            "spine_linewidth": setup.plots["spine_linewidth"],
            "block": parms["qa_showblock"],
            "xlabel": xlabel,
            "title": title,
        }

    else:
        qashow_info = None

    if parms["qa_write"] is True:
        fullpath = os.path.join(
            setup.state["qa_path"],
            config.state["telluric_outputfile_rootname"]
            + "_rv"
            + setup.plots["qa_extension"],
        )

        output["measure_radialvelocity_qafile_fullpath"] = fullpath

        # Build the qafile_info dictionary.

        qafile_info = {
            "figure_size": setup.plots["portrait_size"],
            "font_size": setup.plots["font_size"],
            "spectrum_linewidth": setup.plots["zoomspectrum_linewidth"],
            "spine_linewidth": setup.plots["spine_linewidth"],
            "file_fullpath": fullpath,
            "xlabel": xlabel,
            "title": title,
        }

    else:
        qafile_info = None

    #
    # Compute the RV
    #

    # Locate the region for the object and Vega

    zd = np.where(
        (config.state["normalizedline_wavelengths"] >= window[0])
        & (config.state["normalizedline_wavelengths"] <= window[1])
    )[0]

    zm = np.where(
        (config.state["vega_wavelength"] >= window[0])
        & (config.state["vega_wavelength"] <= window[1])
    )[0]

    # Do the fit

    result = measure_linerv(
        config.state["normalizedline_wavelengths"][zd],
        config.state["normalizedline_fluxes"][zd],
        config.state["vega_wavelength"][zm],
        model[zm],
        qashow_info=qashow_info,
        qafile_info=qafile_info,
    )

    # Report the value

    logging.info(
        " Radial velocity = "
        + "{:g}".format(float("{:.4g}".format(result["rv"])))
        + " km s-1"
    )

    #
    # Store the results
    #

    config.state["standard_rv"] = result["rv"]
    config.state["standard_redshift"] = result["z"]
    config.state["1+z"] = 1 + result["z"]

    #
    # Set the done variable and return output
    #

    config.state["rv_done"] = True

    return output
