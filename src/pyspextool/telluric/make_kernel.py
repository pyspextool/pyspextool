from pyspextool import config as setup
from pyspextool.telluric import config
import logging
import numpy as np
import os

from pyspextool.io import toml
from pyspextool.io.check import check_parameter
from pyspextool.pyspextoolerror import pySpextoolError
from pyspextool.telluric.core import deconvolve_line
from pyspextool.telluric.core import make_instrument_profile


def make_kernel(
    nfwhm: int | float = None,
    verbose: bool = None,
    qa_show: bool = None,
    qa_showscale: float | int = None,
    qa_showblock: bool = None,
    qa_write: bool = None,
):
    """
    Build  the convolution kernel.

    Parameters
    ----------
    nfwhm : int, float, default None
        The number of FWHMs of the line around line center to do the
        deconvolution.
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
        the plot window.  This does NOT affect plots written to disk.

        Set to None to default to the user or package .toml value.

    Returns
    -------
    dict
        `"make_kernel_qafile_fullpath"` : str, NoneType
            The full path the QA plot.

    """

    #
    # Do standard checks
    #

    if config.state["telluric_method"] == "deconvolution":
        # Check previous steps

        if config.state["rv_done"] is False:
            message = (
                "Radial velocity has not been measured.  Please run "
                "measure_radialvelocity.py."
            )
            raise pySpextoolError(message)

    # Check the parameters and keywords

    # fmt:off

    check_parameter('build_kernel', 'nfwhm', 
                    nfwhm, ['NoneType','bool'])

    check_parameter('build_kernel', 'verbose', 
                    verbose, ['NoneType','bool'])

    check_parameter('build_kernel', 'qa_show', 
                    qa_show, ['NoneType','bool'])

    check_parameter('build_kernel', 'qa_scale', 
                    qa_showscale, ['NoneType','float','int'])

    check_parameter('build_kernel', 'qa_block', 
                    qa_showblock, ['NoneType','bool'])
        
    check_parameter('build_kernel', 'qa_write', 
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
        {"telluric.make_kernel.nfwhm": nfwhm},
    )

    #
    # Log the action
    #

    logging.info(" Telluric method = " + config.state["telluric_method"])

    #
    # Start the process by asking what kind of IP
    #

    output = {"make_kernel_qafile_fullpath": None}
    if config.state["telluric_method"] == "deconvolution":
        config.state["deconvolution_nfwhm"] = parms["nfwhm"]

        # Get on with it.

        logging.info(" Deconvolving line.")

        # Get the deconvolution range

        line_range = config.state["normalizedline_fwhm"] * parms["nfwhm"]

        window = np.array(
            [
                config.state["normalizedline_linecenter"] - line_range / 2.0,
                config.state["normalizedline_linecenter"] + line_range / 2.0,
            ]
        )

        config.state["deconvolution_window"] = window

        #
        # Get QA set up
        #

        xlabel = config.state["latex_xlabel"]
        title = (
            config.state["instrument_mode"]
            + " Order "
            + str(config.state["deconvolution_line_order"])
        )

        if parms["qa_show"] is True:
            # Build the qashow_info dictionary.

            figure_size = (
                setup.plots["landscape_size"][0] * parms["qa_showscale"],
                setup.plots["landscape_size"][1] * parms["qa_showscale"],
            )

            font_size = setup.plots["font_size"] * parms["qa_showscale"]

            qashow_info = {
                "plot_number": setup.plots["deconvolution"],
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
            # Build the qafile_info dictionary.

            fullpath = os.path.join(
                setup.state["qa_path"],
                config.state["telluric_outputfile_rootname"]
                + "_decon"
                + setup.plots["qa_extension"],
            )

            # Build the qafile_info dictionary.

            qafile_info = {
                "figure_size": setup.plots["landscape_size"],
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
        # Do the deconvolution
        #

        result = deconvolve_line(
            config.state["normalizedline_wavelengths"],
            config.state["normalizedline_fluxes"],
            config.state["vega_wavelength"] * config.state["1+z"],
            config.state["vega_normalized_fluxdensity"],
            config.state["deconvolution_window"],
            qashow_info=qashow_info,
            qafile_info=qafile_info,
            verbose=parms["verbose"],
        )

        #
        # Store the result
        #

        config.state["kernel"] = result["kernel"]
        config.state["rms_deviation"] = result["rms_deviation"]
        config.state["max_deviation"] = result["max_deviation"]
        config.state["ew_scale"] = result["ew_scale"]

    if config.state["telluric_method"] == "IP":
        logging.info(" Generating the kernel.")

        config.state["rms_deviation"] = np.nan
        config.state["max_deviation"] = np.nan
        config.state["ew_scale"] = 1.0

        FWHM = np.ceil(config.state["slitw_pix"])

        # enforce oddity

        if FWHM % 2 == 0:
            FWHM += 1

        x = np.arange(-1 * (FWHM * 4 // 2), FWHM * 4 // 2 + 1)

        # Create the profile

        kernel = make_instrument_profile(x, config.state["ip_coefficients"])

        config.state["kernel"] = kernel

    #
    # Generate the default control points for the EW scale factors
    #

    control_points = []
    info = config.state["ew_scale_info"]

    # Are there EWs to adjust?

    if info is None:
        # No.  Just create control points at the ends of the orders.

        for i in range(config.state["standard_norders"]):
            minw = config.state["standard_wavelengthranges"][i][0]
            maxw = config.state["standard_wavelengthranges"][i][1]

            points = np.array([minw, maxw])
            labels = np.array(["start", "end"])
            scales = np.full_like(points, config.state["ew_scale"])

            package = [list(points), list(labels), list(scales)]
            control_points.append(package)

    else:
        # Yes.  Parse the user input to create control points.

        orders = np.array(info["Order Numbers"])

        # Loop over each order

        for i in range(config.state["standard_norders"]):
            points = []
            labels = []

            minw = config.state["standard_wavelengthranges"][i][0]
            maxw = config.state["standard_wavelengthranges"][i][1]

            z = np.where(orders == config.state["standard_orders"][i])[0]

            # Did the user pass something?

            if len(z) != 0:
                # Yes

                for fit in info["Fits"][z[0]]:
                    points.extend(
                        [
                            fit["Fit Range"][0],
                            *fit["Lines"],
                            fit["Fit Range"][1],
                        ]
                    )

                    labels.extend(["edge", *fit["Line IDs"], "edge"])

            points = np.array([minw] + points + [maxw])
            labels = np.array(["start"] + labels + ["end"])
            scales = np.full_like(points, config.state["ew_scale"])

            s = np.argsort(points)
            points = points[s]
            labels = labels[s]

            package = [list(points), list(labels), list(scales)]
            control_points.append(package)

    config.state["control_points"] = control_points

    config.state["kernel_done"] = True

    return output
