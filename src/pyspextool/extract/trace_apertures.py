import numpy as np
import logging
import os

from pyspextool import config as setup
from pyspextool.extract import config
from pyspextool.extract.core import trace_spectrum_1dxd, trace_to_xy
from pyspextool.io.check import check_parameter
from pyspextool.io.files import extract_filestring
from pyspextool.io import toml
from pyspextool.plot.plot_image import plot_image
from pyspextool.pyspextoolerror import pySpextoolError

logger = logging.getLogger("pyspextool")


def trace_apertures(
    *,
    fix_orders:int | list | str = None,
    fit_degree: int = None,
    step_size: int = None,
    summation_width: int = None,
    centroid_threshold: int = None,
    seeing_fwhm: int | float = None,
    verbose: bool = None,
    qa_show: bool = None,
    qa_showscale: float | int = None,
    qa_showblock: bool = None,
    qa_write: bool = None,
):
    """
    Command line call for tracing apertures.

    Parameters
    ----------

    fix_orders : int, list, str, optional
        If the type is int, the single order to fix to the aperture positions.  
        If the type is list, a list of integer orders to fix to the aperture positions.
        If the type is str, a str giving the orders, e.g. '1-3,4,5'.

    fit_degree : int, None
        The polynomial degree for the fit.  Setting to None will
        default the value to the user or package .toml file value.

    step_size : int, None
        The step size as the function moves across the array identifying
        the peaks in the spatial dimension.  Setting to None will
        default the value to the user or package .toml file value.

    summation_width : int, None
        The number of columns to combine in order to increase the S/N
        of the data fit to identify the peaks in the spatial dimension.
        Setting to None will default the value to the user or package
        .toml file value.

    centroid_threshold : int, None
        If (fit-guess) > centroid_threshold to peak identification is found
        to fail.  Setting to None will default the value to the user or
        package .toml file value.

    seeing_fwhm : float, int, None
        The approximate FWHM of the peaks in arcseconds.  Setting to None will
        default the value to the user or package .toml file value.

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
        `"trace_apertures_qafile_trace_fullpath` : str, default None
            The full path to the QA plot for the tracing.

    """

    #
    # Check if we can proceed
    #

    if config.state["select_done"] is False:
        message = "Previous steps not complete.  Please run identify_apertures.py"
        raise pySpextoolError(message)

    if config.state["do_all_steps"] is False:

        #
        # Check parameters
        #

        # fmt: off

        check_parameter('trace_apertures', 'fix_orders', 
                        fix_orders, ['NoneType', 'int', 'list', 'str'])

        check_parameter("trace_apertures", "fit_degree", 
                        fit_degree, ["NoneType", "int"])

        check_parameter("trace_apertures", "step_size", 
                        step_size, ["NoneType", "int"])

        check_parameter("trace_apertures", "summation_width", 
                        summation_width, ["NoneType", "int"])

        check_parameter("trace_apertures", "centroid_threshold",
                        centroid_threshold, ["NoneType", "int"])

        check_parameter("trace_apertures", "seeing_fwhm", 
                        seeing_fwhm, ["NoneType", "int", "float"])

        check_parameter("trace_apertures", "verbose", 
                        verbose, ["NoneType", "bool"])

        check_parameter("trace_apertures", "qa_write", 
                        qa_write, ["NoneType", "bool"])

        check_parameter("trace_apertures", "qa_show", 
                        qa_show, ["NoneType", "bool"])

        check_parameter("trace_apertures", "qa_showscale",
                        qa_showscale, ["int", "float", "NoneType"])

        check_parameter("trace_apertures", "qa_showblock", 
                        qa_showblock, ["NoneType", "bool"])

        # fmt: on

        #
        # Check user parameters against defaults
        #

        parms = toml.compare_user2toml(
            setup.state["toml_parameters"],
            {"extract.trace_apertures.fit_degree": fit_degree},
            {"extract.trace_apertures.step_size": step_size},
            {"extract.trace_apertures.summation_width": summation_width},
            {"extract.trace_apertures.centroid_threshold": centroid_threshold},
            {"setup.typical_seeing": seeing_fwhm},
            {"setup.verbose": verbose},
            {"setup.qa_write": qa_write},
            {"setup.qa_show": qa_show},
            {"setup.qa_showscale": qa_showscale},
            {"setup.qa_showblock": qa_showblock},
        )

        # Store the results for use if the user is running do_all_steps.

        config.state["trace_apertures_parameters"] = parms

    else:

        # Load the parameters

        parms = config.state["trace_apertures_parameters"]

    #
    # Run the trace
    #

    z = config.state["doorders"] == 1

    # Note that all of these are "trimmed" to only refer to the orders be traced.
    # Use the config.state versions for all orders.

    orders = config.state["orders"][z]    
    aperture_positions = config.state["aperture_positions"][z, :]

    norders, naps = np.shape(aperture_positions)
    doorders = np.ones(norders,dtype=int)
    
    use_aperture_positions = config.state["aperture_type"] == "fixed"
    if use_aperture_positions==False:

        # Must actually trace the apertures

        logging.info(" Tracing apertures")

        try:

            trace = trace_spectrum_1dxd(
                config.state["workimage"],
                config.state["ordermask"],
                orders,
                config.state["wavecal"],
                config.state["spatcal"],
                config.state["xranges"][z, :],
                aperture_positions,
                fit_degree=parms["fit_degree"],
                step_size=parms["step_size"],
                centroid_threshold=parms["centroid_threshold"],
                fwhm=parms["typical_seeing"],
                verbose=parms["verbose"],
            )

            tracecoeffs = trace["coeffs"]

            # do we want to swap in some aperture positions?

            if fix_orders is not None:

                # yes.  Turn the user input into a numpy array.

                if isinstance(fix_orders, str):

                    replace = np.array(
                        extract_filestring(fix_orders, "index"), dtype=int
                    )

                else:

                    replace = np.array(fix_orders, dtype=int)

                # Loop over each order in replace

                for i in range(np.size(replace)):

                    zreplace = np.where(orders == replace[i])[0]
                    if zreplace.size != 0:

                        idx = np.sum(zreplace)*naps
                        tracecoeffs[idx:(idx+naps),:] = 0
                        tracecoeffs[idx:(idx+naps),0] = aperture_positions[idx,:]
                        doorders[i] = 0

            else:

                tracecoeffs = trace["coeffs"]

        except:

#            raise

            # failed - use the stored aperture positions for all orders

            use_aperture_positions=True

            message = " Tracing failed; using aperture positions instead."
            logging.info(message)

    if use_aperture_positions==True:

        tracecoeffs = np.full((int(norders * naps), 2), 0)
        tracecoeffs[:, 0] = np.ravel(aperture_positions)

    #
    # Store the results
    #

    config.state["trace_doorders"] = doorders
    config.state["tracecoeffs"] = tracecoeffs

    #
    # Get set up for the QA plots
    #

    if parms["qa_show"] is True or parms["qa_write"] is True:

        info = trace_to_xy(
            config.state["ordermask"],
            config.state["wavecal"],
            config.state["spatcal"],
            config.state["xranges"],
            config.state["doorders"],
            naps,
            tracecoeffs,
            verbose=parms["verbose"],
        )

        if use_aperture_positions==False:

            trace_info = {
                "x": trace["x"],
                "y": trace["y"],
                "goodbad": trace["goodbad"],
                "fits": info,
            }

        else:

            trace_info = {"fits": info}

    #
    # Do the QA plotting
    #

    outputs = {
        "trace_apertures_qafile_trace_fullpath": None,
    }

    if parms["qa_show"] is True:
        plot_image(
            config.state["workimage"],
            mask=config.state["maskimage"],
            figure_size=setup.plots["square_size"] * parms["qa_showscale"],
            font_size=setup.plots["font_size"] * parms["qa_showscale"],
            showblock=parms["qa_showblock"],
            plot_number=setup.plots["combine_image"],
            trace_plotinfo=trace_info,
        )

    if parms["qa_write"] is True:
        filename = config.state["qa_filename"] + "_trace" + setup.plots["qa_extension"]
        fullpath = os.path.join(setup.state["qa_path"], filename)

        outputs["trace_apertures_qafile_trace_fullpath"] = fullpath

        plot_image(
            config.state["workimage"],
            mask=config.state["maskimage"],
            output_fullpath=fullpath,
            figure_size=setup.plots["square_size"],
            font_size=setup.plots["font_size"],
            trace_plotinfo=trace_info,
        )

    #
    # Set the done variable
    #

    config.state["trace_done"] = True

    return outputs
