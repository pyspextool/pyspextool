import numpy as np
import logging
import os

from pyspextool import config as setup
from pyspextool.extract import config as extract
from pyspextool.extract.core import trace_spectrum_1dxd, trace_to_xy
from pyspextool.io.check import check_parameter
from pyspextool.io import toml
from pyspextool.plot.plot_image import plot_image
from pyspextool.pyspextoolerror import pySpextoolError

logger = logging.getLogger("pyspextool")


def trace_apertures(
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

    qa_show : {None, True, False}
        Set to True/False to override config.state['qa_show'] in the
        pyspextool config file.  If set to True, quality assurance
        plots will be interactively generated.

    qa_showsize : tuple, default None
        A (2,) tuple giving the plot size that is passed to matplotlib as,
        pl.figure(figsize=(qa_showsize)) for the interactive plot.

    qa_write : {None, True, False}
        Set to True/False to override config.state['qa_write'] in the
        pyspextool config file.  If set to True, quality assurance
        plots will be written to disk.

    verbose : {None, True, False}
        Set to True/False to override config.state['verbose'] in the
        pyspextool config file.

    Returns
    -------
    dict
        `"trace_apertures_qafile_trace_fullpath` : str, default None
            The full path to the QA plot for the tracing.

    """

    #
    # Check if we can proceed
    #

    if extract.state["select_done"] is False:
        message = "Previous steps not complete.  Please run identify_apertures.py"
        raise pySpextoolError(message)

    if extract.state["do_all_steps"] is False:
        #
        # Check parameters
        #

        # fmt: off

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

        extract.state["trace_apertures_parameters"] = parms

    else:
        parms = extract.state["trace_apertures_parameters"]

    #
    # Run the trace
    #

    z = extract.state["doorders"] == 1
    norders, naps = np.shape(extract.state["aperture_positions"][z, :])
    ndoorders = np.sum(extract.state["doorders"])
    fixflag = extract.state["aperture_type"] == "fixed"
    # print(z)
    # print(extract.state["aperture_positions"])
    # print(extract.state["aperture_positions"][z, :])
    
    # if fixflag:
    #     # Build the trace coefficients from the aperture positions

    #     # doorders = extract.state["doorders"]
    #     # z = doorders == 1
        

    #     logging.info(" Using fixed apertures")
    #     tracecoeffs = np.full((int(ndoorders * naps), 2), 0)
    #     tracecoeffs[:, 0] = np.ravel(extract.state["aperture_positions"][z, :])

    if fixflag==False:
        # Must actually trace the apertures

        # z = extract.state["doorders"] == 1

        logging.info(" Tracing apertures")
        try:
            trace = trace_spectrum_1dxd(
                extract.state["workimage"],
                extract.state["ordermask"],
                extract.state["orders"][z],
                extract.state["wavecal"],
                extract.state["spatcal"],
                extract.state["xranges"][z, :],
                extract.state["aperture_positions"][z, :],
                fit_degree=parms["fit_degree"],
                step_size=parms["step_size"],
                centroid_threshold=parms["centroid_threshold"],
                fwhm=parms["typical_seeing"],
                verbose=parms["verbose"],
            )

            tracecoeffs = trace["coeffs"]
# failed - use the stored aperture positions
        except:
            fixflag=True

    if fixflag==True:
        logging.info(" Tracing failed; using fixed apertures")
        tracecoeffs = np.full((int(ndoorders * naps), 2), 0)
        tracecoeffs[:, 0] = np.ravel(extract.state["aperture_positions"][z, :])

    #
    # Store the results
    #

    extract.state["tracecoeffs"] = tracecoeffs

    #
    # Do the QA plots
    #

    if parms["qa_show"] is True or parms["qa_write"] is True:
        norders, naps = np.shape(extract.state["aperture_positions"][z, :])

        info = trace_to_xy(
            extract.state["ordermask"],
            extract.state["wavecal"],
            extract.state["spatcal"],
            extract.state["xranges"],
            extract.state["doorders"],
            naps,
            tracecoeffs,
            verbose=parms["verbose"],
        )

#        if extract.state["aperture_type"] != "fixed":
        if fixflag==False:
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
            extract.state["workimage"],
            mask=extract.state["maskimage"],
            figure_size=setup.plots["square_size"] * parms["qa_showscale"],
            font_size=setup.plots["font_size"] * parms["qa_showscale"],
            showblock=parms["qa_showblock"],
            plot_number=setup.plots["combine_image"],
            trace_plotinfo=trace_info,
        )

    if parms["qa_write"] is True:
        filename = extract.state["qa_filename"] + "_trace" + setup.plots["qa_extension"]
        fullpath = os.path.join(setup.state["qa_path"], filename)

        outputs["trace_apertures_qafile_trace_fullpath"] = fullpath

        plot_image(
            extract.state["workimage"],
            mask=extract.state["maskimage"],
            output_fullpath=fullpath,
            figure_size=setup.plots["square_size"],
            font_size=setup.plots["font_size"],
            trace_plotinfo=trace_info,
        )

    #
    # Set the done variable
    #

    extract.state["trace_done"] = True

    return outputs
