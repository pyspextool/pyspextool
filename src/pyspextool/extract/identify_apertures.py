import numpy as np
import logging
import os
from pyspextool.io import toml

from pyspextool import config as setup
from pyspextool.extract import config as extract
from pyspextool.extract.core import find_spatialprofile_peaks
from pyspextool.extract.core import combine_aperturesigns
from pyspextool.io.check import check_parameter
from pyspextool.io.toml import compare_user2toml
from pyspextool.plot.plot_profiles import plot_profiles
from pyspextool.pyspextoolerror import pySpextoolError

logger = logging.getLogger("pyspextool")


def identify_apertures(
    method_info: list | str = None,
    seeing_fwhm: int | float = None,
    ybuffer: int = None,
    verbose: bool = None,
    qa_show: bool = None,
    qa_showscale: float | int = None,
    qa_showblock: bool = None,
    qa_write: bool = None,
):
    """
    To determine the locations of spectral extraction apertures

    Parameters
    ----------
    method_info : list, str, None
        A str: must be 'psA-B'.  This method assumes the profile contains 
        a single point source that has been pair subtracted resulting in a 
        positive and negative peak.  Furthermore, it assumes each peak 
        resides in only one half of the slit.

        or

        A (2,) list:

        list[0] = 'auto' then list[1] is the number of apertures to
        search for.

        list[0] = 'guess' then list[1] is a (2,) list giving guess positions
        for the apertures (in units of arcseconds).

        list[0] = 'fixed' then list[1] is a (2,) list giving aperture
        positions (in units of arcseconds).

        If set to None, then the value defaults to the user or package
        .toml file.

    seeing_fwhm: float, None
        The approximate FWHM (in units of arcseconds) of the peaks to be
        identified.  If set to None, then the value defaults to the
        user or package .toml file.  Only used if `method` is 'psA-B',
        'auto' or 'guess'.

    ybuffer : int, None
        The number of pixels on the edge of the orders to ignore when
        identifying the peaks.  Useful as sometimes there is a downturn
        that can mess with the finding routine.  If set to None, then the
        value defaults to the user or package .toml file.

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
    outputs
        `"identify_apertures_qafile_profiles_fullpath"` : str, default None
            The fullpath to the profile QA plot.

        `"identify_apertures_qafile__extractedprofiles_fullpath"` : str, default None
            The fullpath to the extracted profile QA plot.  At this step, it is
            the same as `"identify_apertures_qafile_profiles_fullpath"` but is
            created here in case select_orders is not run.

    """

    #
    # Do standard checks
    #

    # Check the profile_done variable

    if extract.state["profile_done"] is False:
        message = "Previous steps not complete.  Please run make_profiles.py."
        raise pySpextoolError(message)

    if extract.state["do_all_steps"] is False:
        # Check parameters
        # fmt: off

        check_parameter('identify_apertures', 'method_info', 
                        method_info, ['NoneType', 'list','str'])

        if isinstance(method_info,list):

            check_parameter('identify_apertures', 'method_info[0]', 
                            method_info[0], 'str', 
                            possible_values=['psA-B','auto','guess','fixed'])

        check_parameter('identify_apertures', 'seeing_fwhm', 
                        seeing_fwhm, ['int', 'float', 'NoneType'])

        check_parameter('identify_apertures', 'ybuffer', 
                        ybuffer, ['int', 'NoneType'])

        check_parameter('identify_apertures', 'verbose', 
                        verbose, ['NoneType', 'bool'])

        check_parameter('identify_apertures', 'qa_write', 
                        qa_write, ['NoneType', 'bool'])

        check_parameter('identify_apertures', 'qa_show', 
                        qa_show, ['NoneType', 'bool'])

        check_parameter('identify_apertures', 'qa_showscale', 
                        qa_showscale, ['int', 'float', 'NoneType'])

        check_parameter('identify_apertures', 'qa_showblock', 
                        qa_showblock, ['NoneType', 'bool'])

        # fmt: on

        #
        # Check user parameters against defaults
        #

        parms = toml.compare_user2toml(
            setup.state["toml_parameters"],
            {"setup.verbose": verbose},
            {"setup.qa_write": qa_write},
            {"setup.qa_show": qa_show},
            {"setup.qa_showscale": qa_showscale},
            {"setup.qa_showblock": qa_showblock},
            {"setup.typical_seeing": seeing_fwhm},
            {"extract.identify_apertures.method_info": method_info},
            {"extract.identify_apertures.ybuffer": ybuffer},
        )

        extract.state["identify_apertures_parameters"] = parms

    else:
        parms = extract.state["identify_apertures_parameters"]

    # Set Verbosity

    if parms["verbose"] is True:
        logger.setLevel(logging.INFO)

    else:
        logger.setLevel(logging.ERROR)

    #
    # Log the action
    #

    logging.info(" Locating the apertures.")

    #
    # Do the search based on the user request
    #

    norders = len(extract.state["profiles"])

    # Start by identifying the user-requested method

    if parms["method_info"] == "psA-B":
        # We need to get the S/N limit

        request = {"method": "psA-B", "value": None}

    elif parms["method_info"][0] == "auto":
        request = {
            "method": parms["method_info"][0],
            "value": parms["method_info"][1],
        }

    elif parms["method_info"][0] == "guess":
        request = {
            "method": parms["method_info"][0],
            "value": np.tile(parms["method_info"][1], (norders, 1)),
        }

    elif parms["method_info"][0] == "fixed":
        request = {
            "method": parms["method_info"][0],
            "value": np.tile(parms["method_info"][1], (norders, 1)),
        }

    # Do the search for peaks

    results = find_spatialprofile_peaks(
        extract.state["profiles"],
        request,
        fwhm=parms["typical_seeing"],
        ybuffer=parms["ybuffer"],
    )

    # Store the results

    aperture_positions = results["peak_positions"]
    aperture_widths = results["peak_widths"]
    aperture_signs = results["peak_signs"]
    doorders = results["doorders"]

    #
    # Combine the aperture signs
    #

    results = combine_aperturesigns(aperture_signs)

    average_aperturesigns = results[0]
    label_aperturesigns = results[1]

    extract.state["aperture_type"] = request["method"]
    extract.state["aperture_positions"] = aperture_positions
    extract.state["aperture_signs"] = aperture_signs
    extract.state["average_aperturesigns"] = average_aperturesigns
    extract.state["naps"] = np.size(average_aperturesigns)

    message = " Aperture signs are (" + label_aperturesigns + ")."
    logging.info(message)

    #
    # Do the QA plotting
    #

    outputs = {
        "identify_apertures_qafile_profiles_fullpath": None,
        "identify_apertures_qafile_extractedprofiles_fullpath": None,
    }

    if parms["qa_show"] is True:
        plot_profiles(
            extract.state["profiles"],
            extract.state["slith_arc"],
            doorders,
            aperture_positions=aperture_positions,
            plot_number=setup.plots["profiles"],
            profilestack_max=setup.plots["profilestack_max"],
            profile_size=setup.plots["profile_size"],
            font_size=setup.plots["font_size"],
            showscale=setup.state["qa_showscale"],
            showblock=setup.state["qa_showblock"],
        )

    if parms["qa_write"] is True:
        filename = (
            extract.state["qa_filename"]
            + "_profiles"
            + setup.plots["qa_extension"]
        )
        fullpath = os.path.join(setup.state["qa_path"], filename)

        outputs["identify_apertures_qafile_profiles_fullpath"] = fullpath

        plot_profiles(
            extract.state["profiles"],
            extract.state["slith_arc"],
            doorders,
            aperture_positions=aperture_positions,
            profilestack_max=setup.plots["profilestack_max"],
            profile_size=setup.plots["profile_size"],
            font_size=setup.plots["font_size"],
            output_fullpath=fullpath,
        )

        filename = (
            extract.state["qa_filename"]
            + "_extractedprofiles"
            + setup.plots["qa_extension"]
        )
        fullpath = os.path.join(setup.state["qa_path"], filename)

        outputs["identify_apertures_qafile_extractedprofiles_fullpath"] = (
            fullpath
        )

        plot_profiles(
            extract.state["profiles"],
            extract.state["slith_arc"],
            doorders,
            aperture_positions=aperture_positions,
            profilestack_max=setup.plots["profilestack_max"],
            profile_size=setup.plots["profile_size"],
            font_size=setup.plots["font_size"],
            output_fullpath=fullpath,
        )

    #
    # Set continue variable
    #

    extract.state["apertures_done"] = True
    extract.state["select_done"] = True

    return outputs
