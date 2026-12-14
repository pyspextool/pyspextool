import numpy as np
import logging
import os

from pyspextool import config as setup
from pyspextool.extract import config
from pyspextool.io import toml
from pyspextool.io.check import check_parameter
from pyspextool.io.files import extract_filestring
from pyspextool.extract.core import combine_aperturesigns
from pyspextool.plot.plot_profiles import plot_profiles
from pyspextool.utils.arrays import trim_nan
from pyspextool.pyspextoolerror import pySpextoolError

logger = logging.getLogger("pyspextool")


def select_orders(
    *,
    testsnr_psAminB: bool = None,
    include: int | str | list = None,
    exclude: int | str | list = None,
    snr_threshold: int | float = None,
    ybuffer: int = None,
    verbose: bool = None,
    qa_show: bool = None,
    qa_showscale: float | int = None,
    qa_showblock: bool = None,
    qa_write: bool = None,
):
    """
    To determine/set which orders are to be extracted

    The user can either manually exclude/include orders or have the routine
    exclude orders with low S/N in their spatial profiles.

    Parameters
    ----------
    testsnr_psAminB : {False, True}, optional
        Set to True to test whether the peaks identified in the profiles
        using have enough S/N ratio.  If set to True, then the keyword
        `method_info` in extract.identify_apertures must be `psAminB`.  The
        function assumes the profile contains a single point source that has
        been pair subtracted resulting in a positive and negative peak.
        Furthermore, it assumes each peak resides in only one half of the slit.

    include : int, list, str, optional
        If the type is int, the single order to include.
        If the type is list, a list of integer orders to include.
        If the type is str, a str giving the orders, e.g. '1-3,4,5'.

    exclude : int, list, str, optional
        If the type is int, the single order to exclude.
        If the type is list, a list of integer orders to include.
        If the type is str, a str giving the orders, e.g. '1-3,4,5'.

    snr_threshold : int, float, None
        The S/N threshold under which an order is identified as not
        containing enough flux for extraction.  Set to None to default to
        the user or package .toml value.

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
    dict
        `"select_orders_qafile_extractedprofiles_fullpath"`: str, default None
            The fullpath to the profile QA plot.

    Notes
    -----
    Only one of `test_snr`, `include`, or `exclude` can be not None.
    if test_snr


    Examples
    --------
    select_orders(include=3)
    select_orders(include=[3, 4])
    select_orders(include='3-4,7-9')
    select_orders(exclude=3)
    select_orders(exclude=[3, 4])
    select_orders(exclude='3-4,7-9')

    """

    #
    # Do standard checks
    #

    # Check if we can proceed

    if config.state["apertures_done"] is False:
        message = (
            " Previous steps not complete.  Please run identify_apertures."
        )
        raise pySpextoolError(message)

    outputs = {"select_orders_qafile_extractedprofiles_fullpath": None}

    # Check parameters and QA keywords

    # fmt: off

    check_parameter('select_orders', 'testsnr_psAminB', 
                    testsnr_psAminB, ['NoneType', 'bool'])
        
    check_parameter('select_orders', 'include', 
                    include, ['NoneType', 'int', 'list', 'str'])

    check_parameter('select_orders', 'exclude', 
                    exclude, ['NoneType', 'int', 'list', 'str'])

    check_parameter('select_orders', 'snr_threshold', 
                    snr_threshold, ['NoneType', 'int','float'])

    check_parameter('select_orders', 'ybuffer', 
                    ybuffer, ['NoneType', 'int'])

    check_parameter('select_orders', 'verbose', 
                    verbose, ['NoneType', 'bool'])

    check_parameter('select_orders', 'qa_write', 
                    qa_write, ['NoneType', 'bool'])

    check_parameter('select_orders', 'qa_show', 
                    qa_show, ['NoneType', 'bool'])

    check_parameter('select_orders', 'qa_showscale', 
                    qa_showscale, ['int', 'float','NoneType'])

    check_parameter('select_orders', 'qa_showblock', 
                    qa_showblock, ['NoneType', 'bool'])

    # fmt: on

    # Bail if not needed.

    if include is None and exclude is None and testsnr_psAminB is False:
        return outputs

    if config.state["do_all_steps"] is True:
        return outputs

    # Make sure multiple operations were not requested.

    if sum(x is not None for x in (include, exclude, testsnr_psAminB)) != 1:
        message = "Select only one of `include`, `exclude`, `testsnr_psAminB`."
        raise pySpextoolError(message)

    # Check user parameters against defaults

    parms = toml.compare_user2toml(
        setup.state["toml_parameters"],
        {"extract.select_orders.testsnr_psAminB": testsnr_psAminB},
        {"extract.select_orders.ybuffer": ybuffer},
        {"extract.select_orders.snr_threshold": snr_threshold},
        {"setup.verbose": verbose},
        {"setup.qa_write": qa_write},
        {"setup.qa_show": qa_show},
        {"setup.qa_showscale": qa_showscale},
        {"setup.qa_showblock": qa_showblock},
    )

    # Set Verbosity

    if parms["verbose"] is True:
        logger.setLevel(logging.INFO)

    else:
        logger.setLevel(logging.ERROR)

    # Update command line

    logging.info(" Selecting orders for extraction.")

    #
    # Do the checks
    #

    doorders = np.full(config.state["norders"], 1, dtype=int)

    if parms["testsnr_psAminB"] is True:
        if config.state["aperture_type"] != "psAminB":
            message = (
                "The keyword `method_info` in extract.identify_apertures "
                "must be `psAminB` in order to set `test_snr` to True here."
            )
            raise pySpextoolError(message)

        # Loop over the orders

        for i in range(config.state["norders"]):
            angles = config.state["profiles"][i]["angles"]
            profile = config.state["profiles"][i]["profile"]
            unc = config.state["profiles"][i]["uncertainty"]

            # Trim NaNs

            good = trim_nan(profile)
            angles = angles[good]
            profile = profile[good]
            unc = unc[good]

            # Remove `ybuffer` pixels

            angles = angles[parms["ybuffer"] + 1 : -(parms["ybuffer"] + 1)]
            profile = profile[parms["ybuffer"] + 1 : -(parms["ybuffer"] + 1)]
            unc = unc[parms["ybuffer"] + 1 : -(parms["ybuffer"] + 1)]

            # is there enough S/N?

            meanangle = np.mean([np.max(angles), np.min(angles)])
            mask = angles <= meanangle

            maxsnr_bottom = np.max(np.abs(profile / unc)[mask])
            maxsnr_top = np.max(np.abs(profile / unc)[~mask])

            if (
                maxsnr_bottom < parms["snr_threshold"]
                or maxsnr_top < parms["snr_threshold"]
            ):
                # No it does not.

                doorders[i] = 0
    #
    if include is not None:
        if isinstance(include, int) is True:
            include = np.array(include, dtype=int)

        if isinstance(include, list) is True:
            include = np.array(include, dtype=int)

        if isinstance(include, str) is True:
            include = np.array(extract_filestring(include, "index"), dtype=int)

        # Find the overlap

        doorders = np.isin(config.state["orders"], include)

        # Test to make sure they are orders you are allowed work with

        if np.sum(doorders) != np.size(include):
            message = " A requested order does not exist."
            raise pySpextoolError(message)

    if exclude is not None:
        if isinstance(exclude, int) is True:
            exclude = np.array(exclude, dtype=int)

        if isinstance(exclude, list) is True:
            exclude = np.array(exclude, dtype=int)

        if isinstance(exclude, str):
            exclude = np.array(extract_filestring(exclude, "index"), dtype=int)

        # Find the overlap

        doorders = ~np.isin(config.state["orders"], exclude)

        # Test to make sure they are orders you are allowed work with

        if np.sum(~doorders) != np.size(exclude):
            message = " A requested order does not exist."
            raise pySpextoolError(message)

    #
    # Set the doorders variable
    #

    config.state["doorders"] = doorders

    #
    # Update the aperture signs
    #

    z = doorders == 1

    results = combine_aperturesigns(config.state["aperture_signs"][z, :])
    average_aperturesigns = results[0]
    label_aperturesigns = results[1]

    config.state["average_aperturesigns"] = average_aperturesigns

    message = " Aperture signs are (" + label_aperturesigns + ")."
    logging.info(message)

    #
    # Do the QA plotting
    #

    if parms["qa_show"] is True:
        plot_profiles(
            config.state["profiles"],
            config.state["slith_arc"],
            doorders,
            aperture_positions=config.state["aperture_positions"],
            plot_number=setup.plots["profiles"],
            profilestack_max=setup.plots["profilestack_max"],
            profile_size=setup.plots["profile_size"],
            font_size=setup.plots["font_size"],
            showscale=parms["qa_showscale"],
            showblock=parms["qa_showblock"],
        )

    if parms["qa_write"] is True:
        filename = (
            config.state["qa_filename"]
            + "_extractedprofiles"
            + setup.plots["qa_extension"]
        )

        fullpath = os.path.join(setup.state["qa_path"], filename)

        plot_profiles(
            config.state["profiles"],
            config.state["slith_arc"],
            doorders,
            aperture_positions=config.state["aperture_positions"],
            profilestack_max=setup.plots["profilestack_max"],
            profile_size=setup.plots["profile_size"],
            font_size=setup.plots["font_size"],
            output_fullpath=fullpath,
        )

        outputs["select_orders_qafile_extractedprofiles_fullpath"] = fullpath

    #
    # Set the done variable
    #

    config.state["select_done"] = True

    return outputs
