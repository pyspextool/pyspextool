import numpy as np
import logging
import os

from pyspextool import config as setup
from pyspextool.extract import config as extract
from pyspextool.io.check import check_parameter
from pyspextool.io import toml
from pyspextool.plot.plot_profiles import plot_profiles
from pyspextool.extract.core import make_1d_profile

logger = logging.getLogger("pyspextool")

def make_profiles(
    robust_sigma_threshold:int | float=None,
    verbose: bool = None,
    qa_show: bool = None,
    qa_showscale: float | int = None,
    qa_showblock: bool = None,
    qa_write: bool = None,
):
    """
    To create 1D "average" spatial profiles of the orders.

    Parameters
    ----------
    robust_sigma_threshold : float or int, default=8
        The sigma threshold of a robust statistic.   Values are identified as
        outliers if

        |x_i - x_med|/MAD > robust_sigma,

        where x_i is the ith data point, x_med is the median of the data, and 
        MAD is the median absolute deviattion given by,

        1.482*medianm(|x_i-x_med|).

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
        the plot window which is (9,6).  This does NOT affect plots written
        to disk.

        Set to None to default to the user or package .toml value.

    Returns
    -------
    dict
        `"make_profiles_qafile_profiles_fullpath"`: str, default None
            The fullpath to the QA plot.

    """

    # 
    # Do standard checks
    #

    # Check to make sure we can proceed.

    if extract.state["load_done"] is False:
        message = "Previous steps complete.  Please run extract.load_images."
        raise ValueError(message)

    if extract.state['do_all_steps'] is False:

        # Check the parameters
        
        # fmt: off

        check_parameter('make_profiles', 'robust_sigma_threshold', 
                        robust_sigma_threshold, ['NoneType', 'int', 'float'])
        
        check_parameter('make_profiles', 'verbose', 
                        verbose, ['NoneType', 'bool'])
        
        check_parameter('make_profiles', 'qa_write', 
                        qa_write, ['NoneType', 'bool'])
        
        check_parameter('make_profiles', 'qa_show', 
                        qa_show, ['NoneType', 'bool'])
        
        check_parameter('make_profiles', 'qa_showscale', 
                        qa_showscale, ['NoneType', 'int', 'float'])
        
        check_parameter('make_profiles', 'qa_showblock', 
                        qa_showblock, ['NoneType', 'bool'])
        
        # fmt: on

        # Check user parameters against defaults

        parms = toml.compare_user2toml(
            setup.state["toml_parameters"],
            {"extract.make_profiles.robust_sigma_threshold": robust_sigma_threshold},
            {"setup.verbose": verbose},
            {"setup.qa_write": qa_write},
            {"setup.qa_show": qa_show},
            {"setup.qa_showscale": qa_showscale},
            {"setup.qa_showblock": qa_showblock},
        )

        extract.state['make_profiles_parms'] = parms

    else:

        parms = extract.state['make_profiles_parms']

    # Set Verbosity

    if parms["verbose"] is True:
        logger.setLevel(logging.INFO)
            
    else:
        logger.setLevel(logging.ERROR)

    #
    # Build the profiles
    #

    logging.info(" Creating the 1D spatial profiles.")

    profiles = []
    for i in range(extract.state["norders"]):
        # Create the profile

        result = make_1d_profile(
            extract.state["rectorders"][i],
            robust_sigma_threshold=parms['robust_sigma_threshold']
            )

        angles = result[0]
        profile = result[1]
        unc = result[2]

        profiles.append(
            {
                "order": extract.state["orders"][i],
                "angles": angles,
                "profile": profile,
                "uncertainty": unc,
            }
        )

#        stack = np.column_stack((angles, profile, unc))
#        np.savetxt("profile" + str(i) + ".dat", stack)

    # Store the results

    extract.state["profiles"] = profiles

    #
    # Do the QA plotting
    #

    outputs = {"make_profiles_qafile_profiles_fullpath":None}

    if parms["qa_show"] is True:
        plot_profiles(
            extract.state["profiles"],
            extract.state["slith_arc"],
            np.ones(extract.state["norders"], dtype=int),
            plot_number=setup.plots["profiles"],
            profilestack_max=setup.plots["profilestack_max"],
            profile_size=setup.plots["profile_size"],
            font_size=setup.plots["font_size"],
            showscale=parms["qa_showscale"],
            showblock=parms["qa_showblock"],
        )

    if parms["qa_write"] is True:
        filename = (
            extract.state["qa_filename"] + "_profiles" + setup.plots["qa_extension"]
        )
        fullpath = os.path.join(setup.state["qa_path"], filename)

        plot_profiles(
            extract.state["profiles"],
            extract.state["slith_arc"],
            np.ones(extract.state["norders"], dtype=int),
            profilestack_max=setup.plots["profilestack_max"],
            profile_size=setup.plots["profile_size"],
            font_size=setup.plots["font_size"],
            output_fullpath=fullpath,
        )

        outputs["make_profiles_qafile_profiles_fullpath"] = fullpath

    # Set the done variable

    extract.state["profile_done"] = True

    return outputs
