import os
from astropy.io import fits
import numpy as np
import logging
import pooch
import tomllib

from pyspextool import config as setup
from pyspextool.io.read import read_instrument_file
from pyspextool.io.check import check_parameter, check_path, check_file
from pyspextool.io import toml
from pyspextool.pyspextoolerror import pySpextoolError
from importlib.resources import files  # Python 3.10+
from pyspextool import __version__

logger = logging.getLogger(__name__)


mishu = pooch.create(
    path=pooch.os_cache("pyspextool"),
    base_url="https://pyspextool.s3.us-east-1.amazonaws.com/",
    registry={
        "uspex_lincorr.fits": "9ba8c54dc9de08aab81a67cd37ee7d5c6aaad2aec6a13537cc8c412b896aca58",
        "uspex_bias.fits": "d1dbbffc882123de5f3e877ca14dbc6740e2e751d1c31d0647583305c6163cc6",
        "spex_lincorr.fits": "47fcbd6b854f1b80fc65615978dffdcfa793af24d12b3ce3b199efae6d78040f",
        "Vega50000.fits": "517f38feaaabe35443fcbd9a2670085b61af0e7dfd05a28a6c3c4f79ed7d7737",
        "Vega5000.fits": "9409530908cb433ab7d557da11ece5d8b9b74eb3b4901785333370141b1bacfd",
    },
)


def pyspextool_setup(
    instrument: str = None,
    raw_path: str = None,
    cal_path: str = None,
    proc_path: str = None,
    qa_path: str = None,
    toml_path:str=None,
    raw_fits_extension: str = None,
    raw_fits_suffix: str = None,
    verbose: bool = None,
    debug: bool = False,
    qa_show: bool = None,
    qa_showscale: float = None,
    qa_showblock: bool = None,
    qa_write: bool = None,
    qa_extension: str = None,
) -> None:
    """
    Set the pyspextool instrument, paths, and quality assurance settings

    Parameters
    ----------
    instrument : str, None
        The name of the instrument.
        If None, the value defaults to the user or package .toml value.

    raw_path : str, optional
        The path to the raw data.

    cal_path : str, optional
        The path where calibration files will be written.

    proc_path : str, optional
        The path to where the processed files will be written.

    qa_path : str, optional
        If qa_write is True, this is the path where the files will be written.

    toml_path : str, optional
        This is the path where users put toml files to override pySpextool 
        defaults.

    raw_fits_extension : {None, '.fits*', '.fits','.fits.gz'}
        The file extension used to search for files.
        If None, the value defaults to the user or package .toml value.

    raw_fits_suffix : str, None
        The file suffix used to search for files.
        If None, the value defaults to the user or package .toml value.

    verbose : {None, True, False}
        If True, sets the logging level to INFO and lots of information
        will be printed to the screen.
        If False, sets the logging level to WARNING so only warnings and
        errors will be printed to the screen.
        If None, the value defaults to the user or package .toml value.

    debug : {False, True}
        If True, sets the logging level to DEBUG, overriding `verbose`.
        Intended for troubleshooting; produces a great deal of output.

    qa_show : {None, False, True}
        If True, displays the quality assurance plots to the screen.
        If False, does not display the quality assurance plots to the screen.
        If None, the value defaults to the user or package .toml value.

    qa_showscale : float, int, None
        A scale factor that resizes the plots shown on the screen by a factor
        of 'qashow_showscale`.
        If None, the value defaults to the user or package .toml value.

    qa_showblock : {None, False, True}
        If True, the workflow is stopped after each plot is shown.
        If False, the workflow is not stopped after each plot is shown.
        If None, the value defaults to the user or package .toml value.

    qa_write : {None, True, False}
        If True, the quality assurance plots are written to `qa_path`.
        If False, the quality assurance plots are not to `qa_path`.
        If None, the value defaults to the user or package .toml value.

    qa_extension : str, None
        The suffix used for the QA plots.
        If None, the value defaults to the user or package .toml value.

    Returns
    -------
    None

    """

    #
    # Check parameters
    #

    # fmt: off

    check_parameter('pyspextool_setup', 'instrument', 
                    instrument, ['str','NoneType'], 
                    possible_values=setup.state['instruments']+[None])

    check_parameter('pyspextool_setup', 'raw_path', 
                    raw_path, ['NoneType', 'str'])

    check_parameter('pyspextool_setup', 'cal_path', 
                    cal_path, ['NoneType', 'str'])

    check_parameter('pyspextool_setup', 'proc_path', 
                    proc_path, ['NoneType', 'str'])

    check_parameter('pyspextool_setup', 'qa_path', 
                    qa_path, ['NoneType', 'str'])

    check_parameter('pyspextool_setup', 'toml_path', 
                    toml_path, ['NoneType', 'str'])

    check_parameter('pyspextool_setup', 'raw_fits_extension', 
                    raw_fits_extension, ['str','NoneType'], 
                    possible_values=[None, '.fits*', '.fits','.fits.gz'])

    check_parameter('pyspextool_setup', 'debug', debug, 'bool')

    check_parameter('pyspextool_setup', 'qa_show', 
                    qa_show, ['bool','NoneType'])

    check_parameter('pyspextool_setup', 'qa_showscale', 
                    qa_showscale, ['float','int','NoneType'])

    check_parameter('pyspextool_setup', 'qa_showblock', 
                    qa_showblock, ['bool','NoneType'])

    check_parameter('pyspextool_setup', 'qa_write', 
                    qa_write, ['bool','NoneType'])

    check_parameter('pyspextool_setup', 'qa_extensioan', 
                    qa_extension, ['str','NoneType'], 
                    possible_values=setup.state['qa_extensions']+[None])

    # fmt: on

    #
    # Get the package path
    #

    setup.state["package_path"] = str(files("pyspextool"))

    #
    # Set the paths
    #

    _set_paths(raw_path, cal_path, proc_path, qa_path, toml_path)
    logger.info(" Paths set")

    #
    # Load the parameters.toml and user.toml (TBD) files, merge, and
    # update for users values.
    #

    _load_parameters(
        instrument=instrument,
        raw_fits_extension=raw_fits_extension,
        raw_fits_suffix=raw_fits_suffix,
        verbose=verbose,
        qa_show=qa_show,
        qa_showscale=qa_showscale,
        qa_showblock=qa_showblock,
        qa_write=qa_write,
        qa_extension=qa_extension,
    )

    #
    # Set up verbose scale and logging
    #

    setup.state["debug"] = debug

    if debug is True:
        logging.getLogger("pyspextool").setLevel(logging.DEBUG)

    elif setup.state["toml_parameters"]["setup"]["verbose"] is True:
        logging.getLogger("pyspextool").setLevel(logging.INFO)

    elif setup.state["toml_parameters"]["setup"]["verbose"] is False:
        logging.getLogger("pyspextool").setLevel(logging.WARNING)

    #
    # Report what you are doing (after the level is set, so verbose=False
    # silences it)
    #

    message = " pySpextool Setup"
    logger.info(message + "\n" + "-" * (len(message) + 5) + "\n")

    logger.info(
        f" Verbose set to { setup.state['toml_parameters']['setup']['verbose']}. \n"
        f" Logging level set to {logging.getLevelName(logger.getEffectiveLevel()) }"
    )



    _set_instrument()

    _set_plotinfo()

    #
    # Set the version number
    #

    _set_version()

    msg = f"""
    Pyspextool Setup
    ----------------
    Instrument: {setup.state['instrument']}

    Rawpath: {setup.state['raw_path']}
    Calpath: {setup.state['cal_path']}
    Procpath: {setup.state['proc_path']}
    QApath: {setup.state['qa_path']}
    QA Plot: {setup.state['toml_parameters']['setup']['qa_show']}
    QA Write: {setup.state['toml_parameters']['setup']['qa_write']}
    QA Extension: {setup.state['toml_parameters']['setup']['plot']['qa_extension']}
    Verbose: {setup.state['toml_parameters']['setup']['verbose']}
    Debug: {setup.state['debug']}
    Version: {setup.state['version']}
    """

    logger.debug(msg)


def _load_parameters(
    instrument: str = None,
    raw_fits_extension: str = None,
    raw_fits_suffix: str = None,
    verbose: bool = None,
    qa_show: bool = None,
    qa_showscale: float = None,
    qa_showblock: bool = None,
    qa_write: bool = None,
    qa_extension: str = None,
) -> None:
    """
    To load the default parameter.toml file into memory

    Parameters
    ----------
    instrument : str, None
        The name of the instrument.
        If None, the value defaults to the user or package .toml value.

    raw_fits_extension : {None, '.fits*', '.fits','.fits.gz'}
        The file extension used to search for files.
        If None, the value defaults to the user or package .toml value.

    verbose : {None, True, False}
        If True, sets the logging level to INFO and lots of information
        will be printed to the screen.
        If False, sets the logging level to WARNING so only warnings and
        errors will be printed to the screen.
        If None, the value defaults to the user or package .toml value.

    qa_show : {None, False, True}
        If True, displays the quality assurance plots to the screen.
        If False, does not display the quality assurance plots to the screen.
        If None, the value defaults to the user or package .toml value.

    qa_showscale : float, int, None
        A scale factor that resizes the plots shown on the screen by a factor
        of 'qashow_showscale`.
        If None, the value defaults to the user or package .toml value.

    qa_showblock : {None, False, True}
        If True, the workflow is stopped after each plot is shown.
        If False, the workflow is not stopped after each plot is shown.
        If None, the value defaults to the user or package .toml value.

    qa_write : {None, True, False}
        If True, the quality assurance plots are written to `qa_path`.
        If False, the quality assurance plots are not to `qa_path`.
        If None, the value defaults to the user or package .toml value.

    qa_extension : str, None
        The suffix used for the QA plots.
        If None, the value defaults to the user or package .toml value.

    Returns
    -------
    None

    """

    #
    # Load the package toml file with default parameters
    #

    default_fullpath = os.path.join(setup.state["package_path"], "parameters.toml")

    with open(default_fullpath, "rb") as f:
        default_toml = tomllib.load(f)

    default_toml = {"toml_fullpath": default_fullpath, **default_toml}

    # Here is where you will load the user toml dictionary.

    if setup.state['toml_path'] is not None:

        # Check to see if there is a user toml.

        user_fullpath = os.path.join(setup.state["toml_path"], "parameters.toml")
        user_fullpath = check_file(user_fullpath, raise_error=False)

        if user_fullpath is not None:

            # There is a user toml.  
        
            with open(user_fullpath, "rb") as f:
                user_toml = tomllib.load(f)

                user_toml = {"toml_fullpath": user_fullpath, **user_toml}

            default_toml = toml.compare_toml_dictionaries(
                default_toml,
                user_toml,
            )

        else:

            message = "There is no user toml file called parameters.toml in "+setup.state["toml_path"]
            logger.info(message)


    # Here is where you will compare and merge the two.

    # Update the merged toml dictionary with users inputs.

    result = toml.update_tomldict(
        default_toml,
        {"setup.instrument": instrument},
        {"setup.verbose": verbose},
        {"setup.raw_fits_suffix": raw_fits_suffix},
        {"setup.raw_fits_extension": raw_fits_extension},
        {"setup.plot.qa_extension": qa_extension},
        {"setup.qa_show": qa_show},
        {"setup.qa_write": qa_write},
        {"setup.qa_showblock": qa_showblock},
        {"setup.qa_showscale": qa_showscale},
    )

#    # Store the modified toml file.

    setup.state["toml_parameters"] = result

    # Now store the ones that will not be changed every again.

    setup.state["instrument"] = result["setup"]["instrument"]

    setup.state["raw_fits_extension"] = result["setup"]["raw_fits_extension"]

    setup.state["raw_fits_suffix"] = result["setup"]["raw_fits_suffix"]


def _set_instrument() -> None:
    """
    Set the instrument.

    Parameters
    ----------
    None

    Returns
    -------
    None

    """

    #
    # Check to make sure the instrument path exists
    #

    instrument_name = setup.state["toml_parameters"]["setup"]["instrument"]
    setup.state["instrument"] = instrument_name
    instrument_data_path = os.path.join(
        setup.state["package_path"], "instruments", instrument_name
    )

    data_path = os.path.join(setup.state["package_path"], "data")

    check_path(instrument_data_path)
    check_path(data_path)

    setup.state["instrument_path"] = instrument_data_path

    #
    # Now get the instrument file and load
    #

    instrument_info_file = os.path.join(
        instrument_data_path, instrument_name + ".dat"
    )

    check_file(instrument_info_file)

    instrument_info = read_instrument_file(instrument_info_file)

    if instrument_name in ["uspex", "spex"]:
        setup.state["irtf"] = True

    # Fill out the state variables

    setup.state["suffix"] = instrument_info["SUFFIX"]
    setup.state["nint"] = instrument_info["NINT"]
    setup.state["extract_keywords"] = instrument_info["KEYWORDS"]
    setup.state["combine_ignore_keywords"] = instrument_info[
        "COMBINE_IGNORE_KEYWORDS"
    ]
    setup.state["telluric_ignore_keywords"] = instrument_info[
        "TELLURIC_IGNORE_KEYWORDS"
    ]

    # Now store linearity numbers

    setup.state["lincormax"] = instrument_info["LINCORMAX"]
    setup.state["linearity_info"] = {"max": setup.state["lincormax"], "bit": 0}

    # Get the bad pixel mask

    bad_pixel_mask_file = os.path.join(
        instrument_data_path, instrument_name + "_bdpxmk.fits"
    )

    check_file(bad_pixel_mask_file)

    setup.state["raw_bad_pixel_mask"] = fits.getdata(bad_pixel_mask_file)

    #
    # Grab the Spextool keywords
    #

    keywords_path = os.path.join(data_path, "pyspextool_keywords.dat")

    keywords = np.loadtxt(keywords_path, comments="#", dtype="str").tolist()

    setup.state["pyspextool_keywords"] = keywords

    msg = f"""
    Instrument Setup
    ----------------
    Instrument: {instrument_name}
    State: {setup.state['suffix']}
    NINT: {setup.state['nint']}
    Extract Keywords: {setup.state['extract_keywords']}
    Combine Keywords: {setup.state['combine_ignore_keywords']}
    Telluric Keywords: {setup.state['telluric_ignore_keywords']}
    Linearity Max: {setup.state['lincormax']}
    Bad Pixel Mask: {bad_pixel_mask_file}
    """

    logger.debug(msg)


def _set_paths(
    raw_path: str,
    cal_path: str,
    proc_path: str,
    qa_path: str,
    toml_path:str,
    default: str = "./",
) -> None:
    """
    Set the pyspextool paths

    Parameters
    ----------
    raw_path : str, optional
        The path to the raw directory.

    cal_path : str, optional
        The path to the calibration directory.

    proc_path : str, optional
        The path to the processed directory.

    qa_path : str, optional
        The path to the quality assurance plots directory.

    toml_path : str, optional
        The path to the user toml files.

    Returns
    -------
    None

    Set values for:
        setup.state["raw_path"]
        setup.state["cal_path"]
        setup.state["proc_path"]
        setup.state["qa_path"]
        setup.state["toml_path"]


    """

    #
    # Load the paths
    #

    # Modify the paths based on the user requests.

    if raw_path is not None:
        raw_path = check_path(raw_path, make_absolute=True)

    setup.state["raw_path"] = raw_path
    logger.debug(f"Set raw_path to {raw_path}")

    if cal_path is not None:
        cal_path = check_path(cal_path, make_absolute=True)

    setup.state["cal_path"] = cal_path
    logger.debug(f"Set cal_path to {cal_path}")

    if proc_path is not None:
        proc_path = check_path(proc_path, make_absolute=True)

    setup.state["proc_path"] = proc_path
    logger.debug(f"Set proc_path to {proc_path}")

    if qa_path is not None:
        qa_path = check_path(qa_path, make_absolute=True)

    setup.state["qa_path"] = qa_path
    logger.debug(f"Set qa_path to {qa_path}")

    if toml_path is not None:
        toml_path = check_path(toml_path, make_absolute=True)

    setup.state["toml_path"] = toml_path
    logger.debug(f"Set toml_path to {toml_path}")


    #
    # Now ensure that `raw_path` does not equal any of the other paths
    #

    if setup.state["raw_path"] is not None:

        if setup.state["raw_path"] == setup.state["cal_path"]:
            message = (
                "The parameter `raw_path` cannot be the same as the "
                + "parameter `cal_path`."
            )
            raise pySpextoolError(message)

        if setup.state["raw_path"] == setup.state["proc_path"]:
            message = (
                "The parameter `raw_path` cannot be the same as the "
                + "parameter `proc_path`."
            )
            raise pySpextoolError(message)

        if setup.state["raw_path"] == setup.state["qa_path"]:
            message = (
                "The parameter `raw_path` cannot be the same as the "
                + "parameter `qa_path`."
            )
            raise pySpextoolError(message)

        if setup.state["raw_path"] == setup.state["toml_path"]:
            message = (
                "The parameter `raw_path` cannot be the same as the "
                + "parameter `toml_path`."
            )
            raise pySpextoolError(message)



def _set_plotinfo():
    # Store the modified toml file.

    plots = setup.state["toml_parameters"]["setup"]["plot"]

    setup.plots["qa_extension"] = plots["qa_extension"]

    setup.plots["spectrum_linewidth"] = plots["spectrum_linewidth"]

    setup.plots["zoomspectrum_linewidth"] = plots["zoomspectrum_linewidth"]

    setup.plots["spine_linewidth"] = plots["spine_linewidth"]

    setup.plots["ticks_direction"] = plots["ticks_direction"]

    setup.plots["ticks_top"] = plots["ticks_top"]

    setup.plots["ticks_right"] = plots["ticks_right"]

    setup.plots["font_size"] = plots["font_size"]

    setup.plots["square_size"] = np.array(plots["square_size"])

    setup.plots["qa_extension"] = plots["qa_extension"]

    setup.plots["landscape_size"] = np.array(plots["landscape_size"])

    setup.plots["portrait_size"] = np.array(plots["portrait_size"])

    qafile_info = {
        "plot_number": None,
        "figure_size": setup.plots["landscape_size"],
        "font_size": setup.plots["font_size"],
        "scale": 1,
        "spectrum_linewidth": setup.plots["zoomspectrum_linewidth"],
        "spine_linewidth": setup.plots["spine_linewidth"],
        "extension": setup.plots["qa_extension"],
        "path": setup.state["qa_path"],
        "filename_root": "",
        "xlabel": "",
        "title": "",
    }

    qashow_info = {
        "plot_number": 0,
        "figure_size": (0, 0),
        "font_size": 12,
        "scale": 1,
        "spectrum_linewidth": setup.plots["zoomspectrum_linewidth"],
        "spine_linewidth": setup.plots["spine_linewidth"],
        "block": setup.state["toml_parameters"]["setup"]["qa_showblock"],
        "xlabel": "",
        "title": "",
    }

    setup.plots["qafile_info"] = qafile_info
    setup.plots["qashow_info"] = qashow_info


def _set_version():
    setup.state["version"] = __version__
    logger.debug(f"Version set to {setup.state['version']}")
