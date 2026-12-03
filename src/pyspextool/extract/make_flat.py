import importlib
import os
import numpy as np
import logging
from decimal import Decimal, getcontext

from pyspextool import config as setup
from pyspextool.io import write
from pyspextool.extract import core
from pyspextool.io.check import check_parameter, check_sansfits
from pyspextool.io.files import files_to_fullpath
from pyspextool.io.read import read_flatcal_file
from pyspextool.io import toml
from pyspextool.io.fitsheader import average_headerinfo
from pyspextool.plot.plot_image import plot_image
from pyspextool.utils import math

logger = logging.getLogger("pyspextool")


def make_flat(
    files: list | str,
    output_filename_root: str,
    correct_nonlinearity=None,
    detector_info: dict = None,
    normalize: bool = None,
    verbose: bool = None,
    qa_show: bool = None,
    qa_showscale: int | float = None,
    qa_showblock: bool = None,
    qa_write: bool = None,
):
    """
    To create a (normalized) pySpextool flat field file.

    Parameters
    ----------
    files : str or list
        If type is str, then a comma-separated string of full file names,
        e.g. 'spc00001.a.fits, spc00002.b.fits'.

        If type is list, then a two-element list where
        files[0] is a str giving the perfix, files[1] is a str giving the
        index numbers of the files, e.g. ['spc', '1-2,5-10,13,14'].

    output_filename_root : str
        The root of the filename (sans .fits) of the flat field image
        to write to disk.

    correct_nonlinearity : {None, False, True}
        Set to None to default to the user or package .toml value.
        Set to True to correct for non-linearity.
        Set to False to not correct for non-linearity.

    detector_info : dict, deafult None
        A dictionary with any information that needs to be passed to the
        instrument specific readfits program.

    normalize : {None, True, False}
        Set to None to default to the user or package .toml value.
        Set to True to normalize the orders.
        Set to False to NOT normalize the orders.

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

    qa_showscale : float or int, default=None
        Set to None to default to the user or package .toml value.
        The scale factor by which to increase or decrease the default size of
        the plot window.  This does NOT affect plots written to disk.

    Returns
    -------
    dict, optional 
        `"make_flat_qafile_locateorders_fullpath"`: str
            The full path to the _locateorders QA plot.

        `"make_flat_qafile_normalized_fullpath"` : str
            The full path to the _normalized QA plot.

        `"make_flat_fitsfile_flat_fullpath"` : str
            The full path to the .fits file.

    """

    #
    # Do standard checks
    #

    # Check the input parmameters
    # fmt: off

    check_parameter('make_flat', 'files', 
                    files, ['str', 'list'])

    check_parameter('make_flat', 'output_filename_root', 
                    output_filename_root, 'str')

    check_sansfits(output_filename_root, 'output_filename_root', 
                   function='make_flat')

    check_parameter('make_flat', 'correct_nonlinearity', 
                    correct_nonlinearity, ['NoneType','bool'])

    check_parameter('make_flat', 'detector_info', 
                    detector_info, ['dict', 'NoneType'])

    check_parameter('make_flat', 'normalize', 
                    normalize, ['NoneType', 'bool'])

    check_parameter('make_flat', 'verbose', 
                    verbose, ['NoneType', 'bool'])

    check_parameter('make_flat', 'qa_write', 
                    qa_write, ['NoneType', 'bool'])

    check_parameter('make_flat', 'qa_show', 
                    qa_show, ['NoneType', 'bool'])

    check_parameter('make_flat', 'qa_showscale', 
                    qa_showscale, ['NoneType', 'int', 'float'])    

    check_parameter('make_flat', 'qa_showblock', 
                    qa_showblock, ['NoneType', 'bool'])

    # fmt: on

    #
    # Check user parameters against defaults
    #

    parms = toml.compare_user2toml(
        setup.state["toml_parameters"],
        {"extract.make_flat.correct_nonlinearity": correct_nonlinearity},
        {"extract.make_flat.normalize": normalize},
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

    #
    # Now start the work
    #

    outputs = {
        "make_flat_qafile_locateorders_fullpath":None,
        "make_flat_qafile_normalized_fullpath":None,
        "make_flat_fitsfile_flat_fullpath":None
    }

    # Let the user know what you are doing.

    message = " Generating Flat Field"
    logging.info(message + "\n" + "-" * (len(message) + 5) + "\n")

    # Load the instrument module for the read_fits program

    module = (
        "pyspextool.instruments."
        + setup.state["instrument"]
        + "."
        + setup.state["instrument"]
    )

    instr = importlib.import_module(module)

    #
    # Load the files into memory
    #

    # Create the file names

    print(setup.state['raw_path'])
    # print(files)
    # print(setup.state['nint'])
    # print(setup.state['suffix'])
    # print(setup.state['input_suffix'])

    result = files_to_fullpath(
        setup.state["raw_path"],
        files,
        setup.state["nint"],
        setup.state["raw_fits_suffix"],
        setup.state["raw_fits_extension"],
    )
    files_fullpath = result[0]
    files_fullname = result[2]

    # Get the mode name from the first file in order to obtain the
    # _flatinfo.fits file.

    result = instr.read_fits(
        files_fullpath, setup.state["linearity_info"], verbose=False
    )

    hdr = result[2]
    mode = hdr[0]["MODE"][0]

    modefile = os.path.join(setup.state["instrument_path"], mode + "_flatinfo.fits")

    modeinfo = read_flatcal_file(modefile)

    # Load the FITS files into memory

    logging.info(" Loading the images.")
    result = instr.read_fits(
        files_fullpath,
        setup.state["linearity_info"],
        rotate=modeinfo["rotation"],
        keywords=setup.state["extract_keywords"],
        linearity_correction=parms["correct_nonlinearity"],
        extra=detector_info,
        verbose=parms["verbose"],
    )

    img = result[0]
    hdr = result[2]
    mask = result[3]

    # Average the headers and combine the masks

    average_header = average_headerinfo(hdr)
    flag = math.combine_flag_stack(mask)

    #
    # Combine the images
    #

    # Now scale their intensities to a common flux level

    logging.info(" Scaling the images.")

    simgs, svars, scales = math.scale_data_stack(img, None)

    # Now median the scaled images

    logging.info(" Medianing the images.")

    med, munc = math.median_data_stack(simgs)

    #
    # Locate the orders
    #

    # Get set up for QA plotting

    if parms["qa_write"] is True:
        qafile_fullname = (
            output_filename_root + "_locateorders" + setup.plots["qa_extension"]
        )
        qafile_fullpath = os.path.join(setup.state["qa_path"], qafile_fullname)
        outputs["make_flat_qafile_locateorders_fullpath"] = qafile_fullpath

    else:
        qafile_fullpath = None

    logging.info(" Locating the orders.")

    result = core.locate_orders(
        med,
        modeinfo["guesspos"],
        modeinfo["xranges"],
        modeinfo["step"],
        modeinfo["slith_range"],
        modeinfo["edgedeg"],
        modeinfo["ybuffer"],
        modeinfo["flatfrac"],
        modeinfo["comwidth"],
        qa_plotnumber=setup.plots["locate_orders"],
        qa_fontsize=setup.plots["font_size"],
        qa_figuresize=setup.plots["square_size"],
        qa_show=parms["qa_show"],
        qa_showblock=parms["qa_showblock"],
        qa_showscale=parms["qa_showscale"],
        qa_fullpath=qafile_fullpath,
    )

    edgecoeffs = result[0]
    xranges = result[1]

    #
    # Normalize the flat if requested
    #

    if parms["normalize"] is True:
        logging.info(" Normalizing the median flat.")

        nimg, nvar, rms = core.normalize_flat(
            med,
            edgecoeffs,
            xranges,
            modeinfo["slith_arc"],
            modeinfo["nxgrid"],
            modeinfo["nygrid"],
            var=munc**2,
            ybuffer=modeinfo["ybuffer"],
            verbose=parms["verbose"],
        )

    else:
        nimg = med
        nvar = munc**2
        rms = np.full((len(modeinfo["orders"])), np.nan)

    # Protect against zeros

    z = np.where(nimg <= 0)
    nimg[z] = 1

    #
    # Create the order mask
    #

    nrows, ncols = np.shape(med)
    ordermask = core.make_ordermask(
        ncols, nrows, edgecoeffs, xranges, modeinfo["orders"]
    )

    #
    # Make the QA plot
    #

    orders_plotinfo = {
        "edgecoeffs": edgecoeffs,
        "xranges": xranges,
        "orders": modeinfo["orders"],
        "idl_unrotate": 0,
    }

    if parms["qa_show"] is True:

        plot_image(
            nimg,
            mask=flag,
            orders_plotinfo=orders_plotinfo,
            figure_size=setup.plots["square_size"] * parms["qa_showscale"],
            font_size=setup.plots["font_size"] * parms["qa_showscale"],
            showblock=parms["qa_showblock"],
            plot_number=setup.plots["flat"],
        )

    if parms["qa_write"] is True:
        qafile_filename = (
            output_filename_root + "_normalized" + setup.plots["qa_extension"]
        )

        qafile_fullpath = os.path.join(setup.state["qa_path"], qafile_filename)

        outputs["make_flat_qafile_normalized_fullpath"] = qafile_fullpath

        plot_image(
            nimg,
            mask=flag,
            orders_plotinfo=orders_plotinfo,
            output_fullpath=qafile_fullpath,
            figure_size=setup.plots["square_size"],
            font_size=setup.plots["font_size"],
        )

    #
    # Write the file to disk
    #

    # Create the HISTORY

    history = (
        "This flat was created by scaling the files "
        + ", ".join(str(b) for b in files_fullname)
        + " to a common "
        + "median flux level and then medianing the scaled imges.  "
        + "The variance is given by (1.4826*MAD)**2/nimages where MAD "
        + "is the median absolute deviation.  The zeroth bit of pixels "
        + "in the third extension are set if their corresponding "
        + "intensity values are greater than LINCORMAX.  User selected "
        + "FITS keywords are from the first frame in the series."
    )

    # Get the slit widths and resolving power and write to disk

    slitw_arc = float(average_header["SLIT"][0][0:3])
    getcontext().prec = 2
    slitw_pix = float(Decimal(slitw_arc) / Decimal(modeinfo["ps"]))
    resolvingpower = int(Decimal(modeinfo["rpppix"]) / Decimal(slitw_pix))

    # Write it to disk.

    output_fullpath = os.path.join(
        setup.state["cal_path"], output_filename_root + ".fits"
    )

    outputs["make_flat_fitsfile_flat_fullpath"] = output_fullpath

    write.write_flat_fits(
        nimg,
        nvar,
        flag,
        ordermask,
        average_header,
        modeinfo["rotation"],
        modeinfo["orders"],
        edgecoeffs,
        xranges,
        modeinfo["ybuffer"],
        modeinfo["ps"],
        modeinfo["slith_pix"],
        modeinfo["slith_arc"],
        slitw_pix,
        slitw_arc,
        mode,
        rms,
        resolvingpower,
        setup.state["version"],
        history,
        output_fullpath,
        overwrite=True,
    )

    message = "Flat field file " + output_filename_root + ".fits written to disk.\n"
    logging.info(message)

    return outputs
