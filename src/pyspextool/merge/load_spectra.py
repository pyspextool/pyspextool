import numpy as np
import logging

from pyspextool import config as setup
from pyspextool.merge import config as config
from pyspextool.io.check import check_parameter, check_sansfits
from pyspextool.io import toml
from pyspextool.io.files import make_full_path
from pyspextool.io.fitsheader import get_headerinfo
from pyspextool.io.read import read_spectra_fits
from pyspextool.pyspextoolerror import pySpextoolError

logger = logging.getLogger("pyspextool")


def load_spectra(
    inputfile_fullname: str,
    outputfile_rootname: str,
    verbose: bool = None,
) -> None:

    """
    Loads a pySpextool FITS file into memory to be merged.

    Parameters
    ----------
    inputfile_fullname : str
        The full file name )including the suffix '.fits') of the pySpextool FITS 
        file containing the multi-order spectra.

    outputfile_rootname : str
        A string giving the root of the output file name, e.g. 'Wolf359'.

    verbose : {None, True, False}
        Set to True to report updates to the command line.
        Set to False to not report updates to the command line.
        Set to None to default to the user of package .toml file value.

    Returns
    -------
    None

    """

    #
    # Do standard checks
    #

    # Check the parameters

    # fmt: off

    check_parameter("load_spectra", "file", 
                    inputfile_fullname, "str")

    check_parameter("load_spectra", "outputfile_rootname", 
                    outputfile_rootname, "str")

    check_sansfits(outputfile_rootname,'outputfile_rootname',
                   function='load_spectra')

    check_parameter("load_spectra", "verbose", 
                    verbose, ["NoneType", "bool"])

    # fmt: on

    # Check user inputs against defaults

    parms = toml.compare_user2toml(
        setup.state["toml_parameters"],
        {"setup.verbose": verbose},
    )

    # Set Verbosity

    if parms["verbose"] is True:
        logger.setLevel(logging.INFO)

    else:
        logger.setLevel(logging.ERROR)

    #
    # Now start the work
    #

    # Clear the state variables

    config.state.clear()

    #
    # Store user inputs
    #

    config.state["inputfile_fullname"] = inputfile_fullname
    config.state["outputfile_rootname"] = outputfile_rootname

    logger.info(" Order Merging\n--------------------\n")
    logger.info(" Loading the spectra.")

    fullpath = make_full_path(
        setup.state["proc_path"], config.state["inputfile_fullname"], exist=True
    )

    spectra, data = read_spectra_fits(fullpath)

    spectra = spectra.astype(np.float64)

    #    print(data.keys())
    hdrinfo = get_headerinfo(data["astropyheader"])
    # commented this next line out as there are no "telluric_keywords"
    #                             keywords=setup.state["telluric_keywords"])

    #
    # Is there more than one order?  If not, no need to merge.


    if data["norders"] == 1:
        message = " The file has only 1 order.  No merging required."
        raise pySpextoolError(message)

    #
    # Store the results
    #

    config.state["rawspectra"] = spectra
    config.state["data"] = data
    config.state["hdrinfo"] = hdrinfo
    config.state["norders"] = data["norders"]
    config.state["napertures"] = data["napertures"]
    config.state["orders"] = data["orders"]
    config.state["xlabel"] = hdrinfo["LXLABEL"][0]

    #
    # Let the user know how many apertures are included.
    #

    message = f" There are {data['napertures']}" f" apertures in this file."
    logger.info(message)

    #
    # Set done variables
    #

    config.state["load_done"] = True
    config.state["merge_done"] = False
