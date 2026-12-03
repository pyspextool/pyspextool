from pyspextool import config as setup

from pyspextool.merge.load_spectra import load_spectra
from pyspextool.merge.merge_orders import merge_orders
from pyspextool.merge.write_spectrum import write_spectrum
from pyspextool.io import toml
from pyspextool.io.check import check_parameter, check_sansfits


def merge(
    file: str,
    outputfile_rootname: str,
    merge_apertures: int = None,
    verbose: bool = None,
    qa_show: bool = None,
    qa_showscale: float = None,
    qa_showblock: bool = None,
    qa_write: bool = None,
)-> None:
    """
    Parameters
    ----------
    file : str
        The name of the pySpextool FITS file containing the multi-order spectra.

    outputfile_rootname : str
        A string giving the root of the output file name, e.g. 'Wolf359'.

    merge_apertures : int, list, default None
        The aperture number or a list of aperture numbers to merge.
        The apetures are index starting with 1.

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
    None
        Writes a pySpextool FITS file to disk.

    """

    #
    # Do standard checks
    #

    # Check parameters

    # fmt: off

    check_parameter("merge", "file", 
                    file, "str")

    check_parameter("merge", "outputfile_rootname", 
                    outputfile_rootname, "str")

    check_sansfits(outputfile_rootname,'outputfile_rootname',
                   function='merge')

    check_parameter("merge", "merge_apertures", 
                    merge_apertures, ["NoneType", "int", "list"])

    check_parameter('merge', 'verbose', 
                    verbose, ['NoneType', 'bool'])

    check_parameter('merge', 'qa_write', 
                    qa_write, ['NoneType', 'bool'])

    check_parameter('merge', 'qa_show', 
                    qa_show, ['NoneType', 'bool'])

    check_parameter('merge', 'qa_showscale', 
                    qa_showscale, ['int', 'float', 'NoneType'])

    check_parameter('merge', 'qa_showblock', 
                    qa_showblock, ['NoneType', 'bool'])

    # fmt: on

    # Check user inputs against defaults

    parms = toml.compare_user2toml(
        setup.state["toml_parameters"],
        {"setup.verbose": verbose},
        {"setup.qa_write": qa_write},
        {"setup.qa_show": qa_show},
        {"setup.qa_showscale": qa_showscale},
        {"setup.qa_showblock": qa_showblock},
    )

    #
    # Now start the work
    #

    # Load the spectrum

    load_spectra(file, outputfile_rootname, verbose=parms["verbose"])

    # Merge the orders

    merge_orders(
        merge_apertures=merge_apertures,
        verbose=parms["verbose"],
        qa_show=parms["qa_show"],
        qa_showscale=parms["qa_showscale"],
        qa_showblock=parms["qa_showblock"],
        qa_write=parms["qa_write"],
    )

    # Write the file to disk

    write_spectrum(
        verbose=parms["verbose"],
        qa_show=parms["qa_show"],
        qa_showscale=parms["qa_showscale"],
        qa_showblock=parms["qa_showblock"],
        qa_write=parms["qa_write"],
    )
