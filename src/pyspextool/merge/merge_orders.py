import numpy as np
import logging
import matplotlib.pyplot as pl
import os

from pyspextool import config as setup
from pyspextool.merge import config
from pyspextool.io.check import check_parameter
from pyspextool.io import toml
from pyspextool.pyspextoolerror import pySpextoolError
from pyspextool.merge.core import merge_spectra
from pyspextool.merge.qaplots import plot_merges

logger = logging.getLogger("pyspextool")

def merge_orders(
    merge_apertures: int = None,
    verbose: bool = None,
    qa_show: bool = None,
    qa_showscale: float = None,
    qa_showblock: bool = None,
    qa_write: bool = None,
):
    """
    To merge the orders.

    Parameters
    ----------
    merge_apertures : int, list, default None
        The aperture number or a list of aperture numbers to merge.
        The apetures are index starting with 1.
        If None, then all apertures are written to disk.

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
    bool
        If True, merging was successful.

    """

    #
    # Do standard checks
    #

    # Check to ensure previous steps completed.

    if config.state["load_done"] is False:
        message = "Spectra have not been loaded.  Please run load_spectra.py."
        raise pySpextoolError(message)

    # Check the parameters and keywords

    # fmt: off

    check_parameter("merge_orders", "merge_apertures", 
                    merge_apertures, ["NoneType", "int", "list"])
    
    # fmt: on

    # Check user inputs against defaults

    parms = toml.compare_user2toml(
        setup.state['toml_parameters'],
        {'setup.verbose':verbose},
        {'setup.qa_write':qa_write},
        {'setup.qa_show':qa_show},
        {'setup.qa_showscale':qa_showscale},
        {'setup.qa_showblock':qa_showblock}
    )

    # Set Verbosity

    if parms["verbose"] is True:
        logger.setLevel(logging.INFO)

    else:
        logger.setLevel(logging.ERROR)

    #
    # Determine which apertures we are merging
    #

    possible_apertures = np.arange(1, config.state['napertures']+1)

    if merge_apertures is None:

        merge_apertures = possible_apertures

    else:

        # Convert the user input into a numpy array

        merge_apertures = np.array(merge_apertures)

        # Check to make sure they are requesting apertures that actually exist.

        result = np.all(np.isin(merge_apertures, possible_apertures))
        
        if result.item() is False:

            string = ', '.join(str(x) for x in list(possible_apertures))
            message = 'Only apertures '+string+' are avaiable for merging.'
            raise pySpextoolError(message)

    # Store the result

    config.state['merge_apertures'] = merge_apertures

    message = ' Merging apertures '+\
        ', '.join(str(x) for x in list(merge_apertures))+'.'
    logger.info(message)

                                                  
    #
    # Start the loop over requested apertures
    #

    merged_spectra = []
    for aperture in merge_apertures:

        # Get the first order

        idx = aperture-1
        merged_wavelength = config.state['rawspectra'][idx,0,:]
        merged_intensity = config.state['rawspectra'][idx,1,:]
        merged_uncertainty = config.state['rawspectra'][idx,2,:]
        merged_bitmask = config.state['rawspectra'][idx,3,:].astype(np.uint8)

        # Now add in other orders.

        for i in range(1,config.state['norders']):

            add_idx = (aperture-1) + i*config.state['napertures']

            add_wavelength = config.state['rawspectra'][add_idx,0,:]
            add_intensity = config.state['rawspectra'][add_idx,1,:]
            add_uncertainty = config.state['rawspectra'][add_idx,2,:]
            add_bitmask = config.state['rawspectra'][add_idx,3,:].astype(np.uint8)

            # Scale the add order?


            # Merge the results

            result = merge_spectra(
                merged_wavelength,
                merged_intensity,
                add_wavelength,
                add_intensity,
                anchor_uncertainty=merged_uncertainty,
                anchor_bitmask=merged_bitmask,
                add_uncertainty=add_uncertainty,
                add_bitmask=add_bitmask
            )
            
            merged_wavelength = result['wavelength']
            merged_intensity = result['intensity']
            merged_uncertainty = result['uncertainty']
            merged_bitmask = result['bitmask']
                        
        # Create spectrum to store

        spectrum = np.vstack((merged_wavelength,merged_intensity, 
                              merged_uncertainty, merged_bitmask))

        merged_spectra.append(spectrum)

    #
    # Make QA plot
    #

    if parms['qa_show'] is True:

        plot_merges(
            setup.plots['shifts'],
            setup.plots['subplot_size'],
            setup.plots['stack_max'],
            setup.plots['font_size'],
            parms['qa_showscale'],
            setup.plots['spectrum_linewidth'],
            setup.plots['spine_linewidth'],
            config.state['xlabel'],
            config.state['rawspectra'],
            config.state['orders'],
            1,
            merged_spectra
        )

        pl.show(block=parms['qa_showblock'])
        if parms['qa_showblock'] is False:

            pl.pause(1)
        
    if parms['qa_write'] is True:

        plot_merges(
            None,
            setup.plots['subplot_size'],
            setup.plots['stack_max'],
            setup.plots['font_size'],
            1,
            setup.plots['spectrum_linewidth'],
            setup.plots['spine_linewidth'],
            config.state['xlabel'],
            config.state['rawspectra'],
            config.state['orders'],
            1,
            merged_spectra
        )
        
        output_fullpath = os.path.join(
            setup.state['qa_path'],
            config.state['outputfile_rootname']+ \
            '_merges' + \
            setup.plots['qa_extension']
        )

        pl.savefig(output_fullpath)
        pl.close()

    #
    # Store the results and set the done variable
    # 

    config.state['merged_spectrum'] = merged_spectra

    config.state["merge_done"] = True
