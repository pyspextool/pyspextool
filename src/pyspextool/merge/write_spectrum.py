from astropy.io import fits
import os
import logging

from pyspextool import config as setup
from pyspextool.merge import config
from pyspextool.io.check import check_parameter
from pyspextool.io import toml
from pyspextool.io.apertures_to_array import apertures_to_array
from pyspextool.plot.plot_spectra import plot_spectra
from pyspextool.pyspextoolerror import pySpextoolError

logger = logging.getLogger("pyspextool")

def write_spectrum(
    verbose:bool=None,
    qa_show:bool=None,
    qa_showscale:float=None,
    qa_showblock:bool=None,
    qa_write:bool=None):
    
    """
    To write merged spectra to disk.

    Parameters
    ----------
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

    """

    # 
    # Do standard checks
    #

    # Check to ensure previous steps completed.

    if config.state["merge_done"] is False:
        message = "Spectra have not been merged.  Please run merge_spectra.py."
        raise pySpextoolError(message)

    # Check parameters
    
    # fmt: off

    check_parameter('write_spectrum', 'verbose', 
                    verbose, ['NoneType', 'bool'])
    
    check_parameter('write_spectrum', 'qa_write', 
                    qa_write, ['NoneType', 'bool'])
    
    check_parameter('write_spectrum', 'qa_show', 
                    qa_show, ['NoneType', 'bool'])
    
    check_parameter('write_spectrum', 'qa_showscale', 
                    qa_showscale, ['int', 'float', 'NoneType'])
    
    check_parameter('write_spectrum', 'qa_showblock', 
                    qa_showblock, ['NoneType', 'bool'])
    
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
    # Now start the work
    #

    # Convert the list of apertures to a single array suitable for FITS

    result = apertures_to_array(
        config.state['merged_spectrum'],
        1,
        config.state['napertures']
    )

    # Get a header going

    hdrinfo = config.state["hdrinfo"]
    hdrinfo['NORDERS'][0] = 1
    hdrinfo['ORDERS'][0] = '1'
    hdrinfo['NAPS'][0] = config.state['napertures']

#    old_history = hdrinfo['HISTORY']
#
#    hdrinfo.pop('HISTORY')
#
    phdu = fits.PrimaryHDU()
    hdr = phdu.header

    # Add our keywords
    
    keys = list(hdrinfo.keys())

    for i in range(len(keys)):

        if keys[i] == 'COMMENT':

            pass

        else:

            hdr[keys[i]] = (hdrinfo[keys[i]][0], hdrinfo[keys[i]][1])
    
#    # Add the history
#
#    for hist in old_history:
#
#        hdr['HISTORY'] = hist

    #
    # Write the file out
    #

    fullpath = os.path.join(
        setup.state['proc_path'],
        config.state["outputfile_rootname"]+'.fits')
    
    fits.writeto(
        fullpath,
        result,
        hdr,
        overwrite=True)

    logger.info(' Wrote file '+os.path.basename(fullpath) + \
                ' to the proc directory.')

    #
    # Do the QA plotting
    #

    if parms['qa_show'] is True:

        figure_size = (setup.plots['landscape_size'][0]*parms['qa_showscale'],
                       setup.plots['landscape_size'][1]*parms['qa_showscale'])

        font_size = setup.plots['font_size']*parms['qa_showscale']
        
        plot_spectra(
            fullpath,
            ytype='flux and uncertainty',
            spectrum_linewidth=setup.plots['spectrum_linewidth'],
            spine_linewidth=setup.plots['spine_linewidth'],            
            title=os.path.basename(fullpath),
            showblock=parms['qa_showblock'],
            plot_number=setup.plots['merged'],
            figure_size=figure_size,
            font_size=font_size,
            colors=['green','black']
        )


    if parms['qa_write'] is True:

        file_fullpath = os.path.join(
            setup.state['qa_path'],
            config.state["outputfile_rootname"]+
            setup.plots['qa_extension']
        )
        
        plot_spectra(
            fullpath,
            ytype='flux and uncertainty',
            spectrum_linewidth=setup.plots['spectrum_linewidth'],
            spine_linewidth=setup.plots['spine_linewidth'],            
            title=os.path.basename(fullpath),
            output_fullpath=file_fullpath,
            figure_size=setup.plots['landscape_size'],
            font_size=setup.plots['font_size'],
            colors=['green','black']
        )


