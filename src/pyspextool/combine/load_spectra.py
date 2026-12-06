import numpy as np
import logging
from astropy.io import fits
import matplotlib.pyplot as pl
import os

from pyspextool import config as setup
from pyspextool.combine import config 
from pyspextool.io.check import check_parameter, check_file, check_sansfits
from pyspextool.io import toml
from pyspextool.combine.qaplots import plot_allorders
from pyspextool.io.files import files_to_fullpath
from pyspextool.io.read import read_spectra_fits
from pyspextool.io.fitsheader import get_headerinfo

logger = logging.getLogger("pyspextool")


def load_spectra(
    filenames:str | list,
    outputfile_rootname:str,
    verbose:bool=None,
    qa_show:bool=None,
    qa_showscale:float | int=None,
    qa_showblock:bool=None,
    qa_write:bool=None,
):


    """
    To load spectra to later be combined.

    Parameters
    ----------
    filenames : str or list
        If type is str, then a comma-separated string of full file names, 
        e.g. 'spc00001.a.fits, spc00002.b.fits'.

        If type is list, then a two-element list where
        filenames[0] is a string giving the perfix.
        filenames[1] is a string giving the index numbers of the files.

        e.g. ['spc', '1-2']

    outputfile_rootname : str
        The output file name sans '.fits'.
    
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
       `"load_spectra_qafile_image_fullpath"`: str, default None
           The fullpath to the the QA plot.

    
    """

    #
    # Do standard checks
    #

    # Check the parameters

    # fmt: off

    check_parameter('load_spectra', 'filenames', 
                    filenames, ['str', 'list'])

    check_parameter('load_spectra', 'outputfile_rootname', 
                    outputfile_rootname, 'str')

    check_sansfits(outputfile_rootname, 'outputfile_rootname',
                   function='load_spectra')

    check_parameter('load_spectra', 'verbose', 
                    verbose, ['NoneType', 'bool'])
    
    check_parameter('load_spectra', 'qa_write', 
                    qa_write, ['NoneType', 'bool'])

    check_parameter('load_spectra', 'qa_show', 
                    qa_show, ['NoneType', 'bool'])

    check_parameter('load_spectra', 'qa_showscale', 
                    qa_showscale, ['int', 'float', 'NoneType'])

    check_parameter('load_spectra', 'qa_showblock', 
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

    #
    # Start the real work
    #

    logger.info(' Combining Spectra\n-----------------------\n')
    logger.info(' Loading the spectra.')
    
    #
    # Create the file names
    #

    results = files_to_fullpath(
        setup.state['proc_path'],
        filenames,
        setup.state['nint'],
        '',
        '.fits')

    inputfiles_fullpaths = results[0]
    inputfiles_fullnames = results[2]

    check_file(inputfiles_fullpaths)

    config.state['inputfiles_fullpaths'] = inputfiles_fullpaths
    config.state['inputfiles_fullnames'] = inputfiles_fullnames
    config.state['nfiles'] = len(inputfiles_fullpaths)
    config.state['outputfile_rootname'] = outputfile_rootname
    
    #
    # Read the first file and store useful things
    #

    first_spectra, info = read_spectra_fits(
        config.state['inputfiles_fullpaths'][0])

    config.state['npixels'] = np.size(first_spectra[0,0,:])
    config.state['module'] = info['module']    
    config.state['orders'] = info['orders']
    config.state['norders'] = len(info['orders'])
    config.state['napertures'] = info['napertures']
    config.state['xlabel'] = info['lxlabel']
    config.state['ylabel'] = info['lylabel']    
    config.state['xunits'] = info['xunits']

    #
    # Determine the combination type
    #

    if config.state['nfiles'] == 1:

        config.state['combine_apertures'] = True 

    else:  

        config.state['combine_apertures'] = False

    #
    #  Compute various values and build the various arrays and lists.
    #

    if config.state['combine_apertures'] is True:

        config.state['final_napertures'] = 1
        config.state['nspectra'] = 2*config.state['nfiles']
        config.state['scales'] = np.full(config.state['nspectra'], 1)
        inputfiles_fullnames.append(inputfiles_fullnames[0])
        
    else:

        config.state['final_napertures'] = config.state['napertures']
        config.state['nspectra'] = config.state['nfiles']
        shape = (config.state['nspectra'], config.state['final_napertures'])
        config.state['scales'] = np.full(shape,1)

    #
    # Create output arrays, wavelength first, then the others
    #

    shape = (config.state['final_napertures'], 
             config.state['norders'],
             config.state['npixels']
             )

    wavelengths = np.full(shape, np.nan)

    shape = (config.state['final_napertures'], 
             config.state['norders'],
             config.state['nspectra'], 
             config.state['npixels']
             )

    intensities = np.full(shape, np.nan)
    uncertainties = np.full(shape, np.nan)
    bitmasks = np.full(shape, 0, dtype=np.int8)

    #
    # Now start the loop over each file
    #

    headers = []

    ignore_keywords  = setup.state['combine_ignore_keywords']

    for i in range(config.state['nfiles']):

        for j in range(config.state['norders']):

            for k in range(config.state['napertures']):

                # read the file

                hdul = fits.open(config.state['inputfiles_fullpaths'][i])
                hdul[0].verify('silentfix')
                # this was needed to correct hdr problems
                spectra = hdul[0].data
                header = hdul[0].header
                hdul.close()

                # Grab header keywords and store

                info = get_headerinfo(header,ignore_keywords=ignore_keywords)
                headers.append(info)

                # store the data

                if config.state['combine_apertures'] is False:

                    idx = j*config.state['napertures']+k
                    wavelengths[k,j,:] = spectra[idx,0,:]
                    intensities[k,j,i,:] = spectra[idx,1,:]
                    uncertainties[k,j,i,:] = spectra[idx,2,:]
                    bitmasks[k,j,i,:] = \
                        np.nan_to_num(spectra[idx,3,:]).astype(np.int8)

                else:

                    idx = j*config.state['napertures']+k
                    wavelengths[0,j,:] = spectra[idx,0,:]
                    intensities[0,j,k,:] = spectra[idx,1,:]
                    uncertainties[0,j,k,:] = spectra[idx,2,:]
                    bitmasks[0,j,k,:] = \
                        np.nan_to_num(spectra[idx,3,:]).astype(np.int8)

    #
    # Load into memory
    #
    
    config.state['headers'] = headers
    config.state['wavelengths'] = wavelengths
    config.state['intensities'] = intensities
    config.state['uncertainties'] = uncertainties
    config.state['bitmasks'] = bitmasks
    config.state['spectra_scaled'] = False
        
    #
    # Do the QA
    #

    outputs = {
        "load_spectra_qafile_image_fullpath":None, 
    }        

    if parms['qa_write'] is True:

        plot_allorders(
            None,
            setup.plots['landscape_size'],
            setup.plots['font_size'],
            setup.plots['spectrum_linewidth'],
            setup.plots['spine_linewidth'],
            inputfiles_fullnames,
            scalerange=None,
            title='Raw Spectra'
        )
        
        fullpath = os.path.join(
            setup.state['qa_path'],
            outputfile_rootname+'_raw'+\
            setup.plots['qa_extension']
        )

        outputs["load_spectra_qafile_image_fullpath"] = fullpath


        pl.savefig(fullpath)
        pl.close()

    if parms['qa_show'] is True:

        scaled_size = setup.plots['landscape_size']*parms['qa_showscale']
        scaled_font = setup.plots['font_size']*parms['qa_showscale']
        
        plot_allorders(
            setup.plots['combine_spectra'],
            scaled_size,
            scaled_font,
            setup.plots['spectrum_linewidth'],
            setup.plots['spine_linewidth'],
            inputfiles_fullnames,
            scalerange=None,                       
            title='Raw Spectra'
        )
        
        pl.show(block=parms['qa_showblock'])
        if parms['qa_showblock'] is False: 
            pl.pause(1)

    #
    # Set the done variables
    #

    config.state['load_done'] = True
    config.state['scale_done'] = False
        
    return outputs
    
    
    
    
    
