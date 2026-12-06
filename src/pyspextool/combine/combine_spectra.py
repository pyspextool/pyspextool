import numpy as np
from astropy.io import fits
import os
import logging

from pyspextool import config as setup
from pyspextool.combine import config as config
from pyspextool.io.check import check_parameter
from pyspextool.io import toml
from pyspextool.utils import math
from pyspextool.io.fitsheader import average_headerinfo
from pyspextool.utils.split_text import split_text
from pyspextool.pyspextoolerror import pySpextoolError
from pyspextool.plot.plot_spectra import plot_spectra

logger = logging.getLogger("pyspextool")

def combine_spectra(
    statistic:str=None,
    robust_sigma_threshold:int | float=None,
    verbose:bool=None,
    qa_show:bool=None,
    qa_showscale:float | int=None,
    qa_showblock:bool=None,
    qa_write:bool=None,
):


    """
    To combine the spectra and write the results to disk

    Parameters
    ----------
    statistic : {'robust weighted mean', 'robust mean', 'weighted mean', 
                 'mean', 'median'}
        For the means, the uncertainty is the standard error on the 
        mean, e.g. s/np.sqrt(n) where s is the sample standard deviation and 
        n is the number of data points.

        For the median, the uncertainty is given by 1.482*MAD/np.sqrt(n) where
        MAD is the median absolute deviation and is given by,

        1.482*median(|x_i-x_med|).

    robust_sigma_threshold : float or int, default 8
        The sigma threshold of a robust statistic is requested.   Values are 
        identified as outliers if 

        |x_i - x_med|/MAD > robust_sigma_threshold,

        where x_i is the ith data point, x_med is the median of the data, and 
        MAD is the median absolute deviation given by,

        1.482*median(|x_i-x_med|).
        
    verbose : {None, True, False}
        Set to True to report updates to the command line.
        Set to False to not report updates to the command line.
        Set to None to default to setup.state['verbose'].
    
    qa_show : {None, True, False}
        Set to True to show a QA plot on the screen.
        Set to False to not show a QA plot on the screen.
        Set to None to default to setup.state['qa_show'].

    qa_write : {None, True, False}
        Set to True to write a QA plot to disk
        Set to False to not write a QA plot to disk.
        Set to None to default to setup.state['qa_write'].
    
    qa_showblock : {None, True, False}
        Set to True to block the screen QA plot.
        Set to False to not block the screen QA plot.
        Set to None to default to setup.state['qa_block'].
    
    qa_showscale : float or int, default=None
        The scale factor by which to increase or decrease the default size of
        the plot window.  Set to None to default to setup.state['qa_scale'].    
        
    Returns
    -------
    dict
       `"combine_spectra_qafile_fullpath"`: str, default None
           The fullpath to the the QA plot.


    """


    #
    # Do standard checks
    #

    # Check to make sure we can proceed.

    if config.state['scale_done'] is False:

        message = 'Previous steps complete.  Please run combine.scale_spectra.'
        raise pySpextoolError(message)
    
    # Check the parameters
    # fmt: off

    check_parameter('combine_spectra', 'statistic', 
                    statistic, ['NoneType', 'str'])
#                    possible_values=[config.state['statistics'],None])

    check_parameter('combine_spectra', 'robust_sigma_threshold', 
                    robust_sigma_threshold, ['int', 'float','NoneType'])  
          
    check_parameter('combine_spectra', 'verbose', 
                    verbose, ['NoneType', 'bool'])

    check_parameter('combine_spectra', 'qa_write', 
                    qa_write, ['NoneType', 'bool'])

    check_parameter('combine_spectra', 'qa_show', 
                    qa_show, ['NoneType', 'bool'])

    check_parameter('combine_spectra', 'qa_showscale', 
                    qa_showscale, ['int', 'float', 'NoneType'])

    check_parameter('combine_spectra', 'qa_showblock', 
                    qa_showblock, ['NoneType', 'bool'])
    
    # fmt: on

    # Check user inputs against defaults

    parms = toml.compare_user2toml(
        setup.state['toml_parameters'],
        {'combine.combine_spectra.statistic':statistic},
        {'combine.combine_spectra.robust_sigma_threshold':
         robust_sigma_threshold},
        {'setup.verbose':verbose},
        {'setup.qa_write':qa_write},
        {'setup.qa_show':qa_show},
        {'setup.qa_showscale':qa_showscale},
        {'setup.qa_showblock':qa_showblock}
    )

    #
    # Start the real work
    #
    
    # Create output arrays

    intensity = np.full_like(config.state['wavelengths'], np.nan)
    uncertainty = np.full_like(config.state['wavelengths'], np.nan)
    bitmask = np.full_like(config.state['wavelengths'], 0,dtype=np.int8)


    logging.info(' Combining the spectra using a '+parms['statistic']+'.')
    
    #
    #  Loop over apertures and orders
    #

    for i in range(config.state['final_napertures']):

        for j in range(config.state['norders']):

            data = config.state['intensities'][i,j,:,:]
            unc = config.state['uncertainties'][i,j,:,:]
            var = config.state['uncertainties'][i,j,:,:]**2

            # First do the data

            if parms['statistic'] == 'robust weighted mean':

                result = math.mean_data_stack(
                    data, 
                    robust_sigma_threshold=parms['robust_sigma_threshold'],
                    weights=1/var, 
                    stderr=True)

            elif parms['statistic'] == 'robust mean':

                result = math.mean_data_stack(
                    data, 
                    robust_sigma_threshold=parms['robust_sigma_threshold'], 
                    stderr=True)

            elif parms['statistic'] == 'weighted mean':

                result = math.mean_data_stack(
                    data,
                    weights=1/var, 
                    stderr=True)

            elif parms['statistic'] == 'mean':

                result = math.mean_data_stack(
                    data,
                    stderr=True)

            elif parms['statistic'] == 'median':                        

                result = math.median_data_stack(
                    data,
                    stderr=True)

            mean = result[0]
            unc = result[1]

            # Now do the mask

            array = config.state['bitmasks'][i,j,:,:]
            mask = math.combine_flag_stack(array)

            # Store the results

            intensity[i,j,:] = mean
            uncertainty[i,j,:] = unc
            bitmask[i,j,:] = mask

    #
    # Write the results to disk
    #

    # Create an array into which you can store the results

    
    shape = (config.state['norders']*config.state['final_napertures'],4, \
             config.state['npixels'])
    array = np.empty(shape)

    # File the array with the result of the combination
    
    for i in range(config.state['norders']):

        for j in range(config.state['final_napertures']):        

            idx = i*config.state['final_napertures']+j            
            array[idx,0,:]  = config.state['wavelengths'][j,i]
            array[idx,1,:]  = intensity[j,i]
            array[idx,2,:]  = uncertainty[j,i]
            array[idx,3,:]  = bitmask[j,i]

    # Determine useful things depending on combination mode
        
    if config.state['combine_apertures'] is False:

        napertures_combined = 0
        avehdr = average_headerinfo(config.state['headers'])

    else:

        napertures_combined = 2
        avehdr = config.state['headers'][0]
        avehdr['TOTITIME'] = [2*avehdr['TOTITIME'][0],
                              ' Total integration time (sec)']

    # Store the history

    old_history = avehdr['HISTORY']

    # remove it from the avehdr

    avehdr.pop('HISTORY')

    #
    # Add things to the average header
    #

    avehdr['MODULE'][0] = 'combine'

    avehdr['FILENAME'][0] = config.state['outputfile_rootname']+'.fits'


    avehdr['NAPS'][0] = config.state['final_napertures']

    avehdr['CMB_NFL'] = [config.state['nfiles'],
                          'Number of spectra files combined']

    avehdr['CMB_NAP'] = [napertures_combined,
                          'Number of apertures combined']

    avehdr['CMB_STAT'] = [parms['statistic'],
                          'Combination statistic']

    avehdr['CMB_THSH'] = [parms['robust_sigma_threshold'],
                         'Combination robust threshold (if used)']   

    # Add the S/N ratio 

    for i in range(config.state['norders']):

        name = 'SNRO' + str(config.state['orders'][i]).zfill(3)
        comment = ' Median S/N for order ' + \
            str(config.state['orders'][i]).zfill(3)

        values = []
        for j in range(config.state['final_napertures']):        

            idx = i*config.state['final_napertures']+j
        
            signal = array[idx,1,:]
            noise = array[idx,2,:]
            
            values.append(str(int(np.round(np.nanmedian(signal/noise)))))

        avehdr[name] = [", ".join(values), comment]

                
    #
    # Create the header
    #
    
    # Create the basic headers

    phdu = fits.PrimaryHDU()
    hdr = phdu.header

    # Add our keywords
    
    keys = list(avehdr.keys())
    
    for i in range(len(keys)):

        if keys[i] == 'COMMENT':

            junk = 1

        else:

            hdr[keys[i]] = (avehdr[keys[i]][0], avehdr[keys[i]][1])

    # Strip the directories.

    files = config.state['inputfiles_fullnames']
                        
    # Deal with the general history

    history = 'The spectra in the file(s) '+', '.join(files)+\
              ' were combined using a '+parms['statistic']

    if 'robust' in parms['statistic']:

        history += ' with a sigma threshold of '+\
                   str(parms['robust_sigma_threshold'])+'.  '

    else:

        history += '.  '

    # Now do the modifications for each aperture

    for i in range(config.state['final_napertures']):

        history += 'Aperture '+str(i+1)+' modifications: '
        
        if config.state['spectra_scaled']:

            scales = [str(i) for i in config.state['scales'][i,:]]
            
            history += 'The scale factors were determined using order '+\
              str(config.state['scale_order'])+' and are: '+\
              ', '.join(scales)+'.  '

    # Now split, add the old history, and add to the hdr

    history = split_text(history, length=65)            

    history = old_history + [' '] + history

    for hist in history:

        hdr['HISTORY'] = hist

    #
    # Write the file out
    #

    full_path = os.path.join(setup.state['proc_path'],
                       config.state['outputfile_rootname']+'.fits')

    fits.writeto(full_path, array, hdr, overwrite=True)

    logging.info(' Wrote file '+os.path.basename(full_path) + ' to proc/.')


    outputs = {
        "combine_spectra_fitsfile_fullpath":full_path, 
        "combine_spectra_qafile_fullpath":None, 
    }        


    #
    # Do the QA plotting
    #
    
    if parms['qa_show'] is True:

        plot_spectra(
            full_path,
            figure_size=setup.plots['landscape_size'],
            font_size=setup.plots['font_size'], 
            spectrum_linewidth=setup.plots['spectrum_linewidth'],
            spine_linewidth=setup.plots['spine_linewidth'],
            showblock=parms['qa_showblock'],
            showscale=parms['qa_showscale']
        )

    
    if parms['qa_write'] is True:

        qafullpath = os.path.join(
            setup.state['qa_path'],
            config.state['outputfile_rootname']+\
            setup.plots['qa_extension'])
        
        plot_spectra(
            full_path,
            figure_size=setup.plots['landscape_size'],
            font_size=setup.plots['font_size'],
            spectrum_linewidth=setup.plots['spectrum_linewidth'],
            spine_linewidth=setup.plots['spine_linewidth'],
            output_fullpath=qafullpath
        )
                
        outputs["combine_spectra_qafile_fullpath"] = qafullpath

    return outputs

            
        
            
    


            
