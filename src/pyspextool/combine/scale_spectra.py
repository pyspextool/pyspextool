import numpy as np
import logging
import matplotlib.pyplot as pl
import os

from pyspextool import config as setup
from pyspextool.combine import config
from pyspextool.io import toml
from pyspextool.io.check import check_parameter, check_range
from pyspextool.utils.math import scale_data_stack
from pyspextool.combine.qaplots import plot_allorders
from pyspextool.pyspextoolerror import pySpextoolError

logger = logging.getLogger("pyspextool")

def scale_spectra(
    order:int=None,
    scale_wavelengthrange:list=None,
    scale_wavelengthfraction:float=None,
    verbose:bool=None,
    qa_show:bool=None,
    qa_showscale:float=None,
    qa_showblock:bool=None,
    qa_write:bool=None,
):

    """
    To scale the orders to a common intensity level

    Parameters
    ----------

    order : int, default None
        The order used to determine the scale factors.
        If None, then the middle-most order is used.

    scale_wavelengthrange : str
        The wavelength range over which the scale factors are determined in
        order `order`.

    scale_wavelengthfraction : int, float or None
        If `scale_wavelengthrange` is None, then wavelength_fraction of the
        wavelength range centered around the center of the order are used to
        determine the scale factors.
        If None, then defaults to the user or package .toml value.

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
       `"scale_spectra_qafile_fullpath"`: str, default None
           The fullpath to the the QA plot.
    
    """

    #
    # Do standard checks
    #

    # Check to make sure we can proceed.

    if config.state['load_done'] is False:

        message = 'Previous steps complete.  Please run combine.load_spectra.'
        raise pySpextoolError(message)

    # Check the parameters 
    # fmt: off
    
    check_parameter('scale_spectra', 'order', 
                    order , ['int', 'NoneType'])

    check_parameter('scale_spectra', 'scale_wavelengthrange', 
                    scale_wavelengthrange , ['list', 'NoneType'])    

    check_parameter('scale_spectra', 'scale_wavelengthfraction', 
                    scale_wavelengthfraction, ['int', 'float','NoneType'])

    check_parameter('scale_spectra', 'verbose', 
                    verbose, ['NoneType', 'bool'])
    
    check_parameter('scale_spectra', 'qa_write', 
                    qa_write, ['NoneType', 'bool'])

    check_parameter('scale_spectra', 'qa_show', 
                    qa_show, ['NoneType', 'bool'])

    check_parameter('scale_spectra', 'qa_showscale', 
                    qa_showscale, ['int', 'float', 'NoneType'])

    check_parameter('scale_spectra', 'qa_showblock', 
                    qa_showblock, ['NoneType', 'bool'])

    # fmt: on 
    
    # Check user inputs against defaults

    parms = toml.compare_user2toml(
        setup.state['toml_parameters'],
        {'combine.scale_spectra.scale_wavelengthfraction':
         scale_wavelengthfraction},
        {'setup.verbose':verbose},
        {'setup.qa_write':qa_write},
        {'setup.qa_show':qa_show},
        {'setup.qa_showscale':qa_showscale},
        {'setup.qa_showblock':qa_showblock}
    )

    #
    # Start the real work
    #

    logging.info(' Scaling the spectra to a common intensity level.')
    
    #
    # First determine which order we are using to scale
    #

    if order is None:

        # Do it ourselves.  Pick the middle-most order.

        order = int(np.take(
            config.state['orders'],
            len(config.state['orders'])/2.)
                    )

    else:

        # Let the user choose, but make sure it is an order we have.

        z = config.state['orders'] == order
        if np.sum(z) == 0:

            message = 'Order '+str(order)+' not in the files.'
            raise pySpextoolError(message)

    logging.info(' Using order '+str(order)+' to determine scale factors.')

    # Store the results

    config.state['scale_order'] = order

    #
    # Now let's figure out the wavelength range over which to do the scaling.

    z_order = config.state['orders'] == config.state['scale_order']    
    
    wave = np.squeeze(config.state['wavelengths'][0, z_order, :])

    min_wave = np.nanmin(wave)
    max_wave = np.nanmax(wave)        
    
    if scale_wavelengthrange is None:

        # Determine the wavelenth range ourselves.

        median_wave = np.nanmedian(wave)

        delta_wave = (max_wave-min_wave)*parms['scale_wavelengthfraction']/2

        scale_range = np.array([median_wave-delta_wave,median_wave+delta_wave])

        config.state['scale_range'] = scale_range

    else:

        # Let the user choose, but make sure it falls in range.

        check_range(
            scale_wavelengthrange[0],
            [min_wave,max_wave],
            'gele',
            variable_name='wavelength_range[0]'
        )

        check_range(
            scale_wavelengthrange[1],
            [min_wave,max_wave],
            'gele',
            variable_name='wavelength_range[1]'
        )        
               
        config.state['wavelength_range'] = scale_wavelengthrange
    
    #
    # Loop over each aperture and order
    #

    scales = np.empty(
        (config.state['final_napertures'],
         config.state['nspectra'])
    )

    for i in range(config.state['final_napertures']):

        # Determine which pixels we are using for the scaling

        wave = np.squeeze(config.state['wavelengths'][i, z_order, :])
        intensity = np.squeeze(config.state['intensities'][i,z_order,:,:])

        z_wave = np.where(
            (wave > config.state['scale_range'][0]) &
            (wave < config.state['scale_range'][1]))

        # Get scale factors

        junk, junk, scale = scale_data_stack(intensity[:, z_wave[0]], None)

        scales[i,:] = scale

        # Now scale each order

        shape = np.shape(intensity)                
        reshape_info = (shape[0], 1)
        tile_info = (1, shape[1])        

        scale_array = np.tile(np.reshape(scale, reshape_info), tile_info)

        for j in range(config.state['norders']):

            np.multiply(
                config.state['intensities'][i,j,:,:], scale_array,
                out=config.state['intensities'][i,j,:,:]
            )

            np.multiply(
                config.state['uncertainties'][i,j,:,:],
                np.sqrt(scale_array),
                out=config.state['uncertainties'][i,j,:,:]
            )

    config.state['scales'] = scales
    config.state['spectra_scaled'] = True

    #
    # Do the QA
    #

    outputs = {
        "scale_spectra_qafile_fullpath":None, 
    }        


    if config.state['combine_apertures'] is True:

        filenames = [
            config.state['inputfiles_fullnames'][0],
            config.state['inputfiles_fullnames'][0]
        ]

    else:

        filenames = config.state['inputfiles_fullnames']

    if parms['qa_write'] is True:

        plot_allorders(
            None,
            setup.plots['landscape_size'],
            setup.plots['font_size'],
            setup.plots['spectrum_linewidth'],
            setup.plots['spine_linewidth'],                       
            filenames,
            scalerange=scale_range,
            title='Scaled Spectra'
        )

        
        fullpath = os.path.join(
            setup.state['qa_path'],
            config.state['outputfile_rootname']+\
            '_scaled'+setup.plots['qa_extension']
        )

        outputs["scale_spectra_qafile_fullpath"] = fullpath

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
            filenames,                       
            scalerange=scale_range,
            title='Scaled Spectra'
        )                       
        
        pl.show(block=parms['qa_showblock'])

        if parms['qa_showblock'] is False: 
            pl.pause(1)

    #
    # Set the done variable
    #

    config.state['scale_done'] = True
    
    return outputs
        


    
    
    
