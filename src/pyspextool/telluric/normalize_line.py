from pyspextool import config as setup
from pyspextool.telluric import config 
import logging
import numpy as np
import numpy.typing as npt
import os
import matplotlib.pyplot as pl

from pyspextool.io.check import check_parameter, check_range
from pyspextool.io import toml
from pyspextool.utils.arrays import find_index
from pyspextool.pyspextoolerror import pySpextoolError
from pyspextool.fit.fit_peak1d import fit_peak1d
from pyspextool.fit.polyfit import poly_1d
from pyspextool.telluric.qaplots import plot_normalize_line

def normalize_line(
    verbose:bool=None,
    qa_show:bool=None,
    qa_showscale:float=None,
    qa_showblock:bool=None,
    qa_write:bool=None,
):

    """
    To normalize a spectrum around a single absorption line.

    The function fits a polynomial continuum and either a Lorentzian or Gaussian line.

    Parameters
    ----------
    verbose : {None, True, False}
        Set to True to report updates to the command line.
        Set to False to not report updates to the command line.
        Set to None to default to setup.state['verbose'].
    
    qa_show : {None, True, False}
        Set to True to show a QA plot on the screen.
        Set to False to not show a QA plot on the screen.
        Set to None to default to setup.state['qa_show'].

    qa_showblock : {None, True, False}
        Set to True to block the screen QA plot.
        Set to False to not block the screen QA plot.
        Set to None to default to setup.state['qa_block'].
    
    qa_showscale : float or int, default=None
        The scale factor by which to increase or decrease the default size of
        the plot window.  Set to None to default to setup.state['qa_scale'].    

    qa_write : {None, True, False}
        Set to True to write a QA plot to disk
        Set to False to not write a QA plot to disk.
        Set to None to default to setup.state['qa_write'].
           
    Returns
    -------
    dict
        `"_normalize_line_qafile_fullpath"` : str, NoneType
            The fullpath to the QA file.

    Notes
    -----

    The function sets the following variables.

        config.state['normalized_line_wavelength']
        config.state['normalized_line_flux']
        config.state['line_center']
        config.state['line_fwhm']
        config.state['prepare_done']
    
    """

    #
    # Check the load_done variable
    #
    
    if config.state['load_done'] is False:

        message = "Spectra have not been loaded.  Please run _load_standard.py."
        raise pySpextoolError(message)

    #
    # Check the parameters and keywords
    #

    # fmt: off

    check_parameter('prepare_line', 'verbose', 
                    verbose, ['NoneType','bool'])

    check_parameter('prepare_line', 'qa_show', 
                    qa_show, ['NoneType','bool'])

    check_parameter('prepare_line', 'qa_showscale', 
                    qa_showscale, ['NoneType','float','int'])

    check_parameter('prepare_line', 'qa_showblock', 
                    qa_showblock, ['NoneType','bool'])
    
    check_parameter('prepare_line', 'qa_write', 
                    qa_write, ['NoneType','bool'])

    # fmt: on

    # Check user inputs against defaults

    parms = toml.compare_user2toml(
        setup.state['toml_parameters'],
        {'setup.verbose':verbose},
        {'setup.qa_show':qa_show},
        {'setup.qa_write':qa_write},
        {'setup.qa_showscale':qa_showscale},
        {'setup.qa_showblock':qa_showblock},
    )

    #
    # log the operation
    #
    
    logging.info(
        " Normalizing continuum in order "+
        str(config.state['deconvolution_line_order'])+"."
    )

    #
    # Get set up for the normalization
    #
    
    # Find the order given the modeinfo file

    z_order = np.where(
        config.state['standard_orders'] == 
        config.state['deconvolution_line_order']
    )

    # Store values in shorter variable names for ease
    
    wavelength = np.squeeze(config.state['standard_spectra'][z_order,0,:])
    flux = np.squeeze(config.state['standard_spectra'][z_order,1,:])
    xlabel = config.state['latex_xlabel']
    title = config.state['standard_name']+', '+\
        config.state['instrument_mode']+' Order '+\
        str(config.state['deconvolution_line_order'])+', degree='+\
        str(config.state['deconvolution_continuum_fit_degree'])

    #
    # Check to make sure the two values fall within the wavelength range of
    # the order
    #

    min = float(np.nanmin(wavelength))
    max = float(np.nanmax(wavelength))
    
    check_range(
        config.state['deconvolution_continuum_fit_range'][0],
        [min,max],
        'gtlt',
        'deconvolution_continuum_fit_range[0]'
    )
    check_range(
        config.state['deconvolution_continuum_fit_range'][1],
        [min,max],
        'gtlt',
        'deconvolution_continuum_fit_range[1]'
    )    
       
    # Cut the region out of the order

    zleft = (wavelength > config.state['deconvolution_continuum_fit_range'][0])
    zright = (wavelength < config.state['deconvolution_continuum_fit_range'][1])
        
    zselection = np.logical_and(zleft,zright)

    wavelength = wavelength[zselection]
    flux = flux[zselection]
    
    # Fit the line and continuum

    idx = find_index(
        wavelength,
        config.state['deconvolution_line'],
    )
    p0 = np.array(
        [flux[int(idx)],
         config.state['deconvolution_line'],
         1/float(config.state['resolving_power'])]
    )
    p0 = np.pad(
        p0,
        (0,config.state['deconvolution_continuum_fit_degree']+1),
        constant_values=0.0)

    result = fit_peak1d(
        wavelength,
        flux,
        type=config.state['deconvolution_line_fit_type'],
        negative=True,
        p0=p0,
        nparms=3+config.state['deconvolution_continuum_fit_degree']+1,
        robust={'thresh':4, 'eps':0.1}
    )

    continuum_coefficients = result['parms'][3:]
    line_center = float(result['parms'][1])
    line_halfwidth = float(result['parms'][2])
    continuum = poly_1d(wavelength, continuum_coefficients)    
    normalized_flux = flux/continuum

    #
    # Store the reults
    #

    config.state['normalizedline_wavelengths'] = wavelength
    config.state['normalizedline_fluxes'] = normalized_flux
    config.state['normalizedline_linecenter'] = line_center

    if config.state['deconvolution_line_fit_type'] == 'gaussian':

        config.state['normalizedline_fwhm'] = 2.354*line_halfwidth

    else:

        config.state['normalizedline_fwhm'] = 2*line_halfwidth        
    
    #
    # Make the QA plot
    #

    outputs = {'normalize_line_qafile_fullpath':None}

    if parms['qa_show'] is True:

        figure_size = (
            setup.plots['portrait_size'][0]*parms['qa_showscale'],
            setup.plots['portrait_size'][1]*parms['qa_showscale']
        )

        font_size = setup.plots['font_size']*parms['qa_showscale']
        
        plot_normalize_line(
            setup.plots['normalize_order'],
            figure_size,
            font_size,
            setup.plots['zoomspectrum_linewidth'],
            setup.plots['spine_linewidth'],                     
            wavelength,
            flux,
            result['fit'],
            result['goodbad'],
            line_center,
            line_halfwidth,
            continuum,
            plot_xlabel=xlabel,
            plot_title=title
        )
        
        pl.show(block=parms['qa_showblock'])
        if parms['qa_showblock'] is False:

            pl.pause(1)
        
    if parms['qa_write'] is True:

        plot_normalize_line(
            None,
            setup.plots['portrait_size'],
            setup.plots['font_size'],
            setup.plots['zoomspectrum_linewidth'],
            setup.plots['spine_linewidth'],                     
            wavelength,
            flux,
            result['fit'],
            result['goodbad'],
            line_center,
            line_halfwidth,
            continuum,
            plot_xlabel=xlabel,
            plot_title=title
        )

        output_fullpath =  os.path.join(
            setup.state['qa_path'],
            config.state['telluric_outputfile_rootname']+ \
            '_normalization' + \
            setup.plots['qa_extension'],
        )
        
        pl.savefig(output_fullpath)

        pl.close()

        outputs['_normalize_line_qafile_fullpath'] = output_fullpath

    #
    # Set the done variable
    #
        
    config.state['normalize_done'] = True

        
    return outputs

