
from pyspextool.io import toml
from pyspextool.io.check import check_parameter, check_sansfits
from pyspextool.combine.load_spectra import load_spectra
from pyspextool.combine.scale_spectra import scale_spectra as scale_them
from pyspextool.combine.combine_spectra import combine_spectra
from pyspextool import config as setup

import logging
logger = logging.getLogger("pyspextool")

def combine(
        files:str | list,
        outputfile_rootname:str,
        scale_spectra:bool=None,
        scale_order:int=None,
        scale_wavelengthrange:list=None,
        scale_wavelengthfraction:float=None,
#        correct_spectral_shape:bool=None,
        statistic:str=None,
        robust_sigma_threshold:int | float=None,
        verbose:bool=None,
        qa_show:bool=None,
        qa_showscale:float | int=None,
        qa_showblock:bool=None,
        qa_write:bool=None,
):    

    """
    To combine raw extracted spectra

    Parameters
    ----------
    files : str or list
        If type is str, then a comma-separated string of full file names, 
        e.g. 'spc00001.a.fits, spc00002.b.fits'.

        If type is list, then a two-element list where
        files[0] is a string giving the perfix.
        files[1] is a string giving the index numbers of the files.

        e.g. ['spc', '1-2']

    outputfile_rootname : str
        The output file name sans the suffix.

    scale_spectra : {True, False, None}
        Set to scale the spectra to a common flux level.  See below.
        If None, then defaults to the user or package .toml value.

    scale_order : int or None
        The order number of the spectra to use to compute the scale factors.
        If None, defaults to middle-most order.

    scale_wavelenthrange : list or None
        A (2,) list giving the wavelength range, e.g. [1.1,1.15].  If None, 
        defaults to the central `scale_range_fraction` of `scale_order`.

    scale_wavelengthfraction : float, default None
        A float giving the central fraction of the wavelength range in order
        `scale_order` to be used to determine the scale factors.  
        If None, then defaults to the user or package .toml value.

    statistic : {'robust weighted mean', 'robust mean', 'weighted mean', 
                 'mean', 'median'}
        For any of the means, the uncertainty is the standard error on the 
        mean, e.g. s/np.sqrt(n), where s is the sample standard deviation and
        n is the number of data points.

        For the median, the uncertainty is given by 1.482*MAD/np.sqrt(n) where
        MAD is the median absolute deviation given by,

        1.482*median(|x_i-x_med|).

    robust_sigma_threshold : float or int, default=8
        The sigma threshold of a robust statistic.   Values are identified as
        outliers if

        |x_i - x_med|/MAD > robust_sigma,

        where x_i is the ith data point, x_med is the median of the data, and 
        MAD is the median absolute deviattion given by,

        1.482*medianm(|x_i-x_med|).
    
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
        Writes a pyspextool FITS file to disk.

    """

    #
    # Do standard checks
    #

    # Check the parameters
    # fmt: off

    check_parameter('combine', 'files', 
                    files, ['str', 'list'])

    check_parameter('combine', 'outputfile_rootname', 
                    outputfile_rootname, 'str')    

    check_parameter('combine', 'scale_spectra', 
                    scale_spectra, ['bool','NoneType'])

    check_parameter('combine', 'scale_order', 
                    scale_order, ['NoneType', 'int'])

    check_parameter('combine', 'scale_wavelengthrange',
                    scale_wavelengthrange, ['NoneType', 'list'])

    check_parameter('combine', 'scale_wavelengthfraction',
                    scale_wavelengthfraction, ['NoneType','float'])
    
    check_parameter('combine', 'statistic', 
                    statistic, ['NoneType','str'])
#                    possible_values=[setup.state['statistics'],None])

    check_parameter('combine', 'robust_sigma_threshold', 
                    robust_sigma_threshold, ['NoneType', 'int', 'float'])

    check_parameter('combine', 'verbose', 
                    verbose, ['NoneType', 'bool'])
    
    check_parameter('combine', 'qa_write', 
                    qa_write, ['NoneType', 'bool'])

    check_parameter('combine', 'qa_show', 
                    qa_show, ['NoneType', 'bool'])

    check_parameter('combine', 'qa_showscale', 
                    qa_showscale, ['int', 'float', 'NoneType'])

    check_parameter('combine', 'qa_showblock', 
                    qa_showblock, ['NoneType', 'bool'])
    
    # fmt: on

    # Check user inputs against defaults

    parms = toml.compare_user2toml(
        setup.state['toml_parameters'],
        {'combine.combine_spectra.statistic':statistic},
        {'combine.combine_spectra.robust_sigma_threshold':
         robust_sigma_threshold},
        {'combine.scale_spectra.scale_wavelengthfraction':
         scale_wavelengthfraction},
        {'combine.combine.scale_spectra':scale_spectra},
        {'setup.verbose':verbose},
        {'setup.qa_write':qa_write},
        {'setup.qa_show':qa_show},
        {'setup.qa_showscale':qa_showscale},
        {'setup.qa_showblock':qa_showblock}
    )

    #
    # Start the real work
    #

    if isinstance(files,list): 
        fstr = (files[-1]).split(',')[0]+'-'+(files[-1]).split(',')[-1]
        logger.info(' Combining Spectra {}\n-------------------------------------\n'.format(fstr))
    else: logger.info(' Combining Spectra\n{}\n-------------------------------------\n'.format(files))

    # Load the spectra

    output1 = load_spectra(
        files,
        outputfile_rootname,
        verbose=parms['verbose'],
    )

    # Scale the spectra

    if parms['scale_spectra'] is True:
    
        # Renamed the function because I have a keyword with the same value.

        output2 = scale_them(
            order=scale_order,
            scale_wavelengthrange=scale_wavelengthrange,
            scale_wavelengthfraction=parms['scale_wavelengthfraction'],
            verbose=parms['verbose'],
            qa_show=parms['qa_show'],
            qa_showscale=parms['qa_showscale'],
            qa_showblock=parms['qa_showblock'],
            qa_write=parms['qa_write']
        )

    # Combine and write the results to disk

    output3 = combine_spectra(
        statistic=parms['statistic'],
        robust_sigma_threshold=parms['robust_sigma_threshold'],
        verbose=parms['verbose'],
        qa_show=parms['qa_show'],
        qa_showscale=parms['qa_showscale'],
        qa_showblock=parms['qa_showblock'],
        qa_write=parms['qa_write']
    )
    
    # Now build the outputs dictionary

    outputs = {}
    for key, value in output1.items():
        
        outputs[key] = [value]
        
    for key, value in output2.items():
            
        outputs[key] = [value]
            
    for key, value in output3.items():
                
        outputs[key] = [value]

    return outputs
