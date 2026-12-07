import os
import importlib
from astropy.io import fits
import logging

from pyspextool import config as setup

from pyspextool.extract.core import median_backgroundsubtraction_1dxd
from pyspextool.extract.core import scale_order_background
from pyspextool.io.check import check_parameter, check_sansfits, check_file
from pyspextool.io.read import read_flat_fits
from pyspextool.io.files import reorder_irtf_files
from pyspextool.io.fitsheader import average_headerinfo
from pyspextool.utils import math
from pyspextool.io import toml
from pyspextool.utils.arrays import idl_unrotate
from pyspextool.utils.split_text import split_text
from pyspextool.plot.plot_image import plot_image
from pyspextool.io.files import files_to_fullpath
from pyspextool.pyspextoolerror import pySpextoolError

logger = logging.getLogger("pyspextool")

def combine_images(
    files: str | list,
    outputfile_rootname: str,
    raw_fits_suffix: str = None,
    raw_fits_extension: str = None,
    output_directory: str = None,
    correct_nonlinearity: bool = None,
    reduction_mode: str = "A",
    subtract_background: bool = None,
    flatfield_fullname: str = None,
    statistic: str = None,
    robust_sigma_threshold: int | float = None,
    verbose=None,
    qa_show=None,
    qa_showscale: float | int = None,
    qa_showblock: bool = None,
    qa_write=None,
):
    """
    To combine (pair-subtracted) images for later extraction.

    Parameters
    ----------
    files : str or list
        If type is str, then a comma-separated string of full file names,
        e.g. 'spc00001.a.fits, spc00002.b.fits'.

        If type is list, then a two-element list where
        files[0] is a str giving the perfix, files[1] is a str giving the
        index numbers of the files, e.g. ['spc', '1-2,5-10,13,14'].

    outputfile_rootname : str
        The root (san .fits) filename of the combined image to be written
    to disk.

    raw_fits_extension : str, None
        The extension string for the raw data files.  If None, then
        the value defaults to the user or package .toml value.

    raw_fits_suffix : str, None
        The suffix string for the raw data files.  If None, then
        the value defaults to the user or package .toml value.

    correct_nonlinearity : {None, True, False}
        Set to None to default to the user or package .toml value.
        Set to True to correct for non-linearity.
        Set to False to not correct for non-linearity.

    reduction_mode : {'A','A-B'}
        Set to 'A' to load images individually.
        Set to 'A-B' to load images after pair subtracting.

    subtract_background : {None, False, True}
        Set to None to default to the user or package .toml value.
        Set to True to subtract the background off of each image.
        Currently only does the median flux level over the slit.
        Set to False to perform no background subtraction.

    flatfield_fullname : str, optional
        A string given the flat field FITS file associated with the images.
        Required if `scale_orders` or `background_subtraction` is
        set to True.

    statistic : None, {'robust weighted mean', 'robust mean', 'weighted mean',
                 'mean', 'median'}
        For any of the means, the uncertainty is the standard error on the
        mean, e.g. s/np.sqrt(n) where s is the sample standard deviation and
        n is the number of data points.

        For the median, the uncertainty is given by 1.482*MAD/np.sqrt(n) where
        MAD is the median absolute deviation and is given by,

        1.482*median(|x_i-x_med|).

    robust_sigma_threshold : float or int, default=8
        The sigma threshold of a robust statistic is requested.   Values are
        identified as outliers if

        |x_i - x_med|/MAD > robust_sigma_threshold,

        where x_i is the ith data point, x_med is the median of the data, and
        MAD is the median absolute deviation given by,

        1.482*median(|x_i-x_med|).

    output_directory : {'proc', 'cal'}
        The pyspextool directory into which the file is written.

    qa_show : {None, True, False}
        Set to True/False to override config.state['qa_show'] in the
        pyspextool config file.  If set to True, quality assurance
        plots will be interactively generated.

    qa_showsize : tuple, default=(10, 6)
        A (2,) tuple giving the plot size that is passed to matplotlib as,
        pl.figure(figsize=(qa_showsize)) for the interactive plot.

    qa_write : {None, True, False}
        Set to True/False to override config.state['qa_write'] in the
        pyspextool config file.  If set to True, quality assurance
        plots will be written to disk.

    verbose : {None, True, False}, optional
        Set to True/False to override config.state['verbose'] in the
        pyspextool config file.

    Returns
    -------
    None
    Writes a FITS file to disk.


    """

    #
    #  Do standard checks
    #

    # Check the input parameters
    # fmt: off

    check_parameter('combine_images', 'files', 
                    files, ['str', 'list'], list_types=['str','str'])

    check_parameter('combine_images', 'outputfile_rootname', 
                    outputfile_rootname, 'str')

    check_sansfits(outputfile_rootname,'outputfile_rootname',
                   function='combine_images')

    check_parameter('combine_images', 'raw_fits_suffix', 
                    raw_fits_suffix, ['NoneType','str'])
    
    check_parameter('combine_images', 'raw_fits_extension', 
                    raw_fits_extension, ['NoneType','str'])

    check_parameter('combine_images', 'output_directory', 
                    output_directory, ['NoneType', 'str'], 
                    possible_values=[None, 'proc', 'cal'])

    check_parameter('combine_images', 'correct_nonlinearity',
                    correct_nonlinearity, ['NoneType', 'bool'])

    check_parameter('combine_images', 'reduction_mode', 
                    reduction_mode, 'str', possible_values=['A', 'A-B'])

    check_parameter('combine_images', 'subtract_background',
                    subtract_background, ['NoneType', 'bool'])

    check_parameter('combine_images', 'flatfield_fullname', 
                    flatfield_fullname, ['NoneType', 'str'])

    check_parameter('combine_spectra', 'statistic', 
                    statistic, ['NoneType', 'str'])

    check_parameter('combine_spectra', 'robust_sigma_threshold', 
                    robust_sigma_threshold, ['NoneType', 'int', 'float'])

    check_parameter('combine_images', 'verbose', 
                    verbose, ['NoneType', 'bool'])

    check_parameter('combine_images', 'qa_write', 
                    qa_write, ['NoneType', 'bool'])

    check_parameter('combine_images', 'qa_show', 
                    qa_show, ['NoneType', 'bool'])

    check_parameter('combine_images', 'qa_showscale', 
                    qa_showscale, ['NoneType', 'int', 'float'])

    check_parameter('combine_images', 'qa_showblock', 
                    qa_showblock, ['NoneType', 'bool'])


    # fmt: on

    #
    # Check user parameters against defaults
    #

    parms = toml.compare_user2toml(
        setup.state["toml_parameters"],
        {"extract.combine_images.output_directory": output_directory},
        {"extract.combine_images.correct_nonlinearity": correct_nonlinearity},
        {"extract.combine_images.subtract_background": subtract_background},
        {"extract.combine_images.statistic": statistic},
        {"extract.combine_images.robust_sigma_threshold": robust_sigma_threshold},
        {'setup.raw_fits_suffix':raw_fits_suffix},
        {'setup.raw_fits_extension':raw_fits_extension},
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

    # Let the user know what you are doing.

    logging.info(' Combining Images \n ---------------------')    

    #
    # Create the file names

    result = files_to_fullpath(
        setup.state['raw_path'],
        files,
        setup.state['nint'],
        parms['raw_fits_suffix'],
        parms['raw_fits_extension']
    )

    input_fullpaths = result[0]
    input_filenames = result[2]

    #
    # Deal with the beam parameter
    #

    if reduction_mode == 'A-B':

        # Are there an even number of images?

        if len(input_filenames) % 2 == 1:

            message = "An even number of images are required for "+ \
            "`reduction_mode` to be equal to 'A-B'."
            raise pySpextoolError(message)

        if setup.state['irtf'] is True:

            input_fullpaths, indices = reorder_irtf_files(input_fullpaths)

        nimages = int(len(input_fullpaths) / 2)            
        pair = True

    else:

        nimages = int(len(input_fullpaths))
        pair = False

    #
    #  Load the images
    #

    # First we have to figure out whether we are doing background subtraction

    if parms['subtract_background'] is True:

        # Check if the flat field file is passed.

        if flatfield_fullname is None:

            message = 'The parameter `flatfield_fullname` is required for '+\
                'scaling orders and/or background subtraction.'
            raise pySpextoolError(message)

        # Read the flat field

        file_name = os.path.join(setup.state['cal_path'], flatfield_fullname)
        check_file(file_name)

        flat_info = read_flat_fits(file_name)
        rotation = flat_info['rotation']
        unrotate = True

    else:

        rotation = 0
        unrotate = False

    # Load the instrument module for the read_fits program

    module = 'pyspextool.instruments.' + setup.state['instrument'] + \
             '.' + setup.state['instrument']

    instr = importlib.import_module(module)

    logging.info(' Loading images...')    

    result = instr.read_fits(
        input_fullpaths,
        setup.state['linearity_info'],
        pair_subtract=pair,
        linearity_correction=correct_nonlinearity,
        keywords=setup.state['extract_keywords'],
        rotate=rotation,
        verbose=parms['verbose']
    )

    data = result[0]
    var = result[1]
    hdr = result[2]
    mask = result[3]

    #
    # Subtract the background? 
    #

    if parms['subtract_background'] is True:

        logging.info(' Subtracting the background.')    
        
        for i in range(nimages):
            
            result = median_backgroundsubtraction_1dxd(
                data[i, :, :],
                flat_info['edgecoeffs'],
                flat_info['xranges'],
                var=var[i, :, :],
                ybuffer=flat_info['ybuffer']
            )

            data[i, :, :] = result[0]
            var[i, :, :] = result[1]

    #
    # Now combine the images
    #

    logging.info(' Combining images with a ' + parms['statistic'] + '.')

    if parms['statistic'] == 'robust weighted mean':
        
        result = math.mean_data_stack(data, robust=robust_sigma_threshold,
                                      weights=1 / var, stderr=True)
    elif parms['statistic'] == 'robust mean':
        
        result = math.mean_data_stack(data, robust=robust_sigma_threshold, stderr=True)
        
    elif parms['statistic'] == 'weighted mean':
        
        result = math.mean_data_stack(data, weights=1 / var, stderr=True)

    elif parms['statistic'] == 'mean':

        result = math.mean_data_stack(data, stderr=True)

    elif parms['statistic'] == 'median':

        result = math.median_data_stack(data, stderr=True)

    else:

        message = '`statistic` is unknown.'
        raise pySpextoolError(message)

    mean = result[0]
    var = result[1] ** 2

    # Now do the mask

    mask = math.combine_flag_stack(mask)

    #
    # Unrotate the images if necessary
    #

    if unrotate is True:
        
        mean = idl_unrotate(mean, rotation)
        var = idl_unrotate(var, rotation)
        mask = idl_unrotate(mask, rotation)

    #        
    # Make the QA plot
    #

    if parms['subtract_background'] is True:

        orders_plotinfo = {
            'xranges': flat_info['xranges'],
            'edgecoeffs': flat_info['edgecoeffs'],
            'orders': flat_info['orders'],
            'idl_unrotate':flat_info['rotation']}

    else:

        orders_plotinfo = None
        
    if parms['qa_show'] is True:
        
        plot_image(
            mean,
            mask=mask,
            orders_plotinfo=orders_plotinfo,
            figure_size=setup.plots['square_size']*parms['qa_showscale'],
            font_size=setup.plots['font_size']*parms['qa_showscale'],
            showblock=parms['qa_showblock'],
            plot_number=setup.plots['flat'])
        
    if parms['qa_write'] is True:

        filename = outputfile_rootname + '_combined' + setup.plots['qa_extension']
        fullpath = os.path.join(setup.state['qa_path'],filename)

        plot_image(
            mean,
            mask=mask,
            orders_plotinfo=orders_plotinfo,
            output_fullpath=fullpath,
            figure_size=setup.plots['square_size'],
            font_size=setup.plots['font_size'])


    #
    # Write the results to disk
    #

    # Average the headers together

    pair = True if reduction_mode == 'A-B' else False

    avehdr = average_headerinfo(hdr, pair=pair)

    # Store the history

    is_history_present = 'HISTORY' in avehdr

    if is_history_present is True:

        old_history = avehdr['HISTORY']

        # remove it from the header_info dictionary

        avehdr.pop('HISTORY')

    # Add useful things to header

    avehdr['MODULE'] = ['extract', ' Creation module']

    avehdr['VERSION'] = [setup.state['version'], ' pySpextool version']

    avehdr['IC_STAT'] = [parms['statistic'], 
                         ' Image combine: combination statistic']

    avehdr['IC_THRSH'] = [parms['robust_sigma_threshold'],
                          ' Image combine:  robust threshold (if used)']

    avehdr['IC_LNCOR'] = [parms['correct_nonlinearity'],
                         ' Image combine: linearity corrected?']

    avehdr['IC_LNMAX'] = [setup.state['linearity_info']['max'],
                          ' Image combine: linearity correction max (DN)']

    avehdr['IC_BGSUB'] = [parms['subtract_background'],
                          ' Imagine combine: background subtraction?']

    avehdr['IC_NIMGS'] = [len(files),
                          ' Image combine: number of images combined']

    avehdr['IC_BEAM'] = [reduction_mode, ' Imagine combine: beam mode']

    avehdr['FILENAME'] = [outputfile_rootname + '.fits', ' Filename']

    # Create the history

    # Strip the directories.

    history = 'This image was created by combining the images ' + \
              ', '.join(input_filenames) + ' with a ' + parms['statistic']

    if 'robust' in parms['statistic'][0:6]:

        history += ' with a sigma threshold of ' + str(robust_sigma_threshold) + '.  '

    else:

        history = history + '.'

    if parms['correct_nonlinearity'] is True:
        history = history + '  The raw data were corrected for non-linearity.'

    if parms['subtract_background'] is True:
        history = history + '  Background subtraction was accomplished by ' + \
                  'subtracting the median flux level on a ' + \
                  'column by column basis within each order.'

    if is_history_present is True:
        
        history = old_history + history

    # Create the primary HDU

    phdu = fits.PrimaryHDU()
    hdr = phdu.header

    # Add the original file header keywords

    keys = list(avehdr.keys())

    for i in range(len(keys)):

        if keys[i] != 'COMMENT':

            hdr[keys[i]] = (avehdr[keys[i]][0], avehdr[keys[i]][1])

    # Add the history

    history = split_text(history, length=65)

    for hist in history:
        hdr['HISTORY'] = hist

        # Write the results

    img_hdu = fits.ImageHDU(mean)
    var_hdu = fits.ImageHDU(var)
    flg_hdu = fits.ImageHDU(mask)

    hdu = fits.HDUList([phdu, img_hdu, var_hdu, flg_hdu])
    hdu.writeto(os.path.join(
        setup.state['proc_path'], outputfile_rootname + '.fits'),
                overwrite=True)

    logging.info(' Wrote ' + outputfile_rootname + '.fits to disk.')

