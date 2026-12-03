import importlib
import numpy as np
from astropy.io import fits
import os
import logging
import glob

from pyspextool import config as setup
from pyspextool.extract import config as extract

from pyspextool.extract import core
from pyspextool.io import toml
from pyspextool.io import read
from pyspextool.io.check import check_parameter, check_file
from pyspextool.io.files import inoutfiles_to_fullpaths, reorder_irtf_files
from pyspextool.io.fitsheader import get_headerinfo
from pyspextool.plot.plot_image import plot_image
from pyspextool.utils.arrays import idl_rotate
from pyspextool.utils.math import combine_flag_stack
from pyspextool.pyspextoolerror import pySpextoolError

logger = logging.getLogger("pyspextool")

def load_image(
    files: str | list,
    flat_fullname: str,
    wavecal_fullname: str | None,
    outputfiles_info:str,
    raw_fits_suffix: str = None,
    raw_fits_extension: str = None,
    load_directory:str=None,
    flat_field:bool=None,
    correct_nonlinearity:bool=None,
    detector_info: dict = None,
    write_rectified_orders: bool = None,
    verbose: bool = None,
    qa_show: bool = None,
    qa_showscale: float | int = None,
    qa_showblock: bool = None,
    qa_write: bool = None,
):
    """
    To load a (pair-subtracted, sky/dark subrtracted) image into memory.

    Parameters
    ----------
    files : str, list
        If type is str, then a comma-separated string of full file names,
        e.g. "spc00001.a.fits, spc00002.b.fits".

        If type is list, then a (2,) list where:

        files[0] is a string giving the perfix.
        files[1] is a string giving the index numbers of the files.

        e.g. ["spc", "1-2"]

    flat_fullname : str
        The full name of a pySpextool flat file.

    wavecal_fullname : str, None
        The full name of a pySpextool wavecal file.  If None, then the
        extraction is done in pixel space.

    outputfiles_info : str
        If `files` is a str, then a comma-separated string of the root output 
        file names, e.g. "spectra00001, spectra00002".  The number of files 
        must be the same as in `files`.  

        If `files` is a list, then a prefix for the output files, e.g. 
        "spectra". 

    raw_fits_extension : str, None
        The extension string for the raw data files.  If None, then
        the value defaults to the user or package .toml value.

    raw_fits_suffix : str, None
        The suffix string for the raw data files.  If None, then
        the value defaults to the user or package .toml value.

    output_files : str or list of str, optional
        A str or list of str of output files names.  Only required if `files`
        gives file names intead of a prefix and index numbers.

    load_directory : {'None', 'raw', 'cal', 'proc'}
        The directory containing the raw file(s) to load.  If None, then
        the value defaults to the user or package .toml value.

    flat_field : {None, True, False}
        Set to True to flat field the image.
        Set to False to not flat field the image.
        If None, then the value defaults to the user or package .toml value.

    correct_nonlinearity : {None, True, False}
        Set to True to correct for non-linearity.
        Set to False to not correct for non-linearity.
        If None, then the value defaults to the user or package .toml value.

    detector_info : dict, deafult None
        A dictionary with any information that needs to be passed to the
        instrument specific readfits program.

    write_rectified_orders: {None, False, True}
        If False, then the rectified orders are not written to disk.
        If True, then the rectified orders are written to disk.
        If None, then the value defaults to the user or package .toml value.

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
        `"load_image_qafile_image_fullpath"`: str, default None
            The fullpath to the the QA plot.
    
        `"load_image_fitsfile_rectifiedorders_fullpath"` : str, default None
            The fullpath to the FITS image of the rectified orders.

    """

    # 
    # Do standard checks
    #


    # Check the parameters
    # fmt: off

    check_parameter('load_image', 'files', 
                    files, ['str', 'list'], list_types=['str','str'])

    check_parameter('load_image', 'flat_fullname', 
                    flat_fullname, 'str')

    check_parameter('load_image', 'wavecal_fullname', 
                    wavecal_fullname, ['NoneType','str'])

    check_parameter('load_image', 'outputfiles_info', 
                    outputfiles_info, 'str')
    
    
    # fmt: on

    # Is this call a part of a do_all_steps call?  If so, load just the data

    if extract.state['do_all_steps'] is False:

        #
        # Check the parameters
        #

        # fmt: off

        
        check_parameter('load_image', 'raw_fits_suffix', 
                        raw_fits_suffix, ['NoneType','str'])
        
        check_parameter('load_image', 'raw_fits_extension', 
                        raw_fits_extension, ['NoneType','str'])
        
        check_parameter('load_image', 'load_directory', 
                        load_directory, ['NoneType','str'], 
                        possible_values=[None, 'raw', 'proc'])
        
        check_parameter('load_image', 'flat_field', 
                        flat_field, ['NoneType', 'bool'])
        
        check_parameter('load_image', 'correct_nonlinearity',
                        correct_nonlinearity, ['NoneType', 'bool'])
        
        check_parameter('load_image', 'detector_info', 
                        detector_info, ['NoneType','dict'])
        
        check_parameter('load_image', 'write_rectified_orders', 
                        write_rectified_orders, ['NoneType', 'bool'])
        
        check_parameter('load_image', 'verbose', 
                        verbose, ['NoneType', 'bool'])
        
        check_parameter('load_image', 'qa_write', 
                        qa_write, ['NoneType', 'bool'])
        
        check_parameter('load_image', 'qa_show', 
                        qa_show, ['NoneType', 'bool'])
        
        check_parameter('load_image', 'qa_showscale', 
                        qa_showscale, ['int', 'float', 'NoneType'])
        
        check_parameter('load_image', 'qa_showblock', 
                        qa_showblock, ['NoneType', 'bool'])

        # fmt: on

        #
        # Check user parameters against defaults
        #

        parms = toml.compare_user2toml(
            setup.state['toml_parameters'],
            {'extract.load_image.load_directory':load_directory},
            {'extract.load_image.flat_field':flat_field},
            {'extract.load_image.correct_nonlinearity':correct_nonlinearity},
            {'extract.load_image.write_rectified_orders':
             write_rectified_orders},
            {'setup.raw_fits_suffix':raw_fits_suffix},
            {'setup.raw_fits_extension':raw_fits_extension},
            {'setup.verbose':verbose},
            {'setup.qa_write':qa_write},
            {'setup.qa_show':qa_show},
            {'setup.qa_showscale':qa_showscale},
            {'setup.qa_showblock':qa_showblock}
        )

        extract.state['load_image_parameters'] = parms
        
        # Set Verbosity

        if parms["verbose"] is True:
            logger.setLevel(logging.INFO)
            
        else:
            logger.setLevel(logging.ERROR)
                                
        #
        # Create and ensure that the flat field and wavecal file existence
        #

        flat_fullpath = os.path.join(
            setup.state['cal_path'], 
            flat_fullname
        )

        check_file(flat_fullpath)
        
        extract.state['wavecalfile'] = None
        if isinstance(wavecal_fullname, str):
            
            wavecal_fullpath = os.path.join(
                setup.state['cal_path'], wavecal_fullname)
            check_file(wavecal_fullpath)
            
            extract.state['wavecalfile'] = wavecal_fullname        
            
        #
        # Load the flat field image and store important things
        #

        logging.info(' Loading the flat file '+flat_fullname+'.')

        flat_info = read.read_flat_fits(flat_fullpath)

        extract.state['flat_fullname'] = flat_fullname
        extract.state['flat'] = flat_info['flat']
        extract.state['flat_bitmask'] = flat_info['bitmask']        
        extract.state['ordermask'] = flat_info['ordermask']
        extract.state['edgecoeffs'] = flat_info['edgecoeffs']
        extract.state['edgedeg'] = flat_info['edgedeg']
        extract.state['orders'] = flat_info['orders']
        extract.state['norders'] = flat_info['norders']
        extract.state['plate_scale'] = flat_info['ps']
        extract.state['slith_arc'] = flat_info['slith_arc']
        extract.state['slith_pix'] = flat_info['slith_pix']
        extract.state['slitw_arc'] = flat_info['slitw_arc']
        extract.state['slitw_pix'] = flat_info['slitw_pix']
        extract.state['resolvingpower'] = flat_info['rp']
        extract.state['xranges'] = flat_info['xranges']
        extract.state['rotation'] = flat_info['rotation']
        extract.state['ncols'] = flat_info['ncols']
        extract.state['nrows'] = flat_info['nrows']
        extract.state['instrument_mode'] = flat_info['mode']
        extract.state['doorders'] = np.ones(flat_info['norders'], dtype=int)

        #
        # Load the wavcal image
        #
        
        if wavecal_fullname is not None:

            logging.info(' Loading the wavecal file '+wavecal_fullname+'.')
            
            wavecal_info = read.read_wavecal_fits(
                wavecal_fullpath,
                rotate=True)
            
            wavecal = wavecal_info['wavecal']
            spatcal = wavecal_info['spatcal']
            indices = wavecal_info['rectindices']
            wavecaltype = wavecal_info['wctype']

            extract.state['wavecal_fullname'] = wavecal_fullname
            
            #
            # Get the atmospheric transmission 
            #

            # First we have to get the possible file names

            fullpath = glob.glob(os.path.join(
                setup.state['package_path'], 'data', 'atran*.fits'))

            # Then strip the paths off

            basenames = [os.path.basename(x) for x in fullpath]

            # Now get the resolving powers

            rps = np.array([int(x[5:x.find('.')]) for x in basenames])

            # Find the closest one

            deltas = rps - flat_info['rp']
            zind = np.argmin(np.abs(deltas))
                             
            logging.info(' Loading the atmospheric transmission at R='+\
                         str(rps[zind])+'.')
            
            # Load that file

            array = fits.getdata(np.array(fullpath)[zind])
            atmosphere = {'wavelength':array[0, :], 'transmission':array[1, :]}
            
            # Get units

            xunits = 'um'
            latex_xunits = r'$\mu$m'
            latex_xlabel = r'Wavelength ($\mu$m)'
                        
        else:

            result = core.simulate_wavecal_1dxd(
                flat_info['ncols'],
                flat_info['nrows'],
                flat_info['edgecoeffs'],
                flat_info['xranges'],
                flat_info['slith_arc'])

            wavecal = result[0]
            spatcal = result[1]            
            indices = result[2]

            for i in range(extract.state['norders']):

                indices[i]['w'] = indices[i]['x']
                indices[i]['a'] = indices[i]['y']                
            
            atmosphere  = None
            xunits = 'pixel'
            latex_xunits = 'pixel'
            latex_xlabel = 'Wavelength (pixel)'
            wavecaltype = None

        #
        # Rotate the bad pixel mask
        #

        bad_pixel_mask = idl_rotate(
            setup.state['raw_bad_pixel_mask'],
            extract.state['rotation']
        )

        extract.state['bad_pixel_mask'] = bad_pixel_mask

        # Store useful things

        extract.state['wavecal'] = wavecal
        extract.state['spatcal'] = spatcal
        extract.state['rectindices'] = indices
        extract.state['atmosphere'] = atmosphere
        extract.state['xunits'] = xunits
        extract.state['latex_xunits'] = latex_xunits
        extract.state['latex_xlabel'] = latex_xlabel
        extract.state['latex_yunits'] = 'DN s$^{-1}$'
        extract.state['latex_ylabel'] = 'Count Rate (DN s$^{-1}$)'
        extract.state['latex_ulabel'] = r'$\sigma$ (DN s$^{-1}$)'        
        extract.state['wavecaltype'] = wavecaltype
        
        #
        # Determine the path in which `files` is located.  
        #

        if parms['load_directory'] == 'raw':
            
            extract.state['load_path'] = setup.state['raw_path']
            extract.state['image_type'] = 'raw'
            
        elif parms['load_directory'] == 'proc':
            
            extract.state['load_path'] = setup.state['proc_path']
            extract.state['image_type'] = 'combined'

    else:

        # Load the user parameters from the first call

        parms = extract.state['load_image_parameters']

        # Set Verbosity

        if parms["verbose"] is True:
            logger.setLevel(logging.INFO)
            
        else:
            logger.setLevel(logging.ERROR)
                
    #
    # Create the full input file names
    #

    outputfiles_info = {
        'function':'load_image',
        'variable_name':'outputfiles_info',
        'value':outputfiles_info
    }

    file_info = inoutfiles_to_fullpaths(    
        extract.state['load_path'],
        files,
        setup.state['nint'],
        parms['raw_fits_suffix'],
        parms['raw_fits_extension'],
        setup.state['proc_path'],
        outputfiles_info,
        inputfiles_exist=True)

    extract.state['file_readmode'] = file_info['readmode']
    extract.state['output_prefix'] = file_info['output_prefix']
    extract.state['raw_fits_prefix'] = file_info['input_prefix']
    extract.state['raw_fits_suffix'] =  parms['raw_fits_suffix']
    extract.state['raw_fits_extension'] =  parms['raw_fits_extension']

    #
    # Determine the reduction mode
    #

    if file_info['nfiles'] == 1:

       reduction_mode = 'A'

    elif file_info['nfiles'] == 2:

        reduction_mode = 'A-B'

    else:

        message = 'More than two files cannot be passed.'
        raise pySpextoolError(message)
    
    extract.state['reduction_mode'] = reduction_mode

    if extract.state['do_all_steps'] is False:
        logging.info(' Setting reduction mode to '+reduction_mode+'.')
        
    # Do we need to reorder because we are IRTF?

    if reduction_mode == 'A-B' and setup.state['irtf'] is True:

        input_fullpaths, indices = reorder_irtf_files(
            file_info['input_fullpaths'])
        file_info['input_fullpaths'] = input_fullpaths

        # Now reorder the others using the indices array

        reordered = [file_info['input_fullnames'][i] for i in indices]
        file_info['input_fullnames'] = reordered

        reordered = [file_info['output_rootnames'][i] for i in indices]
        file_info['output_rootnames'] = reordered

        reordered = [file_info['output_fullnames'][i] for i in indices]
        file_info['output_fullnames'] = reordered

        reordered = [file_info['output_fullpaths'][i] for i in indices]
        file_info['output_fullpaths'] = reordered
                           
    extract.state['outputfiles_rootnames'] = file_info['output_rootnames']
    extract.state['outputfiles_fullnames'] = file_info['output_fullnames']
    extract.state['outputfiles_fullpaths'] = file_info['output_fullpaths']

    # Create the qafilename root

    basenames = []
    for file in file_info['input_fullnames']:

        root = os.path.splitext(file)
        if root[1] == '.gz':
            root = os.path.splitext(root[0])

        basenames.append(root[0])

    qa_filename = '_'.join(basenames)
    extract.state['qa_filename'] = qa_filename

    #
    # Load the data
    #

    outputs = {
        "load_image_qafile_image_fullpath":None, 
        "load_image_fitsfile_rectifiedorders_fullpath":None
    }        

    # Get the readfits module

    module = 'pyspextool.instruments.' + setup.state['instrument'] + \
             '.' + setup.state['instrument']

    instr = importlib.import_module(module)
        
    # Now go reduction mode by reduction mode

    if reduction_mode == 'A':
        
        # This could either be a standard A or a combined image.

        if extract.state['image_type'] == 'raw':

            result = instr.read_fits(
                file_info['input_fullpaths'],
                setup.state['linearity_info'],
                rotate=extract.state['rotation'],
                keywords=setup.state['extract_keywords'],
                linearity_correction=parms['correct_nonlinearity'],
                extra=detector_info,
                verbose=parms['verbose'])
            
            img = result[0]
            var = result[1]
            hdrinfo = result[2]
            linearity_mask = result[3]
            
        else:

            # This is a combined image so just read in.  

            hdul = fits.open(file_info['input_fullpaths'])
            hdul[0].verify('silentfix')

            hdr = hdul[0].header

            hdrinfo = [get_headerinfo(hdr)]
           
            img = idl_rotate(hdul[1].data, extract.state['rotation'])
            var = idl_rotate(hdul[2].data, extract.state['rotation'])
            linearity_mask = idl_rotate(hdul[3].data, extract.state['rotation'])
            
            hdul.close()

    elif reduction_mode == 'A-B':

        result = instr.read_fits(
            file_info['input_fullpaths'],
            setup.state['linearity_info'],
            pair_subtract=True,
            rotate=extract.state['rotation'],
            keywords=setup.state['extract_keywords'],
            linearity_correction=parms['correct_nonlinearity'],
            extra=detector_info,
            verbose=parms['verbose'])

        img = result[0]
        var = result[1]
        hdrinfo = result[2]
        linearity_mask = result[3]
        
    else:

        print('do later.')


    #
    # Flat field the data
    #

    if parms['flat_field'] is True:

        logging.info(' Flat fielding the image.')                

        extract.state['flat_fielded'] = True
        
        np.divide(img, extract.state['flat'], out=img)
        np.divide(var, extract.state['flat'] ** 2, out=var)
        
        # Combine the masks

        flag_mask = combine_flag_stack(
            np.stack((extract.state['flat_bitmask'],
                      linearity_mask)))
        
    else:

        logging.info(' Image not flat field.')
        extract.state['flat_fielded'] = False        
        flag_mask = linearity_mask
              
    # Store the results

    extract.state['workimage'] = img
    extract.state['varimage'] = var
    extract.state['maskimage'] = flag_mask    
    extract.state['hdrinfo'] = hdrinfo

    #
    # Rectify the orders
    #

    logging.info(' Rectifying the orders.')
            
    extract.state['rectorders'] = core.rectify_orders(            
        img,
        extract.state['rectindices'],
        variance=var,
        badpixel_mask=extract.state['bad_pixel_mask'],
        flag_mask=flag_mask)

    #        
    # Make the QA plot
    #

    orders_plotinfo = {
        'xranges': extract.state['xranges'],
        'edgecoeffs': extract.state['edgecoeffs'],
        'orders': extract.state['orders'],
        'idl_unrotate':0}

    if parms['qa_show'] is True:
        
        plot_image(
            img,
            mask=linearity_mask,
            orders_plotinfo=orders_plotinfo,
            figure_size=setup.plots['square_size']*parms['qa_showscale'],
            font_size=setup.plots['font_size']*parms['qa_showscale'],
            showblock=parms['qa_showblock'],
            plot_number=setup.plots['combine_image'])
        
    if parms['qa_write'] is True:

        filename = qa_filename+'_image'+setup.plots['qa_extension']
        fullpath = os.path.join(setup.state['qa_path'],filename)

        plot_image(
            img,
            mask=linearity_mask,
            orders_plotinfo=orders_plotinfo,
            output_fullpath=fullpath,
            figure_size=setup.plots['square_size'],
            font_size=setup.plots['font_size'])

        outputs["load_image_qafile_image_fullpath"] = fullpath

    #
    # Write rectified orders
    #

    if parms['write_rectified_orders'] is True:

        rectorders = extract.state['rectorders']

        # Get output file name 
        
        basename = qa_filename+'_rectifiedorders'+'.fits'
        fullpath = os.path.join(setup.state['proc_path'], basename)
        
        outputs["load_image_fitsfile_rectifiedorders_fullpath"] = fullpath

        logging.info(' Writing rectified orders to file '+basename+'.')

        # Create the primary HDU

        phdu = fits.PrimaryHDU()
        hdr = phdu.header

        hdr['MODE'] = (extract.state['instrument_mode'], ' Instrument Mode')
        hdr['NORDERS'] = (extract.state['norders'], 
                          ' Number of orders identified')
        orders = ','.join(str(o) for o in extract.state['orders'])
        hdr['ORDERS'] = (orders, ' Orders')
        
        list_hdu = [phdu]
        
        # Loop over each order and create the array of images
                
        for i in range(extract.state['norders']):

            ny, nx = np.shape(rectorders[i]['image'])
        
            wavemap = np.tile(rectorders[i]['wavelengths'],(ny,1))
            spatmap = np.rot90(np.tile(rectorders[i]['angles'], (nx, 1)), k=3)

            array = np.full((6, ny,nx), np.nan)
            array[0,:,:] = wavemap
            array[1,:,:] = spatmap
            array[2,:,:] = rectorders[i]['image']
            array[3,:,:] = rectorders[i]['variance']
            array[4,:,:] = rectorders[i]['badpixel_mask']
            array[5,:,:] = rectorders[i]['flag_mask']
            
            idx_hdu = fits.ImageHDU(np.float32(array))        
            list_hdu.append(idx_hdu)

        # Now make the FITS file
            
        hdu = fits.HDUList(list_hdu)
        hdu.writeto(fullpath, overwrite=True)

    #
    # Set the done variables
    #

    extract.state['load_done'] = True
    extract.state['profiles_done'] = False
    extract.state['apertures_done'] = False
    extract.state['orders_done'] = False
    extract.state['trace_done'] = False
    extract.state['parameters_done'] = False
    extract.state['extract_done'] = True

    return outputs


