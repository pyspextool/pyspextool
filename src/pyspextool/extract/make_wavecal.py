import importlib
import os
import numpy as np
import logging
import importlib

from pyspextool import config as setup
from pyspextool.extract import config as extract
from pyspextool.io.check import check_parameter, check_sansfits
from pyspextool.io.files import files_to_fullpath
from pyspextool.io import toml, read, write
from pyspextool.extract import core
from pyspextool.plot.plot_image import plot_image
from pyspextool.utils import math
from pyspextool.pyspextoolerror import pySpextoolError
from pyspextool.utils import math

logger = logging.getLogger("pyspextool")

def make_wavecal(
    arc_files:str | list,
    flat_filename:str,
    outputfile_rootname:str,
    sky_files:str=None,
    correct_nonlinearity=None,
    detector_info:dict=None,
    use_stored_solution:bool=False,
    verbose:bool=None,
    saturation_fraction:float=None,
    ignore_saturation_warning:bool=None,
    qa_show:bool=None,
    qa_showscale:float | int=None,
    qa_showblock:bool=None,
    qa_write_findlines:bool=None,
    qa_write:bool=None,
):


    """
    To create a spextool wavecal file.

    Parameters
    ----------
    arc_files : str or list
        If type is str, then a comma-separated string of full file names, 
        e.g. 'spc-00001.a.fits, spc-00002.b.fits'.

        If type is list, then a two-element list where
        files[0] is a str giving the perfix, files[1] is a str giving the 
        index numbers of the files, e.g. ['spc', '1-2,5-10,13,14'].
        
    flat_filename : str
        The full path of a pySpextool flat field file.

    outputfile_rootname : str
        The root of the filename (sans .fits) of the flat field image 
        to write to disk.

    sky_files : str or list or None
        If type NoneType, then only arc files are required.
    
        If type is str, then a comma-separated string of full file names, 
        e.g. 'spc-00001.a.fits, spc-00002.b.fits'.

        If type is list, then a two-element list where
        files[0] is a str giving the perfix, files[1] is a str giving the 
        index numbers of the files, e.g. ['spc', '1-2,5-10,13,14'].

    correct_nonlinearity : {None, True, False}
        Set to None to default to the user or package .toml value.
        Set to True to correct for non-linearity.
        Set to False to not correct for non-linearity.

    detector_info : dict, deafult None
        A dictionary with any information that needs to be passed to the
        instrument-specific readfits program.  
    
    use_stored_solution : {False, True}
        Set to True to use  the solution stored in the pyspextool cal file.  

    saturation_fraction : float, default None
        The fraction of pixels identified as saturated within in order beyond 
        which a pySpextoolError will be thrown.  The wavelength calibration 
        is most likely bad.  
        Set to None to default to the user or package .toml value.
   
    ignore_saturation_warning : {None, False, True}
        Set to None to default to the user or package .toml value.
        Set to True to ignore issues with saturation of lines.
        Set to False to throw a pySpextoolError error.  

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

    qa_showscale : float or int, default=None
        Set to None to default to the user or package .toml value.
        The scale factor by which to increase or decrease the default size of
        the plot window.  This does NOT affect plots written to disk.

    Returns
    -------
     dict
        "make_wavecal_qafile_wavecalimage_fullpath" : str, default None
            The full path to the wavecal image qafile.

        "make_wavecal_qafile_skyimage_fullpath": str, default None
            The full path to the skyimage image qafile.

        "make_wavecal_qafile_pixelshift_fullpath": str, default None
            The full path to the pixelshift image qafile.

        "make_wavecal_qafile_residuals_fullpath": str, default None
            The full path to the residuals image qafile.

        "make_wavecal_fitsfile_wavecal_fullpath": str, default None
            The full path to the wavecal FITS file.
        
    """

    # 
    # Do standard checks
    #

    # Check parameters and keywords
    # fmt: off

    check_parameter('make_wavecal', 'arc_files', 
                    arc_files, ['str', 'list'], list_types=['str','str'])

    check_parameter('make_wavecal', 'flat_filename', 
                    flat_filename, 'str')

    check_parameter('make_wavecal', 'outputfile_rootname', 
                    outputfile_rootname, 'str')

    check_sansfits(outputfile_rootname, 'outputfile_rootname', 
                   function='make_wavecal')

    check_parameter('make_wavecal', 'sky_files', 
                    sky_files, ['str', 'list','NoneType'], 
                    list_types=['str','str'])

    check_parameter('make_wavecal', 'correct_nonlinearity',
                    correct_nonlinearity, ['NoneType', 'bool'])

    check_parameter('make_wavecal', 'detector_info', 
                    detector_info, ['dict', 'NoneType'])

    check_parameter('make_wavecal', 'saturation_fraction', 
                    saturation_fraction, ['float', 'NoneType'])

    check_parameter('make_wavecal', 'ignore_saturation_warning', 
                    ignore_saturation_warning, ['bool', 'NoneType'])

    check_parameter('make_wavecal', 'use_stored_solution',
                    use_stored_solution, 'bool')

    check_parameter('get_wavecal', 'verbose', 
                    verbose, ['NoneType','bool'])

    check_parameter('get_wavecal', 'qa_show', 
                    qa_show, ['NoneType','bool'])

    check_parameter('get_wavecal', 'qa_showscale', 
                    qa_showscale, ['NoneType','float','int'])
    
    check_parameter('get_wavecal', 'qa_showblock', 
                    qa_showblock, ['NoneType','bool'])
        
    check_parameter('get_wavecal', 'qa_write', 
                    qa_write, ['NoneType','bool'])

    # fmt: on

    # Check user parameters against defaults

    parms = toml.compare_user2toml(
        setup.state['toml_parameters'],
        {'extract.make_wavecal.correct_nonlinearity':correct_nonlinearity},
        {'extract.make_wavecal.saturation_fraction':saturation_fraction},
        {'extract.make_wavecal.ignore_saturation_warning':
         ignore_saturation_warning},
        {'extract.make_wavecal.qa_write_findlines':qa_write_findlines},
        {'setup.verbose':verbose},
        {'setup.qa_write':qa_write},
        {'setup.qa_show':qa_show},
        {'setup.qa_showscale':qa_showscale},
        {'setup.qa_showblock':qa_showblock})

    # Set Verbosity

    if parms["verbose"] is True:
        logger.setLevel(logging.INFO)

    else:
        logger.setLevel(logging.ERROR)

    #
    # Now start the work
    #

    outputs = {
        "make_wavecal_qafile_wavecalimage_fullpath":None,
        "make_wavecal_qafile_skyimage_fullpath":None,
        "make_wavecal_qafile_pixelshift_fullpath":None,
        "make_wavecal_qafile_residuals_fullpath":None,
        "make_wavecal_fitsfile_wavecal_fullpath":None,
    }

    # Let the user know what you are doing.

    message = ' Generating Wavelength Solution'
    logging.info(message+'\n'+'-'*(len(message)+6)+'\n')

    #
    # Read the flat and wavecal info files
    #

    flat_fullpath = os.path.join(
        setup.state['cal_path'],
        flat_filename)

    flat_info = read.read_flat_fits(flat_fullpath)

    wavecal_fullpath = os.path.join(
        setup.state['instrument_path'],
        flat_info['mode'] + '_wavecalinfo.fits')

    wavecal_info = read.read_wavecal_file(wavecal_fullpath)

    #
    # Create the image
    #

    # Create the file names

    result = files_to_fullpath(
        setup.state['raw_path'],
        arc_files,
        setup.state['nint'],
        setup.state['raw_fits_suffix'],
        setup.state['raw_fits_extension']
    )

    arcs_fullpath = result[0]
    arcs_filenames = result[2]

    if sky_files is not None:

        result = files_to_fullpath(
            setup.state['raw_path'],
            sky_files,
            setup.state['nint'],
            setup.state['raw_fits_suffix'],
            setup.state['raw_fits_extension']
        )

        skys_fullpath = result[0]

        skys_filenames = ','.join(result[2])
                      
    else:

        skys_fullpath = None
        skys_filenames = None

    # get the QA set up 


    if parms['qa_write'] is True:

        # Update the qafile_info dictionary in memory

        qafile_info = setup.plots['qafile_info']
        qafile_info['figure_size'] = setup.plots['square_size']
        qafile_info['filename_root'] = outputfile_rootname

    else:

        qafile_info = None

    if parms['qa_show'] is True:

        # Update the qashow_info dictionary in memory

        qashow_info = setup.plots['qashow_info']
        qashow_info['plot_number'] = setup.plots['wavecal_image']
        qashow_info['figure_size'] = setup.plots['square_size']
        qashow_info['block'] = parms['qa_showblock']
        qashow_info['scale'] = parms['qa_showscale']

    else:

        qashow_info = None
        
    # Merge the images

    result = _make_wavecal_image(
        arcs_fullpath,
        skys_fullpath,
        parms['correct_nonlinearity'],
        detector_info,
        flat_info,
        wavecal_info,
        parms['saturation_fraction'],
        parms['ignore_saturation_warning'],
        qafile_info=qafile_info,
        qashow_info=qashow_info,
    )

    wavecal_image = result["image"]
    wavecal_mask = result["mask"]
    result.pop("image")
    result.pop("mask")

    outputs["make_wavecal_qafile_wavecalimage_fullpath"] = \
        result["qafile_wavecalimage_fullpath"]

    outputs["make_wavecal_qafile_skyimage_fullpath"] = \
        result["qafile_skyimage_fullpath"]

    #
    # Let's do the extraction of the wavecal image
    #

    # Create wavecal and spatcal images

    result = core.simulate_wavecal_1dxd(
        flat_info['ncols'],
        flat_info['nrows'],
        flat_info['edgecoeffs'],
        flat_info['xranges'],
        flat_info['slith_arc']
    )

    wavecal_pixels = result[0]
    spatcal = result[1]

    # Extract the spectra     

    
    tracecoeffs = np.full((flat_info['norders'], 2), 0)
    tracecoeffs[:, 0] = flat_info['slith_arc'] / 2
    aperture_radii = np.full((flat_info['norders'], 1), 
                             wavecal_info['apradius'])

    
    message = ' Sum extracting 1 aperture in '+str(flat_info['norders'])+\
        ' orders (without background subtraction).'
    logging.info(message)

    spectra = core.extract_1dxd(
        wavecal_image,
        wavecal_mask,
        flat_info['ordermask'],
        wavecal_pixels,
        spatcal,
        flat_info['orders'],
        tracecoeffs,
        aperture_radii,
        np.full((1),1),
        progressbar=parms['verbose']
    )

    #
    # Find the pixel offset between these spectra and the disk spectra
    #

    # Get the anchor order and spectra.

    z = np.sum(np.where(flat_info['orders'] == wavecal_info['xcororder']))

    xanchor = np.arange(int(wavecal_info['xranges'][z, 0]),
                        int(wavecal_info['xranges'][z, 1] + 1), dtype=int)
    fanchor = np.squeeze(wavecal_info['spectra'][z, 1, :])

    # Get the source order

    xsource = np.squeeze(spectra[z][0, :])
    fsource = np.squeeze(spectra[z][1, :])

    # Get QA set up

    if parms['qa_write'] is True:

        qafile_info = setup.plots['qafile_info']
        qafile_info['figure_size'] = setup.plots['landscape_size']
        qafile_info['filename_root'] =  \
            outputfile_rootname

    else: 

        qafile_info = None
        
    if parms['qa_show'] is True:

        # Update the qashow_info dictionary in memory

        qashow_info = setup.plots['qashow_info']
        qashow_info['plot_number'] = setup.plots['pixel_shift']
        qashow_info['figure_size'] = setup.plots['landscape_size']
        qashow_info['block'] = parms['qa_showblock']
        qashow_info['scale'] = parms['qa_showscale']

    else:

        qashow_info = None

    result = core.get_spectral_pixelshift(
        xanchor,
        fanchor,
        xsource,
        fsource,
        qafile_info=qafile_info,
        qashow_info=qashow_info,
        anchor_label='Stored Spectrum', 
        source_label='Observed Spectrum'
    )

    offset = result["offset"]
    outputs["make_wavecal_qafile_pixelshift_fullpath"] = \
        result["qafile_pixelshift_fullpath"]


    #
    # Are we using the stored solution?
    #

    # Let's check to see what the wavecal file says as a function of the slit
    # width
    
    z = wavecal_info['slits'] == flat_info['slitw_arc'] 

    use_stored_solution_wavecal = bool(wavecal_info['usestored'][z])

    # Now compare to the user request
       
    use_stored_solution = use_stored_solution_wavecal or use_stored_solution

    if use_stored_solution is False:

        #
        # Locate the line positions
        #

        # Get the line list to search for lines

        filename = os.path.join(
            setup.state['instrument_path'], 
            wavecal_info['linelist']
        )

        line_info = read.read_line_list(
            filename,
            delta_to_microns=True
        )
        
        #  Determine the guess position and search range for each
    
        line_info = core.get_line_guess_position(
            wavecal_info['spectra'],
            wavecal_info['orders'],
            wavecal_info['xranges'],
            line_info
        )
        
        # Add the shift offset to the results

        line_info['xguess'] +=  offset
        line_info['range_min_xguess'] += offset
        line_info['range_max_xguess'] += offset

        #
        # Now find the lines
        #

        logging.info(' Finding the lines.')

        # Get QA set up

        if qa_write_findlines is True:

            qafile_info = setup.plots['qafile_info']
            qafile_info['figure_size'] = setup.plots['portrait_size']
            qafile_info['filename_root'] = \
            outputfile_rootname+'_findlines'
            
        else:

            qafile_info = None

        # Find the lines
    
        result = core.find_lines_1dxd(
            spectra,
            wavecal_info['orders'],
            line_info,
            flat_info['slitw_pix'],
            qafile_info=qafile_info,
            verbose=parms['verbose']
        )

        line_info = result[0]
        
        #
        # Let's do the actual calibration
        #

        logging.info(' Determining the wavelength solution.')

        # Get set up for either 1d of 1dxd

        if wavecal_info['wcaltype'] == '1d':

            figure_size = setup.plots['landscape_size']
            xdinfo = None

        else:

            figure_size = setup.plots['portrait_size']
            xdinfo = {
                'homeorder': wavecal_info['homeorder'],
                'orderdeg': wavecal_info['ordrdeg']
            }
        
        # Get QA set up

        if parms['qa_show'] is True:

            qashow_info = setup.plots['qashow_info']
            qashow_info['plot_number'] = setup.plots['wavecal_residuals']
            qashow_info['figure_size'] = figure_size
            qashow_info['block'] = parms['qa_showblock']
            qashow_info['scale'] = parms['qa_showscale']

        else:

            qashow_info = None

        if parms['qa_write'] is True:

            qafile_info = setup.plots['qafile_info']
            qafile_info['figure_size'] = figure_size
            qafile_info['filename_root'] = \
                outputfile_rootname+'_residuals'
    
        else:

            qafile_info = None

        # Find the solution

        solution = core.wavecal_solution_1d(
            wavecal_info['orders'],
            line_info,
            wavecal_info['dispdeg'],
            xd_info=xdinfo,
            verbose=parms['verbose'],
            qafile_info=qafile_info,
            qashow_info=qashow_info
        )

        stored_solution_offset = 0.0
        outputs['make_wavecal_qafile_residuals_fullpath'] = \
            solution['qafile_residuals_fullpath']

    else:

        #
        # Going to use the stored solution.  
        #
        
        logging.info(' Using stored wavelength solution.')

        solution = {
            'coeffs': wavecal_info['coeffs'],
            'covar': wavecal_info['covar'],
            'rms': wavecal_info['rms'],
            'nlines': wavecal_info['nlines'],
            'ngood': wavecal_info['ngood'],
            'nbad': wavecal_info['nbad'],
            'qafile_residuals_fullpath':None,
        }

        stored_solution_offset = -offset.item()

        outputs['make_wavecal_qafile_residuals_fullpath'] = None
          
    #
    # Creating rectification indices
    #

    indices = []
    for i in range(flat_info['norders']):
        idxs = core.make_interp_indices_1d(
            flat_info['edgecoeffs'][i, :, :],
            flat_info['xranges'][i, :],
            flat_info['slith_arc'],
            array_output=True
        )
              
        indices.append(idxs)
        
    #
    # Write the wavecal file to disk.
    #

    logging.info(' Writing wavecal to disk.')

    if wavecal_info['wcaltype'] == '1d':

        xdinfo = None

    else:

        xdinfo = {
            'orderdeg': wavecal_info['ordrdeg'],
            'homeorder': wavecal_info['homeorder']
        }

    oname = os.path.join(
        setup.state['cal_path'], outputfile_rootname + '.fits')

    outputs["make_wavecal_fitsfile_wavecal_fullpath"] = oname

    write.write_wavecal1d_fits(
        flat_info['ordermask'],                         
        flat_info['xranges'],
        solution['coeffs'],
        solution['covar'],
        wavecal_info['dispdeg'],
        solution['rms'] * 1e4,
        solution['nlines'],
        solution['ngood'],
        solution['nbad'],
        wavecal_pixels,
        stored_solution_offset,
        spatcal,
        indices,
        flat_info['rotation'],
        flat_filename,
        skys_filenames,
        oname,
        setup.state['version'],
        xdinfo=xdinfo,
        stored_solution=use_stored_solution
    )

    message = ' Wavecal file '+outputfile_rootname+'.fits written to disk.\n'
    logging.info(message)

    return outputs


def _make_wavecal_image(
    arcfiles_fullpath:list,
    skyfiles_fullpath:list | None,
    correct_nonlinearity:bool,
    detector_info:dict | None,
    flat_info:dict,
    wavecal_info:dict,
    saturation_fraction:float,
    ignore_saturation_error:bool,
    qafile_info:dict=None,
    qashow_info:dict=None):


    """
    Creates an "arc" image using arc and sky images for wavelength calibration.

    Parameters
    ----------
    arcfiles_fullpath : list
        A list of str giving the fullpaths to the arc files.

    skyfiles_fullpath : list, None
        A list of str giving the fullpaths to the sky files.

    correct_nonlinearity : {True, False}
        Set to True to correct for non-linearity.
        Set to False to not correct for non-linearity.

    detector_info : dict, deafult None
        A dictionary with any information that needs to be passed to the
        instrument-specific readfits program.  

    flat_info : dict
        A dictionary returned by read.read_flat_fits.

    wavecal_info : dict
        A dictionary returned by read.read_wavecal_file.

    saturation_fraction : float
        The fraction of pixels within an order required in order to 
        raise an error.  

    ignore_saturation_error : bool
        Set to True to test for saturation.
        Set to False to ignore test of saturation.

    qafile_info : dict

    qashow_info : dict

    Returns
    -------

    """

    #
    # Check parameters
    #
    # fmt: off

    check_parameter('_make_wavecal_image', 'arcfiles_fullpath', 
                    arcfiles_fullpath, 'list')

    check_parameter('_make_wavecal_image', 'skyfiles_fullpath', 
                    skyfiles_fullpath, ['list', 'NoneType'])

    check_parameter('_make_wavecal_image', 'correct_nonlinearity',
                    correct_nonlinearity, 'bool')

    check_parameter('_make_wavecal_image', 'detector_info', 
                    detector_info, ['dict', 'NoneType'])

    check_parameter('_make_wavecal_image', 'flat_info', 
                    flat_info, 'dict')

    check_parameter('_make_wavecal_image', 'wavecal_info', 
                    wavecal_info, 'dict')

    check_parameter('_make_wavecal_image', 'saturation_fraction', 
                    saturation_fraction, 'float')

    check_parameter('_make_wavecal_image', 'ignore_saturation_error', 
                    ignore_saturation_error, 'bool')

    check_parameter('_make_wavecal_image', 'qafile_info', 
                    qafile_info, ['dict','NoneType'])

    check_parameter('_make_wavecal_image', 'qashow_info', 
                    qashow_info, ['dict','NoneType'])

    # fmt: on

    #
    # Load the instrument module for the read_fits program
    #

    instr = importlib.import_module(
        'pyspextool.instruments.' + \
        setup.state['instrument'] + \
        '.' + setup.state['instrument'])

    #
    # Deal with the arc images first
    #

    # Load the data

    logging.info(' Creating the arc image.')    

    result = instr.read_fits(
        arcfiles_fullpath,
        setup.state['linearity_info'],
        pair_subtract=False,
        keywords=setup.state['extract_keywords'],
        rotate=flat_info['rotation'],
        linearity_correction=correct_nonlinearity,
        extra=detector_info,
        verbose=False)
    
    imgs = result[0]
    masks = result[3]

    #
    # Combine images as necessary and don't worry about using the variance
    #

    if np.ndim(imgs) == 3:

        # Scale their intensities to a common flux level

        logging.info(' Scaling the arc images.')

        simgs, svars, scales = math.scale_data_stack(imgs, None)

        # Now median the scaled images
        
        logging.info(' Medianing the scaled arc images.')

        arc, munc = math.median_data_stack(simgs)

        # Combine the masks
        
        arc_mask = math.combine_flag_stack(masks, nbits=1)

    else:
        
        arc = imgs
        arc_mask = masks

    #
    # Now deal with the potential sky frames
    #
    
    if len(wavecal_info['skyorders']) !=0:

        logging.info(' Creating the sky image.')
        dosky = True

        # Load the image(s)

        result = instr.read_fits(
            skyfiles_fullpath,
            setup.state['linearity_info'],
            pair_subtract=False,
            keywords=setup.state['extract_keywords'],
            rotate=flat_info['rotation'],
            verbose=False)

        imgs = result[0]
        masks = result[3]
        
        # Combine them if necessary

        if np.ndim(imgs) == 3:
            
            logging.info(' Scaling the sky images.')
            
            simgs, svars, scales = math.scale_data_stack(imgs, None)
            
            # Now median the scaled images
            
            logging.info(' Medianing the scaled sky images.')
            
            sky, munc = math.median_data_stack(simgs)
 
            # Combine the masks
            
            sky_mask = math.combine_flag_stack(masks, nbits=1)
            
        else:
            
            sky = imgs
            sky_mask = masks
            
        # Mix the orders

        result = core.mix_orders(
            arc,
            arc_mask,
            sky,
            sky_mask,
            flat_info['ordermask'],
            flat_info['orders'],
            wavecal_info['arcorders'],
            wavecal_info['skyorders']
        )
        
        wavecal_image = result[0]
        wavecal_mask = result[1]

    else:
        
        dosky = False
        wavecal_image = arc
        wavecal_mask = arc_mask

    outputs = {
        "image":wavecal_image,
        "mask":wavecal_mask,
        "qafile_wavecalimage_fullpath":None,
        "qafile_skyimage_fullpath":None,
        }
        

    #
    # Check for saturation of lines
    #

    fractions = []
    for i in range(flat_info['norders']):

        zorder = np.where(flat_info['ordermask'] == flat_info['orders'][i])[0]
        zsat   = np.where((wavecal_mask == 1) & 
                          (flat_info['ordermask'] == flat_info['orders'][i]))[0]
       
        if len(zsat)/len(zorder) > saturation_fraction:

            fractions.append(True)

        else:

            fractions.append(False)

    saturated_orders = flat_info['orders'][fractions]

    if len(saturated_orders) > 0:

        if 'output_filename_root' in list(extract.load['wavecal'].keys()):
            filename1 = extract.load['wavecal']['output_filename_root'] + \
                '_image'+setup.state['qa_extension']

            filename2 = extract.load['wavecal']['output_filename_root'] + \
                '_findlines.pdf'
        else: filename1,filename2 = 'UNKNOWN','UNKNOWN'


        message = '>'+str(saturation_fraction*100)+'% of pixels in Order(s) '+\
            ", ".join([str(x) for x in saturated_orders])+' are saturated.  '+\
            'The wavelength calibration will most likely be useless so '+\
            'please check the QA plot '+filename1+'.  Also '+\
            "consider setting `qa_write_findlines` to True and inspecting "+\
            'the QA plot '+filename2+' to ensure all lines are identified '+\
            'properly.  Please choose unsaturated files for the wavelength '+\
            'calibration To proceed without doing so, '+\
            "set the `ignore_saturation_error` keyword to True."

        if ignore_saturation_error is False:
            
            raise pySpextoolError(message)

    #
    # Do the QA plot
    #

    # Get the order information dictionary ready

    orders_plotinfo = {
        'edgecoeffs': flat_info['edgecoeffs'],
        'xranges': flat_info['xranges'],
        'orders': flat_info['orders'],
        'idl_unrotate':0}

    if qafile_info is not None:

        fullpath = os.path.join(
            qafile_info['path'],
            qafile_info['filename_root']+\
            '_wavecalimage'+\
            qafile_info['extension']
        )
        
        outputs["qafile_wavecalimage_fullpath"] = fullpath

        plot_image(
            wavecal_image,
            mask=wavecal_mask,
            orders_plotinfo=orders_plotinfo,
            figure_size=qafile_info['figure_size'],
            font_size=qafile_info['font_size'],
            output_fullpath=fullpath
        )
        
    if qashow_info is not None:
            
        plot_image(
            wavecal_image,
            mask=wavecal_mask,
            plot_number=qashow_info['plot_number'],
            orders_plotinfo=orders_plotinfo,
            figure_size=qashow_info['figure_size'],
            font_size=qashow_info['font_size'],
            showscale=qashow_info['scale'],
            showblock=qashow_info['block']
        )

    if dosky is True:
        
        if qafile_info is not None:

            fullpath = os.path.join(
                qafile_info['path'],
                qafile_info['filename_root']+\
                '_skyimage'+\
                qafile_info['extension']
            )
            
            outputs["qafile_skyimage_fullpath"] = fullpath

            plot_image(
                sky,
                mask=sky_mask,
                orders_plotinfo=orders_plotinfo,
                figure_size=qafile_info['figure_size'],
                font_size=qafile_info['font_size'],
                output_fullpath=fullpath
            )
        
        if qashow_info is not None:
            
            plot_image(
                sky,
                mask=sky_mask,
                plot_number=qashow_info['plot_number'],
                orders_plotinfo=orders_plotinfo,
                figure_size=qashow_info['figure_size'],
                font_size=qashow_info['font_size'],
                showscale=qashow_info['scale'],
                showblock=qashow_info['block']
            )
                
    #
    # Return the arrays
    #
        
    return outputs




