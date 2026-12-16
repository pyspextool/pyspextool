import numpy as np
import os
import logging

from pyspextool import config as setup
from pyspextool.extract import config as extract
from pyspextool.io import toml
from pyspextool.extract.core import extract_1dxd
from pyspextool.io.write import write_apertures_fits
from pyspextool.io.check import check_parameter, check_qakeywords
from pyspextool.plot.plot_spectra import plot_spectra
from pyspextool.pyspextoolerror import pySpextoolError

logger = logging.getLogger("pyspextool")



def extract_apertures(
    fix_badpixels:bool=None,
    use_meanprofile:bool=None,
    badpixel_threshold:int | float=None,
    verbose:bool=None,
    qa_show:bool=None,
    qa_showscale:float | int=None,
    qa_showblock:bool=None,
    qa_write:bool=None):
    
    """
    Command line function to extract spectra.

    Parameters
    ----------
    fix_bad_pixels : {None, True, False}
        Set to None to default to the user or package .toml value.
        Set to True to fix bad pixels using the 2D model profiles.
        Set to False to not fix bad pixels using the 2D model profile.

        If optimal extraction is done, bad pixels are ignored and so this
        keyword has no effect.

    use_meanprofile : {None, False, True}
        Set to None to default to the user or package .toml value.
        Set to True to use the mean profile for bad pixel identification,
        fixing, and optimal extraction instead of the 2D model profile.
        Set to False to use the 2D model profile for bad pixel identification,
        fixing, and optimal extraction.

    badpixel_threshold : int or float, default None
        The sigma threshold over which to pixels are identified as bad.
        Set to None to default to the user or package .toml value.    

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
        `"extract_apertures_fitsfile_abeamfullpath"` : str, default None
            The full path to the A beam FITS file.

        `"extract_apertures_fitsfile_bbeamfullpath"` : str, default None
            The full path to the B beam FITS file.

        `"extract_apertures_qafile_abeamfullpath"` : str, default None
            The full path to the A beam QA file.

        `"extract_apertures_qafile_bbeamfullpath"1 : str, default None
            The full path to the B beam QA file.

    """

    #
    # Check if we can proceed.
    #

    if extract.state['parameters_done'] is False:

        message = "Previous steps not complete.  Please run "+ \
            'define_aperture_parameters.'
        raise pySpextoolError(message)

    if extract.state['do_all_steps'] is False:

        #
        # Check parameters and QA keywords
        #
        
        # fmt: off

        check_parameter('extract_apertures', 'fix_badpixels', 
                        fix_badpixels, ['NoneType', 'bool'])
        
        check_parameter('extract_apertures', 'use_meanprofile', 
                        use_meanprofile, ['NoneType', 'bool'])    
        
        check_parameter('extract_apertures', 'badpixel_threshold', 
                        badpixel_threshold, ['NoneType', 'int', 'float'])    
        
        check_parameter('extract_apertures', 'verbose', 
                        verbose, ['NoneType', 'bool'])
        
        check_parameter('extract_apertures', 'qa_write', 
                        qa_write, ['NoneType', 'bool'])
        
        check_parameter('extract_apertures', 'qa_show', 
                        qa_show, ['NoneType', 'bool'])
        
        check_parameter('extract_apertures', 'qa_showscale', 
                        qa_showscale, ['int', 'float', 'NoneType'])
        
        check_parameter('extract_apertures', 'qa_showblock', 
                        qa_showblock, ['NoneType', 'bool'])
    
        # fmt:on

        #
        # Check user parameters against defaults
        #

        parms = toml.compare_user2toml(
            setup.state['toml_parameters'],
            {'extract.extract_apertures.fix_badpixels':fix_badpixels},
            {'extract.extract_apertures.use_meanprofile':use_meanprofile},
            {'extract.extract_apertures.badpixel_threshold':badpixel_threshold},
            {'setup.verbose':verbose},
            {'setup.qa_write':qa_write},
            {'setup.qa_show':qa_show},
            {'setup.qa_showscale':qa_showscale},
            {'setup.qa_showblock':qa_showblock}
        )

        extract.state['extract_apertures_parameters'] = parms

    else:

        parms = extract.state['extract_apertures_parameters']


    #
    # Get set up
    #

    optimal_extraction = True if extract.state['psf_radius'] else False 

    z = (extract.state['doorders'] == 1)

    # Set up the bad pixel information
    
    if fix_badpixels:

        badpixelinfo = {
            'images':np.asarray(extract.state['rectorders'])[z],
            'usemeanprofile':parms['use_meanprofile'],
            'mask':extract.state['bad_pixel_mask'],
            'thresh':parms['badpixel_threshold']
        }
        
        # Add the atmospheric transmission if a wavecal file was used.
        
        if extract.state['wavecalfile'] is not None:
            
            badpixelinfo['atmosphere'] = extract.state['atmosphere']
            
        else:
            
            badpixelinfo['atmosphere'] = None

    else:

        badpixelinfo = None
            
            
    # Set up the optimal extraction information
        
    if optimal_extraction:

        # Set badpixelinfo to None since it is now redundant
            
        badpixelinfo = None
        
        optimalinfo = {
            'images':np.asarray(extract.state['rectorders'])[z],
            'psfradius':extract.state['psf_radius'],
            'usemeanprofile':parms['use_meanprofile'],
            'mask':extract.state['bad_pixel_mask'],
            'thresh':parms['badpixel_threshold']
        }
        
        # Add the atmospheric transmission if a wavecal file was used.
        
        if extract.state['wavecalfile'] is not None:
            
            optimalinfo['atmosphere'] = extract.state['atmosphere']
            
        else:
            
            optimalinfo['atmosphere'] = None
            
    else:
        
        optimalinfo = None

    #
    # Do the extraction
    #

    naps = len(extract.state['average_aperturesigns'])
    norders = len(extract.state['tracecoeffs']) // naps

    message = ' Optimal ' if optimal_extraction is True else ' Sum '
    
    message = message+('extracting '+str(naps)+' apertures in '+ \
                       str(norders)+' orders')

    if extract.state['bg_annulus'] is not None or \
       extract.state['bg_regions'] is not None:
        
        logging.info(message + ' (with background subtraction).')
            
    else:

        logging.info(message + ' (without background subtraction).')


    z = extract.state['doorders'] == True
    extract_orders = extract.state['orders'][z]
              
    spectra = extract_1dxd(
        extract.state['workimage'],
        extract.state['varimage'],
        extract.state['ordermask'],
        extract.state['wavecal'],
        extract.state['spatcal'],
        extract_orders,
        extract.state['tracecoeffs'],
        extract.state['aperture_radii'],
        extract.state['average_aperturesigns'],
        linmax_bitmask=extract.state['maskimage'],
        bg_annulus=extract.state['bg_annulus'],
        bg_regions=extract.state['bg_regions'],
        bg_fitdegree=extract.state['bg_fitdegree'],
        badpixel_info=badpixelinfo,
        optimal_info=optimalinfo,
        progressbar=parms['verbose']
    )
        
    #
    # Write the results to disk
    #

    if extract.state['wavecalfile'] is not None:

        wavecalinfo = {
            'file': extract.state['wavecalfile'],
            'wavecaltype': extract.state['wavecaltype'],
            'wavetype': 'vacuum'
        }

    else:

        wavecalinfo = None

    # Grab things all modes need

    z = extract.state['doorders'] == 1    
    xranges = extract.state['xranges'][z]
    apertures = extract.state['aperture_positions'][z,:]
    norders = np.sum(z)
    
    # Now go mode by mode


    outputs = {
        "extract_apertures_fitsfile_abeamfullpath": None,
        "extract_apertures_fitsfile_bbeamfullpath": None,
        "extract_apertures_qafile_abeamfullpath": None,
        "extract_apertures_qafile_bbeamfullpath": None,
        }

    if extract.state['reduction_mode'] == 'A':
        
        # Get file information

        hdrinfo = extract.state['hdrinfo'][0]
        aimage = hdrinfo['FILENAME'][0]
        sky = 'None'
        abeam_fullpath = extract.state['outputfiles_fullpaths'][0]
        bbeam_fullpath = None
        
        # Write ther results
        
        write_apertures_fits(
            spectra,
            xranges,
            aimage,
            sky,
            extract.state['flat_fullname'],
            extract.state['flat_fielded'],                    
            extract.state['naps'],
            extract_orders,
            hdrinfo,
            apertures,
            extract.state['aperture_radii'],
            extract.state['plate_scale'],
            extract.state['slith_pix'],
            extract.state['slith_arc'],
            extract.state['slitw_pix'],
            extract.state['slitw_arc'],
            extract.state['resolvingpower'],
            extract.state['xunits'],
            extract.state['yunits'],
            extract.state['latex_xunits'],
            extract.state['latex_yunits'],
            extract.state['latex_xlabel'],
            extract.state['latex_ylabel'],
            extract.state['latex_ulabel'],                  
            setup.state['version'],
            abeam_fullpath,
            bg_annulus=extract.state['bg_annulus'],
            bg_regions=extract.state['bg_regions'],
            bg_fitdegree=extract.state['bg_fitdegree'],
            wavecalinfo=wavecalinfo,
            optimal_info=optimalinfo,
            badpixel_info=badpixelinfo,
            verbose=parms['verbose']
        )

        outputs["extract_apertures_fitsfile_abeamfullpath"] = abeam_fullpath
        
    # Now go mode by mode

    if extract.state['reduction_mode'] == 'A-B':

        abeam_fullpath = None
        bbeam_fullpath = None        
        
        # Are there positive apertures?

        z_pos = extract.state['average_aperturesigns'] == 1
        pos_naps = int(np.sum(z_pos))
        if pos_naps != 0:
            
            # Get file information
            
            hdrinfo = extract.state['hdrinfo'][0]
            aimage = hdrinfo['FILENAME'][0]
            sky = extract.state['hdrinfo'][1]['FILENAME'][0]
            abeam_fullpath = extract.state['outputfiles_fullpaths'][0]

            # Now get the indices for the spectra array
            
            full_apsign = np.tile(
                extract.state['average_aperturesigns'], 
                norders)

            z = (np.where(full_apsign == 1))[0]
            pos_spectra = [spectra[i] for i in z]
            
            # Write ther results
        
            write_apertures_fits(
                pos_spectra,
                xranges,
                aimage,
                sky,
                extract.state['flat_fullname'],
                extract.state['flat_fielded'],                
                pos_naps,
                extract_orders,
                hdrinfo,
                apertures,
                extract.state['aperture_radii'],
                extract.state['plate_scale'],
                extract.state['slith_pix'],
                extract.state['slith_arc'],
                extract.state['slitw_pix'],
                extract.state['slitw_arc'],
                extract.state['resolvingpower'],
                extract.state['xunits'],
                extract.state['yunits'],
                extract.state['latex_xunits'],
                extract.state['latex_yunits'],
                extract.state['latex_xlabel'],
                extract.state['latex_ylabel'],
                extract.state['latex_ulabel'],
                setup.state['version'],
                abeam_fullpath,
                bg_annulus=extract.state['bg_annulus'],
                bg_regions=extract.state['bg_regions'],
                bg_fitdegree=extract.state['bg_fitdegree'],
                wavecalinfo=wavecalinfo,
                optimal_info=optimalinfo,
                badpixel_info=badpixelinfo,
                verbose=parms['verbose']
            )

            outputs["extract_apertures_fitsfile_abeamfullpath"] = abeam_fullpath

        # Are there negative apertures?

        z_neg = extract.state['average_aperturesigns'] == -1
        neg_naps = int(np.sum(z_neg))
        if neg_naps != 0:

            # Get file information
            
            hdrinfo = extract.state['hdrinfo'][1]
            aimage = hdrinfo['FILENAME'][1]
            sky = extract.state['hdrinfo'][0]['FILENAME'][0]
            bbeam_fullpath = extract.state['outputfiles_fullpaths'][1]

            # Now get the indices for the spectra array
            
            full_apsign = np.tile(
                extract.state['average_aperturesigns'], 
                norders)

            z = (np.where(full_apsign == -1))[0]
            neg_spectra = [spectra[i] for i in z]
            
            # Write ther results
        
            write_apertures_fits(
                neg_spectra,
                xranges,
                aimage,
                sky,
                extract.state['flat_fullname'],
                extract.state['flat_fielded'],
                neg_naps,
                extract_orders,
                hdrinfo,
                apertures,
                extract.state['aperture_radii'],
                extract.state['plate_scale'],
                extract.state['slith_pix'],
                extract.state['slith_arc'],
                extract.state['slitw_pix'],
                extract.state['slitw_arc'],
                extract.state['resolvingpower'],
                extract.state['xunits'],
                extract.state['yunits'],
                extract.state['latex_xunits'],
                extract.state['latex_yunits'],
                extract.state['latex_xlabel'],
                extract.state['latex_ylabel'],
                extract.state['latex_ulabel'],                 
                setup.state['version'],
                bbeam_fullpath,
                bg_annulus=extract.state['bg_annulus'],
                bg_regions=extract.state['bg_regions'],
                bg_fitdegree=extract.state['bg_fitdegree'],
                wavecalinfo=wavecalinfo,
                optimal_info=optimalinfo,
                badpixel_info=badpixelinfo,
                verbose=parms['verbose']
            )

            outputs["extract_apertures_fitsfile_bbeamfullpath"] = bbeam_fullpath

    if parms['verbose'] is True:
        
        message = (' Wrote file(s)'
                   +', '.join(extract.state['outputfiles_fullnames'])
                   +' to proc/.\n'
                   )

        logging.info(message)
            

    #
    # Do the QA plotting
    #
    
    if parms['qa_show'] is True:

        figure_size = setup.plots['landscape_size']*parms['qa_showscale']
        font_size = setup.plots['font_size']*parms['qa_showscale']

    # Get the blocking right if you are showing both beams
        
        if abeam_fullpath is not None and bbeam_fullpath is not None:

            a_showblock = False
            b_showblock = parms['qa_showblock']

        else:  

            a_showblock = parms['qa_showblock']
            b_showblock = parms['qa_showblock']
        
        if abeam_fullpath is not None:
            
            plot_spectra(
                abeam_fullpath,
                plot_number=setup.plots['abeam_spectra'],
                figure_size=figure_size,
                font_size=font_size,
                title=os.path.basename(abeam_fullpath),
                showblock=a_showblock
            )
            
        if bbeam_fullpath is not None:

            plot_spectra(
                bbeam_fullpath,
                plot_number=setup.plots['bbeam_spectra'],
                figure_size=figure_size,
                font_size=font_size,
                title=os.path.basename(bbeam_fullpath),
                showblock=b_showblock
            )                         
                    
    if parms['qa_write'] is True:

        if abeam_fullpath is not None:

            fullpath = os.path.join(
                setup.state['qa_path'],
                extract.state['outputfiles_rootnames'][0]+\
                setup.plots['qa_extension']
            )

            outputs["extract_apertures_qafile_abeamfullpath"] = fullpath

            plot_spectra(
                abeam_fullpath,
                figure_size=setup.plots['landscape_size'],
                font_size=setup.plots['font_size'],
                spectrum_linewidth=setup.plots['spectrum_linewidth'],
                spine_linewidth=setup.plots['spectrum_linewidth'],
                title=os.path.basename(abeam_fullpath),
                output_fullpath=fullpath
            )
            
        if bbeam_fullpath is not None:

            fullpath = os.path.join(
                setup.state['qa_path'],
                extract.state['outputfiles_rootnames'][1]+\
                setup.plots['qa_extension'])

            outputs["extract_apertures_qafile_bbeamfullpath"] = fullpath

            plot_spectra(
                bbeam_fullpath,
                figure_size=setup.plots['landscape_size'],
                font_size=setup.plots['font_size'],
                spectrum_linewidth=setup.plots['spectrum_linewidth'],
                spine_linewidth=setup.plots['spectrum_linewidth'],
                title=os.path.basename(bbeam_fullpath),
                output_fullpath=fullpath
            )  

    #
    # Set the done variable
    #

    extract.state['extract_done'] = True

    return outputs
