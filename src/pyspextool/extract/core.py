import numpy as np
import numpy.typing as npt
import scipy
import matplotlib.pyplot as pl
import warnings
import os
import logging
logger = logging.getLogger(__name__)
from matplotlib.backends.backend_pdf import PdfPages

from pyspextool import config as setup
from pyspextool.fit.polyfit import _goodbad_init, polyfit_1d, poly_1d, polyfit_2d
from pyspextool.fit.fit_peak1d import fit_peak1d
from pyspextool.io.check import check_parameter
from pyspextool.plot.plot_image import plot_image
from pyspextool.io import read
from pyspextool.utils.math import bit_set, mean_data_stack, round, moments
from pyspextool.utils.loop_progress import loop_progress
from pyspextool.utils.arrays import find_index, trim_nan
from pyspextool.fit.fiterpolate import fiterpolate
from pyspextool.pyspextoolerror import pySpextoolError
from pyspextool.plot.limits import get_image_range
from pyspextool.utils.arrays import make_image_indices
from pyspextool.fit.robust_savgol import robust_savgol
from pyspextool.extract import qaplot
from pyspextool.utils.interpolate import sinc_interpolation

def combine_aperturesigns(
        aperture_signs:npt.ArrayLike):

    """
    To compute the average aperture signs given by-order aperture signs.

    Parameters
    ----------
    aperture_signs : ndarray
        An (norders, naps) array of integers +1, -1, giving the aperture 
        signs for each order.
    
    Returns
    -------
    average_aperture_signs : ndarray
        An (naps,) int array giving the average aperture signs (1 or -1).

    label : str
        A string giving the apeture signs as a comma-separated string of 
        + and - signs. 

    """

    #
    # Check parameters
    #
    
    # fmt: off

    check_parameter('combine_aperturesigns', 'aperture_signs', 
                    aperture_signs, 'ndarray')

    # fmt: on

    #
    # Compute the average aperture sign.  If the answer is zero, it gets set
    # to +.
    #

    average = np.nansum(aperture_signs, axis=0) / \
              np.nansum(np.abs(aperture_signs), axis=0)

    average_aperturesigns = np.full_like(average,1,dtype=int)

    for i in range(len(average)):
        if average[i] < 0:
            average_aperturesigns[i] = -1

    #
    # Create string version of the aperture signs
    #

    label = ', '.join(list(average_aperturesigns.astype(str)))
    label = label.replace('-1', '-')
    label = label.replace('1', '+')

    return average_aperturesigns, label


def extract_1dxd(
        image:npt.ArrayLike,
        variance:npt.ArrayLike,
        ordermask:npt.ArrayLike,
        wavecal:npt.ArrayLike,
        spatcal:npt.ArrayLike,
        extract_orders:npt.ArrayLike,
        trace_coefficients:npt.ArrayLike,
        aperture_radii:npt.ArrayLike,
        aperture_signs:npt.ArrayLike,
        linmax_bitmask:npt.ArrayLike=None,
        bg_annulus:list | npt.ArrayLike=None,
        bg_regions:str=None,
        bg_fitdegree:int=1,
        optimal_info=None,
        badpixel_info=None,
        progressbar=True):
    
    """
    To extract spectra from a 1dxd formatted image.  

    Parameters
    ----------
    image : ndarray
        An (nrows, ncols) image with spectral orders.  It is assumed
        that the dispersion direction is roughly aligned with the
        rows of `img` and the spatial axis is roughly aligned with
        the columns of `img`.  That is, orders go left-right and not
        up-down.

    variance : ndarray
        (nrows, ncols) variance image for `image`.

    ordermask : ndarray
        (nrows, cols) image where each pixel is set to its order number.  
        Inter-order pixels are set to zero.

    wavecal : ndarray
        (nrows,ncols) image where each pixel is set to its wavelength.

    spatcal : ndarray
        (nrows, ncols) array where each pixel is set to its angular position
        on the sky (arcseconds).

    trace_coefficients : ndarray
        An (norder*nap,) array of trace coefficients.

    aperture_radii : ndarray
        An (norders, naps) array of aperture radii.  

    aperture_signs : ndarray
        An (naps,) array of aperture signs.  1=positive, -1=negative

    linmax_bitmask : ndarray, default None
        An (nrows, ncols) array where a pixel is set to unity if its value is
        beyond the linearity maximum.

    optimal_info : dict, default None
        'images' : ndarray
            An (norders,) array of rectified order dictionaries.  Each entry has

                'image': ndarray
                    An (nangles, nwavelengths) profile array of an rectified 
                    order.

                'angle': ndarray
                    An (nangles,) array of spatial angles.

                'wavelength': ndarray
                    An (nangles,) array of wavelengths.
                
        'psfradius' : int or float
            The radius for the PSF.

        'usemeanprofile' : {False, True}    
             Set to True to use the mean profile for all wavelengths.

        'mask' : ndarray
             An (nrows, ncols) array giving the location of bad pixels. 
             1 = good
             0 = bad

        'thresh' : float or int
             The sigma threshold to identify bad pixels.
    
    badpixel_info : dict or None, optional
        'images' : ndarray
            An (norders,) array of rectified order dictionaries.  Each entry has
                'image': ndarray
                    An (nangles, nwavelengths) profile array of an rectified 
                    order.

                'angle': ndarray
                    An (nangles,) array of spatial angles.

                'wavelength': ndarray
                    An (nangles,) array of wavelengths.

        'usemeanprofile' : {False, True}    
             Set to True to use the mean profile for all wavelengths.

        'mask' : ndarray
             An (nrows, ncols) array giving the location of bad pixels. 
             1 = good
             0 = bad

        'thresh' : float or int
             The sigma threshold to identify bad pixels.    

    verbose : {True, False}, optional
        Set to True for command line updates during execution.

    Returns
    -------
    list
        A (norders,) list. Each entry is a (4, nwave) numpy.ndarray where:
          wave = (0,:)
          intensity = (1,:)
          uncertainty = (2,:)
          flags = (3,:)

    """

    #
    # Check parameters
    #

    # fmt: off

    check_parameter('extract_1dxd', 'image', 
                    image, 'ndarray')

    check_parameter('extract_1dxd', 'variance', 
                    variance, 'ndarray')

    check_parameter('extract_1dxd', 'ordermask', 
                    ordermask, 'ndarray')

    check_parameter('extract_1dxd', 'wavecal', 
                    wavecal, 'ndarray')

    check_parameter('extract_1dxd', 'spatcal', 
                    spatcal, 'ndarray')

    check_parameter('extract_1dxd', 'extract_orders', 
                    extract_orders, 'ndarray')
    
    check_parameter('extract_1dxd', 'trace_coefficients', 
                    trace_coefficients, 'ndarray')

    check_parameter('extract_1dxd', 'aperture_radii', 
                    aperture_radii, 'ndarray')
    
    check_parameter('extract_1dxd', 'aperture_signs', 
                    aperture_signs, 'ndarray')

    check_parameter('extract_1dxd', 'linmax_bitmask', 
                    linmax_bitmask, ['ndarray','NoneType'])

    check_parameter('extract_1dxd', 'bg_annulus', 
                    bg_annulus, ['ndarray', 'list','NoneType'])    

    check_parameter('extract_1dxd', 'bg_regions', 
                    bg_regions, ['str','NoneType'])    
    
    check_parameter('extract_1dxd', 'optimal_info', 
                    optimal_info, ['dict','NoneType'])

    check_parameter('extract_1dxd', 'badpixel_info', 
                    badpixel_info, ['dict','NoneType'])

    check_parameter('extract_1dxd', 'verbose',
                    progressbar, 'bool')

    # fmt: on

    #
    # Get basic information
    #

    nrows, ncols = image.shape

    norders = len(extract_orders)

    naps = len(aperture_signs)

    background_subtraction = bg_annulus is not None or bg_regions is not None

    #
    # Get setup
    #

    # Create pixel coordinate arrays

    xx, yy = make_image_indices(nrows, ncols)
    
    #  Set up linearity maximum mask

    if linmax_bitmask is None:

        linmax_bitmask = np.zeros((nrows, ncols)).astype(int)

    #  Set up bad pixel mask.  Use the oportunity to get the first part of the
    #  verbose message, set `use_profile`, and store things

    if badpixel_info is None and optimal_info is None:

        badpixel_mask = np.ones((nrows, ncols)).astype(int)
        use_profile = False

    else:

        # At least one of them is passed, so grab things you need

        use_profile = True

        if badpixel_info is not None:

            info = badpixel_info
                                 
        if optimal_info is not None:

            if background_subtraction is False:

                message = ' Background subtraction is required for '+ \
                    'optimal extraction.  Please pass either `bg_annulus` '+ \
                    'or `bg_regions`.'
                raise pySpextoolError(message)

            
            info = optimal_info            
            
        badpixel_mask = info['mask']
        rectified_orders = info['images']
        atmosphere = info['atmosphere']
        thresh = info['thresh']
        use_meanprofile = info['usemeanprofile']
        
    #
    # Start the loop!
    #
                  
    spectrum_list = []

    for i in range(norders):

        if use_profile is True:
            
            r = make_2d_profile(
                rectified_orders[i],
                trace_coefficients[i*naps:i*naps+naps],
                aperture_radii[i,:],
                atmospheric_transmission=atmosphere,
                use_mean_profile=False or use_meanprofile)
            
            profile_angles = r[0]
            profile_map = r[1]

        zordr = np.where(ordermask == extract_orders[i])
        xmin = np.min(xx[zordr])
        xmax = np.max(xx[zordr])
        nwaves = xmax - xmin + 1

        #
        # Create the output arrays
        #

        spectrum_wave = np.full(nwaves, np.nan)
        spectrum_flux = np.full((naps, nwaves), np.nan)
        spectrum_unc = np.full((naps, nwaves), np.nan)
        spectrum_mask = np.zeros((naps, nwaves), dtype=int)

        # Start the wavelength loop

        for j in range(nwaves):

            # get the pixels in the slit

            zslit = ordermask[:, xmin + j] == extract_orders[i]

            # Store the wavelength

            spectrum_wave[j] = wavecal[zslit, xmin + j][0]


            # Carve out the slit values            

            slit_arc = spatcal[zslit, xmin + j]
            slit_img = image[zslit, xmin + j]
            slit_var = variance[zslit, xmin + j]
            slit_bpm = badpixel_mask[zslit, xmin + j]
            slit_lmm = linmax_bitmask[zslit, xmin + j]
            
            if use_profile is True:

#                function = interp1d(
#                    profile_angles,
#                    profile_map[:,j],
#                    fill_value=0.0,
#                    bounds_error=False,kind='quadratic')
            
#                slit_prof = function(slit_arc)
                
                slit_prof = sinc_interpolation(
                    profile_map[:,j],
                    profile_angles, 
                    slit_arc)

            # Gernerate the aperture positions using the tracecoeffs
        
            aperture_positions = np.empty(naps)

            for k in range(naps):

                idx = i * naps + k
                wave = np.array(spectrum_wave[j], dtype='float', ndmin=1)
                aperture_positions[k] = poly_1d(wave, trace_coefficients[idx])[0]

            # Generate the aperture mask

            aperture_mask = make_aperture_mask(
                slit_arc,
                aperture_positions,
                aperture_radii[i,:],
                bg_annulus=bg_annulus,
                bg_regions=bg_regions)
            
            # Generate the psf mask

            if optimal_info is not None:

                psf_radii = np.full(naps, optimal_info['psfradius'])
                psf_mask = make_aperture_mask(
                    slit_arc,
                    aperture_positions,
                    psf_radii)
            
            #
            # Do the background subtraction
            #

            if background_subtraction:
                
                # Fit the background

                z_background = (aperture_mask == -1)
                
                if bg_fitdegree == 0:

                    result = moments(
                        slit_img[z_background],
                        robust_sigma_threshold=3,
                        goodbad=slit_bpm[z_background],
                        silent=True)

                    slit_bg = np.full_like(slit_img, result['mean'])

                    slit_bgvar = np.full_like(slit_bg, result['stderr']**2)

                else:

                    result = polyfit_1d(
                        slit_arc[z_background],
                        slit_img[z_background],
                        bg_fitdegree,
                        goodbad=slit_bpm[z_background],
                        yunc=np.sqrt(slit_var[z_background]),
                        robust={'thresh': 4, 'eps': 0.01},
                        silent=True)

                    # Generate a background slit 

                    slit_bg, slit_bgvar = poly_1d(
                        slit_arc, result['coeffs'],
                        covar=result['coeffs_covar'],
                        talk=False)

                # Subtract the background and propagate the uncertainties

                slit_img -= slit_bg
                slit_var += slit_bgvar


#                if spectrum_wave[j] > 2.06:
##                    print(j, slit_bpm)
#                    z = np.where(slit_bpm == 0)[0]
#                    fig = pl.figure(figsize=(7,5))    
#                    axes1 = pl.subplot(1,1,1)
#                    
#                    axes1.step(slit_arc, slit_img,where='mid',label='data')
#                    axes1.plot(slit_arc[z], slit_img[z],'or')
#                    axes1.step(slit_arc, slit_bg,where='mid',color='red',
#                               label='BG fits')
#                    axes1.set_title(str(j)+' '+str(spectrum_wave[j]))
#                    axes1.legend()
#                    pl.pause(0.1)
#
#                   
#                    pl.show()
                
                
            #
            # Scale the profile to the data
            #

            if use_profile is True:

#                if j > 192:
#
#                    silent = False
#                
#                else:
#
#                    silent = True

                fit_img = polyfit_1d(
                    slit_prof,
                    slit_img,
                    1,
                    goodbad=slit_bpm,
                    robust={'thresh':thresh, 'eps':0.1},
                    silent=True)

#                z = np.where(fit_img['goodbad'] == 0)[0]

#                zgood = np.where(fit_img['goodbad'] == 1)[0]
#                if spectrum_wave[j] > 2.06:
#
#                    fig = pl.figure(figsize=(7,5))    
##                    fig = pl.figure(figsize=(15,10))    
##                    print(slit_bpm)
##                    print(z)
##                    print(xmin+j)
#                    axes1 = pl.subplot(1,1,1)
#
#                    scaled = poly_1d(slit_prof, fit_img['coeffs'])
#
#                    tmp = np.concatenate((scaled,slit_img[zgood]))
#                    min = np.min(tmp)
#                    max = np.max(tmp)
#                    axes1.step(slit_arc, slit_img,where='mid',label='data')
#                    axes1.step(slit_arc, scaled,where='mid',color='green',
#                               label='profile')
#                    axes1.step(slit_arc[z], slit_img[z],'ro')
#                    axes1.set_ylim(min,max)
#                    axes1.set_title(str(j)+' '+str(spectrum_wave[j]))
#                    axes1.legend()
#                    pl.show()
##                    pl.draw()
##                    pl.pause(1)
##                    pl.clf()



            #
            # Fix bad pixels if requested
            #

            if badpixel_info is not None:

                # We fit the variances.  Is this good?
                
                fit_var = polyfit_1d(
                    np.abs(slit_prof),
                    slit_var, 
                    1,
                    goodbad=slit_bpm,
                    robust={'thresh':thresh, 'eps':0.1})
                
                z_badpixels = fit_img['goodbad']*slit_bpm == 0

                if sum(z_badpixels) >= 1:
                    
                    slit_img[z_badpixels] = fit_img['yfit'][z_badpixels]
                    slit_var[z_badpixels] = fit_var['yfit'][z_badpixels]

            #
            # Do the extractions
            #
                    
            for k in range(naps):

                if optimal_info is not None:
                    
                    #
                    # Do optimal extraction
                    #

                    # Find the indices of the PSF pixels
                    
                    z_psf = (psf_mask > float(k)) & (psf_mask <= float(k + 1))

                    # Enforce positivity/negativity 

                    if aperture_signs[k] == 1:
                
                        slit_psf = slit_prof.clip(min=0.0)

                    else:

                        slit_psf = slit_prof.clip(max=0.0)

                    # Normalize the profile
                        
                    aperture_psf = aperture_signs[k]*\
                                   np.abs(slit_psf/np.nansum(slit_psf[z_psf]))
                    
                    # Determine the pixels to actually use
                    
                    z_aperture = (aperture_mask > float(k)) & \
                                 (aperture_mask <= float(k + 1)) & \
                                 (fit_img['goodbad'] == 1) & \
                                 (aperture_psf != 0.0)
                    
                    if np.sum(z_aperture) > 0:

                        # Scale the data and variances
                        
                        vals = slit_img[z_aperture]/aperture_psf[z_aperture]

#                       if j > 480 and k == 0:
#
#                           axes2 = pl.subplot(2,1,2,sharex=axes1)
#                           axes2.plot(slit_arc[z_aperture],vals,'or')        
#
#                           #pl.draw()
#                           #pl.pause(0.5)
#                           #pl.clf()
                            

                        vars = slit_var[z_aperture]/aperture_psf[z_aperture]**2

                        # Compute the optimal estimate
                        
                        weights = 1/vars
                        wmean = np.sum(weights*vals)/np.sum(weights)
                        wvar = 1/np.sum(weights)

#                        if j > 480 and k == 0:
#
#                            print(j,wmean, wavecal[zslit, xmin + j][0]) 
#                         
#                            print('data', slit_img[z_aperture])
#                            print()
#                            print('var', slit_var[z_aperture])
#                            print()
#                            print('psf', aperture_psf[z_aperture])
#                            print()
#                            print('estimates', vals)
#                            print()
#                            print('estimates', vars)
#                            print()
#                            print()
#                            print()
#                            pl.show()

                        spectrum_flux[k, j] = wmean
                        spectrum_unc[k, j] = np.sqrt(wvar)

                else:

                    #
                    # Do the sum extraction
                    #
                        
                    # Find the indices for the aperture pixels

                    z_aperture = (aperture_mask > float(k)) & \
                                 (aperture_mask <= float(k + 1))

                    # Create partial pixel array

                    partial = aperture_mask[z_aperture] - float(k)

                    # Now do the sums

                    spectrum_flux[k, j] = np.sum(slit_img[z_aperture]*partial)*\
                                          aperture_signs[k]
                    
                    spectrum_var = np.sum(slit_var[z_aperture] * partial ** 2)

                    spectrum_unc[k, j] = np.sqrt(np.abs(spectrum_var))

                #
                # Deal with the flags
                #
                    
                # Check the bitmask for linearity

                z_linearity = slit_lmm[z_aperture] == 1

                if sum(z_linearity) > 0:
                    spectrum_mask[k, j] = 1

                # Check bad pixels
                
                if badpixel_info is not None:

                    if sum(z_badpixels) == 1:
                        spectrum_mask[k,j] += 2

        #
        # Store the results
        #
    
        # Trim the NaNs if need be

        nonan = trim_nan(spectrum_wave, flag=2)

        # Generate the key

        for k in range(naps):

            spectrum = np.stack(
                (spectrum_wave[nonan],
                 spectrum_flux[k, nonan],
                 spectrum_unc[k, nonan],
                 spectrum_mask[k, nonan]))
            
            spectrum_list.append(spectrum)

        if progressbar is True:
            loop_progress(i, 0, norders)

    return spectrum_list

def find_lines_1dxd(
    spectra:dict,
    orders:npt.ArrayLike,
    line_info:dict,
    pix_thresh:int,
    qafile_info:dict=None,
    verbose:bool=True,
):

    """
    To find the location of emission lines in cross-dispersed spectra.

    The "1dxd" label means the function can be used to identify lines 
    in spectra where the arrays columns are aligned with wavelength 
    (the 1d part) and can be crossed dispersed spectra (the xd part).


    Parameters
    ----------
    spectra : dict
        An (norder,) dictionary where each key has the form ORNNN_AP01
        where NNN is the order number.  The value of each entry is a
        (4, nwave) ndarray where:
        wavelength = (0,:)
        intensity = (1,:)
        uncertainty = (2,:)
        flags = (3,:)

    orders : ndarray
        An (norders,) array of int giving the order numbers.  By convention,
        orders[0] is the order closest to the bottom of the array.

    line_info : dict
        `"order"` : ndarray
            An (nlines, ) array of the order number of each line.

        `"wavelength"` : ndarray
            An (nlines, ) array of the wavelength of each line.

        `"id"` : ndarray of str
            An (nlines, ) array of the id of each line.

        `"delta_wavelength_left"` : ndarray 
            An (nlines, ) array of the delta lambda (in Angstroms) for the left
            edge of the fit window.

        `"delta_wavelength_right"` : ndarray 
            An (nlines, ) array of the delta lambda (in Angstroms) for the right
            edge of the fit window.
            
        `"fit_type"` : {'G', 'L', 'C'}
            Gaussian or Lorentzian or Centroid

        `"num_parms"` : int
            The number of parameters for the fit.  See fit_peak1d.

        `"range_min_xguess"` : ndarray
            An (nlines, ) array of the x value associated with 
            `"wavelength"` - `"delta_wavelength_left"`/1e4

        `"xguess"` : ndarray
            An (nlines, ) array of the x value associated with `'wavelength'`

        `"range_max_xguess"1 : ndarray
            An (nlines, ) array of the x value associated with 
            `"wavelength"` + `"delta_wavelength_left"`/1e4

    pix_thresh: int
        The threshold (in pixels) beyond which an identification is deemed 
        bad.  That is, the fit is deemed bad if (abs(fit[1]-guess) > pix_thresh.


    Returns
    -------
        dict

        Adds four additional keys to the `line_info` dictionary.

        `"x"` : ndarray of float
            An (nlines,) array of the x position of each line.

        `"fwhm"` : ndarray of float
            An (nlines,) array of the fwhm of each line.

        `"intensity"` : ndarray float
            An (nlines,) array of the maximum value of each line.

        `"goodbad"1 : ndarray of int 
            An (nlines,) goodbad array for the lines.

    """

    #
    # Check parameters
    #
    
    # fmt: pff

    check_parameter('find_lines_1dxd', 'spectra', 
                    spectra, 'list')

    check_parameter('find_lines_1dxd', 'orders', 
                    orders, 'ndarray')

    check_parameter('find_lines_1dxd', 'line_info', 
                    line_info, 'dict')

    check_parameter('find_lines_1dxd', 'pix_thresh', 
                    pix_thresh, ['float','int'])

    check_parameter('find_lines_1dxd', 'qafile_info', 
                    qafile_info, ['NoneType','dict'])

    check_parameter('find_lines_1dxd', 'verbose', 
                    verbose, 'bool')


    # fmt: on

    # Get basic information
    
    nlines = len(line_info['wavelength'])

    # Setup the output arrays

    line_xpos = np.full(nlines, np.nan)
    line_fwhm = np.full(nlines, np.nan)
    line_inten = np.full(nlines, np.nan)
    line_goodbad = np.zeros(nlines, dtype=np.uint8)

    # Setup the qaplot if asked

    if qafile_info is not None:

        qa_fullpath = os.path.join(
            qafile_info['path'],
            qafile_info['filename_root']+'.pdf')
        
        pl.ioff()
        pdf = PdfPages(qa_fullpath)

    else:

        qa_fullpath = None

    #                            
    # Loop over each line
    #
    
    for i in range(nlines):

        # Find the order associated with the line
        
        z = np.where(orders == line_info['order'][i])
        if np.size(z) == 0:
            continue

        # get spectra for this order and clip
    
        z = np.sum(z)
        x = trim_nan(spectra[z][0,:],2,trim=True)
        y = trim_nan(spectra[z][1,:],2,trim=True)        
        
        # Cut the line out

        zline = (x >=line_info['range_min_xguess'][i]) & \
                (x <=line_info['range_max_xguess'][i])
        if np.sum(zline) < line_info['num_parms'][i]:
            line_goodbad[i] = 0
            continue

        # Get fit type

        if line_info['fit_type'][i] == 'L':
            fit_type = 'lorentzian'

        elif line_info['fit_type'][i] == 'G':
            fit_type = 'gaussian'

        elif line_info['fit_type'][i] == 'C':
            fit_type = 'centroid'

        else:
            print('Unknown `fittype`.')

        if fit_type != 'centroid':

            offset = np.min(y[zline]) if line_info['num_parms'][i] == 3 else 0

            try:

                fit = fit_peak1d(x[zline],y[zline],
                                 nparms=line_info['num_parms'][i].item(),
                                 type=fit_type,positive=True)

            except RuntimeError:

                fit = {
                    'parms':[np.nan, np.nan, np.nan],
                    'fit':np.full(len(x[zline]), np.nan)
                }

            # Store the results
    
            line_xpos[i] = fit['parms'][1]
            line_fwhm[i] = fit['parms'][2]*2.354
            line_inten[i] = fit['parms'][0]
                    
        else:

            med = np.median((y[zline][0],y[zline][-1]))

            m1 = np.sum(x[zline]*(y[zline]-med)) / np.sum(y[zline]-med)
            
            m2 = np.sum((x[zline]-m1)**2*(y[zline]-med)) / np.sum(y[zline]-med)

            f = scipy.interpolate.interp1d(x[zline],y[zline])
            inten = f(m1)

            line_xpos[i] = m1            
            line_fwhm[i] = np.sqrt(m2)*2.354
            line_inten[i] = inten

        # Now let's check to see whether it is a good find or not.


        if (line_xpos[i] <= line_info['xguess'][i]+pix_thresh) and \
           (line_xpos[i] >= line_info['xguess'][i]-pix_thresh) and \
           (line_fwhm[i] > 0) and (line_inten[i] > 0):
           line_goodbad[i] = 1

        if qafile_info is not None:

            fig = qaplot.plot_find_lines_1dxd(
                qafile_info,
                x,
                y,
                x[zline],
                y[zline],
                fit_type,
                fit['fit'],
                line_info['order'][i],
                line_info['wavelength'][i],
                line_info['xguess'][i],
                line_goodbad[i],                
                line_xpos[i])

            pdf.savefig(fig)
            pl.close(fig)

            if verbose is True:
                loop_progress(i, 0, nlines)

    if qafile_info is not None:
        pdf.close()
                          
    # Add the results to the line_info dictionary

    line_info['x'] = line_xpos
    line_info['fwhm_pix'] = line_fwhm
    line_info['intensity'] = line_inten
    line_info['goodbad'] = line_goodbad

    return line_info, {"qafile_finelines_fullpath":qa_fullpath}




def find_peaks(
        profiles:list,
        method_info:dict,
        fwhm:int | float=0.8,
        ybuffer:int=1):
    
    """
    To determine the locations of peaks in spatial profiles


    Parameters
    ----------
    profiles : list
        An (norders, ) list where each element is a dictionary.  
        Each dictionary has three keys:

        'angles' : ndarray
            An (nangles, ) array of sky angles.

        'profile' : ndarray
            An (nangles, ) array of the profile.

        'uncertainty' : ndarray
            An (nangles, ) array of the profile uncertainties.

    method_info : dict

        'method' : {'stdA-B', 'auto', 'guess', 'fixed'}

        'value' : int, float, list, ndarray, NoneType

            If 'method' is 'stdA-B' then `value` gives the S/N threshold 
            under which an order is considered to have no signal.  

            If `method` is 'auto' then `value` is the number of peaks to find.

            If `method` is 'guess' then `value` are guess positions, either
            an int or float for a single peak, or a list/ndarray of int or
            float for multiple peaks.

            If `method` is 'fixed' then `value` are positions, either
            an int or float for a single peak, or a list/ndarray of int or
            float for multiple peaks.
    
    fwhm : float, default 0.8 (arcseconds)
        The approximate FWHM of the peak to be identified.
        Only used if `method` is 'auto' or 'guess' to estimate the standard
        deviation of the gaussian function fit to the profile.

    ybuffer : int, default 1
        The number of pixels on the edge of the orders to ignore.  Useful
        as sometimes there is a downturn that can mess with the finding
        routine.
    

    Returns
    -------
    ndarray, ndarray, ndarray, ndarray
    
    apertures : An (norders, naps) ndarray of aperture positions.  
                By pySpextool convention, apertures[0,:] are the apertures 
                for the order closest to the bottom of the image.

    widths : An (norders, naps) ndarray of aperture widths.  
                By pySpextool convention, apertures[0,:] are the apertures 
                for the order closest to the bottom of the image.

    apsigns : An (norders, naps) ndarray of aperture signs 
              (1 = positive, -1=negative).  By pySpextool convention, 
              apsigns[0,:] are the aperture signs the order closest to the 
              bottom of the image.

    doorders : An (norders,) ndarray.  1=searched order, 0=ignored order.

    
    Notes
    -----
    'psA-B' assumes that there observation is of a single point source that 
    has been pair subtracted resulting in a positive and negative aperture.
    Furthermore, it assumes each aperture resides in only one half of the slit.
    
    """

    #
    # Check parameters
    #

    check_parameter('find_peaks', 'profiles', 
                    profiles, 'list')

    check_parameter('find_peaks', 'method_info', 
                    method_info, 'dict')

    check_parameter('find_peaks', 'fwhm', 
                    fwhm, ['int', 'float'])

    check_parameter('find_peaks', 'ybuffer', 
                    ybuffer, 'int')            
    
    # Get the number of orders

    norders = len(profiles)
    doorders = np.ones(norders)

    #
    # Run things by the type of method requested
    #

    if method_info['method'] == 'stdA-B':

        # Create output arrays

        npeaks = 2 # note that this is currently hardwired!

        peak_positions = np.full((norders, npeaks), np.nan)
        peak_widths = np.full((norders, npeaks), np.nan)
        peak_signs = np.full((norders, npeaks), np.nan)

        # Loop over the orders

        for i in range(norders):

            angles = profiles[i]['angles']
            profile = profiles[i]['profile']
            unc = profiles[i]['uncertainty']

            # Trim NaNs

            good = trim_nan(profile)
            angles = angles[good]
            profile = profile[good]
            unc = unc[good]

            # Remove `ybuffer` pixels

            angles = angles[ybuffer+1:-(ybuffer+1)]
            profile = profile[ybuffer+1:-(ybuffer+1)]            
            unc = unc[ybuffer+1:-(ybuffer+1)]            

            # is there enough S/N?
            
            meanangle = np.mean([np.max(angles),np.min(angles)])
            mask = angles <= meanangle

            maxsnr_bottom = np.max(np.abs(profile/unc)[mask])
            maxsnr_top = np.max(np.abs(profile/unc)[~mask])
                              
            if (maxsnr_bottom < method_info['value'] or
                maxsnr_top < method_info['value']):
  
                # No it does not.

                doorders[i] = 0
                continue

            # Ok, do the fit and store the results

            result = fit_psab_profile(
                angles,
                profile,
                unc,
                fwhm)

            if result['goodfit'] is True:
            
                for j in range(npeaks):

                    peak_positions[i, j] = result['parms'][3*j+1]
#                peak_positions[i, 1] = result['parms'][4]
                
                    peak_widths[i, j] = result['parms'][3*j+2]
#                peak_widths[i, 1] = result['parms'][5]
                
                    peak_signs[i, j] = result['ap{:.0f}_sign'.format(j+1)]
#                peak_signs[i, 1] = result['ap2_sign']


    if method_info['method'] == 'auto':

        npeaks = method_info['value']

        # Create arrays

        peak_positions = np.full((norders, npeaks), np.nan)
        peak_widths = np.full((norders, npeaks), np.nan)
        peak_signs = np.full((norders, npeaks), np.nan)
        
        # loop over the orders

        for i in range(norders):

            angles = profiles[i]['angles']
            profile = profiles[i]['profile']
            unc = profiles[i]['uncertainty']

            # Trim NaNs

            good = trim_nan(profile)
            angles = angles[good]
            profile = profile[good]
            unc = unc[good]

            # Remove `ybuffer` pixels

            angles = angles[ybuffer+1:-(ybuffer+1)]
            profile = profile[ybuffer+1:-(ybuffer+1)]            
            unc = unc[ybuffer+1:-(ybuffer+1)]            

            # Subtract the background

            profile -= np.median(profile)

            # Take the absolute values of the profile

            abs_profile = np.abs(profile)

            for j in range(npeaks):
                
                # Find the index number of the largest peak in the
                # absolute value of the profile

                idx = int(np.argmax(abs_profile))

                # Do the fit.  
                
                p0 = [abs_profile[idx],angles[idx], fwhm / 2.354, 0]
                               
                fit = fit_peak1d(angles, abs_profile, p0=p0)

                peak_positions[i, j] = fit['parms'][1]
                peak_widths[i, j] = fit['parms'][2]

                # Get the aperture sign relative to the original profile.
                # Find the index of the fitted position first.

                idx = int(find_index(angles, fit['parms'][1]))

                peak_signs[i, j] = 1 if profile[idx] > 0 else -1

                # Subtract the fit off of the absolute profile and repeat.

                abs_profile -= fit['fit']                

    if method_info['method'] == 'guess':

        # Get apertures

        peaks_guess = np.array(method_info['value'])
        npeaks = np.size(peaks_guess) // norders

        # Create arrays

        peak_positions = np.full((norders, npeaks), np.nan)
        peak_widths = np.full((norders, npeaks), np.nan)
        peak_signs = np.full((norders, npeaks), np.nan)

        # loop over the orders

        for i in range(norders):

            angles = profiles[i]['angles']
            profile = profiles[i]['profile']
            unc = unc[i]['uncertainty']

            # Trim NaNs

            good = trim_nan(profile)
            angles = angles[good]
            profile = profile[good]
            unc = unc[good]

            # Subtract the median background off the profile

            profile -= np.median(profile)

            # Take the absolute value

            abs_profile = np.abs(profile)

            # Now loop over each aperture and do the fit

            for j in range(npeaks):

                # Get the index number for the guess position

                idx = int(find_index(angles, float(peaks_guess[i, j])))

                # Do the fit to the absolute value of the profile

                p0 = [abs_profile[idx], peaks_guess[i, j], fwhm / 2.354, 0]

                fit = fit_peak1d(angles, abs_profile, p0=p0)

                peak_positions[i, j] = fit['parms'][1]
                peak_widths[i, j] = fit['parms'][2]

                # Get the aperture sign relative to the original profile.
                # Find the index of the fitted position first.

                idx = int(find_index(angles, fit['parms'][1]))
                
                peak_signs[i, j] = 1 if profile[idx] > 0 else -1
                
    if method_info['method'] == 'fixed':

        # Get apertures

        peak_guesses = np.array(method_info['value'])
        npeaks = np.size(peak_guesses) // norders

        # Create arrays

        peak_positions = np.full((norders, npeaks), np.nan)
        peak_widths = np.full((norders, npeaks), np.nan)
        peak_signs = np.full((norders, npeaks), np.nan)

        # loop over the orders

        for i in range(norders):

            angles = profiles[i]['angles']
            profile = profiles[i]['profile']
            unc = profiles[i]['uncertainty']

            # Trim NaNs

            good = trim_nan(profile)
            angles = angles[good]
            profile = profile[good]
            unc = unc[good]

            # Subtract the median background level from the profile

            profile -= np.median(profile)

            for j in range(npeaks):

                # Store results

                peak_positions[i, j] = peak_guesses[i, j]

                # Get the aperture sign

                idx = find_index(angles, float(peak_guesses[i, j]))
                peak_signs[i, j] = 1 if profile[int(idx)] > 0 else -1

    #
    # A kludge to deal with cases when a some peaks aren't found
    #

    if norders>1:
        npeaks = int(len(peak_positions[0,:]))
        # print(peak_positions)
        # print(peak_signs)
        for i in range(norders):
            for j in range(npeaks):
#                print(peak_positions[i,j],np.isnan(peak_positions[i,j]),peak_positions[i,j]==np.nan)              
                if np.isnan(peak_positions[i,j]) and np.isnan(np.nanmedian(peak_positions[:,j]))==False: 
                    peak_positions[i,j] = np.nanmedian(peak_positions[:,j])
                    peak_signs[i,j] = np.nanmedian(peak_signs[:,j])
                    peak_widths[i,j] = np.nanmedian(peak_widths[:,j])
                    if doorders[i]==0: doorders[i]=1
                    if j==0: logger.info(' swapping in peak information for order {}'.format(i,j))

    
    #
    # Now sort the aperture positions and return the results
    #
    
    for i in range(norders):

        if np.isnan(peak_positions[i,0]) is True:

            continue

        idx = np.argsort(peak_positions[i, :])
        peak_positions[i, :] = peak_positions[i, idx]
        peak_signs[i, :] = peak_signs[i, idx]
        peak_widths[i, :] = peak_widths[i, idx]

    output = {
        'peak_positions':peak_positions,
        'peak_widths':peak_widths,
        'peak_signs':peak_signs,
        'doorders':doorders
    }
        

    return output



def fit_psab_profile(
        x:npt.ArrayLike, 
        y:npt.ArrayLike,
        u:npt.ArrayLike,
        seeing:float,
        background:str='linear',
        ignore_optimizewarning:bool=False,
        robust:dict=None):

    """
    To (robustly) fit 2 peaks in 1D data.

    The function fits either 2 Gaussian/Lorentzian to a 1D spatial
    profile with a positive and negative peak.  
    
    Parameters
    ----------
    x : ndarray of float
        (nx,) array of independent variables.

    y : ndarray of float
        (nx,) array of dependent variables.

    u : ndarray of float
        (nx,) array of uncertainties on the dependent variables.

    aperture_signs : {'+,-'),'-,+'}
        The aperture signs denoting which aperture is positive and which 
        is negative.

    background : {'linear', 'constant'}
        A str giving the type of background to model.

    ignore_optimizewarning : {False, True}, optional
        Set to True to suppress any OptimizeWarning messages.

    robust : dict of {str:int or float, str:int or float}, optional

        `"thresh"` : int or float
            The standard deviation threshold over which to identify pixels as
            an outlier.

        `"eps"` : int or float
            The epsilon value to decide when to stop trying to identify
            outliers.  If abs(stddev_i-1 - stddev_i) / stddev_i < `"eps"` then
            the search is ended.

        If given, an attempt will be made to robustly determine the fit.  

    Returns
    -------
    dict
        'fit' : ndarray of float
            An (nx,) array of fitted values to `y`.  

        'parms' : numpy.ndarray of float
            An (ncoeffs,) array of fitted parameters.

        'goodfit' : bool
            Set to True if the fit is good.
            Set to False if the fit is bad.

        'goodbad' : ndarray of int
            An (nx,) array where 0=bad, 1=good, 2=NaN.

    Notes
    -----

    Let u = (x - p[1])/p[2].  The two possible models are then:

                  Gaussian                Lorentzian

    Model     p[0]*exp(-0.5*u^2)        p[0]/(u^2 + 1) 

    P[0]       Peak Value Ap 1           Peak Value Ap 1
    p[1]       Peak Centroid Ap1         Peak Centroid Ap 1
    p[2]       Gaussian Sigma Ap 1       HWHM Ap 1      
    P[3]       Peak Value Ap 2           Peak Value Ap 2
    p[4]       Peak Centroid Ap2         Peak Centroid Ap 2
    p[5]       Gaussian Sigma Ap 2       HWHM Ap 2      
    p[6]         + p[6]                    + p[6]      
    p[7]*        + p[7]*x                  + p[7]*x    
                                         
    Notes: 
          % Half-width at half maximum
          * Optional 
    
    """

    #
    # Check parameters
    #

    check_parameter('fit_peak1d','x', 
                    x, 'ndarray')

    check_parameter('fit_peak1d','y', y, 
                    'ndarray', ndarray_size=np.size(x))

    check_parameter('fit_peak1d','u', u, 
                    'ndarray', ndarray_size=np.size(x))

    check_parameter('fit_peak1d','background', 
                    background, 'str',possible_values=['constant','linear'])

    check_parameter('fit_peak1d','ignore_optimizewarning', 
                    ignore_optimizewarning, 'bool')

    check_parameter('fit_peak1d','robust', 
                    robust, ['dict','NoneType'])

    #
    # Get setup
    #
    
    # Create a goodbad array and clip inputs

    goodbad = _goodbad_init(y)
    z_initgood = goodbad == 1
    xx = x[z_initgood]
    yy = y[z_initgood]
    uu = u[z_initgood]

    xxmin = np.min(xx)
    xxmax = np.max(xx)

    yymin = np.min(yy)
    yymax = np.max(yy)

    xxmean = np.mean([np.max(xx),np.min(xx)])

    # set up default output

    fit = {'parms':None, 
           'fit':None, 
           'goodfit':None,
           'goodbad':None,
           'ap1_sign':None,
           'ap2_sign':None}

    # Get half mask

    mask = xx <= xxmean

    # Determine mean intensity in each half of slit
            
    mean_bottom = np.average(yy[mask],weights=1/uu[mask]**2)
    mean_top = np.average(yy[~mask],weights=1/uu[~mask]**2)

    # Check sign

    if mean_bottom*mean_top > 0:

        # Both apertures have the same sign.  Probably bad.  

        fit['goodfit']=False

        return fit

    # Get aperture sign

    aperture_signs = '+,-' if mean_top < 0 else '-,+'

    if aperture_signs == '+,-':

        p0 = [np.max(yy[mask]),np.mean(xx[mask]),seeing,
              np.min(yy[~mask]),np.mean(xx[~mask]),seeing,
              np.median(yy)]
        
        lower_bounds = [0, xxmin, 0 ,   # amp, position, sigma
                        -np.inf,xxmean,0, # amp, position, sigma
                        yymin]

        upper_bounds = [np.inf, xxmean, 5, # amp, position, sigma
                        0, xxmax, 5, # amp, position, sigma
                        yymax]

        fit['ap1_sign'] = 1
        fit['ap2_sign'] = -1


    elif aperture_signs == '-,+':

        p0 = [np.min(yy[mask]),np.mean(xx[mask]),seeing,
              np.max(yy[~mask]),np.mean(xx[~mask]),seeing,
              np.median(yy)]
        
        lower_bounds = [-np.inf, xxmin, 0 ,   # amp, position, sigma
                        0,xxmean,0, # amp, position, sigma
                        yymin]

        upper_bounds = [0, xxmean, 5, # amp, position, sigma
                        np.inf, xxmax, 5, # amp, position, sigma
                        yymax]

        fit['ap1_sign'] = -1
        fit['ap2_sign'] = 1

    # Update if a linear background instead of a constant

    if background == 'linear':

        p0.append(0)
        lower_bounds.append(-np.inf)
        upper_bounds.append(+np.inf)
    
    bounds = (lower_bounds,upper_bounds)
    
    #
    # Fit the data
    #
    
    warning =  scipy.optimize.OptimizeWarning
    try:

        if ignore_optimizewarning is True:

            with warnings.catch_warnings():
                warnings.simplefilter("ignore",warning)

                popt, pcov = scipy.optimize.curve_fit(
                    _2gauss1d, 
                    xx, 
                    yy, 
                    p0=p0,
                    sigma=uu,
                    bounds=bounds)

        else:

            popt, pcov = scipy.optimize.curve_fit(
                _2gauss1d, 
                xx, 
                yy, 
                p0=p0,
                sigma=uu,
                bounds=bounds)            
                
        fit['parms']= popt
        fit['fit'] = _2gauss1d(x, *popt)
        fit['goodfit'] = True
        fit['goodbad'] = goodbad
            
    except (RuntimeError, scipy.optimize.OptimizeWarning):

        fit['fit'] = np.full_like(y, np.nan)
        
    return fit
    
    # 
    # Do a robust version if requested.
    #

    if robust is not None:

        # Search for bad points

        residual = yy - _2gauss1d(xx, *popt)

        mean = np.mean(residual)
        stddev = np.std(residual)

        z_good = np.abs((residual - mean) / stddev) <= robust['thresh']
        n_bad = np.sum(~z_good)

        if n_bad != 0:

            # Found a bad data point, so start looping

            itter = 0

            for i in range(11):

                itter += 1
                
                old_stddev = stddev
            
                try:

                    if ignore_optimizewarning is True:
                        
                        with warnings.catch_warnings():
                            warnings.simplefilter("ignore", warning)
                            
                            popt, pcov = scipy.optimize.curve_fit(
                                _2gauss1d, 
                                xx[z_good], 
                                yy[z_good], 
                                bounds=bounds,
                                sigma=uu[z_good],
                                p0=p0)
                            
                    else:
                        
                        popt, pcov = scipy.optimize.curve_fit(
                            _2gauss1d, 
                            xx[z_good], 
                            yy[z_good], 
                            bounds=bounds,
                            sigma=uu[z_good],
                            p0=p0)            
                        
                        fit['parms']=popt
                        fit['fit'] = _2gauss1d(x, *popt)
                        fit['goodfit'] = True
                        
                        # Let's reconstuct the goodbad array
                        
                        tmp = np.zeros(len(xx))
                        tmp[z_good] = 1
                        goodbad[z_initgood] = tmp
                        
                        fit['goodbad'] = goodbad
                        
                except (RuntimeError, scipy.optimize.OptimizeWarning):
                    
                    fit['goodfit']=False
                    
                    return fit
                                
                residual = yy[z_good] - _2gauss1d(xx[z_good], *popt)
                
                mean = np.mean(residual)
                stddev = np.std(residual)

                # Check to see if the new stddev isn't much of a change
                # from the old one
                
                if (old_stddev - stddev) / old_stddev < robust['eps']:
                    break
                
                # Create full residual array and search for bad ones
                
                residual = yy - _2gauss1d(xx, *popt)
                z_good = np.abs((residual - mean) / stddev) <= robust['thresh']
                

    return fit

def get_line_guess_position(spectra:npt.ArrayLike,
                            orders:npt.ArrayLike | int,
                            xranges:npt.ArrayLike,
                            line_info:dict):

    """
    To determine the (guess) column position of calibration lines

    Parameters
    ----------
    spectra :

    orders:

    xranges:

    line_info:





    Returns
    -------
    list
         A list of integers giving the individual file numbers


    Notes
    -----


    Examples
    --------

    """
    # Get basic information

    norders = len(orders)
    nlines = len(line_info['wavelength'])
    
    # Get output arrays set up

    x_cen = np.full(nlines, np.nan)
    x_left = np.full(nlines, np.nan)
    x_rght = np.full(nlines, np.nan)

    # Loop over each order

    for i in range(norders):

        # Find the lines for each order, if none, continue

        z  = line_info['order'] == orders[i]
        if np.sum(z) == 0:
            continue

        # Get set up for the interolation.  Get the stored wavecal
        # wavelengths, and their associated x values.

        w_stored = trim_nan(spectra[i,0,:],2,trim=True)
        x_stored = np.arange(xranges[i,0],xranges[i,1]+1)

        # Now let's get the wavelengths we want the positions of

        cen_w_want = line_info['wavelength'][z].astype(float)        
        left_w_want = cen_w_want-line_info['delta_wavelength_left'][z]
        rght_w_want = cen_w_want+line_info['delta_wavelength_right'][z]

        # Trim the left and right side to ensure they don't go below the
        # wavelength range of the order

        left_w_want = np.where(left_w_want < np.min(w_stored),
                             np.min(w_stored), left_w_want)

        rght_w_want = np.where(rght_w_want > np.max(w_stored),
                             np.max(w_stored), rght_w_want)

#        for_print(left_w_want,cen_w_want,rght_w_want)

        # Do the interplation 

        f = scipy.interpolate.interp1d(w_stored,x_stored)

        left_x_want = f(left_w_want)
        cen_x_want = f(cen_w_want)
        rght_x_want = f(rght_w_want)                

        # Store the results

        x_cen[z] = cen_x_want
        x_left[z] = left_x_want
        x_rght[z] = rght_x_want

    # Add to line_info dictionary
 
    line_info['range_min_xguess'] = x_left
    line_info['xguess'] = x_cen
    line_info['range_max_xguess'] = x_rght

    return line_info



def get_spectral_pixelshift(
    xanchor:npt.ArrayLike,
    yanchor:npt.ArrayLike,
    xsource:npt.ArrayLike,
    ysource:npt.ArrayLike,
    smooth_source:bool=True,
    anchor_label:str='Anchor', 
    source_label:str='Source',
    qashow_info:bool=None,
    qafile_info:bool=None,
):


    """
    To determine the shift (in pixels) between two spectra.

    Parameters
    ----------
    xanchor : ndarray of int
        (nanchor,) array of pixel values.

    yanchor : ndarray
        (nanchor,) array of intensity values.

    xsource : ndarray of int
        (nsource,) array of pixel values.

    ysource : ndarray
        (nsource,) array of intensity values.

    smooth_source : {False, True}
        Set to True smooth the `yanchor` and `ysource` with a savitzky-golay
        filter before cross correlation to protect against bad pixels.
        Set to False to use the `yanchor` and `ysource` as given.

    output_fullpath : str, optional

    qa_show : {None, True, False}, optional
        Set to True/False to override config.setup['qa_show'].  If set to True,
        quality assurance plots will be interactively generated.

    Returns
    -------
    int
        The shift of `ysource` relative to `yanchor` in pixels.
        if `ysource` is shifted to the right of `yanchor` the returned
        value is positive.

    Notes
    -----
    Uses scipy.signal.correlate for the cross correlation.
    The savitzky-golay parameters are window_length=5 and polydeg=2.

    """

    #
    # Check parameters
    #

    # fmt: off

    check_parameter('get_spectral_pixelshift', 'xanchor', 
                    xanchor, 'ndarray')

    check_parameter('get_spectral_pixelshift', 'yanchor', 
                    yanchor, 'ndarray')

    check_parameter('get_spectral_pixelshift', 'xsource', 
                    xsource, 'ndarray')

    check_parameter('get_spectral_pixelshift', 'ysource', 
                    ysource, 'ndarray')

    check_parameter('get_spectral_pixelshift', 'smooth_source', 
                    smooth_source, 'bool')

    # fmt: on
           
    ndat = len(xanchor)

    #
    # Find the intersection of the two x arrays.  That is, find the values
    # that are in common between the two arrays.

    junk, zanchor, zsource = np.intersect1d(
        xanchor, xsource,
        return_indices=True)

    # clip the results

    xanchor = xanchor[zanchor]
    yanchor = yanchor[zanchor]

    xsource = xsource[zsource]
    ysource = ysource[zsource]

    #
    # Savitzky-Golay the results to protect against bad pixels
    #

    if smooth_source is not False:

        sgyanchor = robust_savgol(xanchor, yanchor, 5)['fit']
        sgysource = robust_savgol(xsource, ysource, 5)['fit']

    else:

        sgyanchor = yanchor
        sgysource = ysource

    #
    # Check for NaNs
    #

    z = np.isnan(sgyanchor)
    if np.sum(z) != 0:

        sgyanchor[z] = 0

    z = np.isnan(sgysource)
    if np.sum(z) != 0:

        sgysource[z] = 0
               
    #     
    # Run the cross correlation
    #
    
    xcor = scipy.signal.correlate(
        sgysource, 
        sgyanchor, 
        mode='same', 
        method='direct')
    
    xcor = xcor / np.nanmax(xcor)

    lag = scipy.signal.correlation_lags(
        ndat, 
        ndat, 
        mode='same')

    # Assume the peak occurs within 100 pixels of zero and clip the results.

    z = np.logical_and(lag > -100, lag < 100)
    xcor = xcor[z]
    lag = lag[z]
    
    #
    # Now lets find the fit window.  We don't want to fit the entire thing, just
    # around the peak of the cross correlation.  So work your way awake from
    # the peak until the derivative changes sign.
    #

    maxidx = np.argmax(xcor)    

    dif = -1
    npix = 0
    while dif < 0 and maxidx + npix + 1 < ndat - 1:
        dif = xcor[maxidx + npix + 1] - xcor[maxidx + npix]
        npix += 1
        
    halfwin = np.around(npix).astype('int')

    # Clip out the fit zone

    fitlag = lag[maxidx - halfwin:maxidx + halfwin]
    fitxcor = xcor[maxidx - halfwin:maxidx + halfwin]

    # Do the fit
    
    r = fit_peak1d(fitlag, fitxcor, nparms=4, positive=True)
    offset = r['parms'][1]
    
    #
    # Do the QA plotting
    #
    
    outputs = {
        "offset":offset,
        "qafile_pixelshift_fullpath":None,
        }

    if qashow_info is not None:

        qaplot.plot_spectral_pixelshift(
            qashow_info['plot_number'],
            qashow_info['figure_size']*qashow_info['scale'],
            qashow_info['font_size']*qashow_info['scale'],
            xanchor,
            yanchor,
            xsource,
            ysource,
            lag,
            xcor,
            fitlag,
            fitxcor,
            r['fit'],
            offset,
            anchor_label=anchor_label,
            source_label=source_label
        )
        
        pl.show(block=qashow_info['block'])
        if qashow_info['block'] is False: 
            
            pl.pause(1)

    if qafile_info is not None:

        qaplot.plot_spectral_pixelshift(
            None,
            qafile_info['figure_size'],
            qafile_info['font_size'],
            xanchor,
            yanchor,
            xsource,
            ysource,
            lag,
            xcor,
            fitlag,
            fitxcor,
            r['fit'],
            offset,
            anchor_label=anchor_label,
            source_label=source_label
        )

        fullpath = os.path.join(
            qafile_info['path'],
            qafile_info['filename_root']+
            "_pixelshift"+qafile_info['extension']
        )


        pl.savefig(fullpath)
        pl.close()

    return outputs



def locate_orders(
        img: npt.ArrayLike,
        guess_positions: npt.ArrayLike,
        search_ranges: npt.ArrayLike,
        step_size: int,
        slit_height_range: npt.ArrayLike,
        poly_degree: int,
        ybuffer: int,
        intensity_fraction: int or float,
        com_width: int,
        qa_plotnumber: int = None,
        qa_figuresize:npt.ArrayLike = np.array((7, 7)),
        qa_fontsize: int = 12,
        qa_show: bool = None,
        qa_showscale: int | float = 1,
        qa_showblock: bool = False,
        qa_fullpath: str = None,
        debug: bool = False):

    """
    Locates orders in a (cross-dispersed) spectral image


    Parameters
    ----------
    img : ndarray
        An (nrows, ncols) image with (cross-dispersed) spectral orders.  It is
        assumed that the dispersion direction is roughly aligned with the
        rows of `img` and the spatial axis is roughly aligned with the
        columns of `img.  That is, orders go left-right and not up-down.

    guess_positions : ndarray
        An (norders,2) int array giving the positions to start the search.
        guesspos[0,0] gives the column number for the order closest to the
        bottom of `img` and guesspos[0,1] gives the row number for said
        order.  Typically, the positions are near the center of the image
        and center of the slit.

    search_ranges : ndarray
        An (norders,2) int array giving the column numbers over which to
        search.  search_ranges[0,0] gives the starting column number for
        the order closest to the bottom of `img` and search_ranges[0,1]
        gives the end column number for said order.

    step_size : int
        The step size in the dispersion or column direction

    slit_height_range: ndarray
        (2, ) array giving the minimum and maxmimum possible slit heights in
        units of pixels.

    poly_degree : int
        Polynomial fit degree for the edges of the orders

    ybuffer : int
        Number of pixels to buffer from the top and bottom of `img`
        during the search

    intensity_fraction : float
        The fraction of the flux of the center of the slit used to
        identify the location of the edge of the order

    com_width : int
        The window in units of pixels used to compute the center-of-mass (COM).

    qa_figuresize : ndarray, default=(7,7)
        A (2,) ndarray giving the plot size.

    qa_fullpath : str, optional
        The fullpath to write the QA file to disk.

    debug : bool, default=False
        If True, the function will plot the results of the order

    Returns
    -------
    (edgecoeffs, xranges) : tuple
    edgecoeffs : ndarray
        (norders, 2, ncoeffs) array giving the polynomial coefficients
        delineating the top and bottom of each order.  edgecoeffs[0,0,:]
        gives the coefficients for the bottom of the order closest to the
        bottom of `img` and edgecoeffs[0,1,:] gives the coefficients for
        the top of said order.

    xranges : ndarray
        An (norders, 2) array giving the columns where the orders fall entirely.
        xranges[0, 0] is the left column of the order nearest the bottom of the
        array and xranges[0, 1] is the right column of the same order.

    Notes
    -----
        The IDL sobel function is used to enhance the edges of the orders.
        Within an order, and at a particular column, the positions above
        and below the guess position at which the flux falls to `frac` the
        value at the guess position is determined.  Centroids are computed
        at these positions on the Sobeled image to determine the location
        of the edge of the order.  As the program steps away from the guess
        position, the new guess position is estimated using the previously
        determined edges.  After the entire array has been checked, the
        results are fit with a robust least-squares polynomial of degree
        `deg`.

    """

    #
    # Check parameters
    #

    check_parameter("locate_orders", "img", 
                    img, "ndarray", 2)

    check_parameter("locate_orders", "guess_positions", 
                    guess_positions, "ndarray", 2)

    check_parameter("locate_orders", "search_ranges", 
                    search_ranges, "ndarray", 2)

    check_parameter("locate_orders", "step_size", 
                    step_size, "int")

    check_parameter("locate_orders", "slit_height_range", 
                    slit_height_range, "ndarray")

    check_parameter("locate_orders", "poly_degree", 
                    poly_degree, "int")

    check_parameter("locate_orders", "ybuffer", 
                    ybuffer, "int")

    check_parameter("locate_orders", "intensity_fraction", 
                    intensity_fraction, "float")

    check_parameter("locate_orders", "com_width", 
                    com_width, "int")

    check_parameter("locate_orders", "qa_figuresize", 
                    qa_figuresize, "ndarray")

    # Get set up to collect plotting info

    plguesspos = []
    plcols = []
    pledges = []
    pledgecoeffs = []
    plgoodbad = []

    # Get basic info and do basic things

    nrows, ncols = img.shape
    norders = len(guess_positions)

    rownum = np.arange(nrows)

    halfwin = int(com_width / 2.0)

    edgecoeffs = np.empty((norders, 2, poly_degree + 1))
    xranges = np.empty((norders, 2), dtype=int)

    # Sobel the image

    scl = np.max(img)
    simg1 = scipy.ndimage.sobel(img / scl, axis=0)
    simg2 = scipy.ndimage.sobel(img / scl, axis=1)
    simg = np.sqrt(simg1**2 + simg2**2)

    if debug is True:

        print('hi')
        pl.ion()
        # plotfig2 = pl.figure(2, figsize=(6, 6))  # sobel profile
        # plotfig3 = pl.figure(3, figsize=(6, 6))  # image profile

        minmax = get_image_range(simg, "zscale")
        if minmax[0] > minmax[1]:
            minmax = (np.min(simg), np.max(simg))

        # plotfig3 = pl.figure(4, figsize=(10, 10))  # sobel image

        cmap = pl.cm.gray
        pl.imshow(
            simg, 
            vmin=minmax[0], 
            vmax=minmax[1], 
            cmap=cmap, 
            origin="lower")

        pl.pause(1)
        return

    # Start looping over each order

    for i in range(0, norders):

        # Collect the guess positions for plotting

        plguesspos.append(list(guess_positions[i, :]))

        # Determine the start and stop column

        start = search_ranges[i, 0] + step_size - 1
        stop = search_ranges[i, 1] - step_size + 1

        # Generate an array of columns where you will find the slit

        fcols = np.arange(start, stop, step_size)  # "f"ind columns
        nfcols = len(fcols)

        # Create some empty arrays to fill

        edges = np.full((2, nfcols), np.nan)  # edges of slit
        cens = np.full(nfcols, np.nan)  # center point of slit

        # Fill the first few points in the cens array with the guess position

        delta = fcols - guess_positions[i, 0]
        gpidx = np.ndarray.item(
            np.where(np.absolute(delta) == np.absolute(delta).min())[0]
        )

        cens[(gpidx - poly_degree) : (gpidx + poly_degree)] = guess_positions[i, 1]
        cens_mask = ~np.isnan(cens)

        if debug is True:
            # plotfig3 = pl.figure(4)
            pl.plot(fcols, cens, "ro", markersize=0.5)

        #
        # Now move left from the guess position
        #

        for j in range(gpidx, 0, -1):

            imgcol = img[:, fcols[j]].ravel()  # the image column
            sobcol = simg[:, fcols[j]].ravel()  # the sobel image column

            # Fit the centers, so you can project away from the guess position

            r = polyfit_1d(
                fcols, cens, max(1, poly_degree - 2), justfit=True, silent=True
            )

            # Find the new guess position yguess

            yguess = np.polynomial.polynomial.polyval(fcols[j], r["coeffs"])

            if debug is True:

                # plotfig2 = pl.figure(3)
                pl.plot(fcols[j], yguess, "ro", markersize=0.5)

            # Clip it to avoid the edges

            yguess = int(np.clip(yguess, ybuffer, (nrows - ybuffer - 1)))
            iguess = imgcol[yguess]

            if debug is True:
                print(f"yguess: {yguess}")

            bot, top = _find_top_bot(
                fcols[j],
                rownum,
                imgcol,
                sobcol,
                yguess,
                iguess,
                intensity_fraction,
                halfwin,
                debug=debug,
            )

            if debug is True:
                print("Bot/Top", bot, top)

            # Confirm that both COMs were computed

            if np.isfinite(bot):

                # Now check to make sure calculated slit height falls within the
                # parameter slith_pix

                if debug is True:
                    print(f"fcols: {fcols}, fcols[j]: {fcols[j]}")
                    print("Slit height range", slit_height_range)
                    print("Top-Bot", top - bot)

                if slit_height_range[0] <= top - bot <= slit_height_range[1]:

                    # Store the results, update the cens array
                    edges[:, j] = np.array([bot, top])

                    z = np.where((fcols <= fcols[j]) & (cens_mask == 1))[0]
                    if z.size == 0:

                        cens[j] = (bot + top) / 2

                    else:

                        cens[z] = (bot + top) / 2

        #
        # Now move right from the guess position
        #

        for j in range(gpidx, nfcols, 1):

            imgcol = img[:, fcols[j]].ravel()  # the image column
            sobcol = simg[:, fcols[j]].ravel()  # the sobel image column

            # Fit the centers, so you can project away from the guess position

#            print(f"debug: {debug}")
            r = polyfit_1d(fcols, cens, max(1, poly_degree - 2), silent=not debug)

            # Find the new guess position yguess

            yguess = np.polynomial.polynomial.polyval(fcols[j], r["coeffs"])

            # Clip it to avoid the edges

            yguess = int(np.clip(yguess, ybuffer, (nrows - ybuffer - 1)))
            iguess = imgcol[yguess]

            bot, top = _find_top_bot(
                fcols[j],
                rownum,
                imgcol,
                sobcol,
                yguess,
                iguess,
                intensity_fraction,
                halfwin,
                debug=debug,
            )

            # Confirm that both COMs were computed

            if np.isfinite(bot + top):

                # Now check to make sure calculated slit height falls within the
                # parameter slith_pix

                if slit_height_range[0] <= top - bot <= slit_height_range[1]:
                    # Store the results, update the cens array

                    edges[:, j] = np.array([bot, top])
                    cens[j] = (bot + top) / 2

        # Now fit the results

        tmp = np.empty([2, poly_degree + 1])
        for j in range(0, 2):
            fit = polyfit_1d(
                fcols,
                edges[j, :],
                poly_degree,
                robust={"thresh": 4, "eps": 0.1},
                justfit=True,
                silent=not debug,
            )
            tmp[j, :] = fit["coeffs"]

            # Store the results for possible plotting

            plcols.append(fcols)
            pledges.append(edges[j, :])
            pledgecoeffs.append(fit["coeffs"])
            plgoodbad.append(fit["goodbad"])

        edgecoeffs[i, :, :] = tmp

        #
        # Confirm the orders fall on the arrays within search_ranges
        #

        xs = np.arange(search_ranges[i, 0], search_ranges[i, 1] + 1)
        top = poly_1d(xs, edgecoeffs[i, 1, :])
        z = top <= nrows - 1
        xranges[i, :] = [np.min(xs[z]), np.max(xs[z])]

    # Make the plotinfo dictionary

    plotinfo = {
        "guess_positions": plguesspos,
        "x": plcols,
        "y": pledges,
        "goodbad": plgoodbad,
        "edgecoeffs": pledgecoeffs,
    }

    if qa_show is True:

        plot_image(
            img,
            plot_number=qa_plotnumber,
            figure_size=(
                qa_figuresize[0] * qa_showscale,
                qa_figuresize[1] * qa_showscale,
            ),
            font_size=qa_fontsize * qa_showscale,
            showblock=qa_showblock,
            locateorders_plotinfo=plotinfo,
        )

    if qa_fullpath is not None:

        plot_image(
            img,
            figure_size=qa_figuresize,
            font_size=qa_fontsize,
            output_fullpath=qa_fullpath,
            locateorders_plotinfo=plotinfo,
        )

    return edgecoeffs, xranges




def make_1d_profile(
        rectified_order:dict,
        robust_sigma_threshold:int | float=None,
        ):

    """
    To create a mean spatial profile for a rectified order

    Parameters
    ----------
    robust_sigma_threshold : float or int, default=8
        The sigma threshold of a robust statistic.   Values are identified as
        outliers if

        |x_i - x_med|/MAD > robust_sigma,

        where x_i is the ith data point, x_med is the median of the data, and 
        MAD is the median absolute deviattion given by,

        1.482*medianm(|x_i-x_med|).
    
    rectified_order : dict

        'image': ndarray
            A (nangles, nwavelength) rectified order image.

        'wavelengths': ndarray
            A (nwavelength, ) array of wavelengths.

        '`angles`': ndarray
            A (nangles,) array of angles on the sky.

    Returns
    -------
    ndarray, ndarray

        angles : ndarray
            The rectified_order['angles'] array

        mean_profile : ndarray
            An (nangles,) array giving the mean profile.

    """

    #
    # Check parameters
    #

    check_parameter('make_1d_profile', 'rectified_order', 
                    rectified_order, 'dict')
    
    #
    # Build the profile
    #
    
    # Unpack the data
    
    img = rectified_order['image']
    var = rectified_order['variance']
    bdpxmask = rectified_order['badpixel_mask']
    angles = rectified_order['angles']
    wavelengths = rectified_order['wavelengths']
    
    nrows = len(angles)    

    # Subtract the background

    medbg = np.median(img, axis=0)

    bgimg = np.tile(medbg, (nrows, 1))

    np.subtract(img, bgimg, out=img)
    
    # Build the atmospheric transmission weight mask if requested

#    if atmospheric_transmission is not None:
#
#        # Do the interpolation of the atmosphere
#
#        f = scipy.interpolate.interp1d(
#            atmospheric_transmission['wavelength'],
#            atmospheric_transmission['transmission'],
#            fill_value=1)
#        rt = f(wavelengths)
#
#        # Clip the low points, (np.where works oddly in this mode!)
#        
#        rt = np.where(rt > 0.1, rt, 0.1)
#
#        # Creat a weight array
#
#        weights = np.tile((1 / rt) ** 2, (nrows, 1))
#        weights = np.rot90(weights,3)
#        
#    else:
#        
#        weights = None
#        
#    # Collapse the profile using a mean, weighted by `weights`.
    
    mean, unc, mask = mean_data_stack(
        np.fliplr(np.rot90(img, 3)),
        weights=np.fliplr(np.rot90(1/var*bdpxmask, 3)),
        goodbad=np.fliplr(np.rot90(bdpxmask, 3)),
        robust_sigma_threshold=robust_sigma_threshold)
    
    # Normalize by the total absolute flux and return the results

    scale = np.sum(np.abs(mean))    
    mean /= scale
    unc /=scale

    return angles, mean, unc

def make_2d_profile(
        rectified_order,
        trace_coefficients,
        aperture_radii,
        atmospheric_transmission=None,
        use_mean_profile=False,
        robust_sigma_threshold=5):


    """
    To create a 2D spatial profile of a rectified order

    Parameters
    ----------
    rectified_order : dict

        '`image`': ndarray
            The 2D rectified order image.

        '`wavelength`': ndarray
            The wavelength array

        '`angle`': ndarray
            The spatial angle array

    trace_coefficients : ndarray
        A (naps,) ndarray of trace coefficients.  Each item in the list is a 
        (ncoeffs,) ndarray which when evaluated using 
        rectified_order['wavelength'] gives the aperture position in units of 
        rectified_order['angle'].

    aperture_radii : ndarray
        A (naps,) array of aperture radii values in units of 
        rectified_order['angle'].

    atmospheric_transmission : dict or None

        '`wavelength`': ndarray
            An (nwavelength,) array of wavelengths.

        '`transmission`': ndarray
            An (nwavelengths,) array giving the tranmission of the atmosphere.

    use_mean_profile : {False, True} 
        Set to True to use the mean profile for all wavelengths.  Useful when
        the S/N of the data is low.

    robust_sigma_threshold : int or float, default=5
        The threshold for identifying outliers when the mean profile is 
        created.  
    
    Returns
    -------

    Returns
    -------
    ndarray, ndarray

        angles : ndarray
            The rectified_order['angles'] array

        model_profile : ndarray
            An (nangles,nwavelengths) array giving the model profile.

    """
    
    #
    # Check parameters
    #
    
    check_parameter('make_2d_profile', 'rectified_order', 
                    rectified_order, 'dict')

    check_parameter('make_2d_profile', 'trace_coefficients', 
                    trace_coefficients, 'ndarray')

    check_parameter('make_2d_profile', 'aperture_radii', 
                    aperture_radii, 'ndarray')        

    check_parameter('make_2d_profile', 'atmospheric_transmission',
                    atmospheric_transmission, ['NoneType', 'dict'])

    check_parameter('make_2d_profile', 'use_mean_profile', 
                    use_mean_profile, 'bool')    

    check_parameter('make_2d_profile', 'robust_sigma_threshold', 
                    robust_sigma_threshold, ['int', 'float'])


    #
    # Unpack the data and get useful information
    #
    
    img = rectified_order['image']
    angles = rectified_order['angles']
    wavelengths = rectified_order['wavelengths']

    nangles, nwavelengths = np.shape(img)

    napertures = len(aperture_radii)
    
    #
    # Setup coefficient array
    #

    coeffs = np.zeros((nangles,3))

    #
    # Create the mean profile and map
    #

    a_profile, mean_profile, unc_profile = make_1d_profile(
        rectified_order,
#        atmospheric_transmission=atmospheric_transmission,
#        robust_sigma_threshold=robust_sigma_threshold
    )

    mean_model = np.column_stack((mean_profile,)*nwavelengths)

    if use_mean_profile is True:

        return angles, mean_model

    else:

        # Set any zero values to NaN

        z = np.where(mean_model == 0)
        mean_model[z] = np.nan

        # Divide the mean map into the data

        ratio = np.divide(img,mean_model)

        # Determine the pixels to use to determine the scale factors based
        # on the trace and aperture radius.

        trace_arc = np.empty((nwavelengths, napertures))
        for i in range(napertures):

            trace_arc[:,i] = poly_1d(wavelengths,trace_coefficients[i])

        trace_arc = np.median(trace_arc,axis=0)

        aperture_mask = make_aperture_mask(angles, trace_arc, aperture_radii)

        z = aperture_mask == 0

        aperture_mask[z] = np.nan
        aperture_mask[~np.isnan(aperture_mask)] = 1

        aperture_mask_map = np.column_stack((aperture_mask,)*nwavelengths)

        normalization = np.nanmedian(np.multiply(ratio,aperture_mask_map),
                                     axis=0)
        z = normalization == 0.0
        normalization[z] = np.nan

    
        normalization_map = np.divide(
            img,
            np.row_stack((normalization,)*nangles))

        # Build the atmospheric transmission weight mask if requested
    
        if atmospheric_transmission is not None:

            # Do the interpolation of the atmosphere

            f = scipy.interpolate.interp1d(
                atmospheric_transmission['wavelength'],
                atmospheric_transmission['transmission'],
                fill_value=1)
            rt = f(wavelengths)

            # Clip the low points, (np.where works oddly in this mode!)
            
            rt = np.where(rt > 0.1, rt, 0.1)
            
            # Create weight array

            yunc = 1/rt
                
        else:
            
            yunc = None

        for i in range(nangles):

            result = polyfit_1d(wavelengths,normalization_map[i,:],2,
                                robust={'thresh':3.5,'eps':0.01},
                                yunc=yunc)

            coeffs[i,:] = result['coeffs']
            
        #
        # Now create the spatial map using the coeffs array
        #

        model = np.empty((nangles,nwavelengths))
        for i in range(nangles):

            model[i,:] = poly_1d(wavelengths,coeffs[i,:])

        #
        # Return the results
        #

        return angles, model

def make_aperture_mask(
        angles:npt.ArrayLike,
        aperture_positions:npt.ArrayLike,
        aperture_radii:npt.ArrayLike,
        bg_annulus:list=None,
        bg_regions:str=None):

    """
    To create an aperture mask for use in extraction.

    Parameters
    ----------
    angles : ndarray
        An array of angular positions along the slit (typically in arcseconds).

    aperture_positions : ndarray 
        An (norders, naps) array of aperture positions (same units as
        `angles`).
    
    aperture_radii : ndarray 
        An(norders, naps) array of aperture radii (same units as `slit_arc`).

    bg_annulus : list, default None
        If given, background regions will be defined as a 1D annulus.  That
        is, `bg_annulus`[0] is the start radius and `bg_annulus`[1] is the
        width of the 1D annulus.

    bg_regions : str, default None
        If given, background regions will be defined based on values passed
        by the user.  For example, `bg_regions`='1-2,14-15' will have a
        background region from 1-2 (units of `angles`) and 14-15 (units of
        `angles`).
    
    Returns
    -------
    ndarray
         An array of the aperture mask.  The pixel values denote their status:

         val = 0 - nothing
         val = -1 - a background pixel
         0 < val <= 1 - a pixel belonging to aperture 1
         1 < val <= 2 - a pixel belonging to aperture 2
         etc.

    Notes
    -----
    The function generates an array where each pixel value denotes its status.
    To construct the mask, the background regions are identified without
    regard to potential overlap.  If `psbginfo` is passed, then overlap is
    dealt with by clearing out from `aperture_positions`-`bgstart` to
    `aperture_positions`+`bgstart`.  Finally, the apertures are labeled by
    their aperture number, e.g. 1, 2, etc. Pixels at the edge of an aperture
    are adjust to reflect their fractional pixel value, e.g. 1 -> 0.5 or
    2 -> 1.6.


    """

    #
    # Check parameters
    #

    check_parameter('make_aperture_mask', 'angles',  
                    angles, 'ndarray')

    check_parameter('make_aperture_mask', 'aperture_positions',
                    aperture_positions, 'ndarray')    

    check_parameter('make_aperture_mask', 'aperture_radii',  
                    aperture_radii, 'ndarray')    

    check_parameter('make_aperture_mask', 'bg_annulus', 
                    bg_annulus, ['list','NoneType'])
    
    check_parameter('make_aperture_mask', 'bg_regions', 
                    bg_regions, ['str','NoneType'])

    #
    # Let's get started
    #
    
    # Now do basic things

    npix = len(angles)
    naps = len(aperture_positions)

    # Now check to see if the apertures overlap

    mask = np.zeros([npix])

    for i in range(naps):

        ap = [aperture_positions[i] - aperture_radii[i],
              aperture_positions[i] + aperture_radii[i]]

        idx = find_index(angles, ap)
        mask[int(idx[0]):int(idx[1])+1] += 1
        
    test = mask > 1
    if sum(test) >= 1:

        exception = 'The apertures overlap.'
        raise pySpextoolError(exception)

    # Create the mask

    mask = np.zeros([npix])

    #
    # Let's deal with the background regions
    #

    if bg_regions is not None:

        regions = bg_regions.split(',')

        for bgrange in regions:

            left, right = bgrange.split('-')

            idx = find_index(angles, [float(left), float(right)])
            mask[int(idx[0]):int(idx[1])+1] = -1

    if bg_annulus is not None:

        bgstart = bg_annulus[0]
        bgwidth = bg_annulus[1]

        # Set all pixels that fall in the background region around
        # each aperture to -1 regardless of whether there is overlap.

        for i in range(naps):

            if bgstart <= aperture_radii[i]:

                error = '`bg_annulus`[0] (bgstart) must be greater than ' + \
                        'the aperture radius.'
                raise pySpextoolError(error)

            leftbg = [aperture_positions[i] - bgstart - bgwidth,
                      aperture_positions[i] - bgstart]

            rghtbg = [aperture_positions[i] + bgstart,
                      aperture_positions[i] + bgstart + bgwidth]
            
            leftidx = find_index(angles, leftbg)
            rghtidx = find_index(angles, rghtbg)
            
            mask[int(leftidx[0]):int(leftidx[1])] = -1
            mask[int(rghtidx[0]):int(rghtidx[1])] = -1

        # Now clear out from -bgstart to +bgstart around each aperture
        # position to deal with any overlap

        for i in range(naps):
            clr = [aperture_positions[i] - bgstart,
                   aperture_positions[i] + bgstart]
            clridx = find_index(angles, clr)
            mask[int(clridx[0]):int(clridx[1])+1] = 0

    #
    # Now fill in the apertures
    #
    
    for i in range(naps):

        ap = [aperture_positions[i] - aperture_radii[i],
              aperture_positions[i] + aperture_radii[i]]

        idx = find_index(angles, ap)
        mask[int(idx[0]):int(idx[1])+1] += i + 1

        # Fix end points to reflect fractional pixels


        if idx[0] - np.floor(idx[0]) >= 0.5:

            mask[int(idx[0])] = 0
            mask[int(idx[0]) + 1] = 0.5 + round(idx[0]) - idx[0] + i

        else:

            mask[int(idx[0])] = 0.5 - (idx[0] - np.floor(idx[0])) + i

        if idx[1] - np.floor(idx[1]) >= 0.5:

            mask[int(idx[1]) + 1] = 0.5 - (round(idx[1]) - idx[1]) + i

        else:

            mask[int(idx[1])] = 0.5 + (idx[1] - round(idx[1])) + i
            
    return mask


def make_interp_indices_1d(
        edgecoeffs:npt.ArrayLike,
        xranges:npt.ArrayLike,
        slith_arc:int | float,
        array_output:bool=False):

    """
    To generate 1D indices for resampling of a spectral order.

    The program generates indices that can be used with 
    scipy.interpolate.RegularGridInterpolator to "straighten" a spectral order.
    The "1D" refers to the fact that it is assumed that each column of the 
    detector represents a single wavelength.  


    Parameters
    ----------
    edgecoeffs : ndarray
        A (`edgedeg`+1, 2) float array giving the polynomial coefficients 
        delineating the top and bottom of each order.  edgecoeffs[0,:]
        gives the coefficients for the bottom of the order and 
        edgecoeffs[1,:] gives the coefficients for the top of the order.  

    xranges : ndarray
        An (2, ) array giving the column numbers over which to 
        operate.  xranges[0] gives the starting column number for the 
        order and xranges[1] gives the end column number for the order.

    slith_arc : float
        The nominal slit height (arcseconds).

    array_output : {False, True}, optional
        Set to pack the results into a single array (see Returns).

    Returns
    -------
    array_output=False
        wavemap : ndarray
        The (ny, nx) array of columns associated with the resampled order
        spatmap : ndarray
        The (ny, nx) spatial positions associated with the resampled order 
        in arcseconds.
        xidx : ndarray
        The (ny, nx) array of x coordinates.
        yidx : ndarray
        The (ny, nx) array of y coordinates.

    array_output=True
    
    ndarray 
        A (2, nx+1, ny+1) float array.          
        [0,0,1:] = x_pix
        [0,1:,0] = y_arc
        [0,:,:] = the array of x coordinates.
        [1,0,1:] = x_pix
        [1,1:,0] = y_arc
        [1,:,:] = the array of y coordinates.    

    Examples
    --------
    later

    """

    # Check the parameters

    check_parameter('make_interp_indices_1d', 'edgecoeffs', 
                    edgecoeffs, 'ndarray', 2)

    check_parameter('make_interp_indices_1d', 'xranges', 
                    xranges, 'ndarray', 1)

    check_parameter('make_interp_indices_1d', 'slith_arc', 
                    slith_arc, ['int', 'float'])
        
    # Generate the the positions at the top and bottom of the slit
    
    x_pix = np.arange(xranges[0], xranges[1]+1)
    top = poly_1d(x_pix, edgecoeffs[1,:])
    bot = poly_1d(x_pix, edgecoeffs[0,:])    

    # Find the minimum number of pixels spanned by the slit
    
    dif = top-bot
    ny = np.floor(np.min(dif)).astype(int)

    #
    # Generate the rectification grid
    # 

    # Build the xidx array
    
    xidx = np.tile(x_pix, (ny, 1))

    # Now do the yidx array.

    y_pix = np.arange(ny)

    slope = dif/(ny-1)
    nx = len(x_pix)

    yimg = np.tile(np.reshape(y_pix,(ny, 1)), (1, nx))
    
    scale = np.tile(slope, (ny, 1))
    zpt = np.tile(bot, (ny, 1))    

    yidx = yimg*scale+zpt

    y_arc = y_pix/y_pix[-1]*slith_arc

    #
    # Now return the results
    #
    
    if array_output is False:

        wavemap = np.tile(x_pix,(ny,1))
        spatmap = np.rot90(np.tile(y_arc, (nx, 1)), k=3)
        
        return xidx, yidx, wavemap, spatmap

    else:
        
        indices = np.full((2, ny+1, nx+1),np.nan)
        
        indices[0,1:, 1:] = xidx
        indices[0,0,1:] = x_pix
        indices[0,1:,0] = y_arc
        
        indices[1,1:, 1:] = yidx
        indices[1,0,1:] = x_pix
        indices[1,1:,0] = y_arc
        
        return indices


def make_ordermask(
        ncols:int,
        nrows:int,
        edgecoeffs:npt.ArrayLike,
        xranges:npt.ArrayLike,
        orders:npt.ArrayLike,
        ybuffer:int=0):

    """
    To create an order mask.

    Parameters
    ----------
    ncols : int
        The number of columns of the image.

    nrows : int
        The number of rows of the image.

    edgecoeffs : ndarray
        (norders,`edgedeg`+1,2) array giving the polynomial coefficients 
        delineating the top and bottom of each order.  edgecoeffs[0,0,:]
        gives the coefficients for the bottom of the order closest to the 
        bottom of the image and edgecoeffs[0,1,:] gives the coefficients 
        for the top of said order.  

    xranges : ndarray
        An (norders,2) array giving the column numbers over which to 
        operate.  xranges[0,0] gives the starting column number for the 
        order nearest the bottom of the image and xranges[0,1] gives 
        the end column number for said order.

    orders : list of int
        The order numbers.  orders[0] is the order number of the 
        order nearest the bottom of the image after rotation. 

    ybuffer : int, default 0
        The number of native pixels from the top and bottom of the slit to
        avoid during the operation.  Useful to account for the fact that
        the drop-off in intensity at the edge of the slit is not a
        heaviside function but rather occurs over a few pixels. 


    Returns
    -------
    ndarray
        An (nrows, ncols) int array where each pixel is set to its order number.
        Inter-order pixels are set to zero. 

    """

    #
    # Check parameters
    #

    check_parameter('make_ordermask', 'ncols', 
                    ncols, 'int')

    check_parameter('make_ordermask', 'nrows', 
                    nrows, 'int')

    check_parameter('make_ordermask', 'edgecoeffs', 
                    edgecoeffs, 'ndarray')

    check_parameter('make_ordermask', 'xranges', 
                    xranges, 'ndarray')

    check_parameter('make_ordermask', 'orders', 
                    orders, 'ndarray')

    check_parameter('make_ordermask', 'ybuffer', 
                    ybuffer, 'int')            
    
    
    #
    # Get basic info and get set up
    #
    
    ndimen = edgecoeffs.ndim
    if ndimen == 2:
        norders = 1

    if ndimen == 3:
        norders = edgecoeffs.shape[0]

    order_mask = np.zeros([nrows, ncols])

    # start the loop over order and column number
    
    for i in range(norders):

        start = xranges[i, 0]
        stop = xranges[i, 1]

        x = np.arange(stop - start + 1) + start

        # Get the top and bottom positions of the slit

        botedge = np.polynomial.polynomial.polyval(x, edgecoeffs[i, 0, :])
        topedge = np.polynomial.polynomial.polyval(x, edgecoeffs[i, 1, :])

        # Fill things in

        for j in range(stop - start + 1):

            bottom = np.floor(botedge[j]+ybuffer).astype('int')
            top = np.ceil(topedge[j]-ybuffer).astype('int')
            
            order_mask[bottom:top, x[j]] = orders[i]

    return order_mask

def mix_orders(
        image1:npt.ArrayLike,
        image1_mask:npt.ArrayLike,
        image2:npt.ArrayLike,
        image2_mask:npt.ArrayLike,
        order_mask:npt.ArrayLike,
        orders:npt.ArrayLike | list,
        orders_from_image1:npt.ArrayLike | list,
        orders_from_image2:npt.ArrayLike | list,
        interorder_value=0.0):

    """
    To create an image with orders from two different images.

    Parameters
    ----------
    image1 : ndarray
        An (nrows, ncols) array.

    image1_mask : ndarray
        An (nrows, ncols) bit mask.

    image2 : ndarray
        An (nrows, ncols) array.

    image2_mask : ndarray
        An (nrows, ncols) bit mask.

    order_mask : ndarray
        An (nrows, ncols) array where each pixel is set to its order number.

    orders : ndarray
        An (norders,) array of the orders numbers in order_mask.

    orders_from_image1: ndarray
        A array of orders numbers to grab from image 1.

    orders_from_image2: ndarray
        A array of orders numbers to grab from image 2.

    interorder_value : float, optional
        The value to use for inter-order pixels.  The default is np.nan.
             
    Returns
    -------
    ndarray

       
    """

    #
    # Check parameters
    #

    check_parameter('mix_orders', 'image1', 
                    image1, 'ndarray')

    check_parameter('mix_orders', 'image1_mask', 
                    image1_mask, 'ndarray')

    check_parameter('mix_orders', 'image2', 
                    image2, 'ndarray')

    check_parameter('mix_orders', 'image2_mask', 
                    image2_mask, 'ndarray')

    check_parameter('mix_orders', 'order_mask', 
                    order_mask, 'ndarray')

    check_parameter('mix_orders', 'orders', 
                    orders, ['ndarray','list'])

    check_parameter('mix_orders', 'orders_from_image1', 
                    orders_from_image1, ['ndarray','list'])                

    check_parameter('mix_orders', 'orders_from_image2', 
                    orders_from_image2, ['ndarray','list'])

    check_parameter('mix_orders', 'interorder_value', 
                    interorder_value, ['int','float'])

    #
    # Do checking to make sure the requested orders exist.
    #

    # Check the orders from image 1

    if np.sum(np.in1d(orders_from_image1, orders)) != len(orders_from_image1):

        message = 'Order number in parameter `orders_from_image1` is not in ' \
            '`orders`.'
        raise pySpextoolError(message)
    
    # Check the orders from image 2

    if np.sum(np.in1d(orders_from_image2, orders)) != len(orders_from_image2):

        message = 'Order number in parameter `orders_from_image2` is not in ' \
            '`orders`.'
        raise pySpextoolError(message)

    # Check whether threre is overlap in orders_from_image1 and
    # orders_from_image2

    if np.sum(np.in1d(orders_from_image2, orders_from_image1)) != 0:

        message = 'At least one order number is in both parameters ' \
            '`orders_from_image1` and `orders_from_image2`.'
        raise pySpextoolError(message)
       
    #
    # Loop over each request
    #

    output_image = np.full_like(image1, interorder_value, dtype=float)
    output_mask = np.full_like(image1_mask, 0)

    for order in orders_from_image1:

        z = np.where(order_mask == order)
        output_image[z] = image1[z]
        output_mask[z] = image1_mask[z]

    for order in orders_from_image2:
       
        z = np.where(order_mask == order)
        output_image[z] = image2[z]
        output_mask[z] = image2_mask[z]

    #
    # Return the new array
    #

    return output_image, output_mask

def median_backgroundsubtraction_1dxd(image:npt.ArrayLike,
                edgecoeffs:npt.ArrayLike,
                xranges:npt.ArrayLike,
                var:npt.ArrayLike=None,
                ybuffer:int=1):
    
    """
    To background subtraction a 1DXD image.

    The median value is subtracted off each column of each order.

    Parameters
    ----------

    image : ndarray
        (nrows, ncols) image.

    edgecoeffs : ndarray
        (norders,2,ncoeffs) array giving the polynomial 
        coefficients delineating the top and bottom of each order.  
        edgecoeffs[0,0,:] gives the coefficients for the bottom of 
        the order closests to the bottom of `img` and 
        edgecoeffs[0,1,:] gives the coefficients for the top of said 
        order.  

    xranges : ndarray of int
        An (norders,2) array giving the column numbers over which to 
        search.  sranges[0,0] gives the starting column number for 
        the first order and sranges[0,1] gives the end column number 
        for the first order.

    var : ndarray, default None
        (nrows, ncols) variance image.    

    ybuffer : int, default 1
        The number of native pixels from the top and bottom of the slit to
        avoid during the operation.  Useful to account for the fact that
        the drop-off in intensity at the edge of the slit is not a
        heaviside function but rather occurs over a few pixels.

    Returns
    -------
    ndarray, optional ndarray
    The background subtracted image where the median intensity is subtracted
    from each column in each row.

    If var is not None, then (1.4826 * MAD) ** 2, where MAD is the median
    absolute deviation given by median(abs(med-data)), is added to each
    column.  
    
    """

    #
    # Check parameters
    #

    check_parameter('median_1dxd', 'image', image, 'ndarray')

    check_parameter('median_1dxd', 'edgecoeffs', edgecoeffs, 'ndarray')

    check_parameter('median_1dxd', 'xranges', xranges, 'ndarray')

    check_parameter('median_1dxd', 'ybuffer', ybuffer, 'int')

    check_parameter('median_1dxd', 'var', var, ['ndarray', 'NoneType'])

    # Do basic things

    norders = np.shape(xranges)[0]

    # Star the loop over the orders

    for i in range(norders):

        # Determine the start and stop column numbers

        startcol = xranges[i, 0]
        stopcol = xranges[i, 1]

        order_ncols = stopcol - startcol + 1
        order_cols = np.arange(order_ncols, dtype=int) + startcol

        # Determine the top and the bottom of the slit

        botedge = np.polynomial.polynomial.polyval(order_cols,
                                                   edgecoeffs[i, 0, :])
        topedge = np.polynomial.polynomial.polyval(order_cols,
                                                   edgecoeffs[i, 1, :])

        # Start the loop over the columns

        for j in range(order_ncols):

            # Get the indices

            bot_idx = int(np.ceil(botedge[j]) + ybuffer)
            top_idx = int(np.floor(topedge[j]) - ybuffer)

            # Get the median and do the subtraction

            med = np.median(image[bot_idx:top_idx, j])

            # Do the subtraction

            image[bot_idx:top_idx, j] -= med

            # Do the error propagation if need be

            if var is not None:
                mad = np.median(np.abs(image[bot_idx:top_idx+1, j] - med))
                var[bot_idx:top_idx+1, j] += (1.4826 * mad) ** 2

    # Return the results

    if var is None:

        return image

    else:

        return image, var


        
      
def normalize_flat(
        img: npt.ArrayLike,
        edgecoeffs: npt.ArrayLike,
        xranges: npt.ArrayLike,
        slith_arc: int | float,
        nxgrid: int,
        nygrid: int,
        var: npt.ArrayLike = None,
        oversamp: int = 1,
        ybuffer: int = 0,
        verbose: bool = False):

    """
    Normalize spectral flat field image using Tonry's fiterpolate routine


    Parameters
    ----------
    img : ndarray
        An (nrows, ncols) image with (cross-dispersed) spectral orders.
        It is assumed that the dispersion direction is roughly aligned
        with the rows of `img` and the spatial axis is roughly aligned
        with the columns of `img.  That is, orders go left-right and
        not up-down.

    edgecoeffs : ndarray
        (norders, ncoeffs+1, 2) array giving the polynomial coefficients
        delineating the top and bottom of each order.  edgecoeffs[0,0,:]
        gives the coefficients for the bottom of the order closest to the
        bottom of `img` and edgecoeffs[0,1,:] gives the coefficients for
        the top of said order.

    xranges : ndarray
        An (norders,2) array giving the column numbers over which to
        operate.  xranges[0,0] gives the starting column number for the
        order nearest the bottom of `img` and xranges[0,1] gives the end
        column number for said order.

    slith_arc : float
        The slit height in arcseconds

    nxgrid : int

    nygrid : int

    var : ndarray

    ybuffer : int, default 1, optional
        The number of native pixels from the top and bottom of the slit to
        avoid during the operation.  Useful to account for the fact that
        the drop-off in intensity at the edge of the slit is not a
        heaviside function but rather occurs over a few pixels.

    Returns
    -------
    ndarray, ndarray, ndarray

        nimg :  An image of the same size as `img` with the spectral ordered
        normalized to unity, and all other pixels set to unity.


        nvar :  A variance image of the same size as `img` with the spectral
            ordered normalized by the same model as `nimg`.  All other pixels
            are set to NaN.


        rms : (norders,) array giving the RMS value of the pixels


    Notes
    -----
    Resampling each order onto a rectangular grid.  Uses fiterpolate
    to create a surface model and then resamples the model back onto the
    original pixels.

    """

    #
    # Check parameters
    #

    check_parameter("normalize_flat", "img", 
                    img, "ndarray", 2)

    check_parameter("normalize_flat", "edgecoeffs", 
                    edgecoeffs, "ndarray")

    check_parameter("normalize_flat", "xranges", 
                    xranges, "ndarray")

    check_parameter("normalize_flat", "slith_arc", 
                    slith_arc, ["int", "float"])

    check_parameter("normalize_flat", "nxgrid", 
                    nxgrid, "int")

    check_parameter("normalize_flat", "nygrid", 
                    nygrid, "int")

    check_parameter("normalize_flat", "ybuffer", 
                    ybuffer, "int")

    #
    # Get basic info and do basic things
    #

    nrows, ncols = img.shape

    ndimen = edgecoeffs.ndim
    if ndimen == 2:
        norders = 1
    if ndimen == 3:
        norders = edgecoeffs.shape[0]

    nimg = np.full((nrows, ncols), 1.0)
    nvar = np.full((nrows, ncols), np.nan) if var is not None else None
    rms = np.empty(norders)

    #
    # Rectify the orders
    #

    # Build the rectification indices 

    indices = []
    for i in range(norders):

        xidx, yidx, wavemap, spatmap = make_interp_indices_1d(
            edgecoeffs[i, :, :], xranges[i, :], slith_arc
        )

        dict = {'order':i,
                'w':wavemap[0,:],
                'a':spatmap[:,0],
                'xidx':xidx,
                'yidx':yidx}

        indices.append(dict)

    # Do the rectification

    rectified_orders = rectify_orders(            
        img,
        indices,
        ybuffer=ybuffer)

    #
    # Now do the normalization
    #

    for i in range(norders):
        
    # Fiterpolate the results after median smoothing to minimize bad pixels

        model = fiterpolate(
            scipy.signal.medfilt2d(
                rectified_orders[i]["image"], 
                kernel_size=(5, 5)), 
            nxgrid, nygrid)

        # Normalize the raw data using the fiterpolated model

        # Get useful things and set up

        startcol = xranges[i, 0]
        stopcol = xranges[i, 1]

        order_ncols = stopcol - startcol + 1
        order_cols = np.arange(order_ncols, dtype=int) + startcol

        botedge = np.polynomial.polynomial.polyval(
            order_cols, edgecoeffs[i, 0, :])
        topedge = np.polynomial.polynomial.polyval(
            order_cols, edgecoeffs[i, 1, :])
        dif = topedge - botedge

        # Loop over each column, interpolate the model onto the data
        # sampling, and divide.

        # NOTE:  This has to be redone at some point...

        mask = np.full((nrows, ncols), 0)
        for j in range(order_ncols):

            # get linear conversion from pixels to arcseconds

            b = slith_arc / dif[j]
            m = -1 * b * botedge[j]

            # get range over which the slit falls and create y values

            yrange = [
                np.ceil(botedge[j]).astype("int") + ybuffer,
                np.floor(topedge[j]).astype("int") - ybuffer,
            ]

            ypix_slit = np.arange(yrange[0], yrange[1] + 1)

            # Do the linterpolation

            f = scipy.interpolate.interp1d(
                rectified_orders[i]['angles'], model[:, j])

            slit_model = f(np.polynomial.polynomial.polyval(ypix_slit, [m, b]))

            # divide the data by the interpolated model

            nimg[yrange[0] : yrange[1] + 1, j + startcol] = (
                img[yrange[0] : yrange[1] + 1, j + startcol] / slit_model
            )

            # divide the variance by the interpolated model if need be

            if var is not None:
                nvar[yrange[0] : yrange[1] + 1, j + startcol] = (
                    var[yrange[0] : yrange[1] + 1, j + startcol] / slit_model
                )

                # fill the mask

            mask[yrange[0] : yrange[1] + 1, j + startcol] = 1

        # Compute the RMS of the result

        z = np.where(mask == 1)
        m = moments(nimg[z], robust_sigma_threshold=4.5)
        rms[i] = m["stddev"]


    return nimg, nvar, rms


def rectify_orders(    
        image:npt.ArrayLike,
        indices:list,
        variance:npt.ArrayLike=None,
        badpixel_mask:npt.ArrayLike=None,
        flag_mask:npt.ArrayLike=None,
        ybuffer:int=0,
        nbits:int=8):

    """
    To rectify spectral orders.

    The function "straightens" a spectral order onto a uniform rectangular 
    ndarray of size (nangles, nwavelengths).

    Parameters
    ----------

    image : ndarray 
        An (nrows, ncols) image with (cross-dispersed) spectral orders.  
        It is assumed that the dispersion direction is roughly aligned 
        with the rows of `img` and the spatial axis is roughly aligned 
        with the columns of `img.  That is, orders go left-right and 
        not up-down. 

    indices : list
        An (norders,) list of dictionaries with the following keys:

        'order' : int
            The order number.
    
        'w' : ndarray
            An (nwavelengths,) array of wavelengths on which the order 
            is rectified.

        'a' : ndarray
            An (nangles,) array of angles on which the rectified 
            order.

        'xidx': ndarray
            An (nwavelengths, nangles) array of zero-based x positions 
            in `image` at which to interpolate.

        'yidx': ndarray
            An (nwavelengths, nangles) array of zero-based y positions in 
            `image` at which to interpolate.

    badpixel_mask : ndarray 
        An (nrows, ncols) bad pixel mask.  Good=1, bad=0.

    flag_mask : ndarray
        An (nrows, ncols) flag array.  This is a bit-set array with values 
        up to `nbit`.

    ybuffer : int
        Number of pixels at the top and bottom of the rectified image set 

    nbits : int, default=8
        The number of bits used in each pixel of `flag_mask`.

    Returns
    -------
    list
        An (norders,) list of dictionaries with the following keys:

        'wavelengths' : ndarray
            An (nwavelengths,) array of wavelengths on which the order 
            is rectified.

        'angles' : ndarray
            An (nangles,) array of angles on which the rectified 
            order.

        'image' : ndarray
            An (nangles, nwavelengths) array of interpolated values from `image` 
            at positions indices['xidx'] and indices['yidx'].

        'variance' : ndarray, None
            An (nangles, nwavelengths) array of interpolated values from 
            `variance` at positions indices['xidx'] and indices['yidx'].

        'badpixel_mask' : ndarray, None
            An (nangles, nwavelengths) array of interpolated values from 
            `badpixel_mask` at positions indices['xidx'] and indices['yidx'].  

        'flag_mask' : ndarray, None
            An (nangles, nwavelengths) array of interpolated values from 
            `flagmask_mask` at positions indices['xidx'] and indices['yidx'].  

    Notes
    -----
    uses scipy.interpolate.RegularGridInterpolator with method='linear' for the 
    interpolation.  Using method ='cubic' causes issues with the variance 
    interpolation and so currently we are limited to using 'linear'.

    """

    #
    # Check the parameters
    #

    check_parameter('rectify_orders','image', 
                    image, 'ndarray', 2)

    check_parameter('rectify_orders','indices', 
                    indices, 'list', 2)

    check_parameter('rectify_orders','variance', 
                    variance, ['NoneType', 'ndarray'])

    check_parameter('rectify_orders','badpixel_mask', 
                    badpixel_mask, ['NoneType', 'ndarray'], 2)    

    check_parameter('rectify_orders','flag_mask', 
                    flag_mask, ['NoneType', 'ndarray'], 2)    
    
    check_parameter('rectify_orders','ybuffer', 
                    ybuffer, 'int')

    check_parameter('rectify_orders','nbits', 
                    nbits, 'int')

    
    # Get basic info and create basic things

    nrows, ncols = image.shape

    points = (np.arange(nrows), np.arange(ncols))

    #
    # Get the functions defined first
    #

    image_function = scipy.interpolate.RegularGridInterpolator(
        points, 
        image,
        method='linear')

    if variance is not None:

        variance_function = scipy.interpolate.RegularGridInterpolator(
            points, 
            variance,
            method='linear')

    if badpixel_mask is not None:

        badpixel_function = scipy.interpolate.RegularGridInterpolator(
            points, 
            badpixel_mask,
            fill_value=1,
            method='linear')

    if flag_mask is not None:

        
        flag_function = []
        for i in range(nbits):

            set = bit_set(flag_mask, i)

            # Do the resampling
    
            f = scipy.interpolate.RegularGridInterpolator(
                points, 
                set, 
                fill_value=0,
                method='linear')
            
            flag_function.append(f)

    #
    # Now do the rectifications
    #

    rectorders = []
    for order in indices:

        # Do the image first

        rimg = image_function((order['yidx'],order['xidx']))
    
        ny, nx = rimg.shape

        # Do the buffering if requested

        if ybuffer > 0:

            rimg[0:ybuffer,:] = np.tile(rimg[ybuffer,:],(ybuffer,1))
            rimg[ny-ybuffer:,:] = np.tile(rimg[ny-ybuffer-1,:],(ybuffer,1))

        # do the variance if requested.

        rvar=None
        if variance is not None:

            rvar = variance_function((order['yidx'],order['xidx']))

            if ybuffer > 0:
                
                rvar[0:ybuffer,:] = np.tile(rvar[ybuffer,:],(ybuffer,1))
                rvar[ny-ybuffer:,:] = np.tile(rvar[ny-ybuffer-1,:],(ybuffer,1))
                
        # Do the bad pixel mask if requested.
                
        rbp = None
        if badpixel_mask is not None:

            # The interpolation alone will give values between [0,1] because
            # the original mask has just zeros or ones.  So we floor the values
            # to convert any number that isn't zero to zero.

            rbp = badpixel_function(
                    (order['yidx'],order['xidx'])).astype('uint8')
        
        # Do the flag mask if requested.

        rfl = None
        if flag_mask is not None:

            rfl = np.zeros((ny,nx),dtype=np.uint8)
            for func in flag_function:

                set = np.floor(
                    func(
                        (order['yidx'],order['xidx']))).astype(np.uint8)
                                   
                mask = set > 0
                
                rfl += np.multiply(mask, (2**i), dtype='uint8')

        # Store the results for return

    
        rectorders.append(
            {'wavelengths':order['w'],
             'angles':order['a'],
             'image':rimg,
             'variance':rvar,
             'badpixel_mask':rbp,
             'flag_mask':rfl})

    return rectorders

def scale_order_background(
        stack:npt.ArrayLike,
        orders:npt.ArrayLike,
        edgecoeffs:npt.ArrayLike,
        xranges:npt.ArrayLike,
        var_stack:npt.ArrayLike=None,
        ybuffer:int=1,
        verbose:bool=False):

    """
    Scale orders to a common a flux level across a data stack.

    Parameters
    ----------
    stack : ndarray
        (nrows, ncols, nimages) stack of spectral images.

    orders : ndarray of int
        (norders,) array of order numbers.  orders[0] is the order number of 
        the order nearest the bottom of the image after rotation. 

    edgecoeffs : ndarray
        (norders,2,ncoeffs) array giving the polynomial 
        coefficients delineating the top and bottom of each order.  
        edgecoeffs[0,0,:] gives the coefficients for the bottom of 
        the order closests to the bottom of `img` and 
        edgecoeffs[0,1,:] gives the coefficients for the top of said 
        order.  

    xranges : ndarray of int
        An (norders,2) array giving the column numbers over which to 
        search.  sranges[0,0] gives the starting column number for 
        the first order and sranges[0,1] gives the end column number 
        for the first order.

    var_stack : ndarray, optional
        (nrows, ncols) stack of variance images.

    ybuffer : int, default 1
        The number of native pixels from the top and bottom of the slit to
        avoid during the operation.  Useful to account for the fact that
        the drop-off in intensity at the edge of the slit is not a
        heaviside function but rather occurs over a few pixels.

    Returns
    -------
    Later

    """

    #
    # Check parameters
    #

    # fmt: off
    
    check_parameter('scale_order_background', 'stack', 
                    stack, 'ndarray')

    check_parameter('scale_order_background', 'orders', 
                    orders, 'ndarray')

    check_parameter('scale_order_background', 'edgecoeffs', 
                    edgecoeffs, 'ndarray')

    check_parameter('scale_order_background', 'xranges', 
                    xranges, 'ndarray')

    check_parameter('scale_order_background', 'ybuffer', 
                    ybuffer, 'int')

    check_parameter('scale_order_background', 'var_stack', 
                    var_stack, ['ndarray', 'NoneType'])

    check_parameter('scale_order_background', 'verbose', 
                    verbose, 'bool')    

    # fmt: on

    # Do basic things

    nimages, nrows, ncols = stack.shape

    norders = len(orders)

    # Create the order mask

    order_mask = make_ordermask(
        ncols,
        nrows,
        edgecoeffs,
        xranges,
        orders,
        ybuffer=ybuffer)

    # Star the loop over order number

    for i in range(norders):

        if verbose is True:

            loop_progress(i, 0, norders)

        # Get the median values of the orders for each image

        meds = np.zeros(nimages)

        for j in range(nimages):
            # Grab the image and protect against gettting a median of zero.

            image = stack[j, :, :].copy()  # need a deep copy

            z = np.where(image == 0.0)
            image[z] = np.nan

            # Find the order pixels and compute the median

            z = np.where(order_mask == orders[i])
            meds[j] = np.nanmedian(image[z])
            print(meds[j])

        # Compute the median of the median value

        med_all = np.median(meds)

        # Compute the scale factor

        scales = med_all / meds

        for j in range(nimages):

            # Grab the image 

            image = stack[j, :, :]

            # Find the order pixels

            z = np.where(order_mask == orders[i])

            # Scale the values and store

            image[z] *= scales[j]

            # Don't need to store because I did a shallow copy of the stack

            if var_stack is not None:
                image = var_stack[j, :, :]
                image *= scales[j] ** 2

                # Don't need to store because I did a shallow copy of the
                # stack                

    if var_stack is None:

        return stack

    else:

        return stack, var_stack

def simulate_wavecal_1dxd(ncols:int,
                          nrows:int,
                          edgecoeffs:npt.ArrayLike,
                          xranges:npt.ArrayLike,
                          slith_arc:float):

    """
    To simulate Spextool wavecal and spatcal arrays.

    Will generate wavecal and spatcal files in the 1DXD case with the
    wavelengths replaced with the column numbers.


    Input Parameters
    ----------------
    ncols : int
        The number of columns of the image.

    nrows : int
        The number of rows of the image.

    edgecoeffs : ndarray
        (norders,`edgedeg`+1,2) array giving the polynomial coefficients 
        delineating the top and bottom of each order.  edgecoeffs[0,0,:]
        gives the coefficients for the bottom of the order closest to the 
        bottom of the image and edgecoeffs[0,1,:] gives the coefficients 
        for the top of said order.  

    xranges : ndarray
        An (norders,2) array giving the column numbers over which to 
        operate.  xranges[0,0] gives the starting column number for the 
        order nearest the bottom of the image and xranges[0,1] gives 
        the end column number for said order.

    slith_arc : float
        The nominal slit height (arcseconds).

    Returns
    -------
    wavecal : ndarray
        Wavecal (nrows,ncols) array where each pixel is set to its
        wavelength which in this case is the column number.

    spatcal : ndarray
        Spatcal (nrows,ncols) array where each pixel is set to its 
        angular position on the sky (in arcseconds).

    indices : list
        An (norders,) list where each element is a dictionary with the
        following keys:

        'x' : ndarray
            An (ncols,) array of x values (in pixels).

        'y' : ndarray
            An(nrows,) array of y values (in arcseconds).

        'xidx' : ndarray
            An (nrows, ncols) array of x indices.

        'yidx' : ndarray
            An (nrows, ncols) array of y indices.
        
    """

    #
    # Check parameters
    #

    check_parameter('simulate_wavecal_1dxd', 'ncols', ncols, 'int')

    check_parameter('simulate_wavecal_1dxd', 'nrows', nrows, 'int')

    check_parameter('simulate_wavecal_1dxd', 'edgecoeffs', edgecoeffs,
                    'ndarray')    

    check_parameter('simulate_wavecal_1dxd', 'xranges', xranges, 'ndarray')

    check_parameter('simulate_wavecal_1dxd', 'slith_arc', slith_arc,
                    ['int', 'float'])    

    #
    # Get basic info and do basic things
    #
    
    ndimen = edgecoeffs.ndim

    if ndimen == 2:
        norders = 1

    # Add a dimension for consistency with multi-order data

        edgecoeffs = np.expand_dims(edgecoeffs,axis=0)
        xranges = np.expand_dims(xranges,axis=0)        

        
    if ndimen == 3:
        norders = edgecoeffs.shape[0]

    # Create empty NaN arrays for the wavecal and spatcal arrays and an empty
    # list of the rectification indices
    
    wavecal = np.full([nrows, ncols], np.nan)
    spatcal = np.full_like(wavecal, np.nan)
    indices = []
    
    #
    # start the loop over order
    #
    
    y = np.arange(nrows)

    for i in range(norders):

        start = xranges[i, 0]
        stop = xranges[i, 1]

        x_pix = np.arange(stop - start + 1) + start
        nx = len(x_pix)

        # Get the top and bottom positions of the slit

        botedge = np.polynomial.polynomial.polyval(x_pix, edgecoeffs[i, 0, :])
        topedge = np.polynomial.polynomial.polyval(x_pix, edgecoeffs[i, 1, :])

        difference = topedge-botedge

        #
        # Create the rectification indices
        #

        # Do the x indices first
        
        ny = np.floor(np.min(difference)).astype(int)
        xidx = np.tile(x_pix, (ny, 1))
        
        # Now do the y indices

        y_pix = np.arange(ny)        
        ny = len(y_pix)
        yidx = np.tile(np.reshape(y_pix,(ny, 1)), (1, nx))

        # Get the linear transformation
        
        slope = difference/(ny-1)
        scale = np.tile(slope, (ny, 1))
        zpt = np.tile(botedge, (ny, 1))    

        yidx = yidx*scale+zpt

        y_arc = y_pix/y_pix[-1]*slith_arc

        # Store the results

        indices.append({'x': x_pix, 'y': y_arc, 'xidx': xidx, 'yidx': yidx})
        
        #
        # Now create the wavecal and spatcal arrays
        #
        
        # Creat the pixel to arcsecond transformation

        pixtoarc = np.empty([2, stop - start + 1])
        pixtoarc[1, :] = slith_arc / (difference)
        pixtoarc[0, :] = -1 * pixtoarc[1, :] * botedge

        # Fill things in

        for j in range(stop - start + 1):

            wavecal[np.floor(botedge[j]).astype('int'):
                    np.ceil(topedge[j]).astype('int'), x_pix[j]] = x_pix[j]

            # Create ysub to make things readable...

            ysub = y[np.floor(botedge[j]).astype('int'):
                     np.ceil(topedge[j]).astype('int')]

            spatcal[np.floor(botedge[j]).astype('int'):
                    np.ceil(topedge[j]).astype('int'), x_pix[j]] = \
                np.polynomial.polynomial.polyval(ysub, pixtoarc[:, j])

    return wavecal, spatcal, indices





def trace_spectrum_1dxd(
    image: npt.ArrayLike,
    order_mask: npt.ArrayLike,
    orders: npt.ArrayLike,
    wavecal: npt.ArrayLike,
    spatcal: npt.ArrayLike,
    xranges: npt.ArrayLike,
    apertures: npt.ArrayLike,
    fit_degree: int = 2,
    step_size: int = 5,
    summation_width: int = 5,
    centroid_threshold: int = 2,
    fwhm: int | float = 0.8,
    verbose: bool = False,
):
    """
    To trace a spectrum.

    Parameters
    ----------
    image : ndarray
        A float (nrows, ncols) image with (cross-dispersed) spectral
        orders.  It is assumed that the dispersion direction is roughly
        aligned with the rows of `image` and the spatial axis is roughly
        aligned with the columns of `image`.  That is, orders go
        left-right and not up-down.

    order_mask : ndarray
        An int (nrows, cols) order mask.  A pixel is set to its
        order number.  Interorder pixels are set to zero.

    orders : ndarray
        An int (norders,) array of order numbers to be traced.

    wavecal : ndarray
        A float (nrows, cols) wavelength image.  A pixel is set to its
        wavelength.  Interorder pixels are set to NaN.

    spatcal : ndarray
        A float (nrows, cols) spatial image.  A pixel is set to its
        spatial position.  Interorder pixels are set to NaN.

    xranges : ndarray
        A float (norders, 2) array giving the column numbers over which
        to operate.  xranges[0,0] gives the starting column number for
        the order nearest the bottom of the image and xranges[0,1] gives
        the end column number for said order.

    apertures : ndarray
        A float (norders, naps) array of aperture positions.  By Spextool
        convention, apertures[0,0] is the aperture closest to the bottom of
        `image`.

    fit_degree : int, optional, default 2
        The polynomial degree for the fit.

    step_size : int, optional, default 5
        The step size as the function moves across the array identifying
        the peaks in the spatial dimension.

    summation_width : int, optional, default 5
        The number of columns to combine in order to increase the S/N
        of the data fit to identify the peaks in the spatial dimension.

    centroid_threshold : int, optional, default 2
        If (fit-guess) > centroid_threshold to peak identification is found
        to fail.

    fwhm : float, optional, default 0.8
        The approximate FWHM of the peaks in arcseconds.

    verbose : {True, False}, optional
        Set to True for command line updates during execution.

    Returns
    -------
    dictionary
        `"coeffs"` : ndarray
            A float (norders*naps,fit_degree+1) array giving the polynomial
            coefficients for each aperture.  By Spextool convention,
            dictionary['coeffs'][0,:] is the aperture closest to the bottom
            of `image`.

        `"x"` : ndarray
            A float (ndata,) array of all the x positions for the fits.

        `"y"` : ndarray
            A float (ndata,) array of all the y positions for the fits.

        `"goodbad"` : ndarray
            A int (ndata,) goodbad array.  1=good data, 0=data identified
            as an outlier by the fit.

    Notes
    -----
    Loops over each order and aperture and fits a gaussian to the slit
    at the aperture position in `apertures` with a FWHM of `fwhm`.
    Then fits the spatial positions (typically in arcseconds) as a function
    of wavelength to determine the trace coeffients stored in
    dictionary['tracecoeffs'].  The function also converts the spatial
    positions into (x,y) positions on the array for later plotting.

    Examples
    --------
    later

    """

    #
    # Check parameters
    #

    # fmt: off

    check_parameter("trace_spectrum_1dxd", "image", 
                    image, "ndarray", 2)

    check_parameter("trace_spectrum_1dxd", "order_mask", 
                    order_mask, "ndarray", 2)

    check_parameter("trace_spectrum_1dxd", "orders", 
                    orders, "ndarray", 1)

    check_parameter("trace_spectrum_1dxd", "wavecal", 
                    wavecal, "ndarray", 2)

    check_parameter("trace_spectrum_1dxd", "spatcal", 
                    spatcal, "ndarray", 2)

    check_parameter("trace_spectrum_1dxd", "xranges", 
                    xranges, "ndarray", 2)

    check_parameter("trace_spectrum_1dxd", "apertures", 
                    apertures, "ndarray", 2)

    check_parameter("trace_spectrum_1dxd", "fit_degree", 
                    fit_degree, "int")

    check_parameter("trace_spectrum_1dxd", "step_size", 
                    step_size, "int")

    check_parameter("trace_spectrum_1dxd", "summation_width", 
                    summation_width, "int")

    check_parameter("trace_spectrum_1dxd", "centroid_threshold", 
                    centroid_threshold, "int")

    check_parameter("trace_spectrum_1dxd", "fwhm", 
                    fwhm, "float")

    check_parameter("trace_spectrum_1dxd", "verbose", 
                    verbose, "bool")

    # fmt: on

    #
    # Get set up
    #

    nrows, ncols = np.shape(image)

    norders, naps = np.shape(apertures)
    coeffs = np.empty((naps * norders, fit_degree + 1), dtype=float)

    half = int(summation_width / 2.0)

    xx, yy = make_image_indices(nrows, ncols)

    # intialize plotting stuff
    plot_x = []
    plot_y = []
    plot_goodbad = []

    #
    # Start the loop over the orders
    #

    #    pl.clf()

    for i in range(norders):

        # Define the start and end points

        starts = xranges[i, 0]
        stops = xranges[i, 1]

        # Create an array of column numbers at which you will fit

        numstep = int((stops - starts) / step_size) + 1
        columns = np.arange(numstep) * step_size + starts

        # Define arrays you fill in

        peaks_pix = np.full((numstep, naps), np.nan)
        peaks_arc = np.full((numstep, naps), np.nan)
        waves = np.full(numstep, np.nan)

        # Now loop over the columns

        for j in range(numstep):

            # Increase S/N by combining a bunch of columns

            colz = np.mean(
                image[:, max(columns[j] - half, 0) : min(columns[j] + half, ncols - 1)],
                axis=1,
            )

            omaskz = order_mask[:, columns[j]]
            wavez = wavecal[:, columns[j]]

            # Grab just the pixels in the slit

            z = omaskz == orders[i]

            slitz = colz[z]
            slits = spatcal[z, columns[j]]
            slity = yy[z, columns[j]]

            waves[j] = wavez[z][0]

            # Now loop over each aperture

            for k in range(naps):

                guesss = apertures[i, k]

                f = scipy.interpolate.interp1d(slits, slitz)
                guessz = f(guesss)

                fit = fit_peak1d(
                    slits,
                    slitz,
                    p0=[guessz, guesss, fwhm / 2.354, 0],
                    ignore_optimizewarning=True,
                )

                # Check the fit

                if not fit["goodfit"]:
                    continue

                if (
                    np.abs(fit["parms"][1] - guesss) <= centroid_threshold
                    and fit["parms"][1] > 0
                    and fit["parms"][1] < np.max(slits)
                ):

                    peaks_arc[j, k] = fit["parms"][1]
                    f = scipy.interpolate.interp1d(slits, slity)
                    peaks_pix[j, k] = f(fit["parms"][1])

        for j in range(naps):

            # Generate index number to fill in results

            l = naps * i + j

            # Fit the trace in w/s space

            fit = polyfit_1d(
                waves, peaks_arc[:, j], fit_degree, robust={"thresh": 4, "eps": 0.1}
            )

            coeffs[l, :] = fit["coeffs"]

            # Store the results for plotting

            plot_x = plot_x + list(columns)
            plot_y = plot_y + list(peaks_pix[:, j])
            plot_goodbad = plot_goodbad + list(fit["goodbad"])

        if verbose is True:
            loop_progress(i, 0, norders)

    dictionary = {
        "coeffs": coeffs,
        "x": np.array(plot_x),
        "y": np.array(plot_y),
        "goodbad": np.array(plot_goodbad, dtype=int),
    }

    return dictionary


def trace_to_xy(
    order_mask, wavecal, spatcal, xranges, doorders, naps, tracecoeffs, verbose=False
):
    """
    To convert a trace in wavelength/arcseconds to x/y in an image.

    Parameters
    ----------
    order_mask : ndarray
        An int (nrows, cols) order mask.  A pixel is set to its
        order number.  Interorder pixels are set to zero.

    wavecal : ndarray
        A float (nrows, cols) wavelength image.  A pixel is set to its
        wavelength.  Interorder pixels are set to NaN.

    spatcal : ndarray
        A float (nrows, cols) spatial image.  A pixel is set to its
        spatial position.  Interorder pixels are set to NaN.

    xranges : ndarray
        A float (norders, 2) array giving the column numbers over which
        to operate.  xranges[0,0] gives the starting column number for
        the order nearest the bottom of the image and xranges[0,1] gives
        the end column number for said order.

    orders : ndarray
        An int (norders,) array giving the order numbers.  By Spextool
        convention, `orders[0]` is the order closest to the bottom
        of the array.

    doorders : ndarray
        An int (norders,) array indicating whether an order should be
        operated on.  1=yes, 0=no.

    naps : int
        The number of apertures.

    tracecoeffs : numpy.ndarray
        A float (norders*naps, ncoeffs) array giving the polynomial
        coefficents to convert from wavelength to spatial angle in the slit.

    verbose : {None, True, False}, optional
        Set to True/False to override config.setup['verbose']

    Returns
    -------
    list
    A (norders*naps) list where each element is a (2, ndat) numpy.ndarray
    giving the trace points in (x,y) image coordinates.
    x values = array[0,:], y values = array[0,:].

    Notes
    -----

    Example
    -------

    """

    #
    # Check parameters
    #

    check_parameter("trace_to_xy", "order_mask", order_mask, "ndarray", 2)

    check_parameter("trace_to_xy", "wavecal", wavecal, "ndarray", 2)

    check_parameter("trace_to_xy", "spatcal", spatcal, "ndarray", 2)

    check_parameter("trace_to_xy", "xranges", xranges, "ndarray", 2)

    #
    # Get set up
    #

    nrows, ncols = np.shape(order_mask)

    orders = np.unique(order_mask)[1:]

    norders = len(orders)
    donorders = np.sum(doorders)

    xx, yy = make_image_indices(nrows, ncols)

    plot_fits = []
    l = 0

    #
    # Start the loop over each
    #

    for i in range(norders):

        # Check the doorders array

        if doorders[i] == 0:
            continue

        # Define the start and end points

        starts = xranges[i, 0]
        stops = xranges[i, 1]
        ncols = stops - starts + 1

        # Create the x array for this array

        x = np.arange(ncols) + starts

        # Get the wavelengths

        z = order_mask == orders[i]
        waves = np.unique(wavecal[z])

        # Now determine the trace position in angular units at each wavelength

        trace_ang = np.full((naps, ncols), np.nan)

        for j in range(naps):

            trace_ang[j, :] = poly_1d(waves, tracecoeffs[l, :])

            if verbose is True:
                loop_progress(
                    l,
                    0,
                    donorders * naps,
                    message="Collecting plotting data for trace...",
                )
            l += 1

        # Convert these angular positons to pixel coordinates

        trace_pix = np.full((naps, ncols), np.nan)
        for j in range(ncols):
            omaskz = order_mask[:, x[j]]
            z = omaskz == orders[i]

            slits = spatcal[z, x[j]]
            slity = yy[z, x[j]]

            f = scipy.interpolate.interp1d(slits, slity)
            trace_pix[:, j] = f(trace_ang[:, j])

        # Store them in a list

        for j in range(naps):
            plot_fits.append(np.stack([x, trace_pix[j, :]]))

    return plot_fits


def wavecal_solution_1d(
        orders:npt.ArrayLike,
        line_info:dict,
        dispersion_degree:float | int,
        xd_info:dict=None,
        verbose:bool=False,
        qafile_info:dict=None,
        qashow_info:dict=None
):
    """
    To calculate a wavelength solution in the pySpextool 1D or 1DXD case.

    Parameters
    ----------
    orders : ndarray
        An (norders,) array with the order numbers.

    line_info : dict
        `"order"` : ndarray
             A (nlines,) array giving the order number of each line.

        `"x"` : ndarray
             A (nlines,) array giving the x position of each line.

        `"wavelength"` : ndarray
             A (nlines,) array giving the wavelength of each line.

        `"goodbad"` : ndarray
             A (nlines,) ndarray.  0 = a bad fit, 1= a good fit.
        
    dispersion_degree : int
        The polynomial degree to fit in the dispersion direction.

    xdinfo : dict, optional
        `"homeorder"' : int
            The home order used to scale lines.  See Notes.

        '"orderdeg"' : int
            The polynomial degree to fit in the order dimension.

    verbose : {False, True}
        Set to True to report updates to the command line.
        Set to False to not report updates to the command line.

    Returns
    -------
    ndarray
        An array of coefficients generated from poly_fit_2d.

    Notes
    -----
    The program determines a single wavelength solution for all orders
    in a spectrogram.   The technique is based on Hall et al. (1994, PASP,
    106, 315).  The ratio of two different wavelengths, lambda_1 and
    lambda_2, diffracted at the same angle but located in two different
    orders m_1 and m_2, is given by,

    lambda_1/lambda_2 = m_2/m_1

    """

    #
    # Check parameters and keywords
    #

#    fmt: off

    check_parameter('wavecal_solution_1d', 'orders', 
                    orders, 'ndarray')

    check_parameter('wavecal_solution_1d', 'line_info', 
                    line_info, 'dict')

    check_parameter('wavecal_solution_1d', 'dispersion_degree',
                    dispersion_degree, ['float','int'])        
    
    check_parameter('wavecal_solution_1d', 'xd_info', 
                    xd_info, 
                    ['dict', 'NoneType'])

    check_parameter('wavecal_solution_1d', 'verbose', 
                    verbose, 'bool')

    check_parameter('wavecal_solution_1d', 'qafile_info', 
                    qafile_info, ['NoneType', 'dict'])

    check_parameter('wavecal_solution_1d', 'qashow_info', 
                    qashow_info, ['NoneType', 'dict'])    
    
    #
    # We just need to test whether this is a 1D or 1DXD fit
    #
    
    if xd_info is None: # This is a 1D fit

        # Do the fit
        
        fit = polyfit_1d(
            line_info['x'],
            line_info['wavelength'].astype(np.float16),
            dispersion_degree,
            goodbad=line_info['goodbad'],
            robust={'thresh': 4, 'eps': 0.1})

        
        # Do the QA plotting
        
        residuals = (line_info['wavelength'].astype(np.float16) -
                     fit['yfit']) * 1e4

#        if qashow_info is not None:
#            pl.ion()
#            plot_1d_residuals(
#                qa_showsize,
#                residuals,
#                line_info['x'],
#                fit['goodbad'],
#                fit['rms'],
#                dispersion_degree)
#            pl.show()
#            pl.pause(1)
#
#
        if qafile_info is not None:

            qaplot.plot_1d_residuals(
                qafile_info,
                residuals,
                line_info['x'],
                fit['goodbad'],
                fit['rms'].item(),
                dispersion_degree)

            qafile_fullpath = os.path.join(
                qafile_info['path'],
                qafile_info['filename_root']+\
                qafile_info['extension']
            )

          
            pl.savefig(qafile_fullpath)
            pl.close()


        else:

            qafile_fullpath = None

        

    else: # This is a 1DXD fit

        # Scale the wavelengths to the home order


        scales = line_info['order'] / xd_info['homeorder']

        scaled_wavelengths = line_info['wavelength'].astype(np.float64) * scales
                
        fit = polyfit_2d(
            line_info['x'],
            line_info['order'],
            scaled_wavelengths,
            dispersion_degree,
            xd_info['orderdeg'],                          
            goodbad=line_info['goodbad'],
            robust={'thresh': 4, 'eps': 0.1})
        
        # Now do the qa plot

        residuals = (scaled_wavelengths - fit['zfit']) * 1e4

        if qashow_info is not None:
                        
            qaplot.plot_1dxd_residuals(
                qashow_info,
                residuals,
                line_info['order'],
                line_info['x'],
                orders,
                fit['goodbad'],
                fit['rms'].item(),
                dispersion_degree,
                xd_info['orderdeg'])
            
            pl.show(block=qashow_info['block'])
            if qashow_info['block'] is False:  
            
                pl.pause(1)

        if qafile_info is not None:

            qaplot.plot_1dxd_residuals(
                qafile_info,
                residuals,
                line_info['order'],
                line_info['x'],
                orders,
                fit['goodbad'],
                fit['rms'].item(),
                dispersion_degree,
                xd_info['orderdeg'])

            qafile_fullpath = os.path.join(
                qafile_info['path'],
                qafile_info['filename_root']+\
                qafile_info['extension']
            )


            pl.savefig(qafile_fullpath)
            pl.close()
            
        else:

            qafile_fullpath = None

                
    #
    # Now get the results together and return the results
    #
    
    # Get the number of good and bad points

    zgood = fit['goodbad'] == 1
    ntot = np.sum(zgood)
            
    zbad = fit['goodbad'] == 0
    nbad = np.sum(zbad)

    # Create the dictionary
    
    solution = {
        'coeffs':fit['coeffs'],
        'covar':fit['coeffs_covar'],
        'rms':fit['rms'].item(),
        'nlines':ntot.item(),
        'ngood':ntot.item()-nbad.item(),
        'nbad':nbad.item(),
        'qafile_residuals_fullpath':qafile_fullpath,
    }
                
    return solution


def _2gauss1d(
        x:npt.ArrayLike, 
        amp1:float, 
        mean1:float, 
        sigma1:float, 
        amp2:float, 
        mean2:float, 
        sigma2:float, 
        *args):

    """
    Computes values of a gaussian function given user parameters.

    The function is given by,

    u = (x - mean)/hwhm
    y =  amp*exp(-0.5*u**2)

    Parameters
    ----------
    x : ndarray
        (nx,) array of independent variables.

    amp: float
        The amplitude

    mean: float
        The mean value

    sigma: float
        The gaussian standard deviation 

    args[0] : float, optional
        A constant background level

    args[1] : float, optional
        The slope of the backgrond level given by args[0] + args[1]*x

    Returns
    -------
    ndarray
        The gaussian function evaluated at `x`. 

    Notes
    -----
    Based on the mpfitpeak_gauss code written by Craig Markwardt.

    $Id: mpfitpeak.pro,v 1.19 2011/12/08 17:51:33 cmarkwar Exp $

    Copyright (C) 1997-2001, 2003, 2005, 2007, 2008, 2009, 2010,
    Craig Markwardt.  This software is provided as is without any
    warranty whatsoever.  Permission to use, copy, modify, and
    distribute modified or unmodified copies is granted, provided
    this copyright and disclaimer are included unchanged.

    """

    u1 = (x-mean1)/sigma1
    uz1 = np.exp(-0.5*u1**2)

    u2 = (x-mean2)/sigma2
    uz2 = np.exp(-0.5*u2**2)

    # Deal with the baseline
        
    nargs = len(args)
    bl = args[0] if nargs >= 1 else 0
    if nargs == 2:
        bl = bl + args[1]*x

    #   Compute the values and return

    return bl + amp1*uz1 + amp2*uz2

        


def _find_top_bot(
        fcol: npt.ArrayLike,
        rownum: int,
        imgcol: npt.ArrayLike,
        sobcol: npt.ArrayLike,
        yguess,
        imgguess,
        frac: int | float,
        halfwin: int,
        debug: bool = False):

    """
    To identify the top and bottom of the slit in a given column.

    Called from within locate_orders as a subroutine

    Parameters
    ----------
    fcol :

    rownum :

    imgcol : 

    """

    # Moving up from the guess position, find the index of the first pixel in
    # the column that falls below the flux threshold, i.e. the edge of the slit

    ztop = np.where((imgcol < frac * imgguess) & (rownum > yguess))
    if len(ztop[0]) > 0:

        # Compute the index of the bottom and top of the center-of-mass window
        # being careful not to fall off of the array

        bidx = max(0, ztop[0][0] - halfwin)
        tidx = min(ztop[0][0] + halfwin, max(rownum))

        # Yank out the pixels to compute the center of mass

        yvals = rownum[bidx:tidx]
        zvals = sobcol[bidx:tidx]

        # Compute the center of mass

        com_top = np.sum(yvals * zvals) / np.sum(zvals)

    else:
        com_top = np.nan

    # Moving down from the guess position, find the index of the first pixel in
    # the column that falls below the flux threshold, i.e. the edge of the slit

    zbot = np.where((imgcol < frac * imgguess) & (rownum < yguess))
    if len(zbot[0]) > 0:

        # Compute the index of the bottom and top of the center-of-mass window
        # being careful not to fall off of the array

        bidx = max(0, zbot[0][-1] - halfwin)
        tidx = min(zbot[0][-1] + halfwin, max(rownum))

        # Yank out the pixels to compute the center of mass

        yvals = rownum[bidx:tidx]
        zvals = sobcol[bidx:tidx]

        # Compute the center of mass

        com_bot = np.sum(yvals * zvals) / np.sum(zvals)

    else:
        com_bot = np.nan

    if debug is True:

        plotfig2 = pl.figure(2)
        pl.plot(rownum, sobcol)

        pl.axvline(yguess, color="g")
        pl.axvline(com_top, color="r")
        pl.axvline(com_bot, color="r")
        pl.title(fcol)

        plotfig3 = pl.figure(3)
        pl.plot(rownum, imgcol)

        pl.axvline(yguess, color="g")
        pl.axvline(com_top, color="r")
        pl.axvline(com_bot, color="r")
        pl.title(fcol)
        plotfig2.clear()
        plotfig3.clear()

    return com_bot, com_top






        

                

            

    




