import numpy as np
import numpy.typing as npt
from astropy.io import fits
import os

from pyspextool.io.check import check_parameter
from pyspextool.utils.arrays import idl_unrotate
from pyspextool.utils.split_text import split_text
from pyspextool.fit.polyfit import poly_1d, poly_2d


def write_apertures_fits(
    spectra:list,
    xranges:npt.ArrayLike,
    aimagefile_fullname:str,
    skyordarkfile_fullname:str,
    flatfile_fullname:str,
    flat_fielded:bool,
    naps:int,
    orders:npt.ArrayLike,
    header_info:dict,
    aperture_positions:npt.ArrayLike,
    aperture_radii:npt.ArrayLike,
    trace_doorders:npt.ArrayLike,
    plate_scale:float,
    slith_pix:float,
    slith_arc:float,
    slitw_pix:float,
    slitw_arc:float,
    resolving_power:float,
    xunits:str,
    yunits:str,
    latex_xunits:str,
    latex_yunits:str,
    latex_xlabel:str,
    latex_ylabel:str,
    latex_ulabel:str,
    version:str,
    outputfile_fullpath:str,
    wavecalinfo:dict=None,
    bg_annulus:float=None,
    bg_regions:list=None,
    bg_fitdegree:int=None,
    optimal_info:dict=None,
    badpixel_info:dict=None,
    overwrite:bool=True,
    verbose:bool=True,
):
    """
    To write a spextool spectral FITS file to disk

    Parameters
    ----------
    spectra: list
    An (norders*naps,) list of (nwavelengths,4,norders*naps) ndarrays.

    xranges : ndarray

    aimagefile_fullname : str
        The full name (with .fits) of the A image filename.

    skyordarkfile_fullname : str, None
        The full name (with .fits) of the sky or dark image.
    
    flatfile_fullname : str
            The full name (with .fits) of the flat field image.

    naps : int
        The number of apertures extracted.

    orders : ndarray
        An (norders,) array of order numbers.

    header_info : dict
        
    aperture_positions : ndarray
        A (norders, naps) array of aperture positions in arcseconds.  By 
        pySpextool convention, aperture_positions[0,0] is the aperture 
        closest to the bottom of the slit.  

    aperture_radii : ndarray
        An (norders, naps) array of aperture radii in arcseconds.  

    trace_doorders : ndarray of int
        An (trace_norders,) array.  
        1=aperture was traced
        0=aperture was fixed.

    plate_scale : float
        The plate scale in arcseconds per pixels.

    slith_pix : int
        The nominal slit height in pixels.

    slith_arc : arc
        The slit height in arcseconds.

    slitw_pix : int
        The slit width in pixels.

    slitw_arc : arc
        The slit width in arcseconds.

    resolving_power : float
        The average resolving power of the spectra.

    xunits: str
        A units of the x axis, e.g. um

    yunits : str
        The units of the y axis, e.g. Wm-2um-1

    latex_xunits : str 
        The units of the x axis in latex, e.g. $\mu$m.

    latex_yunits : str
        The units of the y axis in latex, e.g. Wm$^{-2}$$\mu$m$^{-1}$    

    latex_xlabel : str
        The x axis label, e.g. Wavelength ($\mu$m).
        
    latex_ylabel : str
        The y axis label for the intensity, 
        e.g. $f_\lambda$ (Wm$^{-2}$$\mu$m$^{-1}$)    

    latex_ulabel : str
        The y axis label for the uncertainty, 
        e.g. $f_\lambda$ (Wm$^{-2}$$\mu$m$^{-1}$)    

    version : str
        The pySpextool version that reduced the spectrum.

    outputfile_fullpath : str
        The full path for the output file.

    wavecalinfo : dict, optional

    bg_annulus : list, default None
        If given, background regions will be defined as a 1D annulus.  That
        is, `bg_annulus`[0] is the start radius and `bg_annulus`[1] is the
        width of the 1D annulus.

    bg_regions : str, default None
        If given, background regions will be defined based on values passed
        by the user.  For example, `bg_regions`='1-2,14-15' will have a
        background region from 1-2 (units of `angles`) and 14-15 (units of
        `angles`).        

    bg_fitdegree : int, optional
        The polynomial fit degree of the background.

    optimal_info : dict, optional
        'images' : ndarray
            An (norders,) array of rectified order dictionaries

                'image': ndarray
                    An (nangles, nwavelengths) profile array of an rectified 
                    order.

                'angle': ndarray
                    An (nangles,) array of spatial angles.

                'wavelength': ndarray
                    An (nangles,) array of wavelengths.
                
        'psfradius' : int or float
            The radius for the PSF in arcseconds.

        'usemeanprofile' : {False, True}    
             Set to True to use the mean profile for all wavelengths.

        'mask' : ndarray
             An (nrows, ncols) array giving the location of bad pixels. 
             1 = good
             0 = bad

        'thresh' : float or int
             The sigma threshold to identify bad pixels.
    
    badpixel_info : dict, optional

        'images' : ndarray
            An (norders,) array of rectified order dictionaries.  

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

    verbose : {True, False}
        Set to True for verbosity.
        Set to False for silence.
  
    Returns
    -------
    None.  Writes FITS files to disk.


    """

    #
    # Check parameters
    #

    # fmt: off

    check_parameter('write_apertures_fits', 'spectra', 
                    spectra, 'list')

    check_parameter('write_apertures_fits', 'xranges', 
                    xranges, 'ndarray')

    check_parameter('write_apertures_fits', 'aimagefile_fullname', 
                    aimagefile_fullname, 'str')

    check_parameter('write_apertures_fits', 'skyordarkfile_fullname', 
                    skyordarkfile_fullname, ['str','NoneType'])

    check_parameter('write_apertures_fits', 'flatfile_fullname', 
                    flatfile_fullname, 'str')

    check_parameter('write_apertures_fits', 'flat_fielded', 
                    flat_fielded, 'bool')

    check_parameter('write_apertures_fits', 'naps', 
                    naps, 'int')

    check_parameter('write_apertures_fits', 'orders', 
                    orders, 'ndarray')

    check_parameter('write_apertures_fits', 'header_info', 
                    header_info, 'dict')

    check_parameter('write_apertures_fits', 'aperture_positions',
                    aperture_positions, 'ndarray')

    check_parameter('write_apertures_fits', 'aperture_radii', 
                    aperture_radii, 'ndarray')

    check_parameter('write_apertures_fits', 'trace_doorders', 
                    trace_doorders, 'ndarray')

    check_parameter('write_apertures_fits', 'plate_scale', 
                    plate_scale, 'float')

    check_parameter('write_apertures_fits', 'slith_pix', 
                    slith_pix, 'float')

    check_parameter('write_apertures_fits', 'slith_arc', 
                    slith_arc, 'float')

    check_parameter('write_apertures_fits', 'slitw_pix', 
                    slitw_pix, 'float')

    check_parameter('write_apertures_fits', 'slitw_arc', 
                    slitw_arc, 'float')

    check_parameter('write_apertures_fits', 'resolving_power',
                    resolving_power, 'int')

    check_parameter('write_apertures_fits', 'xunits', 
                    xunits, 'str')

    check_parameter('write_apertures_fits', 'yunits', 
                    yunits, 'str')

    check_parameter('write_apertures_fits', 'latex_xunits', 
                    latex_xunits, 'str')

    check_parameter('write_apertures_fits', 'latex_yunits', 
                    latex_yunits, 'str')

    check_parameter('write_apertures_fits', 'latex_xlabel', 
                    latex_xlabel, 'str')

    check_parameter('write_apertures_fits', 'latex_ylabel', 
                    latex_ylabel, 'str')

    check_parameter('write_apertures_fits', 'version', 
                    version, 'str')

    check_parameter('write_apertures_fits', 'outputfile_fullpath',
                    outputfile_fullpath, 'str')

    check_parameter('write_apertures_fits', 'optimal_info', 
                    optimal_info, ['NoneType', 'dict'])

    check_parameter('write_apertures_fits', 'badpixel_info', 
                    badpixel_info, ['NoneType', 'dict'])    

    check_parameter('write_apertures_fits', 'wavecalinfo', 
                    wavecalinfo, ['dict', 'NoneType'])

    check_parameter('write_apertures_fits', 'verbose', 
                    verbose, 'bool')

    # fmt: on

    #
    # Get set up
    #

    orders = np.asarray(orders)
    norders = len(orders)

    #
    # Get the list of spectra into an array format
    #

    # Determine the maximum size of each aperture array

    npixels = []
    for slice in spectra:
        npixels.append(np.shape(slice)[1])

    max_npixels = np.max(np.asarray(npixels))

    # Now create arrays into which the slices will be placed

    array = np.full((norders * naps, 4, max_npixels), np.nan)
    array[:, 3, :] = 0.0

    # Now fill in the arrays

    idx = 0
    for slice in spectra:
        array[idx, :, 0 : npixels[idx]] = slice
        idx += 1

    #
    # Now write the file(s) to disk
    #

    # Create the headers

    phdu = fits.PrimaryHDU()
    hdr = phdu.header

    # Add the original file header keywords.  Cut out any history first
    # if need be.

    is_history_present = "HISTORY" in header_info

    if is_history_present is True:
        old_history = header_info["HISTORY"]

        # remove it from the header_info dictionary

        header_info.pop("HISTORY")

    keys = list(header_info.keys())

    for i in range(len(keys)):
        if keys[i] != "COMMENT":
            hdr[keys[i]] = (header_info[keys[i]][0], header_info[keys[i]][1])

    # Add spextool keywords

    hdr["MODULE"] = ("extract", " Creation module")
    hdr["VERSION"] = (version, " pySpextool version")
    hdr["AIMAGE"] = (aimagefile_fullname, " A image")
    hdr["SKYORDRK"] = (skyordarkfile_fullname, " Sky or dark image")
    hdr["FLAT"] = (flatfile_fullname, " Flat field image")
    hdr["FLFIELD"] = (flat_fielded, " Flat fielded?")

    if wavecalinfo is not None:
        hdr["WAVECAL"] = (wavecalinfo["file"], " Wavecal file")
        hdr["WCTYPE"] = (
            wavecalinfo["wavecaltype"], 
            " Wavelength calibration type "
        )
        hdr["WAVETYPE"] = (wavecalinfo["wavetype"], " Wavelength type")

    hdr["NORDERS"] = (norders, " Number of orders")
    hdr["ORDERS"] = (",".join(str(o) for o in orders), " Orders")
    hdr["NAPS"] = (naps, " Number of apertures")

    hdr["PLTSCALE"] = (plate_scale, " Plate scale (arcseconds pixel-1)")
    hdr["SLTH_ARC"] = (slith_arc, " Nominal slit height (arcseconds)")
    hdr["SLTW_ARC"] = (slitw_arc, " Slit width (arcseconds)")
    hdr["SLTH_PIX"] = (slith_pix, " Nominal slit height (pixels)")
    hdr["SLTW_PIX"] = (slitw_pix, " Slit width (pixels)")
    hdr["RP"] = (resolving_power, " Average resolving power")

    # Add the aperture positions and radii

    for i in range(norders):
        name = "APOSO" + str(orders[i]).zfill(3)
        comment = (
            " Aperture positions (arcseconds) for order "
            + str(orders[i]).zfill(3)
        )
        val = ",".join([str(round(elem, 4)) for elem in aperture_positions[i]])
        hdr[name] = (val, comment)

        name = "ARADO" + str(orders[i]).zfill(3)
        comment = (
            " Aperture radii (arcseconds) for order " 
            + str(orders[i]).zfill(3)
        )
        val = ",".join([str(round(elem, 3)) for elem in aperture_radii[i, :]])
        hdr[name] = (val, comment)

    # Add the trace information

    for i in range(norders):

        name = "TRCO" + str(orders[i]).zfill(3)
        comment = (" Order "+str(orders[i]).zfill(3)+" traced?")
        hdr[name] = (bool(trace_doorders[i]), comment)


    # Deal with the background info

    if bg_annulus is not None:
        hdr["BGSUB"] = (True, " Background subtraction?")
        hdr["BGREGS"] = (None, " Background regions (arcseconds)")
        hdr["BGSTART"] = (
            bg_annulus[0], 
            " Background annulus start (arcseconds)"
        )
        hdr["BGWIDTH"] = (
            bg_annulus[1], 
            " Background annulus width (arcseconds)"
        )
        hdr["BGFITDEG"] = (bg_fitdegree, " Background fit degree")

    elif bg_regions is not None:
        hdr["BGSUB"] = (True, " Background subtraction?")
        hdr["BGREGS"] = (bg_regions, " Background regions (arcseconds)")
        hdr["BGSTART"] = (None, " Background annulus start (arcseconds)")
        hdr["BGWIDTH"] = (None, " Background annulus width (arcseconds)")
        hdr["BGFITDEG"] = (bg_fitdegree, " Background fit degree")

    else:
        hdr["BGSUB"] = (False, " Background subtraction?")
        hdr["BGREGS"] = (None, " Background regions (arcseconds)")
        hdr["BGSTART"] = (None, " Background annulus start (arcseconds)")
        hdr["BGWIDTH"] = (None, " Background annulus width (arcseconds)")
        hdr["BGFITDEG"] = (None, " Background fit degree")

    if optimal_info is not None:
        hdr["BDPXFIX"] = (False, " Bad pixels fixed?")
        hdr["THRESH"] = (optimal_info["thresh"], " Bad pixel sigma threshold")
        hdr["OPTEXT"] = (True, " Optimal extraction?")
        hdr["SUMEXT"] = (False, "Sum extraction?")
        hdr["PSFRAD"] = (optimal_info["psfradius"], " PSF radius (arcseconds)")

    else:
        hdr["BDPXFIX"] = (False, " Bad pixels fixed?")
        hdr["THRESH"] = (None, " Bad pixel sigma threshold")
        hdr["OPTEXT"] = (False, " Optimal extraction?")
        hdr["SUMEXT"] = (True, " Sum extraction?")
        hdr["PSFRAD"] = (None, " PSF radius (arcseconds)")

    if badpixel_info is not None:
        hdr["BDPXFIX"] = (True, " Bad pixels fixed?")
        hdr["THRESH"] = (badpixel_info["thresh"], " Bad pixel sigma threshold")

    else:
        hdr["BDPXFIX"] = (False, " Bad pixels fixed?")

    # Add the S/N ratio

    for i in range(norders):
        name = "SNRO" + str(orders[i]).zfill(3)
        comment = " Median S/N values for order " + str(orders[i]).zfill(3)

        values = []
        for j in range(naps):
            idx = i * naps + j

            signal = array[idx, 1, :]
            noise = array[idx, 2, :]

            values.append(str(int(np.round(np.nanmedian(signal / noise)))))

        hdr[name] = (", ".join(values), comment)

    # Deal with units

    hdr["XUNITS"] = (xunits, " Units of the x axis")
    hdr["YUNITS"] = (yunits, " Units of the y axis")

    hdr["LXUNITS"] = (latex_xunits, " LateX units of the x axis")
    hdr["LYUNITS"] = (latex_yunits, " LateX units of the y axis")

    hdr["LXLABEL"] = (latex_xlabel, " LateX x-axis label")
    hdr["LYLABEL"] = (latex_ylabel, " LateX y-axis flux label")
    hdr["LULABEL"] = (latex_ulabel, " LateX y-axis uncertainty label")

    # Now add the HISTORY

    history = (
        "Spextool FITS files contain an array of size "
        "[nwaves,4,norders*naps]. The ith image (array[*,*,i]) "
        "contains the data for a single extraction aperture within "
        "an order such that, lambda=array[*,0,i], flux=array[*,1,i], "
        "uncertainty=array[*,2,i],flag=array[*,3,i].  The zeroth "
        "image (array[*,*,0]) contains the data for the aperture in "
        "the order closest to the bottom of the detector that is "
        "closest to the bottom of the slit (i.e. also closest to the "
        "bottom of the detector).  Moving up the detector, the FITS "
        "array is filled in with subsequent extraction apertures.  "
        "If no orders have been deselected in the extraction process, "
        "the contents of the ith aperture in order j can be found as "
        "follows: lambda=array[*,0,{j-min(orders)}*naps + (i-1)], "
        "flux=array[*,1,{j-min(orders)}*naps + (i-1)], "
        "uncertainty=array[*,2,{j-min(orders)}*naps + (i-1)], "
        "flag=array[*,3,{j-min(orders)}*naps + (i-1)]."
    )

    history = split_text(history, length=65)

    if is_history_present is True:
        # Join the two histories

        history = old_history + [" "] + history

    for hist in history:
        hdr["HISTORY"] = hist

    # Set the file name for the spectra file and write

    hdr["FILENAME"] = (os.path.basename(outputfile_fullpath), " File name")

    fits.writeto(outputfile_fullpath, array, hdr, overwrite=True)


def write_flat_fits(
    flat: npt.ArrayLike,
    var: npt.ArrayLike,
    flag: npt.ArrayLike,
    order_mask: npt.ArrayLike,
    hdrinfo: dict,
    rotate: int,
    orders: npt.ArrayLike,
    edgecoeffs: npt.ArrayLike,
    xranges: npt.ArrayLike,
    ybuffer: int,
    ps: int | float,
    slith_pix: int | float,
    slith_arc: int | float,
    slitw_pix: int | float,
    slitw_arc: int | float,
    modename: str,
    rms: float,
    rp: int | float,
    version: str,
    history: list,
    oname: str,
    linmax: int | float = None,
    overwrite: bool = True,
):
    """
    To write a Spextool flat FITS file to disk.

    Parameters
    ----------
    flat : ndarray
        (nrows, ncols) flat field image.

    var : ndarray
        (nrows, ncols) variance image.

    flag : ndarray
        (nrows, ncols) int bitset image.

    hdrinfo : dict

    rotate : {0, 1, 2, 3, 4, 5, 6, 7}

        Direction to rotate a raw image so that the dispersion direction
        roughly aligns with the columns of the array and wavelength
        increases to the right, and the spatial axis roughly aligns with
        the rows of the array.

        Direction  Transpose?  Rotation Counterclockwise
        -------------------------------------------------

        0          No          None
        1          No          90 deg
        2          No          180 deg
        3          No          270 deg
        4          Yes         None
        5          Yes         90 deg
        6          Yes         180 deg
        7          Yes         270 deg

        The directions follow the IDL rotate function convention.
        Choices in brackets, default first when optional.

    orders : list of int
        The order numbers.  orders[0] is the order number of the
        order nearest the bottom of the image after rotation.

    edgecoeffs : array_like of float
        (norders,ncoeffs+1,2) array giving the polynomial coefficients
        delineating the top and bottom of each order.  edgecoeffs[0,0,:]
        gives the coefficients for the bottom of the order closest to the
        bottom of the image and edgecoeffs[0,1,:] gives the coefficients
        for the top of said order.

    xranges : array_like of float
        An (norders,2) array giving the column numbers over which to
        operate.  xranges[0,0] gives the starting column number for the
        order nearest the bottom of the image and xranges[0,1] gives the
        end column number for said order.

    ybuffer : int
        The number of native pixels from the top and bottom of the slit to
        avoid during the operation.  Useful to account for the fact that
        the drop-off in intensity at the edge of the slit is not a
        heaviside function but rather occurs over a few pixels.

    ps : float
        The plate scale (arcseconds per pixel).

    slith_pix : float
        The slit height (pixels).

    slith_arc : float
        The nominal slit height (arcseconds).

    slitw_arc : float
        The slit width (arcseconds).

    slitw_pix : float
        The slit width (pixels).

    modename : str
        The name of the instrument mode.

    rms : list of float
        (norders,) list of RMS values for each order.

    rp: float
        The nominal resolving power.

    version : str
        The version of the pySpextool software used to create the flat.

    oname : str
        The filename of the flat field image to written to disk.

    linmax : int, optional
        The linearity maximum used to identified pixels beyond the
        linearity limit.

    history : list of str, optional
        The history string spliced to fit in a FITS file.

    overwrite : {True, False}, optional
        Set to True to overwrite an existing file.

    Returns
    -------
    None
        Writes a FITS file to PROCPATH.

    """

    # Get basic things

    norders = len(orders)
    edgedeg = edgecoeffs.shape[-1]

    # Create the primary HDU

    phdu = fits.PrimaryHDU()
    hdr = phdu.header

    # Add the hdrlist keywords and values

    keys = hdrinfo.keys()
    for key in keys:
        if key == "COMMENT":
            comments = hdrinfo["COMMENT"]

        elif key != "HISTORY":  # probably not necessary, just in case
            hdr[key] = tuple(hdrinfo[key])

        # Now add new ones

        hdr["FILENAME"] = (os.path.basename(oname), " Filename")
        hdr["MODE"] = (modename, " Instrument Mode")
        hdr["NORDERS"] = (norders, " Number of orders identified")
        hdr["ORDERS"] = (",".join(str(o) for o in orders), " Orders identified")
        hdr["PLTSCALE"] = (ps, " Plate scale (arcseconds per pixel)")
        hdr["YBUFFER"] = (ybuffer, " y buffer (pixels)")
        hdr["SLTH_PIX"] = (slith_pix, " Nominal slit length (pixels)")
        hdr["SLTH_ARC"] = (slith_arc, " Slit length (arcseconds)")
        hdr["SLTW_PIX"] = (slitw_pix, " Slit width (pixels)")
        hdr["SLTW_ARC"] = (slitw_arc, " Slit width (arcseconds)")
        hdr["RP"] = (rp, " Nominal resolving power")
        hdr["ROTATION"] = (rotate, " IDL rotate value")
        hdr["VERSION"] = (version, " Spextool version")

    # Record linearity maximum if given

    if linmax is not None:
        hdr["LINMAX"] = (linmax, " Linearity maximum")

    # Add the RMS values.  Check to make sure not NaN

    if np.sum(np.isnan(rms)) == 0:
        for i in range(norders):
            name = "OR" + str(orders[i]).zfill(3) + "RMS"
            comment = " RMS of normalized order " + str(orders[i]).zfill(3)
            hdr[name] = (rms[i], comment)

    # Add the xranges

    for i in range(norders):
        name = "OR" + str(orders[i]).zfill(3) + "_XR"
        comment = " Extraction range for order " + str(orders[i]).zfill(3)
        hdr[name] = (",".join(str(x) for x in xranges[i, :]), comment)

    # Add the edgecoeffs

    hdr["EDGEDEG"] = (edgedeg, " Degree of the polynomial fit to order edges")
    for i in range(norders):
        for j in range(2):
            for k in range(edgedeg):
                if j == 0:
                    name = "OR" + str(orders[i]).zfill(3) + "_B" + str(k + 1)
                    comment = (
                        " a"
                        + str(k)
                        + " edge coefficient for bottom of order "
                        + str(orders[i]).zfill(3)
                    )

                    hdr[name] = (edgecoeffs[i, j, k], comment)

                if j == 1:
                    name = "OR" + str(orders[i]).zfill(3) + "_T" + str(k + 1)
                    comment = (
                        " a"
                        + str(k)
                        + " edge coefficient for top of order "
                        + str(orders[i]).zfill(3)
                    )

                    hdr[name] = (edgecoeffs[i, j, k], comment)

    # Now add the comments

    if "comments" in locals():
        for com in comments:
            hdr["COMMENT"] = com

    # and then the history

    label = "         ============ Spextool History ============"
    hdr["HISTORY"] = label
    history = split_text(history)
    for hist in history:
        hdr["HISTORY"] = hist

    # Write the results

    flat = np.float32(flat)
    var = np.float32(var)
    flag = np.int8(flag)
    order_mask = np.int8(order_mask)

    img_hdu = fits.ImageHDU(idl_unrotate(flat, rotate))
    var_hdu = fits.ImageHDU(idl_unrotate(var, rotate))
    flg_hdu = fits.ImageHDU(idl_unrotate(flag, rotate))
    ord_hdu = fits.ImageHDU(idl_unrotate(order_mask, rotate))

    hdu = fits.HDUList([phdu, img_hdu, var_hdu, flg_hdu, ord_hdu])
    hdu.writeto(oname, overwrite=overwrite)


def write_wavecal1d_fits(
    order_mask: npt.ArrayLike,
    xranges: npt.ArrayLike,
    coeffs: npt.ArrayLike,
    covar: npt.ArrayLike,
    dispersion_degree: int,
    rms: float | int,
    nlines: int,
    ngood: int,
    nbad: int,
    wavecal_pixels: npt.ArrayLike,
    stored_solution_offset: int | float,
    spatcal: npt.ArrayLike,
    indices,
    rotate: int,
    flatname: str,
    skysnames: str,
    oname: str,
    version: str,
    xdinfo: dict = None,
    stored_solution: bool = False,
):
    """
    To write a Spextool 1D (or 1DXD) wavecal file to disk.

    Parameters
    ----------
    orders : ndarray of int
        An (norders,) int array of the order numbers.  By Spextool convention,
        orders[0] is the order closest to the bottom of the array.



    flatname : str
        A str giving the name of the pySpextool flat field file.

    stored_solution : {False, True}
        Set to True to indicate that a stored solution was used.
        Set to False to indicate that the solution was generated.

    """

    #
    # Check parameters
    #

    # fmt: off

    check_parameter('write_wavecal1d_fits', 'order_mask', 
                    order_mask, 'ndarray')

    check_parameter('write_wavecal1d_fits', 'xranges', 
                    xranges, 'ndarray')

    check_parameter('write_wavecal1d_fits', 'coeffs', 
                    coeffs, 'ndarray')

    check_parameter('write_wavecal1d_fits', 'covar', 
                    covar, 'ndarray')

    check_parameter('write_wavecal1d_fits', 'dispersion_degree', 
                    dispersion_degree, 'int')

    check_parameter('write_wavecal1d_fits', 'rms', 
                    rms, 'float')

    check_parameter('write_wavecal1d_fits', 'nlines', 
                    nlines, 'int')

    check_parameter('write_wavecal1d_fits', 'ngood', 
                    ngood, 'int')

    check_parameter('write_wavecal1d_fits', 'nbad', 
                    nbad, 'int')

    check_parameter('write_wavecal1d_fits', 'wavecal_pixels', 
                    wavecal_pixels, 'ndarray')

    check_parameter('write_wavecal1d_fits', 'stored_solution_offset', 
                    stored_solution_offset, 'float')

    check_parameter('write_wavecal1d_fits', 'spatcal', 
                    spatcal, 'ndarray')

#    check_parameter('write_wavecal1d_fits', 'indices', 
#                    indices, 'ndarray')

    check_parameter('write_wavecal1d_fits', 'rotate', 
                    rotate, 'int')

    check_parameter('write_wavecal1d_fits', 'flatname', 
                    flatname, 'str')

    check_parameter('write_wavecal1d_fits', 'skysnames', 
                    skysnames, ['str','NoneType'])

    check_parameter('write_wavecal1d_fits', 'oname', 
                    oname, 'str')

    check_parameter('write_wavecal1d_fits', 'version', 
                    version, 'str')

    check_parameter('write_wavecal1d_fits', 'xdinfo', 
                    xdinfo, ['dict','NoneType'])

    check_parameter('write_wavecal1d_fits', 'stored_solution', 
                    stored_solution, 'bool')

    # fmt: on



    # Get basic things

    nrows, ncols = np.shape(wavecal_pixels)
    orders = np.unique(order_mask)[1:]
    norders = len(orders)

    # Create the primary HDU

    phdu = fits.PrimaryHDU()
    hdr = phdu.header

    # Generate the wavelengths

    wavecal = np.full_like(wavecal_pixels, np.nan)
    if xdinfo is None:
        # This is the pure 1D case.

        for i in range(norders):
            #
            # Create the 2D wavecal image
            #

            # Find the pixels in the order

            z = np.where(order_mask == orders[i])

            # Evaluate the polynomial at these values

            wgrid = poly_1d(wavecal_pixels[z] + stored_solution_offset, coeffs)

            # Now store the results

            wavecal[z] = wgrid

            #
            # compute the wavelengths for the indices
            #

            wgrid = poly_1d(indices[i][0, 0, 1:] + stored_solution_offset, coeffs)

            indices[i][0, 0, 1:] = wgrid

        ncoeffs = dispersion_degree + 1
        wctype = "1D"

    else:
        # This is the 1DXD case.

        for i in range(norders):
            #
            # Create the 2D wavecal image
            #

            # Find the pixels in the order and get the scale factor

            z = np.where(order_mask == orders[i])
            scale = xdinfo["homeorder"] / orders[i]

            # Evaluate the polynomial at these values

            wgrid = (
                poly_2d(
                    wavecal_pixels[z] + stored_solution_offset,
                    order_mask[z],
                    dispersion_degree,
                    xdinfo["orderdeg"],
                    coeffs,
                )
                * scale
            )

            # Now store the results

            wavecal[z] = wgrid

            #
            # compute the wavelengths for the indices
            #

            order_array = np.full_like(indices[i][0, 0, 1:], orders[i])

            wgrid = (
                poly_2d(
                    indices[i][0, 0, 1:] + stored_solution_offset,
                    order_array,
                    dispersion_degree,
                    xdinfo["orderdeg"],
                    coeffs,
                )
                * scale
            )

            indices[i][0, 0, 1:] = wgrid

        ncoeffs = (dispersion_degree + 1) * (xdinfo["orderdeg"] + 1)

        wctype = "1DXD"

    # Fill in header things

    hdr["FLATFILE"] = (flatname, " Associated flat-field image")
    hdr["SKYFILES"] = (skysnames, " Sky images")
    hdr["ROTATION"] = (rotate, " IDL rotate value")
    hdr["NORDERS"] = (norders, " Number of orders identified")
    hdr["ORDERS"] = (",".join(str(o) for o in orders), "Orders identified")
    hdr["EXTTYPE"] = ("1D", " Extraction type")
    hdr["WCTYPE"] = (wctype, " Wavelength calibration type")
    hdr["DISPDEG"] = (dispersion_degree, " Dispersion fit degree")

    if xdinfo is not None:
        hdr["ORDRDEG"] = (xdinfo["orderdeg"], " Order fit degree")
        hdr["HOMEORDR"] = (xdinfo["homeorder"], " Home Order")

    hdr["RMS"] = (rms, "RMS of fit in Angstroms")
    hdr["NLINES"] = (nlines, " Number of lines in the fit")
    hdr["NGOOD"] = (ngood, " Number of good points")
    hdr["NBAD"] = (nbad, "Number of bad points")
    hdr["STORED"] = (stored_solution, " Use stored solution?")
    hdr["VERSION"] = (version, "pySpextool version")

    # Write the extract ranges

    for i in range(norders):
        name = "OR" + str(orders[i]).zfill(3) + "_XR"
        comment = " Extraction range for order " + str(orders[i]).zfill(3)
        hdr[name] = (",".join(str(x) for x in xranges[i, :]), comment)

    # Write the coefficients

    for i in range(ncoeffs):
        name = "COEFF_" + str(i).zfill(2)
        comment = " c" + str(i) + " coefficient for solution"
        hdr[name] = (coeffs[i], comment)

    # Write the covariance

    for i in range(ncoeffs):
        for j in range(ncoeffs):
            name = "COV_" + str(i).zfill(2) + str(j).zfill(2)
            comment = str(i) + "," + str(j) + " (col,row) element of the covariance"
            hdr[name] = (covar[j, i], comment)

   # Write the results

    wavecal = np.float32(wavecal)
    spatcal = np.float32(spatcal)

    wavecal_hdu = fits.ImageHDU(idl_unrotate(wavecal, rotate))
    spatcal_hdu = fits.ImageHDU(idl_unrotate(spatcal, rotate))

    list_hdu = [phdu, wavecal_hdu, spatcal_hdu]

    # Add the indices

    for i in range(norders):
        idx_hdu = fits.ImageHDU(np.float32(indices[i]))
        list_hdu.append(idx_hdu)

    hdu = fits.HDUList(list_hdu)
    hdu.writeto(oname, overwrite=True)

