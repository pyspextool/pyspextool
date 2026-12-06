import numpy as np
import numpy.typing as npt
import re
import os
import ast
from astropy.io import fits
import logging
logger = logging.getLogger(__name__)

from pyspextool import config as setup
from pyspextool.utils.add_entry import add_entry
from pyspextool.io.check import check_parameter, check_file
from pyspextool.utils.arrays import idl_rotate, idl_unrotate
from pyspextool.pyspextoolerror import pySpextoolError


def read_flatcal_file(
        filename: str):

    """
    Reads a Spextool flatinfo calibration file.

    Parameters
    ----------
    file : str
        A Spextool flatinfo file, e.g. ShortXD_flatinfo.fits

    Returns
    -------
    dict
       A dictionary with the following keywords:

       'rotation' : int
           IDL rotation command for the order numbers to increase
           upwards and wavelength increase to the right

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

       'slith_arc' : float
           The slit height in arcseconds.

       'slith_pix' : float
           The nominal slit height in pixels.

       'slith_range'  : list of int
           (2, ) list range of slit heights in pixels

       'orders' : ndarray of int
           The order numbers.

       'rppix' : float
           resolving power per pixel

       'ps' : float
           plate scale in arcseconds per pixel

       'step' : int
           step size in pixels for tracing

       'flatfrac' : float
           see findorders.py

       'comwidth' : int
           The window in units of pixels used to compute the
           center-of-mass (COM) (see findorders.py)

       'edgedeg' : int
           Polynomial fit degree for the edges of the orders
           (see findorders.py)

       'norm_nxg' : int
           See normspecflat.py and fiterpolate.py

       'norm_nyg' : int
           See normspecflat.py and fiterpolate.py

       'oversamp' : float
           See normspecflat.py

       'ybuffer'  : int
           See normspecflat.py

       'ycororder' : int
           See adjustguesspos.py

       'xranges' : ndarray of int
           An (norders,2) array giving the column numbers over which to
           search.  sranges[0,0] gives the starting column number for
           the first order and sranges[0,1] gives the end column number
           for the first order.

       'edgecoeffs' : ndarray
           (norders,2,ncoeffs) array giving the polynomial
           coefficients delineating the top and bottom of each order.
           edgecoeffs[0,0,:] gives the coefficients for the bottom of
           the order closests to the bottom of `img` and
           edgecoeffs[0,1,:] gives the coefficients for the top of said
           order.

       'guesspos' : ndarray
           An (norders,2) array giving the positions to start the
           search.  guesspos[0,0] gives the column number for the
           first order and guesspos[0,1] gives the row number for the
           first order.  Typically, the positions are near the center
           of the image and center of the slit.

    """

    #
    # Check parameters
    #

    check_parameter("read_flatcal_file", "filename", 
                    filename, "str")

    # Open the file, grab the mask

    hdul = fits.open(filename)

    # Clean the header and grab important keywords

    hdul[0].verify("silentfix")  # this was needed for to correct hdr problems

    val = hdul[0].header["ROTATION"]
    result = {"rotation": val}

    val = hdul[0].header["SLTH_ARC"]
    result.update({"slith_arc": val})

    val = hdul[0].header["SLTH_PIX"]
    result.update({"slith_pix": val})

    val = hdul[0].header["SLTH_RNG"].split(",")
    val = [int(x) for x in val]
    result.update({"slith_range": np.array(val)})

    val = hdul[0].header["ORDERS"].split(",")
    orders = [int(x) for x in val]
    norders = len(orders)
    result.update({"orders": np.array(orders)})

    val = hdul[0].header["RPPIX"]
    result.update({"rpppix": val})

    val = hdul[0].header["PLTSCALE"]
    result.update({"ps": val})

    val = hdul[0].header["STEP"]
    result.update({"step": val})

    val = hdul[0].header["FLATFRAC"]
    result.update({"flatfrac": val})

    val = hdul[0].header["COMWIN"]
    result.update({"comwidth": val})

    deg = int(hdul[0].header["EDGEDEG"])
    result.update({"edgedeg": deg})

    val = hdul[0].header["NORM_NXG"]
    result.update({"nxgrid": int(val)})

    val = hdul[0].header["NORM_NYG"]
    result.update({"nygrid": int(val)})

    val = hdul[0].header["OVERSAMP"]
    result.update({"oversamp": val})

    val = hdul[0].header["YBUFFER"]
    result.update({"ybuffer": val})

    val = hdul[0].header["YCORORDR"]
    result.update({"ycororder": val})

    # Get the edge coefficients and the xranges

    xranges = np.empty((norders, 2), dtype=int)
    edgecoeffs = np.empty((norders, 2, deg + 1))
    guesspos = np.empty((norders, 2), dtype=int)

    for i in range(0, norders):

        # Get the xrange and guess position x position

        val = hdul[0].header["OR" + str(orders[i]).zfill(3) + "_XR"].split(",")
        val = [int(x) for x in val]
        xranges[i, :] = val

        guesspos[i, 0] = sum(xranges[i, :]) / 2

        # Now grab the edgecoefficients

        for j in range(0, deg + 1):
            keyt = "OR" + str(orders[i]).zfill(3) + "_T" + str(j + 1).zfill(1)
            keyb = "OR" + str(orders[i]).zfill(3) + "_B" + str(j + 1).zfill(1)

            edgecoeffs[i, 0, j] = hdul[0].header[keyb]
            edgecoeffs[i, 1, j] = hdul[0].header[keyt]

        # Now determine the guess position y position

        bot = np.polynomial.polynomial.polyval(guesspos[i, 0], edgecoeffs[i, 0, :])
        top = np.polynomial.polynomial.polyval(guesspos[i, 0], edgecoeffs[i, 1, :])

        guesspos[i, 1] = int((bot + top) / 2)

    result.update({"xranges": xranges})
    result.update({"edgecoeffs": edgecoeffs})
    result.update({"guesspos": guesspos})
    hdul.close()

    return result



def read_flat_fits(filename: str):
    """
    To read a pySpextool FITS flat image into memory.

    Parameters
    ----------
    filename : str
        The full path to a pySpextool FITS flat file.

    Returns
    -------
    dict
        'flat' : ndarray
            An (nrows, ncols) flat image array

        'var' : ndarray
            An (nrows, ncols) variance image array

        'bitmask' : ndarray of int
            An (nrows, ncols) bitmask image array.  First bit is set if a
            pixel in the original stack was over the linmax limit.

        'ordermask' : ndarray of int
            An (nrows, ncols) order mask image array.  A pixel is set to its
            order number.  Inter-order pixels are set to zero.

        'ncols' : float
            The number of columns

        'nrows' : float
            The number of rows

        'mode' : str
            The instrument mode name

        'norders' : int
            The number of orders on the image.

        'orders' : ndarray of int
            The orders numbers.  orders[0] is the order number of the order
            nearest the bottom of the image after rotation.

        'edgedeg' : int
            The polynomial degree for the fits to the edge of the order.

        'ps' : float
            The plate scale (arcseconds per pixel).

        'ybuffer' : int
            The number of native pixels from the top and bottom of the slit to
            avoid during the operation.  Useful to account for the fact that
            the drop-off in intensity at the edge of the slit is not a
            heaviside function but rather occurs over a few pixels.

        'slith_pix' : float
            The nominal slit height (pixels).

        'slith_arc' : float
            The slit height (arcseconds).

        'slitw_arc' : float
            The slit width (arcseconds).

        'slitw_pix' : float
            The slit width (pixels).

        'rp' : float
            The nominal resolving power.

        'rotation' : {0, 1, 2, 3, 4, 5, 6, 7}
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

        'edgecoeffs' : ndarray
            An (norders, `edgedeg`+1, 2) array giving the polynomial
            coefficients delineating the top and bottom of each order.
            edgecoeffs[0,0,:] gives the coefficients for the bottom of the
            order closest to the bottom of the image and edgecoeffs[0,1,:]
            gives the coefficients for the top of said order.

        'xranges' : ndarray
            An (norders, 2) array giving the column numbers over which to
            operate.  xranges[0,0] gives the starting column number for the
            order nearest the bottom of the image and xranges[0,1] gives the
            end column number for said order.

        'rms' : list
            An (norders,) list of RMS values for each order.

    """

    #
    # Check parameters
    #

    check_parameter("read_flat_fits", "filename", filename, "str")

    #
    # Read the data
    #

    hdul = fits.open(filename)
    hdul[0].verify("silentfix")

    hdr = hdul[0].header

    flat = idl_rotate(hdul[1].data, hdr["ROTATION"])
    var = idl_rotate(hdul[2].data, hdr["ROTATION"])
    mask = idl_rotate(hdul[3].data, hdr["ROTATION"])
    ordermask = idl_rotate(hdul[4].data, hdr["ROTATION"])

    hdul.close()

    #
    # create flatinfo dictionary and add values
    #

    flatinfo = {"flat": flat}
    flatinfo.update({"var": var})
    flatinfo.update({"bitmask": np.uint8(mask)})

    shape = np.shape(flat)
    flatinfo.update({"ncols": shape[1]})
    flatinfo.update({"nrows": shape[0]})

    flatinfo.update({"mode": hdr["MODE"]})

    norders = hdr["NORDERS"]
    flatinfo.update({"norders": norders})

    orders = hdr["ORDERS"].split(",")
    orders = [int(o) for o in orders]
    flatinfo.update({"orders": np.array(orders, dtype=int)})

    edgedeg = hdr["EDGEDEG"]
    flatinfo.update({"edgedeg": edgedeg})

    flatinfo.update({"ps": hdr["PLTSCALE"]})
    flatinfo.update({"ybuffer": hdr["YBUFFER"]})
    flatinfo.update({"slith_arc": hdr["SLTH_ARC"]})
    flatinfo.update({"slith_pix": hdr["SLTH_PIX"]})
    flatinfo.update({"slitw_arc": hdr["SLTW_ARC"]})
    flatinfo.update({"slitw_pix": hdr["SLTW_PIX"]})
    flatinfo.update({"rp": round(hdr["RP"])})
    flatinfo.update({"rotation": hdr["ROTATION"]})

    # Grab the edge coeffiecients, xranges, and rms values

    edgecoeffs = np.empty([norders, 2, edgedeg])
    xranges = np.empty([norders, 2], dtype=int)
    rms = np.empty([norders])

    for i in range(norders):

        root = "OR" + str(orders[i]).zfill(3)

        for j in range(edgedeg):
            edgecoeffs[i, 0, j] = hdr[root + "_B*"][j]
            edgecoeffs[i, 1, j] = hdr[root + "_T*"][j]

        xranges[i, :] = [int(x) for x in hdr[root + "_XR"].split(",")]

        #  May not have an RMS if it wasn't normalized

        try:

            rms[i] = hdr[root + "RMS"]

        except KeyError:

            rms[i] = np.nan

    flatinfo.update({"edgecoeffs": edgecoeffs})
    flatinfo.update({"xranges": xranges})
    flatinfo.update({"rms": rms})

    flatinfo = add_entry(flatinfo, "bitmask", "after", "ordermask", ordermask)

    return flatinfo




def read_hlines_file(*args:str):

    """
    To load H I wavelengths and line IDs into numpy arrays.

    Parameters
    ----------
    args : str, optional
    If given, the fullname path to the pySpextool HI.dat file.  
    If not given, the default location is used.

    Returns
    -------
    ndarray
        An (nlines,) array of H I wavelengths in microns in vacuo.

    ndarray
        An (nlines,) array of H I latex line IDs.

    ndarray
        An (nlines,) array of H I ASCII line IDs.
     
    """
    
    if len(args) == 0:
        
        fullpath = os.path.join(setup.state["package_path"], "data", "HI.dat")  

    else:

        fullpath = check_file(args[0])
        

    wavelength, latex_lineid, ascii_lineid = np.loadtxt(
        fullpath, 
        comments="#", 
        unpack=True, 
        dtype="str", 
        delimiter="|")


    wavelength = np.array(wavelength).astype(float)
    
    latex_lineid = np.char.strip(latex_lineid)
    ascii_lineid = np.char.strip(ascii_lineid)
    
    return wavelength, latex_lineid, ascii_lineid


def read_instrument_file(
    filename:str):

    """
    To read a Spextool instrument configuration file.  

    Parameters
    ----------
    filename : str
        The fullname path to the Spextool instrument file.

    Returns
    --------
    dict
        Later, when you finalize the pySpextool cal file

    """

    # Read the file into to string arrays

    labels, vals = np.loadtxt(
        filename,
        comments='#',
        delimiter='=',
        unpack=True,
        dtype='str')

    # Strip any edge white spaces from poor formatting of the file

    labels = [value.strip() for value in labels]
    labels = np.array(labels)

    vals = [value.strip() for value in vals]
    vals = np.array(vals)

    # Start the search for each keyword.

    output = {}

    # NINT

    keyword = 'NINT'
    z = _find_keyword(labels, keyword)
    output[keyword] = int(vals[z].item())

    # BADPIXMASK

    keyword = 'BADPIXMASK'
    z = _find_keyword(labels, keyword)
    output[keyword] = vals[z].item()

    # SUFFIX

    keyword = 'SUFFIX'
    z = _find_keyword(labels, keyword)
    output[keyword] = vals[z].item()

    # FITSREADPROGRAM

    keyword = 'READFITS'
    z = _find_keyword(labels, keyword)
    output[keyword] = vals[z].item()

    # LINCORMAX

    keyword = 'LINCORMAX'
    z = _find_keyword(labels, keyword)
    output[keyword] = int(vals[z].item())

    # KEYWORDS

    keyword = 'KEYWORD'
    z = _find_keyword(labels, keyword)

    output['KEYWORDS'] = []
    output['COMBINE_IGNORE_KEYWORDS'] = []
    output['TELLURIC_IGNORE_KEYWORDS'] = []
    output['MERGE_IGNORE_KEYWORDS'] = []
    for value in vals[z]:

        list = value.split(' ')

        output['KEYWORDS'].append(list[0].strip())
        if 'combine' not in list[1::]:

            output['COMBINE_IGNORE_KEYWORDS'].append(list[0].strip())

        if 'telluric' not in list[1::]:

            output['TELLURIC_IGNORE_KEYWORDS'].append(list[0].strip())

        if 'merge' not in list[1::]:

            output['MERGE_IGNORE_KEYWORDS'].append(list[0].strip())


    return output



def read_line_list(filename:str,
                   delta_to_microns:bool=False):
    
    """
    To read a Spextool line list into memory.

    Parameters
    ----------
    filename : str
        The fullpath to a Spextool line list, e.g. "ShortXD_lines.dat".

    Returns
    -------
    dict
        'order_number' : ndarray
            (nlines, ) int array of the order number

        'wavelength' : ndarray
            (nlines, ) str array of the wavelengths (microns).

        'id' : ndarray
            (nlines, ) str array with the line identification.

        'delta_wavelength_left' : ndarray
            (nlines,) float array with the delta_lambda value
            for the lower wavelength of the fit range.

        'delta_wavelength_right' : ndrray
            (nlines, ) float array with the delta_lambda value
            for the upper wavelength of the fit range.

        'fit_type' : ndarray
            (nlines, ) str array giving the type of fit to use.
            "G"=gaussian, "L"=Lorentzian, "C"=centroid

        'num_params' : ndarray
            (nlines, ) int array giving he number of terms in a
            gaussian or lorentzian fit.  see fitpeak1d for details.

    Notes
    -----
    The wavelengths are given in microns and the delta_wavelenths are
    given in Angstroms unless delta_to_microns is set to True.

    """

    #
    # Check parameters
    #

    check_parameter('read_line_list', 'filename', filename, 'str')

    check_parameter('read_line_list', 'delta_to_microns', delta_to_microns,
                    'bool')

    # set up empty lists

    order = []
    swave = []
    lineid = []
    lwin = []
    rwin = []
    fittype = []
    nterms = []

    # Load them in

    f = open(filename, 'r')
    for line in f:

        if line[0] == '#':
            continue

        vals = line.strip().split('|')
        order.append(int(vals[0]))
        swave.append(str(vals[1]).strip())
        lineid.append(str(vals[2]).strip())
        lwin.append(float(vals[3]))
        rwin.append(float(vals[4]))
        fittype.append(str(vals[5]).strip())
        nterms.append(int(vals[6]))

    # Convert to numpy array and dictionary-ify

    lineinfo = {'order': np.array(order), 'wavelength': np.array(swave),
                'id': np.array(lineid),
                'delta_wavelength_left': np.array(lwin),
                'delta_wavelength_right': np.array(rwin),
                'fit_type': np.array(fittype), 'num_parms': np.array(nterms)}

    if delta_to_microns:
        lineinfo['delta_wavelength_left'] = \
            lineinfo['delta_wavelength_left'] / 1e4
        lineinfo['delta_wavelength_right'] = \
            lineinfo['delta_wavelength_right'] / 1e4

    return lineinfo

def read_spectra_fits(file:str):

    """
    To read a pyspextool FITS file and return ndarray and dictionary.

    Parameters
    ----------
        file : str
            The fullpath to a pyspextool spectral FITS file.

    Returns
    -------
        tuple (ndarray, dict)

            tuple(0) : ndarray
                An (norders*napertures, 4, nwavelength) array of spectra.

            tuple(1) : dict

                `'header'` : astropy.io.fits.header.Header

                `'instr'` : str
                    A str giving the name of the instrument

                `'obsmode'` : str
                    A str giving the obseving mode.

                `'norders'` : int
                    An int giving the number of orders.
                
                `'orders'` : ndarray
                    An (norders,) array giving the order numbers.

                `'xunits'` : str
                    A str giving the xunits, e.g. 'um'.
                
                `'yunits'` : str
                    A str giving the yunits, e.g. 'W m-2 um-1'
                
                `'slith_pix'` : int
                    An int giving the nominal slit height in pixels.
                
                `'slith_arc'` : float
                    A float giving the slit height in arcseconds.
                
                `'slitw_pix'` : int
                    An int giving the slit width in pixels.
                
                `'slitw_arc'`: float
                    A float giving the slight width in arcseconds.
                
                `'module'` : str 
                    A str giving the pyspextool module that created the file.
                
                `'history'` : astropy.io.fits.header._HeaderCommentaryCards
                    The astropy header.

                `'wranges'` : list
                    A (norders*naps) list of (2,) arrays giving the minimum 
                    and maximum wavelength value for each order/aperture.

    """

    #
    # Check parameters
    #

    check_parameter('read_spectra_fits', 'file', file, 'str')

    #
    # Read the file
    #

    hdul = fits.open(file)
    hdul[0].verify('silentfix')  # this was needed to correct hdr problems

    spectra = hdul[0].data
    header = hdul[0].header
    hdul.close()
    
    #
    # Check to see if it is a (py)Spextool FITS file.  Assume yes if it has 
    # these three keywords that it is.
    #

    try:

        header['NAPS']
        header['ORDERS']
        header['NORDERS']

    except:

        message = file + ' is not a pySpextool FITS file.'
        raise pySpextoolError(message)

    #
    # Now add minimum information to output dictionary
    #

    val = header['ORDERS'].split(',')
    orders = np.array([int(x) for x in val])

    dictionary = {'astropyheader': header,
                  'napertures': header['NAPS'],
                  'norders': header['NORDERS'],
                  'orders':orders}
    
    #
    # Now add optional things
    #

    # First set up a mapping between FITS keywords and dictionary keys.  

    keys = [('instr', 'INSTR'),
            ('obsmode', 'MODE'),
            ('norders', 'NORDERS'),
            ('xunits', 'XUNITS'),
            ('yunits', 'YUNITS'),
            ('lxunits', 'LXUNITS'),
            ('lyunits', 'LYUNITS'),
            ('lxlabel', 'LXLABEL'),
            ('lylabel', 'LYLABEL'),
            ('slith_pix', 'SLTH_PIX'),
            ('slith_arc', 'SLTH_ARC'),
            ('slitw_pix', 'SLTW_PIX'),
            ('slitw_arc', 'SLTW_ARC'),
            ('module', 'MODULE'),
            ('resolving_power', 'RP'),            
            ('history','HISTORY'),
            ]
            
    # Now go through and search for these FITS keywords.

    for key in keys:

        try:

            dictionary[key[0]] = header[key[1]]

        except:

            dictionary[key[0]] = None

    #
    # Obtain the wavelength ranges of each order/aperture
    #

    wavelength_ranges = []

    for i in range(header['NORDERS']):

        for j in range(header['NAPS']):
            
            idx = i * header['NAPS'] + j
            min = np.nanmin(spectra[idx, 0, :])
            max = np.nanmax(spectra[idx, 0, :])
            
        wavelength_ranges.append(np.array([min, max]))

    dictionary['wranges'] = wavelength_ranges
    
    #
    # return results
    #

    return spectra, dictionary



def read_telluric_file(
    fullpath:str):

    """
    To read a pySpextool MODE_telluric.dat file.

    Parameters
    ----------
    fullpath : str
        The fullname path to the pySpextool MODE_telluric.dat file

    Returns
    --------
    dict
        'VEGAMODEL' : str
            The Vega model subscript.

        'METHOD' : str
            The convolution method, deconvolution or IP.

        'DECONVOLUTION_LINE_ORDER' : int, optional
            If METHOD=deconvolution, the order with the line to deconvolve.

        'DECONVOLUTION_LINE' : float, optional
            If METHOD=deconvolution, the wavelength of the line to deconvolve.

        'DECONVOLUTION_CONTINUUM_RANGE' : tuple, optional
            If METHOD=deconvolution, the wavelength range around the line.

        'DECONVOLUTION_CONTINUUM_FIT_DEGREE' : int, optional
            If METHOD=deconvolution, the polynomial degree of the continuum fit.

        'DECONVOLUTION_LINE_FIT_TYPE' : str {'gaussian', 'lorentzian'}
            If METHOD=deconvolution, the functional form of the line fit.

        'DECONVOLUTION_RVFIT_NFWHM' : int, optional
            If METHOD=deconvolution, the number of FWHM around the line to 
            determine the radial velocity.

        'DECONVOLUTIONN_NFWHM' : int, optional 
            If METHOD=deconvolution, the number of FWHM around the line to 
            deconvolve the line.

        'PIXEL_SHIFT_RANGE=

        'EW_SCALE_INFO': list, optional
            A list of dictionaries with X keys: 

        'TELLURIC_NOISE_INFO : list, optional
            A list of dictionaries with two keys: 'Order Number' : int, 
            and 'Wavelength Range' (2,)


    """

    # Read the file into to string arrays

    labels, vals = np.loadtxt(
        fullpath,
        comments='#',
        delimiter='=',
        unpack=True,
        dtype='str')

    # Strip any edge white spaces from poor formatting of the file

    labels = np.char.strip(labels)
    vals = np.char.strip(vals)

    # Start the search for each keyword.

    output = {}

    keyword = 'TELLURIC_VEGAMODEL'
    z = _find_keyword(labels, keyword)
    output[keyword.lower()] = str(vals[z].item())

    keyword = 'TELLURIC_METHOD'
    z = _find_keyword(labels, keyword)
    output[keyword.lower()] = str(vals[z].item())

    keyword = 'DECONVOLUTION_LINE_ORDER'
    z = _find_keyword(labels, keyword, required=False)
    output[keyword.lower()] = int(vals[z].item()) if z is not None else None

    keyword = 'DECONVOLUTION_LINE'
    z = _find_keyword(labels, keyword, required=False)
    output[keyword.lower()] = float(vals[z].item()) if z is not None else None
    
    keyword = 'DECONVOLUTION_CONTINUUM_FIT_RANGE'
    z = _find_keyword(labels, keyword, required=False)

    output[keyword.lower()] = ast.literal_eval(vals[z].item()) \
        if z is not None else None
    
    keyword = 'DECONVOLUTION_CONTINUUM_FIT_DEGREE'
    z = _find_keyword(labels, keyword, required=False)
    output[keyword.lower()] = int(vals[z].item()) if z is not None else None
    
    keyword = 'DECONVOLUTION_LINE_FIT_TYPE'
    z = _find_keyword(labels, keyword, required=False)
    output[keyword.lower()] = str(vals[z].item()) if z is not None else None
    
    keyword = 'DECONVOLUTION_RVFIT_NFWHM'
    z = _find_keyword(labels, keyword, required=False)

    if z is not None:

        lis = [int(vals[z].item()),int(vals[z].item())]
        output[keyword.lower()] = lis 

    else:

        output[keyword.lower()] = [None,None]
    
    keyword = 'DECONVOLUTION_NFWHM'
    z = _find_keyword(labels, keyword, required=False)
    
    if z is not None:

        lis = [int(vals[z].item()),int(vals[z].item())]
        output[keyword.lower()] = lis 

    else:

        output[keyword.lower()] = [None, None]

    keyword = 'PIXEL_SHIFT_INFO'
    z = _find_keyword(labels, keyword, required=False)
    
    if z is not None:

        dict = {}

        tmp = np.char.strip(vals[z[0]][0].split(':'))
        
        dict['Order Number'] = int(tmp[0])
        dict['Wavelength Range'] = ast.literal_eval(tmp[1])
        
    else:
        
        dict = None

    output[keyword.lower()] = dict

    keyword = 'EW_SCALE_INFO'
    z = _find_keyword(labels, keyword, required=False)

    # Were any changes requested?
    
    if z is None:

        # No.

        fit_info = None

    else:

        # Yes.  Parse the results into a list of dictionaries equivalent 
        # to what the user can pass (eventually)

        nfits = np.size(z)

        # First, read the hydrogen line list

        waves, junk, ascii_hlineids = read_hlines_file()

        # And now start the parsing.

        all = []
        for i in range(nfits):

            dict = {}
            tmp = np.char.strip(vals[z[0]][i].split(':'))            

            dict['Order Number'] = int(tmp[0])
            dict['Fit Range'] = ast.literal_eval(tmp[1])
            dict['Line IDs'] = ast.literal_eval(tmp[2])
            idx = np.in1d(ascii_hlineids, np.array(dict['Line IDs']))
            dict['Lines'] = list(waves[idx])
            dict['Poly Degree'] = int(tmp[3])
            dict['Fit Tolerance'] = float(tmp[4])

            all.append(dict)

        # Now do the conversion to the code inputs

        orders = np.array([a['Order Number'] for a in all])
        unique_orders = np.unique(orders)
        
        by_order = []

        for order in list(unique_orders):

            z = np.where(order == orders)[0]
            tmp = []

            for idx in list(z):
                
                all[idx].pop("Order Number")
                tmp.append(all[idx])

            by_order.append(tmp)
            
        fit_info = {'Order Numbers':list(unique_orders),
                    'Fits':by_order}

    output[keyword.lower()] = fit_info

    keyword = 'TELLURIC_NOISE_INFO'
    z = _find_keyword(labels, 
        keyword, 
        required=False)
    
    if z is not None:


        result = []
        for i in range(np.size(z)):

            dict = {}
            tmp = np.char.strip(vals[z[0]][i].split(':'))

            dict['Order Number'] = int(tmp[0])
            dict['Wavelength Range'] = ast.literal_eval(tmp[1])

            result.append(dict)
    else:

        result = None
    
    output[keyword.lower()] = result

    return output

def read_wavecal_file(
        file:str):

    """
    To read a pySpextool wavecal calibration file.

    Parameters
    ----------
    file : str
        The fullpath to a calibration file.

        Typically, the file will end in "_wavecalinfo.fits".

    Returns
    -------
    dict
        `'spectra'` : ndarray
            (4,nwave) flat array where:

            spectra[0,:] = wave
            spectra[1,:] = ''flux''
            spectra[2,:] = uncertainty
            spectra[3,:] = bit-set mask

        `'norders'` : int
            The number of orders

        `'orders'` : ndarray of int
            (norders,) int array of the order numbers.  By Spextool convention,
            orders[0] is the order closest to the bottom of the array.

        `'wcaltype'` : str
            '1D' - A single spectrum where wavelength aligns with the columns
                   of the array.
            '1DXD' - Cross-dispersed spectra where wavelength aligns with the
                   columns of the array.
            '2D' - A single spectrum where wavelength does not align with
                   the columns of the array.
            '2DXD' - Cross-dispersed spectra where wavelength does not align
                   with the columns of the array.

        `'arctype'`: str
            'on' - Images taken with lights "on"
            'on-off' - Images taken with lights "on" and "off"    

        `'arcorders'` : ndarray of int
            An array of order numbers to grab from the "arc" image.

        `'skyorders'` : ndarray of int
            An array of order numbers to grab from the "sky" image.
    
        ''linelist'` : str
            The name of the file with the line list.

        `'xranges'` : numpy.ndarray
            An (norders,2) array giving the column numbers over which to
            operate.  xranges[0,0] gives the starting column number for the
            order nearest the bottom of the image and xranges[0,1] gives
            the end column number for said order.

        `"apradius"` : float
            The extraction aperture radius (in arcseconds).

        `"xcororder"` : int
            The order number to be used for the cross-correlation.

        `"dispdeg"` : int
            The polynomial order for the pixel-to-wavelength coefficients.

        if `wcaltype`== '1DXD'

        `"ordrdeg"` : int, optional
            If `"wcaltype" == '1DXD', the polynomial order for the
            2D pixel-to-wavelength coefficients.

        `"p2wcoeffs"` : numpy.ndarray
            Float array of the polynomial coefficients to convert a pixel
            number to a wavelength.

        `"homeorder"` : int
            The order the other orders are scaled to for the fit.

        `"wavefmt"` : str
            The format string for wavelengths.

        `"spatfmt"` : str
            The format string for spatial angles.

    """

    #
    # Check the parameters
    #

    check_parameter('read_wavecal_file', 'file', file, 'str')

    # Open the file
    try:
        hdul = fits.open(file)
    except OSError as e:
        msg = (
            f"Could not open the wavecal file:  {file} \n"
            "Please check that the file downloaded from Git LFS properly. "
            "It should be 3-30 MB. Try `git lfs pull` or"
            "download directly from <URL TBD>"
        )
        logger.error(msg)
        raise e

    # Store the spectrum
    spectra = hdul[0].data
    if spectra.ndim == 2:
        spectra = np.expand_dims(spectra, 0)

    result = {'spectra': spectra}

    # Clean the header and grab important keywords

    hdul[0].verify('silentfix')  # this was needed for to correct hdr problems

    norders = hdul[0].header['NORDERS']
    result.update({'norders': norders})

    val = hdul[0].header['ORDERS'].split(',')
    orders = np.array([int(x) for x in val])
    result.update({'orders': orders})

    wcaltype = hdul[0].header['WCALTYPE']
    result.update({'wcaltype': wcaltype.strip()})

    arctype = hdul[0].header['ARCTYPE']
    result.update({'arctype': arctype.strip()})    

    val = hdul[0].header['ARCORDRS'].split(',')
    arcorders = np.array([int(x) for x in val])
    result.update({'arcorders': arcorders})

    val = hdul[0].header['SKYORDRS'].strip()
    if val == '':

        result.update({'skyorders': []})        

    else:

        val = hdul[0].header['SKYORDRS'].split(',')
        skyorders = np.array([int(x) for x in val])
        result.update({'skyorders': skyorders})        

        
    slits = hdul[0].header['SLITS'].split(',')
    slits = np.array([float(x) for x in slits])
    result.update({'slits': slits})

    usestored = hdul[0].header['USESTORE'].split(',')
    usestored = np.array([eval(x) for x in usestored])
    result.update({'usestored': usestored})

    linelist = hdul[0].header['LINELIST']
    result.update({'linelist': linelist.strip()})

    xranges = np.empty((norders, 2), dtype=int)

    for i in range(norders):
        val = hdul[0].header['OR' + str(orders[i]).zfill(3) + '_XR'].split(',')
        val = [int(x) for x in val]
        xranges[i, :] = val

    result.update({'xranges': xranges})

    val = hdul[0].header['EXTAP']
    result.update({'apradius': val})

    # Get the cross correlation spectrum

    xcororder = hdul[0].header['XCORORDR']
    result.update({'xcororder': xcororder})

    z = orders == xcororder
    xcorspec = np.squeeze(spectra[z, :, :])
    xcorspec[0, :] = np.arange(np.squeeze(xranges[z, 0]),
                               np.squeeze(xranges[z, 1]) + 1)

    result.update({'xcorspec': xcorspec})

    val = hdul[0].header['NLINES']
    result.update({'nlines': val})

    val = hdul[0].header['NGOOD']
    result.update({'ngood': val})

    val = hdul[0].header['NBAD']
    result.update({'nbad': val})

    val = hdul[0].header['RMS']
    result.update({'rms': val})

    dispdeg = hdul[0].header['DISPDEG']
    result.update({'dispdeg': dispdeg})

    if wcaltype == '1dxd':

        val = hdul[0].header['HOMEORDR']
        result.update({'homeorder': val})

        ordrdeg = hdul[0].header['ORDRDEG']
        result.update({'ordrdeg': ordrdeg})

        ncoeffs = (dispdeg + 1) * (ordrdeg + 1)

    elif wcaltype == '1d':

        ncoeffs = (dispdeg + 1)

    # Now get the pixel to wavelength coefficients

    p2wcoeffs = np.empty(ncoeffs)

    for i in range(ncoeffs):
        key = 'P2W_C' + str(i).zfill(2)
        p2wcoeffs[i] = hdul[0].header[key]

    result.update({'coeffs': p2wcoeffs})

    # Get the covariance matrix

    p2wcovar = np.empty((ncoeffs, ncoeffs))
    for i in range(ncoeffs):

        for j in range(ncoeffs):
            key = 'COV_' + str(i).zfill(2) + str(j).zfill(2)
            p2wcovar[j, i] = hdul[0].header[key]

    result.update({'covar': p2wcovar})

    val = hdul[0].header['WAVEFMT']
    result.update({'wavefmt': val.strip()})

    val = hdul[0].header['SPATFMT']
    result.update({'spatfmt': val.strip()})

    hdul.close()

    return result



def read_wavecal_fits(
        fullpath:str,
        rotate:bool=True):

    """
    Reads a pyspextool "wavecal" calibration FITS file.

    Parameters
    ----------
    fullpath : str
        The fullpath to a pySpextool wavecal file.

    rotate : {True, False}
        Set to True to rotate the images give the ROTATION keyword.
    
    Returns
    -------
    dict
       
    """

    #
    # Check the parameters
    #

    check_parameter('read_wavecal_fits', 'fullpath', fullpath, 'str')

    check_parameter('read_wavecal_fits', 'rotate', rotate, 'bool')    

    #
    # Read the data 
    #

    hdul = fits.open(fullpath)
    hdul[0].verify('silentfix')

    hdr = hdul[0].header

    if rotate is True:

        rotation = hdr['ROTATION']

    else:

        rotation = 0

    wavecal = idl_rotate(hdul[1].data, rotation)
    spatcal = idl_rotate(hdul[2].data, rotation)


    orders = hdr['ORDERS'].split(',')
    orders = np.array([int(o) for o in orders])
    
    # Grab the indices

    indices = []

    for i in range(hdr['NORDERS']):
        tmp = hdul[i + 3].data
        x = tmp[0, 0, 1:]
        y = tmp[0, 1:, 0]
        xidx = tmp[0, 1:, 1:]
        yidx = tmp[1, 1:, 1:]

        indices.append({'order':orders[i], 'w': x, 'a': y, 'xidx': xidx,
                        'yidx': yidx})

    hdul.close()

    #
    # Now create the wavecalinfo dictionary
    #

    wavecalinfo = {'wavecal': wavecal}
    wavecalinfo.update({'spatcal': spatcal})
    wavecalinfo.update({'rectindices': indices})

    # Do the header info

    wavecalinfo.update({'flatfile': hdr['FLATFILE']})
    wavecalinfo.update({'rotation': hdr['ROTATION']})
    wavecalinfo.update({'norders': hdr['NORDERS']})
    wavecalinfo.update({'orders': hdr['ORDERS']})
    wavecalinfo.update({'exttype': hdr['EXTTYPE']})
    wavecalinfo.update({'wctype': hdr['WCTYPE']})
    wavecalinfo.update({'dispdeg': hdr['DISPDEG']})

    if wavecalinfo['wctype'] in ['1DXD', '2DXD']:

        wavecalinfo.update({'orderdeg': hdr['ORDRDEG']})
        wavecalinfo.update({'homeorder': hdr['HOMEORDR']})

        ncoeffs = (hdr['ORDRDEG'] + 1) * (hdr['DISPDEG'] + 1)

    else:

        ncoeffs = hdr['DISPDEG'] + 1

    wavecalinfo.update({'rms': hdr['RMS']})
    wavecalinfo.update({'nlines': hdr['NLINES']})
    wavecalinfo.update({'ngood': hdr['NGOOD']})
    wavecalinfo.update({'nbad': hdr['NGOOD']})
    wavecalinfo.update({'stored': hdr['STORED']})
    wavecalinfo.update({'version': hdr['VERSION']})

    # Get the xranges, coeffs, and covariance matrix

    xranges = np.empty([hdr['NORDERS'], 2], dtype=int)
    coeffs = np.empty(ncoeffs, dtype=float)
    covar = np.empty([ncoeffs, ncoeffs], dtype=float)

    for i in range(hdr['NORDERS']):

        name = 'OR' + str(orders[i]).zfill(3) + '_XR'
        xranges[i, :] = [int(x) for x in hdr[name].split(',')]

    wavecalinfo.update({'xranges':xranges})
                                                      
    for i in range(ncoeffs):
        name = 'COEFF_' + str(i).zfill(2)
        coeffs[i] = hdr[name]

    for i in range(ncoeffs):

        for j in range(ncoeffs):
            name = 'COV_' + str(i).zfill(2) + str(j).zfill(2)
            covar[j, i] = hdr[name]

    wavecalinfo.update({'coefficients':coeffs})
    wavecalinfo.update({'covariance':covar})                           

                           
    return wavecalinfo




def _find_keyword(
    labels:npt.ArrayLike,
    keyword:str,
    required:bool=True):

    """



    """

    z = np.where(labels == keyword)
    if np.size(z):

        return z

    else:

        if required is True:

            message = 'Keyword '+keyword+' required and not found.'
            raise pySpextoolError(message)
        
        else:

            return None
