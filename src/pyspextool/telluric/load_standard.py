from pyspextool import config as setup
from pyspextool.telluric import config 
import logging
import numpy as np
import numpy.typing as npt
import os
from astropy.io import fits

from pyspextool.io.check import check_parameter
from pyspextool.io.files import make_full_path
from pyspextool.io import toml
from pyspextool.io import read
from pyspextool.io.query_simbad import query_simbad
from pyspextool.io.read import read_spectra_fits
from pyspextool.io.sptype2teff import sptype2teff
from pyspextool.io.load_atmosphere import load_atmosphere
from pyspextool.pyspextoolerror import pySpextoolError
from pyspextool.utils.interpolate import linear_interp1d
from pyspextool.setup_utils import mishu # pooch class for caching files

logger = logging.getLogger("pyspextool")

def load_standard(
    standardfile_fullname: str,
    standard_info: list | str | dict,
    outputfile_rootname: str,
    correction_type: str = None,
    verbose: bool = None,
)->None:

    """
    Loads standard spectra and ancillary things.

    Parameters
    ----------
    standardfile_fullname : str
        The full file name (including the suffix '.fits') of the pySpextool 
        FITS file containing the standard spectra.

    standard_info : str, list, dict

        If a string is passed, it is assumed to be the name of the standard.
        SIMBAD is queried for the spectral type and B- and V-band magnitudes.

        If a list is passed, it is assumed to contain the coordinates of the
        standard.  standard_info[0] = RA, standard_info[1] = Dec.  Each element
        of the list is a string which gives the sexigesimal coordidates,
        separated by a either a ' ', :, or h/m/s, d/m/s.  SIMBAD is then
        queried for the id, spectral type, and B- and V-band magnitudes.

        If a dict is passed, it is assumed to contain a dictionary with the
        standard star information.

        `"id"` : str
            The name of the standard.

        `"sptype"` : str
            The standard star spectral type.

        `"bmag"` : int or float
            The standard star B-band magnitude

        `"vmag"` : int or float
            The standard star V-band magnitude.

    outputfile_rootname : str
        A string giving the root of the output file name, e.g. 'Wolf359'.

    correction_type : {'A0 V', 'reflectence', 'basic'}
        The type of telluric correction requested.
        type = 'A0 V' -> standard correction using an A0 V standard star
        type = 'reflectence' -> ratio the object and standard.
        type = 'basic' -> ratio the object and standard and multiply by a
               Planck function of the appropriate temperature.

    verbose : {None, True, False}
        Set to None to default to the user or package .toml value.
        Set to True to report updates to the command line.
        Set to False to not report updates to the command line.

    Returns
    -------

    """

    #
    # Do standard checks
    #

    # Check the parameters

    # fmt: off

    check_parameter("load_standard", "standardfile_fullname", 
                    standardfile_fullname, "str")

    check_parameter("load_standard", "standard_info", 
                    standard_info,  ["str", "list", "dict"])

    check_parameter("load_standard", "outputfile_rootnamn", 
                    outputfile_rootname, "str")

    check_parameter("load_standard", "correction_type", 
                    correction_type, ["str","NoneType"],
                    possible_values=
                    setup.state["telluric_correctiontypes"].append(None))

    check_parameter("load_standard", "verbose", 
                    verbose, ["NoneType", "bool"])

    # fmt: on

    # Check user inputs against defaults

    parms = toml.compare_user2toml(
        setup.state['toml_parameters'],
        {'setup.verbose':verbose},
        {'telluric.telluric.correction_type':correction_type},
    )


    #
    # Clear the config.state 
    #

    config.state.clear()

    config.state["standardfile_fullname"] = standardfile_fullname
    config.state["standard_info"] = standard_info
    config.state["telluric_outputfile_rootname"] = outputfile_rootname
    config.state["correction_type"] = parms["correction_type"].replace(" ", "")

    #
    # Load and store the standard file.
    #

    logging.info(" Loading the standard spectrum.")

    fullpath = make_full_path(
        setup.state["proc_path"], 
        config.state["standardfile_fullname"], 
        exist=True)

    spectra, pars = read_spectra_fits(fullpath)

    # Ensure the standard has only one aperture.

    if pars["napertures"] != 1:

        message = "The standard must have one aperture."
        raise pySpextoolError(message)

    # Store results and useful information

    config.state['standard_spectra'] = spectra
    config.state['standard_dictionary'] = pars
    config.state['standard_astropyheader'] = pars['astropyheader']
    config.state["slitw_pix"] = pars["slitw_pix"]
    config.state["resolving_power"] = pars["resolving_power"]
    config.state["standard_orders"] = pars["orders"]
    config.state["latex_xlabel"] = pars["lxlabel"]
    config.state["instrument_mode"] = pars["obsmode"]
    config.state["standard_norders"] = pars["norders"]
    
    # Compute the minimum and maximum wavelengths for each standard order 
    #(This may go away eventually once you implement mikeline_convolve).
    
    wavelength_ranges = []

    for i in range(pars["norders"]):

        # Do min max first

        min = np.nanmin(spectra[i, 0, :])
        max = np.nanmax(spectra[i, 0, :])

        wavelength_ranges.append(np.array([min, max]))

    # Store the results

    config.state["standard_wavelengthranges"] = wavelength_ranges
    
    #
    # Load and store the standard's B mag, V mag, and effective temperature.
    #

    result = query_simbad(standard_info)

    config.state['standard_name'] = result['name']
    config.state['standard_sptype'] = result['sptype']
    config.state['standard_vmag'] = result['vmag']
    config.state['standard_bmag'] = result['bmag']
    config.state['standard_teff'] = sptype2teff(result['sptype'])

    # Set default things

    config.state['standard_rv'] = 0.0
    config.state['model_pixelshift'] = 0.0

    #
    # Load and store the hydrogen lines
    #
    
    result = read.read_hlines_file()

    config.state["H_wavelengths"] = result[0]
    config.state["H_latex_ids"] = result[1]
    config.state["H_ascii_ids"] = result[1]
    
    #
    # Load the IP coefficients for the specific slit
    #

    file = os.path.join(setup.state["instrument_path"], "IP_coefficients.dat")

    # Read the file

    slitw_arc, c0, c1, c2 = np.loadtxt(file, comments="#", unpack=True)

    # Find the right slit width and store the coefficients

    z = np.where(slitw_arc == pars["slitw_arc"])[0]

    ip_coefficients = np.squeeze(np.array((c0[z], c1[z], c2[z])))

    config.state["ip_coefficients"] = ip_coefficients

    #
    # Load and store the atmospheric transmission
    #

    atmospheric_transmission = np.copy(spectra)
    wavelengths, transmission = load_atmosphere(pars['resolving_power'])

    for i in range(pars['norders']):

        atmosphere = linear_interp1d(wavelengths, transmission, spectra[i, 0, :])
        atmospheric_transmission[i, 1, :] = atmosphere

    config.state["atmospheric_transmission"] = atmospheric_transmission

    #
    # Get and store the mode telluric information
    #

    fullpath = os.path.join(setup.state["instrument_path"], 
        config.state["instrument_mode"]+"_telluric.dat")

    result = read.read_telluric_file(fullpath)
    keys = list(result.keys())
    vals = list(result.values())


    for i in range(len(keys)):

        config.state[keys[i]] = vals[i]

    #
    # Get and store the Vega model 
    #

    root = "Vega" + config.state["telluric_vegamodel"] + ".fits"
        
    fullpath = mishu.fetch(root)

    hdul = fits.open(fullpath)
    data = hdul[1].data

    hdul.close()

    # Store the results

    config.state["vega_wavelength"] = data["wavelength"]
    config.state["vega_fluxdensity"] = data["flux density"]
    config.state["vega_continuum"] = data["continuum flux density"]
    config.state["vega_fitted_continuum"] = data["fitted continuum flux density"]

    normalized = data["flux density"] / data["continuum flux density"]

    config.state["vega_normalized_fluxdensity"] = normalized

    # Create the output dictionary

#    output = {}
#    
#    output["vega_wavelength"] = data["wavelength"]
#    output["vega_fluxdensity"] = data["flux density"]
#    output["vega_continuum"] = data["continuum flux density"]
#    output["vega_fitted_continuum"] = data["fitted continuum flux density"]
#    output["vega_normalized_fluxdensity"] = normalized

    #
    # Set the done variables
    #

    config.state["load_done"] = True
    config.state["normalize_done"] = False
    config.state["rv_done"] = False
    config.state["kernel_done"] = False

