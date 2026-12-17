import copy
import logging

from pyspextool import config as setup
from pyspextool.telluric import config
from pyspextool.pyspextoolerror import pySpextoolError
from pyspextool.io.check import check_parameter
from pyspextool.io import toml
from pyspextool.utils.units import convert_fluxdensity
from pyspextool.utils.irplanck import irplanck
from pyspextool.telluric.core import make_telluric_spectrum


def make_telluric_spectra(
    correctedintensity_units: str = None, 
    verbose: bool = True,
) -> None:
    """
    To create telluric correction spectra.

    Parameters
    ----------
    corrected_units : str, default None
        Set to None to default to the user or package .toml value.

    verbose : {None, True, False}
        Set to None to default to the user or package .toml value.
        Set to True to report updates to the command line.
        Set to False to not report updates to the command line.

    Returns
    -------
    None

    """

    #
    # Do standard checks
    #

    if (
        config.state["telluric_method"] == "deconvolution"
        and config.state["correction_type"] == "A0 V"
    ):
        if config.state["kernel_done"] is False:
            message = "The kernels have not been created.  Please run '\
            'make_kernels.py."
            raise pySpextoolError(message)

    else:
        if config.state["load_done"] is False:
            message = "The spectra have not been loaded.  Please run '\
            'load_spectra.py."
            raise pySpextoolError(message)

    #
    # Check parameters
    #

    # fmt: off

    check_parameter('make_telluric_spectra', 'correctedintensity_units',
                    correctedintensity_units, ['NoneType','str'],
                    possible_values=setup.state['units'].append(None))    

    check_parameter('make_telluric_spectra', 'verbose',
                    verbose, ['NoneType','bool'])

    # fmt:on

    # Check user inputs against defaults

    parms = toml.compare_user2toml(
        setup.state["toml_parameters"],
        {"setup.verbose": verbose},
        {"telluric.telluric.correctedintensity_units":correctedintensity_units},
    )

    logging.info(" Making telluric correction spectra.")

    config.state["correctedintensity_units"] = parms["correctedintensity_units"]

    telluric_spectra = copy.deepcopy(config.state["standard_spectra"])

    #
    # Operate based on the correction type: A0 V, basic, reflectance
    #

    model_spectra = copy.deepcopy(config.state["standard_spectra"])
    model_spectra[:, 1, :] = 1.0
    model_spectra[:, 2, :] = 1.0
    model_spectra[:, 3, :] = 0

    #
    # A0 V correction
    #

    if config.state["correction_type"] == "A0V":
        # Loop over each order and create the telluric spectrum

        for i in range(config.state["standard_norders"]):
            result = make_telluric_spectrum(
                config.state["standard_spectra"][i, 0, :],
                config.state["standard_spectra"][i, 1, :],
                config.state["standard_spectra"][i, 2, :],
                config.state["standard_rv"],
                config.state["standard_bmag"],
                config.state["standard_vmag"],
                config.state["vega_wavelength"],
                config.state["vega_fluxdensity"],
                config.state["vega_continuum"],
                config.state["vega_fitted_continuum"],
                config.state["kernel"],
                config.state["model_pixelshift"],
                config.state["control_points"][i][0],
                config.state["control_points"][i][2],
                int(config.state["standard_orders"][i]),
                intensity_unit=config.state["correctedintensity_units"],
            )

            # Store results

            telluric_spectra[i, 1, :] = result[0]
            telluric_spectra[i, 2, :] = result[1]
            model_spectra[i, 1, :] = result[2]

    #
    # Basic correction
    #

    if config.state["correction_type"] == "basic":

        for i in range(config.state["standard_norders"]):
            standard_wavelength = config.state["standard_spectra"][i, 0, :]
            standard_fluxdensity = config.state["standard_spectra"][i, 1, :]
            standard_uncertainty = config.state["standard_spectra"][i, 2, :]

            telluric_spectrum = 1 / standard_fluxdensity
            telluric_unc = 1 / standard_fluxdensity**2 * standard_uncertainty

            # Flux calibrate using a Planck function

            planck_atzlambda = irplanck(
                setup.state["vega_zlambda"], config.state["standard_teff"]
            )

            dmag = config.state["standard_vmag"] + setup.state["vega_zmag"]
            scale = (
                setup.state["vega_zfd"]
                * 10 ** (-0.4 * (dmag))
                / planck_atzlambda
            )

            planck = (
                irplanck(standard_wavelength, config.state["standard_teff"])
                * scale
            )

            telluric_spectrum *= planck
            telluric_unc *= planck

            #
            # Change units to those requested by the user
            #

            flux = convert_fluxdensity(
                standard_wavelength,
                telluric_spectrum,
                "um",
                "erg s-1 cm-2 A-1",
                parms["correctedintensity_units"],
            )

            unc = convert_fluxdensity(
                standard_wavelength,
                telluric_unc,
                "um",
                "erg s-1 cm-2 A-1",
                parms["correctedintensity_units"],
            )

            planck = convert_fluxdensity(
                standard_wavelength,
                planck,
                "um",
                "erg s-1 cm-2 A-1",
                parms["correctedintensity_units"],
            )

            # Updates labels

            telluric_spectra[i, 1, :] = flux
            telluric_spectra[i, 2, :] = unc
            model_spectra[i, 1, :] = planck

    #
    # Reflectance correction
    #

    if config.state["correction_type"] == "reflectance":
        config.state["correctedintensity_units"] == "reflectance"

        vega_spectra = copy.deepcopy(config.state["standard_spectra"])
        vega_spectra[:, 1, :] = 1.0
        vega_spectra[:, 2, :] = 1.0
        vega_spectra[:, 3, :] = 0

        for i in range(config.state["standard_norders"]):
            standard_fluxdensity = config.state["standard_spectra"][i, 1, :]
            standard_uncertainty = config.state["standard_spectra"][i, 2, :]

            telluric_spectra[i, 1, :] = 1 / standard_fluxdensity
            telluric_spectra[i, 2, :] = (
                1 / standard_fluxdensity**2 * standard_uncertainty
            )

    #
    # Store the results.
    #
    
    config.state["model_spectra"] = model_spectra
    config.state["rawtc_spectra"] = telluric_spectra

    config.state["make_done"] = True
