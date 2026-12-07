from pyspextool import config as setup
from pyspextool.telluric import config
import logging

from pyspextool.io.check import check_parameter
from pyspextool.io import toml
from pyspextool.telluric.load_standard import load_standard
from pyspextool.telluric.normalize_line import normalize_line
from pyspextool.telluric.measure_radialvelocity import measure_radialvelocity
from pyspextool.telluric.make_kernel import make_kernel
from pyspextool.telluric.adjust_ews import adjust_ews
from pyspextool.telluric.make_telluric_spectra import make_telluric_spectra
from pyspextool.telluric.write_telluric_spectra import write_telluric_spectra


def make_correction_spectra(
    standardfile_fullname: str,
    standard_info: list | str | dict,
    outputfile_rootname: str,
    correction_type: str = None,
    correctedintensity_units: str = None,
    write_model_spectra: bool = None,
    skip_adjust_ews: bool = None,
    verbose: bool = None,
    qa_show: bool = None,
    qa_showscale: float = None,
    qa_showblock: bool = None,
    qa_write: bool = None,
):
    """
    To create a "telluric correction" spectra and write a FITS file to disk.

    Parameters
    ----------
    standardfile_fullname : str
        The name of the pySpextool FITS file containing the standard star
        spectra.

    standard_info : str, list, dict
        If a string is passed, it is assumed to be the name of the standard.
        SIMBAD is queried for the spectral type and B- and V-band magnitudes.

        If a list is passed, it is assumed to contain the coordinates of the
        standard.  standard_info[0] = RA, standard_info[1] = Dec.  Each element
        is a string which gives the sexigesimal coordidates, separated by a
        blank space, :, or hms, dms.  SIMBAD is then queried for the id,
        spectral type, and B- and V-band magnitudes.

        If a dict is passed, it is assumed to contain the standard information.

        `"id"` : str
            The name of the standard.

        `"sptype"` : str
            The standard star spectral type.

        `"bmag"` : int or float
            The standard star B-band magnitude

        `"vmag"` : int or float
            The standard star V-band magnitude.

    outputfile_rootname : str
        The output file name sans the suffix, e.g. 'Wolf359'.

    correction_type : {'None', 'A0 V', 'reflectance', 'basic'}
        The type of telluric correction requested.

        type = None -> default to the user or package .toml value.
        type = 'A0 V' -> standard correction using an A0 V standard star
        type = 'reflectance' -> ratio the object and standard.
        type = 'basic' -> ratio the object and standard and multiply by a
               Planck function of the appropriate temperature.

    correctedintensity_units : {None, 'W m-2 um-1', 'erg s-1 cm-2 A-1', 'W m-2 Hz-1',
                    'ergs s-1 cm-2 Hz-1', 'Jy', 'mJy', 'uJy'}
        The flux density units of the output.

        If None -> default to the user or package .toml value.
        If `correction_type`=`reflectance`, this has no effect.

    write_model_spectra : {None, False, True}
        Set to None to default to the user or package .toml value.
        Set to True to write model spectra to disk.
        Set to False to not write model spectra to disk.

    skip_adjust_ews : {None, True, False}
        Set to None to default to the user or package .toml value.
        Set to True to adjust EWs.
        Set to False to not adjust EWs.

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
        the plot window.  This does NOT affect plots written
        to disk.

        Set to None to default to the user or package .toml value.

    Returns
    -------
    None
        Writes pyspextool FITS file(s) to disk.

    """

    #
    # Do standard checks
    #

    # Check the parameters and keywords

    # fmt:off

    check_parameter('make_correction_spectra', 'standardfile_fullname', 
                    standardfile_fullname, 'str')

    check_parameter('make_correction_spectra', 'standard_info', 
                    standard_info, ['str','list','dict'])
        
    check_parameter('make_correction_spectra', 'outputfile_rootname', 
                    outputfile_rootname, 'str')

    check_parameter('make_correction_spectra', 'correction_type', 
                    correction_type, ['str','NoneType'], 
                    possible_values=setup.state['telluric_correctiontypes'].append(None))

    check_parameter('make_correction_spectra', 'write_model_spectra',
                    write_model_spectra, ['bool','NoneType'])

    check_parameter('make_correction_spectra', 'correctedintensity_units', 
                    correctedintensity_units, ['str','NoneType'])

    check_parameter('make_correction_spectra', 'skip_adjust_ews', 
                    skip_adjust_ews, ['NoneType', 'bool'])

    check_parameter('make_correction_spectra', 'verbose', 
                    verbose, ['NoneType', 'bool'])

    check_parameter('make_correction_spectra', 'qa_write', 
                    qa_write, ['NoneType', 'bool'])

    check_parameter('make_correction_spectra', 'qa_show', 
                    qa_show, ['NoneType', 'bool'])

    check_parameter('make_correction_spectra', 'qa_showscale', 
                    qa_showscale, ['int', 'float', 'NoneType'])

    check_parameter('make_correction_spectra', 'qa_showblock', 
                    qa_showblock, ['NoneType', 'bool'])

    # fmt:on

    # Check user inputs against defaults

    parms = toml.compare_user2toml(
        setup.state["toml_parameters"],
        {"setup.verbose": verbose},
        {"setup.qa_show": qa_show},
        {"setup.qa_write": qa_write},
        {"setup.qa_showscale": qa_showscale},
        {"setup.qa_showblock": qa_showblock},
        {"telluric.telluric.correction_type": correction_type},
        {"telluric.telluric.correctedintensity_units":correctedintensity_units},
        {"telluric.telluric.write_model_spectra": write_model_spectra},
        {"telluric.telluric.skip_adjust_ews": skip_adjust_ews},
    )

    #
    # Log the process
    #

    logging.info(" Telluric Correction\n--------------------------\n")

    #
    # Load and store the standard spectra
    #

    load_standard(
        standardfile_fullname,
        standard_info,
        outputfile_rootname,
        correction_type=parms["correction_type"],
        verbose=parms["verbose"],
    )

    #
    # Are we doing a solar system object?
    #

    output = {}

    if parms["correction_type"].replace(' ','') == "reflectance":
        parms['correctedintensity_units'] = "reflectance"

    if parms["correction_type"].replace(' ','') == "A0V":
        # No.  Do we need to deconvolve?

        if config.state["telluric_method"] == "deconvolution":
            # Yes.  Prepare line

            tmp = normalize_line(
                verbose=parms["verbose"],
                qa_show=parms["qa_show"],
                qa_showscale=parms["qa_showscale"],
                qa_showblock=parms["qa_showblock"],
                qa_write=parms["qa_write"],
            )

            output = output | tmp

            # Measure radial velocity

            tmp = measure_radialvelocity(
                verbose=parms["verbose"],
                qa_show=parms["qa_show"],
                qa_showscale=parms["qa_showscale"],
                qa_showblock=parms["qa_showblock"],
                qa_write=parms["qa_write"],
            )

            output = output | tmp

        #
        # Build the kernel
        #

        tmp = make_kernel(
            verbose=parms["verbose"],
            qa_show=parms["qa_show"],
            qa_showscale=parms["qa_showscale"],
            qa_showblock=parms["qa_showblock"],
            qa_write=parms["qa_write"],
        )

        output = output | tmp

        #
        # Get EW scales
        #

        if parms["skip_adjust_ews"] is False:
            tmp = adjust_ews(
                verbose=parms["verbose"],
                qa_show=parms["qa_show"],
                qa_showscale=parms["qa_showscale"],
                qa_showblock=parms["qa_showblock"],
                qa_write=parms["qa_write"],
            )

            output = output | tmp

    #
    # Make the telluric correction spectra
    #

    tmp = make_telluric_spectra(
        correctedintensity_units=parms['correctedintensity_units'], 
        verbose=parms["verbose"],
    )
    
    #
    # Write the results to disk
    #

    tmp = write_telluric_spectra(
        write_model_spectra=parms["write_model_spectra"],
        verbose=parms["verbose"],
        qa_show=parms["qa_show"],
        qa_showscale=parms["qa_showscale"],
        qa_showblock=parms["qa_showblock"],
        qa_write=parms["qa_write"],
    )

    output = output | tmp

    return output
