import logging

from pyspextool import config as setup
from pyspextool.io.check import check_parameter
from pyspextool.io import toml
from pyspextool.telluric.make_correction_spectra import make_correction_spectra
from pyspextool.telluric.correct_spectra import correct_spectra

logging.basicConfig(format="%(levelname)s:%(message)s", level=logging.INFO)
logging.basicConfig(format="%(levelname)s:%(message)s", level=logging.DEBUG)


def telluric(
    objectfiles: str | list,
    standardfile_fullname: str,
    standard_info: list | str | dict,
    correctionfile_rootname: str,
    correctedfiles: str,
    correction_type: str = None,
    correctedintensity_units: str = None,
    user_shiftranges: list = None,
    write_model_spectra: bool = None,
    skip_adjust_ews: bool = None,
    verbose: bool = None,
    qa_show: bool = None,
    qa_showscale: float = None,
    qa_showblock: bool = None,
    qa_write: bool = None,
):
    """
    To correct spectra for telluric absorption and flux calibrate.


    Parameters
    ----------
    objectfiles : str or list
        If type is str, then a comma-separated string of full pyspextool
        file names, e.g. 'spc00001.a.fits, spc00002.b.fits' or a single
        file 'spc00001.a.fits'

        If type is list, then a two-element list where
        files[0] is a string giving the perfix.
        files[1] is a string giving the index numbers of the files.

        e.g. ['spectra', '1-2']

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

    correctionfile_rootname : str
        The root file name (sans .fits) of the pySpextool FITS file
        containing the telluric correction spectra.

    correctedfiles : str
        If type `objectfiles` is str, then a comma-separated string of the root
        output file names, e.g. 'spectra00001, spectra00002'.  The number of
        input files must equal the the number of output files.

        If type `objectfiles` is list, then the prefix, e.g. 'spectra', of the
        output files.

    correction_type : {'A0 V', 'reflectance', 'basic'}
        The type of telluric correction requested.
        type = 'A0 V' -> standard correction using an A0 V standard star
        type = 'reflectance' -> ratio the object and standard.
        type = 'basic' -> ratio the object and standard and multiply by a
               Planck function of the appropriate temperature.

    correctedintensity_units : {'W m-2 um-1', 'erg s-1 cm-2 A-1', 'W m-2 Hz-1',
                    'ergs s-1 cm-2 Hz-1', 'Jy', 'mJy', 'uJy'}
        The flux density units of the output.

        If `correction_type`=True, this has no effect.

    user_shiftranges : tuple, list, deafult None
        If a (3,) tuple, then
        (order number, lower wavelength, upper wavelength).

        If a (0,) tuple, then no shifts are requested.

        If a list, then a (norders,) list of (3,) tuples as
        (order number, lower wavelength, upper wavelength).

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
        the plot window.  This does NOT affect plots written to disk.

        Set to None to default to the user or package .toml value.

    Returns
    -------
    dict
    'normalize_line_qafile_fullpath' : str

    'measure_radialvelocity_qafile_fullpath' : str

    'make_kernel_qafile_fullpath' : str

    '_shift_spectra_qafile_fullpath' : str

    'correct_spectra_qafile_fullpath' : str

    'correct_spectra_snrqafile_fullapath' : str

    'correct_spectra_fitsfile_fullpath' : str

    'write_telluric_spectra_model_spectra_fitsfile_fullpath' : str

    'write_telluric_spectra_telluric_spectra_fitsfile_fullpath' : str

    """

    #
    # Do standard checks
    #

    # Check the parameters and keywords

    # fmt:off

    check_parameter('telluric', 'objectfiles', 
                    objectfiles, ['str', 'list'])

    check_parameter('telluric', 'standardfile_fullname', 
                    standardfile_fullname, 'str')

    check_parameter('telluric', 'standard_info', 
                    standard_info, ['str','list','dict'])
        
    check_parameter('telluric', 'correctionfile_rootname', 
                    correctionfile_rootname, 'str')

    check_parameter('telluric', 'correctedfiles', 
                    correctedfiles, 'str')

    check_parameter('telluric', 'correction_type', 
                    correction_type, ['NoneType', 'str'],
                    possible_values=
                    setup.state['telluric_correctiontypes'].append(None))

    check_parameter('telluric', 'write_model_spectra', 
                    write_model_spectra, ['NoneType', 'bool'])

    check_parameter('telluric', 'skip_adjust_ews', 
                    write_model_spectra, ['NoneType', 'bool'])

    check_parameter('telluric', 'correctedintensity_units', 
                    correctedintensity_units, ['NoneType', 'str'])

    check_parameter('telluric', 'verbose', 
                    verbose, ['NoneType', 'bool'])

    check_parameter('telluric', 'qa_write', 
                    qa_write, ['NoneType', 'bool'])

    check_parameter('telluric', 'qa_show', 
                    qa_show, ['NoneType', 'bool'])

    check_parameter('telluric', 'qa_showscale', 
                    qa_showscale, ['int', 'float', 'NoneType'])

    check_parameter('telluric', 'qa_showblock', 
                    qa_showblock, ['NoneType', 'bool'])

    # fmt: on

    # Check user inputs against defaults

    parms = toml.compare_user2toml(
        setup.state["toml_parameters"],
        {"setup.verbose": verbose},
        {"setup.qa_show": qa_show},
        {"setup.qa_write": qa_write},
        {"setup.qa_showscale": qa_showscale},
        {"setup.qa_showblock": qa_showblock},
        {"telluric.telluric.correction_type": correction_type},
        {
            "telluric.telluric.correctedintensity_units": correctedintensity_units
        },
        {"telluric.telluric.write_model_spectra": write_model_spectra},
        {"telluric.telluric.skip_adjust_ews": skip_adjust_ews},
    )

    #
    # Make the telluric correction spectra
    #

    output1 = make_correction_spectra(
        standardfile_fullname,
        standard_info,
        correctionfile_rootname,
        correction_type=parms['correction_type'],
        correctedintensity_units=parms['correctedintensity_units'],
        write_model_spectra=parms['write_model_spectra'],
        skip_adjust_ews=True,
        verbose=parms["verbose"],
        qa_show=parms["qa_show"],
        qa_showscale=parms["qa_showscale"],
        qa_showblock=parms["qa_showblock"],
        qa_write=parms["qa_write"],
    )

    #
    # Correct the object spectra
    #

    output2 = correct_spectra(
        objectfiles,
        correctionfile_rootname + ".fits",
        correctedfiles,
        user_shiftranges=user_shiftranges,
        verbose=parms["verbose"],
        qa_show=parms["qa_show"],
        qa_showscale=parms["qa_showscale"],
        qa_showblock=parms["qa_showblock"],
        qa_write=parms["qa_write"],
    )

    # Now build the outputs dictionary

    outputs = output1 | output2

    return outputs
