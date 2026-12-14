import os

from pyspextool import config as setup
from pyspextool.extract import config as extractconfig

from pyspextool.io import toml
from pyspextool.io.check import check_parameter
from pyspextool.io.files import inoutfiles_to_fullpaths
from pyspextool.extract import load_image
from pyspextool.extract import make_profiles
from pyspextool.extract import identify_apertures
from pyspextool.extract import select_orders
from pyspextool.extract import override_aperturesigns
from pyspextool.extract import trace_apertures
from pyspextool.extract import define_aperture_parameters
from pyspextool.extract import extract_apertures
from pyspextool.pyspextoolerror import pySpextoolError

def extract(
    reduction_mode:str,
    files:str | list,
    flat_fullname:str,
    wavecal_fullname:str,
    outputfiles_info:str,
    identifyapertures_info:list,
    aperture_radii:int | float | list,
    raw_fits_suffix: str = None,
    raw_fits_extension: str = None,
    load_directory:str=None,
    flat_field:bool=None,
    correct_nonlinearity:bool=None,
    detector_info:dict=None,
    write_rectified_orders:bool=None,
    seeing_fwhm:int | float=None,
    profile_ybuffer:int=None,
    profile_snrthreshold:int=None,
    profile_testsnr_psAminB:bool=None,
    aperture_signs:list=None,
    include_orders:int | str | list=None,
    exclude_orders:int | str | list=None,
    trace_fitdegree:int=None,
    trace_stepsize:int=None,
    trace_summationwidth:int=None,
    trace_centroidthreshold:int=None,
    bg_annulus:list=None,
    bg_regions:str=None,
    bg_fitdegree:int=0,
    psf_radius:int | float=None,
    fix_badpixels:bool=None,
    use_meanprofile:bool=None,
    badpixel_threshold:int | float=None,                                  
    noextract:bool=None,
    verbose:bool=None,
    qa_show:bool=None,
    qa_showscale:float | int=None,
    qa_showblock:bool=None,
    qa_write:bool=None
):

    """
    To perform all steps necessary to extract spectra.

    Parameters
    ----------
    reduction_mode : setup.state['reduction_modes']
        The reduction mode to be used.
        If 'A', then no pair subtraction is done.
        If 'A-B', then each pair of images is subtracted.

    files : str or list
        If type is str, then a comma-separated string of full file names, 
        e.g. 'spc00001.a.fits, spc00002.b.fits'.

        If type is list, then a two-element list where
        files[0] is a str giving the perfix, files[1] is a str giving the 
        index numbers of the files, e.g. ['spc', '1-2,5-10,13,14'].
    
    flat_fullname : str
        The full name of a pySpextool flat file.

    wavecal_fullname : str, None
        The full name of a pySpextool wavecal file.  If None, then the
        extraction is done in pixel space.

    identifyapertures_info : list, str, None
        A str which currently must be 'psAminB'.

        or

        A (2,) list:

        list[0] = 'stdA-B' then list[1] is the S/N threshold used to 
        identify orders with little to no flux.  Setting to None will 
        default the value to the user or package .toml file value.
        
        list[0] = 'auto' then list[1] is the number of apertures to
        search for.

        list[0] = 'guess' then list[1] is a (2,) list giving guess positions
        for the apertures (in units of arcseconds).

        list[0] = 'fixed' then list[1] is a (2,) list giving aperture 
        positions (in units of arcseconds). 

        If set to None, then the value defaults to the user or package 
        .toml file.
       
    aperture_radii : int, float, list
        If int or float, then the aperture radius to use for all apertures.
        If list, then a (naps,) list of aperture radii.  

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

    load_directory : {'None', 'raw', 'proc'}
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

    seeing_fwhm: float, None
        The approximate FWHM (in units of arcseconds) of the peaks to be 
        identified.  If set to None, then the value defaults to the 
        user or package .toml file.  Only used if `method` is 'stdA-b', 
        'auto' or 'guess'.  

    profile_snrthreshold : int, float, None
        The S/N threshold under which an order is identified as not 
        containing enough flux for extraction.  

    profile_ybuffer : int, None
        The number of pixels on the edge of the orders to ignore when 
        identifying the peaks.  Useful as sometimes there is a downturn 
        that can mess with the finding routine.  If set to None, then the 
        value defaults to the user or package .toml file.

    profile_testsnr_psAminB : {False, True}, optional
        Set to True to test whether the peaks identified in the profiles
        using have enough S/N ratio.  If set to True, then the keyword
        `method_info` in extract.identify_apertures must be `psAminB`.  The
        function assumes the profile contains a single point source that has
        been pair subtracted resulting in a positive and negative peak.
        Furthermore, it assumes each peak resides in only one half of the slit.

    aperture_signs : list, optional
        If given, an (naps,) list of aperture signs, e.g. '-','+' that will
        override results computed by the software.

    include_orders : int, list, str, optional
        If the type is int, the single order to include.
        If the type is list, a list of integer orders to include.
        If the type is str, a str giving the orders, e.g. '1-3,4,5'.

    exclude_orders : int, list, str, optional
        If the type is int, the single order to exclude.  
        If the type is list, a list of integer orders to include.
        If the type is str, a str giving the orders, e.g. '1-3,4,5'.

    trace_fitdegree : int, None
        The polynomial degree for the fit.

    trace_stepsize : int, None
        The step size as the function moves across the array identifying
        the peaks in the spatial dimension.  Setting to None will 
        default the value to the user or package .toml file value.

    trace_summationwidth : int, None
        The number of columns to combine in order to increase the S/N
        of the data fit to identify the peaks in the spatial dimension.  
        Setting to None will default the value to the user or package 
        .toml file value.

    trace_centroidthreshold : int, None
        If (fit-guess) > centroid_threshold to peak identification is found
        to fail.  Setting to None will default the value to the user or 
        package .toml file value.

    bg_annulus : list, optional
        A (2,) list giving the bg start radius and bg width (arcseconds).

    bg_regions : str, optional
        A string giving bg regions, e.g. '1-2,14,15'.

    bg_fitdegree: int, None
        The polynomial degree of the background fit.  Setting to None will 
        default the value to the user or package .toml file value.

    psf_radius:int, float, optional
        The PSF radius (in arcsconds) used in optimal extraction.  

    fix_badpixels : {True, False}
        Set to True to fix bad pixels.  Only used when not optimal extraction.
        Set to False to not fix bad pixels.  Only used when not optimal 
        extraction.

    use_meanprofile {False, True}
        Set to False to use the wavelength-dependent spatial profile for 
        bad pixel finding and/or optimal extraction.

        Set to True to use the mean of the wavelength-dependent spatial 
        profile for bad pixel finding and/or optimal extraction.

    badpixel_threshold : int, float, None
        The sigma threshold used to identify bad pixels.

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
        "load_image_qafile_image_fullpath": list of str, default None
            The fullpath to the the QA plot.

        "load_image_fitsfile_rectifiedorders_fullpath" : list of str, 
            default None
            The full paths to the rectified orders QA plot.
    
        "make_profiles_qafile_profiles_fullpath": list of str, default None
            The fullpath to the QA plot.

        "identify_apertures_qafile_profiles_fullpath" : str, default None
            The fullpath to the profile QA plot.

        "identify_apertures_qafile__extractedprofiles_fullpath" : str, 
            default None

            The fullpath to the extracted profile QA plot.  At this step, it is 
            the same as `"identify_apertures_qafile_profiles_fullpath"` but is 
            created here in case select_orders is not run. 

        "select_orders_qafile_extractedprofiles_fullpath": list of str, 
            default None

            The fullpath to the profile QA plot.

        "trace_apertures_qafile_trace_fullpath" : list of str, default None
            The full path to the QA plot for the tracing.

        "define_aperture_parameters_qafile_extractedprofiles_fullpath" : str, 
            default None
            The full paths to the aperture parameter definition QA plot.    

        "extract_apertures_fitsfile_abeamfullpath" : list of str, default None
            The full path to the A beam FITS file.

        "extract_apertures_fitsfile_bbeamfullpath" : list of str, default None
            The full path to the B beam FITS file.

        "extract_apertures_qafile_abeamfullpath" : list of str, default None
            The full path to the A beam QA file.

        "extract_apertures_qafile_bbeamfullpath" : list of str, default None
            The full path to the B beam QA file.

    """

    #
    # Check the parameters and QA keywords
    #

    # fmt: off

    check_parameter('extract', 'reduction_mode', 
                    reduction_mode, 'str', 
                    possible_values=setup.state['reduction_modes'])

    check_parameter('extract', 'files', 
                    files, ['str', 'list'], list_types=['str','str'])

    check_parameter('extract', 'flat_fullname', 
                    flat_fullname, 'str')

    check_parameter('extract', 'wavecal_fullname', 
                    wavecal_fullname, ['NoneType','str'])

    check_parameter('extract', 'identifyapertures_info', 
                    identifyapertures_info, 'list')

    check_parameter('extract', 'aperture_radii', 
                    aperture_radii, ['int', 'float','list'])

    check_parameter('extract', 'outputfiles_info', 
                    outputfiles_info, 'str')

    check_parameter('extract', 'raw_fits_suffix', 
                    raw_fits_suffix, ['NoneType', 'str'])

    check_parameter('extract', 'load_directory', 
                    load_directory, ['NoneType','str'], 
                    possible_values=[None, 'raw','proc'])

    check_parameter('extract', 'flat_field', 
                    flat_field, ['NoneType', 'bool'])

    check_parameter('extract', 'correct_nonlinearity', 
                    correct_nonlinearity, ['NoneType', 'bool'])

    check_parameter('extract', 'detector_info', 
                    detector_info, ['dict','NoneType'])

    check_parameter('extract', 'write_rectified_orders', 
                    write_rectified_orders, ['NoneType', 'bool'])

    check_parameter('extract', 'seeing_fwhm', 
                    seeing_fwhm, ['int','float', 'NoneType'])

    check_parameter('extract', 'profile_ybuffer', 
                    profile_ybuffer, ['int', 'NoneType'])

    check_parameter('extract', 'profile_snrthreshold', 
                    profile_snrthreshold, ['int', 'float', 'NoneType'])

    check_parameter('extract', 'profile_testsnr_psAminB', 
                    profile_testsnr_psAminB, ['NoneType', 'bool'])

    check_parameter('extract', 'aperture_signs', 
                    aperture_signs, ['list', 'NoneType'])

    check_parameter('extract', 'include_orders', 
                    include_orders, ['NoneType', 'int', 'list', 'str'])

    check_parameter('extract', 'exclude_orders', 
                    exclude_orders, ['NoneType', 'int', 'list', 'str'])    

    check_parameter("extract", "trace_fitdegree", 
                    trace_fitdegree, ["NoneType", "int"])
    
    check_parameter("extract", "trace_stepsize", 
                    trace_stepsize, ["NoneType", "int"])
    
    check_parameter("extract", "trace_summationwidth", 
                    trace_summationwidth, ["NoneType", "int"])

    check_parameter("extract", "trace_centroidthreshold", 
                    trace_centroidthreshold, ["NoneType", "int"])

    check_parameter('extract', 'bg_annulus', 
                    bg_annulus, ['ndarray', 'list','NoneType'])    

    check_parameter('extract', 'bg_regions', 
                    bg_regions, ['str','NoneType'])    

    check_parameter('extract', 'bg_fitdegree', 
                    bg_fitdegree, ['int','NoneType'])    
    
    check_parameter('extract', 'psf_radius', 
                    psf_radius, ['int','float', 'NoneType'])

    check_parameter('extract', 'fix_badpixels', 
                    fix_badpixels, ['NoneType', 'bool'])

    check_parameter('extract', 'use_meanprofile', 
                    use_meanprofile, ['NoneType', 'bool'])

    check_parameter('extract', 'badpixel_threshold', 
                    badpixel_threshold, ['int','float', 'NoneType'])

    check_parameter('extract', 'verbose', 
                    verbose, ['NoneType', 'bool'])
    
    check_parameter('extract', 'qa_write', 
                    qa_write, ['NoneType', 'bool'])

    check_parameter('extract', 'qa_show', 
                    qa_show, ['NoneType', 'bool'])

    check_parameter('extract', 'qa_showscale', 
                    qa_showscale, ['int', 'float', 'NoneType'])

    check_parameter('extract', 'qa_showblock', 
                    qa_showblock, ['NoneType', 'bool'])

    # fmt: on

    parms = toml.compare_user2toml(
        setup.state["toml_parameters"],
        {'setup.raw_fits_suffix':raw_fits_suffix},
        {'setup.raw_fits_extension':raw_fits_extension},
        {'setup.verbose':verbose},
        {'setup.qa_write':qa_write},
        {'setup.qa_show':qa_show},
        {'setup.qa_showscale':qa_showscale},
        {'setup.qa_showblock':qa_showblock},
        {'setup.typical_seeing':seeing_fwhm},
        {'extract.load_image.load_directory':load_directory},
        {'extract.load_image.flat_field':flat_field},
        {'extract.load_image.correct_nonlinearity':correct_nonlinearity},
        {'extract.load_image.write_rectified_orders':write_rectified_orders},
        {'extract.identify_apertures.method_info':identifyapertures_info},
        {'extract.identify_apertures.ybuffer':profile_ybuffer},
        {'extract.select_orders.snr_threshold':profile_snrthreshold},
        {"extract.select_orders.testsnr_psAminB":profile_testsnr_psAminB},
        {"extract.trace_apertures.fit_degree": trace_fitdegree},
        {"extract.trace_apertures.step_size": trace_stepsize},
        {"extract.trace_apertures.summation_width": trace_summationwidth},
        {"extract.trace_apertures.centroid_threshold": trace_centroidthreshold},
        {"extract.define_aperture_parameters.bg_fit_degree": bg_fitdegree},
        {'extract.extract_apertures.fix_badpixels':fix_badpixels},
        {'extract.extract_apertures.use_meanprofile':use_meanprofile},
        {'extract.extract_apertures.badpixel_threshold':badpixel_threshold},
    )
    

    #
    # Let's get set up for the for loop.  Build the input and output file names.
    #

    # Determine the path in which `files` is located.  
    
    if parms['load_directory'] == 'raw':

        load_path = setup.state['raw_path']
        
    elif parms['load_directory'] == 'proc':

        load_path = setup.state['proc_path']

    outputfiles_info = {
        'function':'load_image',
        'variable_name':'outputfiles_info',
        'value':outputfiles_info
    }

    file_info = inoutfiles_to_fullpaths(    
        load_path,
        files,
        setup.state['nint'],
        parms['raw_fits_suffix'],
        parms['raw_fits_extension'],
        setup.state['proc_path'],
        outputfiles_info,
        inputfiles_exist=True,
        outputpath_exist=True)

    if file_info['nfiles'] % 2 != 0 and reduction_mode == 'A-B':

        message = "The number of images must be even when "+ \
            "`reduction_mode`='A-B'."
        raise pySpextoolError(message)

    if reduction_mode.upper() == 'A-B':

        nloop = int(file_info['nfiles'] / 2)

    else:

        nloop = int(file_info['nfiles'])

    #
    # start the loop
    #

    extractconfig.state['do_all_steps'] = False
    for i in range(nloop):

        if i > 0: extractconfig.state['do_all_steps'] = True

        if reduction_mode.upper() == 'A':

            input_subset = file_info['input_fullnames'][i]
            output_subset = file_info['output_rootnames'][i]
        
        if reduction_mode.upper() == 'A-B':

            input_subset = file_info['input_fullnames'][i * 2:i * 2 + 2]
            output_subset = file_info['output_rootnames'][i * 2:i * 2 + 2]
                    
            input_subset = ",".join(input_subset)
            output_subset = ",".join(output_subset)

        output1 = load_image(
            input_subset,
            flat_fullname,
            wavecal_fullname,
            outputfiles_info=output_subset,
            load_directory=load_directory,
            flat_field=parms['flat_field'],
            correct_nonlinearity=parms['correct_nonlinearity'],
            detector_info=detector_info,
            write_rectified_orders=parms['write_rectified_orders'],
            verbose=parms['verbose'],
            qa_show=parms['qa_show'],
            qa_write=parms['qa_write'],
            qa_showscale=parms['qa_showscale'],
            qa_showblock=parms['qa_showblock'],
        )

        # Make the profile

        output2 = make_profiles(
            verbose=parms['verbose'],
            qa_show=parms['qa_show'],
            qa_write=parms['qa_write'],
            qa_showscale=parms['qa_showscale'],
            qa_showblock=parms['qa_showblock'],
        )

        # INSERT BREAK IF WE DON'T WANT TO EXTRACT - JUST GENERATE QA IMAGES
        if noextract==True: return

        # Identify apertures

        output3 = identify_apertures(
            verbose=parms['verbose'],
            qa_show=parms['qa_show'],
            qa_write=parms['qa_write'],
            qa_showscale=parms['qa_showscale'],
            qa_showblock=parms['qa_showblock'],
        )

        # Select orders

        output4 = select_orders(
            testsnr_psAminB=parms['testsnr_psAminB'],
            snr_threshold=parms['snr_threshold'],
            include=include_orders,
            exclude=exclude_orders,
            verbose=parms['verbose'],
            qa_show=parms['qa_show'],
            qa_write=parms['qa_write'],
            qa_showscale=parms['qa_showscale'],
            qa_showblock=parms['qa_showblock'],
        )


        # Update aperture positions if requested

        if aperture_signs is not None:

            override_aperturesigns(
                aperture_signs,
            verbose=parms['verbose'],
            qa_show=parms['qa_show'],
            qa_write=parms['qa_write'],
            qa_showscale=parms['qa_showscale'],
            qa_showblock=parms['qa_showblock'],
            )

        # Trace the orders

        output5 = trace_apertures(
            verbose=parms['verbose'],
            qa_show=parms['qa_show'],
            qa_write=parms['qa_write'],
            qa_showscale=parms['qa_showscale'],
            qa_showblock=parms['qa_showblock'],
        )

        # Define the aperture parameters

        output6 = define_aperture_parameters(
            aperture_radii,
            bg_annulus=bg_annulus,
            bg_regions=bg_regions,
            bg_fit_degree=bg_fitdegree,
            psf_radius=psf_radius,
            verbose=parms['verbose'],
            qa_show=parms['qa_show'],
            qa_write=parms['qa_write'],
            qa_showscale=parms['qa_showscale'],
            qa_showblock=parms['qa_showblock'],
        )

        # Extract the apertures

        output7 = extract_apertures(
            verbose=parms['verbose'],
            qa_show=parms['qa_show'],
            qa_write=parms['qa_write'],
            qa_showscale=parms['qa_showscale'],
            qa_showblock=parms['qa_showblock'],
        )

        # Now build the outputs dictionary

        if i == 0:
            
            # get the keywords needed.

            outputs = {}
            for key, value in output1.items():

                outputs[key] = [value]

            for key, value in output2.items():

                outputs[key] = [value]

            for key, value in output3.items():

                outputs[key] = [value]

            for key, value in output4.items():

                outputs[key] = [value]

            for key, value in output5.items():

                outputs[key] = [value]

            for key, value in output6.items():

                outputs[key] = [value]

            for key, value in output7.items():

                outputs[key] = [value]


        else:

            # Just add the new values in

            for key, value in output1.items():

                tmp = outputs[key] 
                tmp.append(value)
                outputs[key] = tmp

            for key, value in output2.items():

                tmp = outputs[key] 
                tmp.append(value)
                outputs[key] = tmp

            for key, value in output3.items():

                tmp = outputs[key] 
                tmp.append(value)
                outputs[key] = tmp

            for key, value in output4.items():

                tmp = outputs[key] 
                tmp.append(value)
                outputs[key] = tmp

            for key, value in output5.items():

                tmp = outputs[key] 
                tmp.append(value)
                outputs[key] = tmp

            for key, value in output7.items():

                tmp = outputs[key] 
                tmp.append(value)
                outputs[key] = tmp
            
    return outputs




        






        

        
    

    
