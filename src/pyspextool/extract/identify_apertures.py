import numpy as np
import logging
import os 
from pyspextool.io import toml

from pyspextool import config as setup
from pyspextool.extract import config as extract
from pyspextool.extract.core import find_peaks
from pyspextool.extract.core import combine_aperturesigns
from pyspextool.io.check import check_parameter
from pyspextool.io.toml import compare_user2toml
from pyspextool.plot.plot_profiles import plot_profiles
from pyspextool.pyspextoolerror import pySpextoolError

logger = logging.getLogger("pyspextool")

def identify_apertures(
    method_info:list | str = None,
    seeing_fwhm:int | float=None,
    snr_threshold:int | float=None,
    ybuffer:int=None,
    verbose:bool=None,
    qa_show:bool=None,
    qa_showscale:float | int=None,
    qa_showblock:bool=None,
    qa_write:bool=None
):
    
    """
    To determine the locations of spectral extraction apertures

    Parameters
    ----------
    method_info : list, str, None
        A str which currently must be 'stdA-B'.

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
       
    seeing_fwhm: float, None
        The approximate FWHM (in units of arcseconds) of the peaks to be 
        identified.  If set to None, then the value defaults to the 
        user or package .toml file.  Only used if `method` is 'stdA-b', 
        'auto' or 'guess'.  

    snr_threshold : int, float, None
        The S/N threshold under which an order is identified as not 
        containing enough flux for extraction.  

    ybuffer : int, None
        The number of pixels on the edge of the orders to ignore when 
        identifying the peaks.  Useful as sometimes there is a downturn 
        that can mess with the finding routine.  If set to None, then the 
        value defaults to the user or package .toml file.
       
    qa_show : {None, True, False}
        Set to True/False to override config.state['qa_show'] in the
        pyspextool config file.  If set to True, quality assurance
        plots will be interactively generated.

    qa_showsize : tuple, default None
        A (2,) tuple giving the plot size that is passed to matplotlib as,
        pl.figure(figsize=(qa_showsize)) for the interactive plot.

    qa_write : {None, True, False}
        Set to True/False to override config.state['qa_write'] in the
        pyspextool config file.  If set to True, quality assurance
        plots will be written to disk.

    verbose : {None, True, False}
        Set to True/False to override config.state['verbose'] in the
        pyspextool config file.

    Returns
    -------
    outputs
        `"identify_apertures_qafile_profiles_fullpath"` : str, default None
            The fullpath to the profile QA plot.

        `"identify_apertures_qafile__extractedprofiles_fullpath"` : str, default None
            The fullpath to the extracted profile QA plot.  At this step, it is 
            the same as `"identify_apertures_qafile_profiles_fullpath"` but is 
            created here in case select_orders is not run. 
    
    """
    
    # 
    # Do standard checks
    #

    # Check the profile_done variable

    if extract.state['profile_done'] is False:

        message = "Previous steps not complete.  Please run make_profiles.py."
        raise pySpextoolError(message)

    if extract.state['do_all_steps'] is False:
        
        # Check parameters
        # fmt: off

        check_parameter('identify_apertures', 'method_info', 
                        method_info, ['NoneType', 'list','str'])
        
        if isinstance(method_info,list):

            check_parameter('identify_apertures', 'method_info[0]', 
                            method_info[0], 'str', 
                            possible_values=['strA-B','auto','guess','fixed'])
    
        check_parameter('identify_apertures', 'seeing_fwhm', 
                        seeing_fwhm, ['int', 'float', 'NoneType'])

        check_parameter('identify_apertures', 'snr_threshold', 
                        snr_threshold, ['int', 'float', 'NoneType'])
        
        check_parameter('identify_apertures', 'ybuffer', 
                        ybuffer, ['int', 'NoneType'])
        
        check_parameter('identify_apertures', 'verbose', 
                        verbose, ['NoneType', 'bool'])
        
        check_parameter('identify_apertures', 'qa_write', 
                        qa_write, ['NoneType', 'bool'])
        
        check_parameter('identify_apertures', 'qa_show', 
                        qa_show, ['NoneType', 'bool'])
        
        check_parameter('identify_apertures', 'qa_showscale', 
                        qa_showscale, ['int', 'float', 'NoneType'])
        
        check_parameter('identify_apertures', 'qa_showblock', 
                        qa_showblock, ['NoneType', 'bool'])
        
        # fmt: on
        
        #
        # Check user parameters against defaults
        #
        
        parms = toml.compare_user2toml(
            setup.state["toml_parameters"],
            {"setup.verbose": verbose},
            {"setup.qa_write": qa_write},
            {"setup.qa_show": qa_show},
            {"setup.qa_showscale": qa_showscale},
            {"setup.qa_showblock": qa_showblock},
            {'setup.typical_seeing':seeing_fwhm},
            {'extract.identify_apertures.method_info':method_info},
            {'extract.identify_apertures.snr_threshold':snr_threshold},
            {'extract.identify_apertures.ybuffer':ybuffer},
        )

        extract.state['identify_apertures_parameters'] = parms

    else:

        parms =extract.state['identify_apertures_parameters']

    # Set Verbosity

    if parms["verbose"] is True:
        logger.setLevel(logging.INFO)
        
    else:
        logger.setLevel(logging.ERROR)
        
    #
    # Log the action
    #

    logging.info(' Locating the apertures.')

    #
    # Do the search based on the user request
    #
    
    norders = len(extract.state['profiles'])

    # Start by identifying the user-requested method

    if parms['method_info'] == 'stdA-B':

        # We need to get the S/N limit

        outputs = {'method':'stdA-B','value':parms['snr_threshold']}

    elif parms['method_info'][0] == 'auto':

        outputs = {
            'method':parms['method_info'][0], 
            'value':parms['method_info'][1]
        }

    elif  parms['method_info'][0] == 'guess':

        method = 'guess'
        outputs = {'method':parms['method_info'][0],
                'value':np.tile(parms['method_info'][1], (norders, 1))}

    elif parms['method_info'][0] == 'fixed':

        outputs = {'method':parms['method_info'][0],
                'value':np.tile(parms['method_info'][1], (norders, 1))}
        
    # Do the search for peaks

    results = find_peaks(
        extract.state['profiles'],
        outputs,
        fwhm=parms['typical_seeing'],
        ybuffer=parms['ybuffer'])

    # Store the results

    aperture_positions = results['peak_positions']
    aperture_widths=results['peak_widths']
    aperture_signs = results['peak_signs']
    doorders = results['doorders']

    #
    # Combine the aperture signs
    #

    results = combine_aperturesigns(aperture_signs)

    average_aperturesigns = results[0]
    label_aperturesigns = results[1]

    extract.state['aperture_type'] = outputs['method']
    extract.state['aperture_positions'] = aperture_positions
    extract.state['aperture_signs'] = aperture_signs
    extract.state['average_aperturesigns'] = average_aperturesigns
    extract.state['naps'] = np.size(average_aperturesigns)

    message = ' Aperture signs are (' + label_aperturesigns + ').'
    logging.info(message)

    if extract.state['do_all_steps'] is False:

        extract.state['doorders'] = doorders

    else:

        doorders = extract.state['doorders']
        
    #
    # Do the QA plotting
    #
    
    outputs = {
        "identify_apertures_qafile_profiles_fullpath":None,
        "identify_apertures_qafile_extractedprofiles_fullpath":None
    }

    if parms['qa_show'] is True:
               
        plot_profiles(
            extract.state['profiles'],
            extract.state['slith_arc'],
            doorders,
            aperture_positions=aperture_positions,
            plot_number=setup.plots['profiles'],
            profilestack_max=setup.plots['profilestack_max'],
            profile_size=setup.plots['profile_size'],
            font_size=setup.plots['font_size'],
            showscale=setup.state['qa_showscale'],
            showblock=setup.state['qa_showblock'])

    if parms['qa_write'] is True:

        filename = extract.state['qa_filename'] + '_profiles' + \
            setup.plots['qa_extension']
        fullpath = os.path.join(setup.state['qa_path'],filename)

        outputs["identify_apertures_qafile_profiles_fullpath"] = fullpath

        plot_profiles(
            extract.state['profiles'],
            extract.state['slith_arc'],
            doorders,
            aperture_positions=aperture_positions,
            profilestack_max=setup.plots['profilestack_max'],
            profile_size=setup.plots['profile_size'],
            font_size=setup.plots['font_size'],
            output_fullpath=fullpath)

        filename = extract.state['qa_filename'] + '_extractedprofiles' + \
            setup.plots['qa_extension']
        fullpath = os.path.join(setup.state['qa_path'],filename)

        outputs["identify_apertures_qafile_extractedprofiles_fullpath"] = fullpath

        plot_profiles(
            extract.state['profiles'],
            extract.state['slith_arc'],
            doorders,
            aperture_positions=aperture_positions,
            profilestack_max=setup.plots['profilestack_max'],
            profile_size=setup.plots['profile_size'],
            font_size=setup.plots['font_size'],
            output_fullpath=fullpath)

    #
    # Set continue variable
    #

    extract.state['apertures_done'] = True
    extract.state['select_done'] = True

    return outputs





    
