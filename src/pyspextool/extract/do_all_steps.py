import logging

from pyspextool import config as setup
from pyspextool.extract import config as extract
from pyspextool.io.check import check_parameter
from pyspextool.io.files import inoutfiles_to_fullpaths
from pyspextool.extract.load_image import load_image
from pyspextool.extract.make_profiles import make_profiles
from pyspextool.extract.identify_apertures import identify_apertures
from pyspextool.extract.select_orders import select_orders
from pyspextool.extract.trace_apertures import trace_apertures
from pyspextool.extract.define_aperture_parameters import define_aperture_parameters
from pyspextool.extract.extract_apertures import extract_apertures


def do_all_steps(
    files:str,
):

    """
    To extract spectra from images in a loop after parameters are set.

    Parameters
    ----------
    files : str
        A str giving the index numbers of the files.

        e.g. "1-10", "1-4,10-14", "1,2,3,4"

    Returns 
    -------
    dict
        `"_image_qa_fullpath"`: list of str, default None
            The full paths to the the QA plot.
    
        `"rectified_orders_fullpath"` : list of str, default None
            The full paths to the rectified orders QA plot.

        `"_profiles_qa_fullpath"`: list of str, default None
            The full paths to the profile QA plot.

        '"_trace_qa_fullpath"`: list of str, default None
            The full paths to the trace QA plot.            

        `"_define_aperture_parameters_qa_fullpath"`: list of str, default None
            The full paths to the aperture parameter definition QA plot.    

        `"_extract_apertures_proc_abeamfullpath"`: list of str, default None
            The full paths to the A beam spectrum.

        `"_extract_apertures_proc_bbeamfullpath"`: list of str, default None
            The full paths to the B beam spectrum.

        `"_extract_apertures_qa_abeamfullpath"`: list of str, default None
            The full paths to the A beam spectrum QA plot.    

        `"_extract_apertures_qa_bbeamfullpath"`: list of str, default None
            The full paths to the B beam spectrum QA plot.    

    """

    #
    # Check if we can proceed
    #

    if extract.state['extract_done'] is False:
        
        message = (
            "Previous steps not completed.  "
            "Must Run a complete extraction to set parameters."
        )
        raise ValueError(message)

    if extract.state['file_readmode'] == 'filename':
        
        message = (
            "do_all_steps can only be used in index file readmode.  "
        )
        raise ValueError(message)

    #
    # Check parameter
    #

    # fmt: off

    check_parameter('do_all_steps', 'files', 
                    files, 'str')

    # fmt: on

    # 
    # Create the filenames and paths

    outputfiles_info = {
        'function':'do_all_steps',
        'variable_name':'nothing',
        'value':extract.state['output_prefix'],
    }

    file_info = inoutfiles_to_fullpaths(
        extract.state['load_path'],
        [extract.state['raw_fits_prefix'],files],
        setup.state['nint'],
        extract.state['raw_fits_suffix'],
        extract.state['raw_fits_extension'],
        setup.state['proc_path'],
        outputfiles_info,
        inputfiles_exist=True)

    # Test for even-ity if the mode is A-B

    if (file_info['nfiles'] % 2 != 0 and 
        extract.state['reduction_mode'] == 'A-B'):

        message = 'The number of images must be even.'
        raise ValueError(message)

    if extract.state['reduction_mode'] == 'A-B':

        nloop = int(file_info['nfiles'] / 2)

    else:

        nloop = int(file_info['nfiles'])

    #
    # Start the loop
    #

    output = []
    extract.state['do_all_steps'] = True
        
    for i in range(nloop):

        if extract.state['reduction_mode'] == 'A-B':
            input_subset = file_info['input_fullnames'][i * 2:i * 2 + 2]
            output_subset = file_info['output_rootnames'][i * 2:i * 2 + 2]
                    
            input_subset = ",".join(input_subset)
            output_subset = ",".join(output_subset)

        if extract.state['reduction_mode'] == 'A':

            input_subset = file_info['input_fullnames'][i]
            output_subset = file_info['output_rootnames'][i]

        #
        # Load the data
        #

        output1 = load_image(
            input_subset,
            extract.state['flat_fullname'],
            extract.state['wavecal_fullname'],
            output_subset,
        )

        #
        # Make the Profiles
        #

        output2 = make_profiles()

        #
        # Locate the Aperture Positions
        #

        output3 = identify_apertures()
            
        #
        # Select orders
        #

        output4 = select_orders()        

        #
        # Trace apertures
        #

        output5 = trace_apertures()

        #
        # Define aperture parameters
        #

        output6 = define_aperture_parameters(None)

        #
        # Extract the spectra
        #

        output7 = extract_apertures()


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

            for key, value in output6.items():

                tmp = outputs[key] 
                tmp.append(value)
                outputs[key] = tmp

            for key, value in output7.items():

                tmp = outputs[key] 
                tmp.append(value)
                outputs[key] = tmp

    extract.state['do_all_steps'] = False

    logging.info(f" Do All Steps Complete.")

    return outputs
