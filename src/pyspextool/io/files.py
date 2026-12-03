import os
import numpy as np

from pyspextool.io.check import check_file
from pyspextool.io.check import check_parameter, check_sansfits
from pyspextool.pyspextoolerror import pySpextoolError

def extract_filestring(
        string:str,
        method:str):

    """
    Extracts the indices or filenames from a comma-separated string.

    Parameters
    ----------
    string : str
        A comma separated string of either file names or file index numbers.

    method : {'index', 'filename'}
        'index' if the values passed are index values and 'filename' if the 
        values passed are full file names, e.g. 

    Returns
    -------
    list
        `method`='index'
         A list of integers giving the individual file numbers

        `method`='filename'
         A list of strings giving the individual file names

    Notes
    -----
    `method` = 'index'
    1.  separate into groups based on the comma.
    2.  loop over each group, and separate based on dash.
    3.  if no dash detected, append group (which is a number) to output list.
    3.  if dash detected, generate sequential numbers between limits and add to
        output list.
    
    'method` = 'filename'
    1.  separate into groups based on the comma.

    Examples
    --------
    > extract_filestring('1-3,5,7,10-12','index')
    [1, 2, 3, 5, 7, 10, 11, 12]

    > extract_filestring('spc00001.a.fits,spc00002.a.fits','filename')
    ['spc00001.a.fits', 'spc00002.a.fits']

    """

    #
    # Check parameters
    #

    # fmt: off

    check_parameter('extract_filestring', 'string',  
                    string, 'str')

    check_parameter('extract_filestring', 'method',  
                    method, 'str')    

    # fmt: on

    #
    #  Check whether you are in index or filename mode
    #
    
    if method == 'index':

        #  Split on the comma
        
        groups = string.split(',')

        #  Now loop and split on the dash, full in the missing numbers,
        #  and convert to a string
        
        oarr = []
        for group in groups:
            lowupp = group.split('-')
            if len(lowupp) == 1:

                # no dash, just add to output list               

                oarr.append(int(lowupp[0]))

            else:

                # dash detected, generate sequential numbers and add to
                # output list
                
                arr = list(range(int(lowupp[0]), int(lowupp[1])+1))
                oarr+=arr

        return oarr

    elif method == 'filename':

        # Just split on the comma and return
        
        return string.split(',')
        
    else:

        message = 'Unknown method: `index` or `filename`.'
        raise ValueError(message)


def make_full_path(
        dir:str,
        files:list | str,
        indexinfo:dict=None,
        exist:bool=True):
    
    """
    Constructs fullpath strings for files.

    Parameters
    ----------
    dir : str
        the directory where the files are located

    files : list, str
        a list of strings that either contain the index numbers of the 
        files or the file names

    indexinfo : dict, optional
        A dictionary giving the information necessary to create the file 
        names from the index numbers.

        `"nint"` : int
            the length of the number.  zeros fill unused spaces.

        `"prefix"` : str
            the prefix of the file

        `"suffix"` : str
            the suffix of the file.

    exist : {False, True}, optional
        Set to True to test whether the file exists.
        Set to False to NOT test whether the file exists.
        Choices in brackets, default first when optional.
    
    Returns
    --------
    list or str
        A list of strings giving the fullpath of the `files` if `files` is list
        A str giving the fullpath of `files` if `files` is a string

    Examples
    --------

    > files = '1-5'
    > dir = '../../uSpeXdata/raw/'
    > mk_full_path(dir,files,indexinfo={'nint':5,'prefix':'spc-',
                   'suffix':'.[ab].fits'})

    ['../../uSpeXdata/raw/spc-00001.a.fits', 
     '../../uSpeXdata/raw/spc-00002.b.fits', 
     '../../uSpeXdata/raw/spc-00003.b.fits', 
     '../../uSpeXdata/raw/spc-00004.a.fits', 
     '../../uSpeXdata/raw/spc-00005.a.fits']                 

    """

    #
    # Check parameters
    #

    # fmt: off

    check_parameter('make_full_path', 'dir', 
                    dir, 'str')

    check_parameter('make_full_path', 'files', 
                    files, ['list', 'str'])

    check_parameter('make_full_path', 'indexinfo', 
                    indexinfo, ['NoneType','dict'])

    check_parameter('make_full_path', 'exist', 
                    exist, 'bool')            

    #
    #  Check whether you are in filename or index mode
    #
    
    if indexinfo:

        #  Parse the index numbers if required

        if isinstance(files, str):

            files = extract_filestring(files, 'index')

        # Take integers and make them lists.

        if isinstance(files, int):

            files = [files]
            
        #  Check to see if any of the numbers are too large.

        for test in files:

            if test > 10 ** indexinfo['nint']:

                message = 'File numbers >='+str(10**indexinfo['nint'])+\
                          'are not allowed.'
                raise ValueError(message)

                # Now create the file names

        output = [os.path.join(dir,indexinfo['prefix'] +
                  str(root).zfill(indexinfo['nint']) +
                  indexinfo['suffix']+indexinfo['extension'])
                  for root in files]

    else:

        if isinstance(files, str):

            output = os.path.join(dir,files)

        else:
        
            output = [os.path.join(dir,root) for root in files]

        #  Now let's check to see if the file actually exists

    if exist is True:
        test = check_file(output)

    return output


def files_to_fullpath(
    path:str,
    files:list | str,
    nint:int,
    suffix:str,
    extension:str,
    exist:bool=True):

    """
    Takes pySpextool user inputs and create full paths.

    Parameters
    ----------
    path : str
        The path to the files.

    files : str or list
    
        If type is str, then a comma-separated string of full file names, 
        e.g. 'spc-00001.a.fits, spc-00002.b.fits'.

        If type is list, then a two-element list where
        files[0] is a str giving the perfix, files[1] is a str giving the 
        index numbers of the files, e.g. ['spc', '1-2,5-10,13,14'].

    nint : int
        The number of integers to use for indexed files, e.g. 5 -> 00001.

    suffix : str
        The file suffix.

    extension : str
        The file extension, e.g. '.fits'

    exist : {True, False}
        Set to True to test whether the file exists.
        Set to False to not test whether the file exists.    
    
    Returns
    -------
    list or str
    

    """


    #
    # Check the input parmameters
    #

    check_parameter('files_to_fullpath', 'path', path, 'str')

    check_parameter('files_to_fullpath', 'files', files, ['str','list'],
                    list_types=['str','str'])

    check_parameter('files_to_fullpath', 'nint', nint, 'int')

    check_parameter('files_to_fullpath', 'suffix', suffix, 'str')

    check_parameter('files_to_fullpath', 'extension', extension, 'str')

    check_parameter('files_to_fullpath', 'exist', exist, 'bool')    

    #
    # Figure out whether you are in FILENAME mode or INDEX mode
    #

    if isinstance(files, str):

        # You are in FILENAME mode

        files = files.replace(" ", "").split(',')
        fullpaths = make_full_path(path, files, exist=exist)

        readmode = 'filename'
        
    else:

        # You are in INDEX mode

        prefix = files[0]
        nums = files[1]

        indexinfo={'nint': nint, 'prefix': prefix,
                   'suffix': suffix, 'extension': extension}
                              
        
        fullpaths = make_full_path(path, nums, indexinfo=indexinfo,exist=exist)

        readmode = 'index'
        
    filenames = [os.path.basename(x) for x in fullpaths]

               
    return fullpaths, readmode, filenames


    
def inoutfiles_to_fullpaths(    
        input_path:str,
        inputs:list | str,
        nint:int,
        input_suffix:str,
        input_extension:str,
        output_path:str,
        outputfiles_info:dict,
        inputfiles_exist:bool=True,
        outputpath_exist:bool=True):

    """
    Creates fullpaths for both input and output files.
   
    Parameters
    ----------
    input_path : str
        The path to the input files.

    inputs : str or list
    
        If type is str, then a comma-separated string of full file names, 
        e.g. 'spc-00001.a.fits, spc-00002.b.fits' or a single full file name, 
        e.g. 'spc-00001.a.fits'.

        If type is list, then a two-element list where
        files[0] is a str giving the prefix, files[1] is a str giving the 
        index numbers of the files, e.g. ['spc', '1-2,5-10,13,14'].

    nint : int
        The number of integers to use for indexed files, e.g. 5 -> 00001.

    input_suffix : str
        The input file suffix.

    input_extension : str
        The file extension, e.g. '.fits'

    output_path : str
        The path to the output files.

    outputfiles_info : dict
        `"function"` : str
            The name of the function calling.

        `"variable_name"` : str
            The name of the variable being passed.

        `"value"` : str
            If `inputs` is a str, then a comma-separated string of the root 
            output file names, e.g. "spectra00001, spectra00002".  The number 
            of files must be the same as in `files`.  

            If `inputs` is a list, then a prefix for the output files, e.g. 
            "spectra". 

    inputfiles_exist : {True, False}
        Set to True to test whether the innput files exist.
        Set to False to not test whether the input files exist.    

    outputpath_exist : {True, False}
        Set to True to test whether the output path exists.
        Set to False to not test whether the output path exists.    


    Returns
    -------
    dict
        `"input_prefix"` : str

        `"input_fullnames"` : str 

        `"input_fullpaths"` : str

        `"output_prefix"` : str

        `"output_rootnames"` : str

        `"output_fullnames"` : str

        `"output_fullpaths"` : str

        `"readmode"` : str

        `"nfiles"` : str
    
    """

    #
    # Check the input parmameters
    #

    # fmt: off

    check_parameter('inoutfiles_to_fullpaths', 'input_path', 
                    input_path, 'str')

    check_parameter('inoutfiles_to_fullpaths', 'inputs', 
                    inputs, ['str','list'], list_types=['str','str'])

    check_parameter('inoutfiles_to_fullpaths', 'nint', 
                    nint, 'int')

    check_parameter('inoutfiles_to_fullpaths', 'input_suffix', 
                    input_suffix, 'str')

    check_parameter('inoutfiles_to_fullpaths', 'input_extension', 
                    input_extension, 'str')

    check_parameter('inoutfiles_to_fullpaths', 'output_path', 
                    output_path, 'str')

    check_parameter('inoutfiles_to_fullpaths', 'outputfiles_info', 
                    outputfiles_info, 'dict')

    check_parameter('inoutfiles_to_fullpaths', 'inputfiles_exist', 
                    inputfiles_exist, 'bool')
    
    check_parameter('inoutfiles_to_fullpaths', 'outputpath_exist', 
                    outputpath_exist, 'bool')

    # fmt: on

    #
    # Does the output path exist?
    #

    if outputpath_exist is True:

        if os.path.exists(output_path) is False:

            message = '`output_path` does not exist.'
            raise pySpextoolError(message)
            
    #
    # Figure out whether you are in FILENAME mode or INDEX mode
    #

    if isinstance(inputs, str):

        # You are in FILENAME mode

        input_fullnames = inputs.replace(" ", "").split(',')
        input_fullpaths = make_full_path(
            input_path, 
            input_fullnames, 
            exist=inputfiles_exist)

        input_prefix = None
        readmode = 'filename'
        
    else:

        # You are in INDEX mode

        input_prefix = inputs[0]
        nums = inputs[1]

        indexinfo={
            'nint': nint, 
            'prefix': input_prefix, 
            'suffix': input_suffix, 
            'extension': input_extension}
                                      
        input_fullpaths = make_full_path(
            input_path, 
            nums, 
            indexinfo=indexinfo,
            exist=inputfiles_exist)

        readmode = 'index'
        
    input_fullnames = [os.path.basename(x) for x in input_fullpaths]

    #
    # Now deal with the output files
    #

    if readmode == 'filename':

        output_filenames = outputfiles_info['value'].replace(" ", "").split(',')
        
        for file in output_filenames:

            check_sansfits(
                file,
                outputfiles_info['variable_name'],
                outputfiles_info['function']
            )

        output_filenames = [x+'.fits' for x in output_filenames]

        output_fullpaths = make_full_path(
            output_path, 
            output_filenames, 
            exist=False)

        output_prefix = None
        
    if readmode == 'index':

        output_prefix = outputfiles_info['value']
        nums = inputs[1]

        indexinfo={
            'nint': nint, 
            'prefix': output_prefix, 
            'suffix':'',  
            'extension':'.fits'}
                                      
        output_fullpaths = make_full_path(
            output_path, 
            nums, 
            indexinfo=indexinfo,
            exist=False)
        
    output_fullnames = [os.path.basename(x) for x in output_fullpaths]
    output_rootnames = [x[:-5] for x in output_fullnames]
    
    #
    # Do the numbers match?
    #

    if len(input_fullnames) != len(output_fullnames):

        message = (
            'The number of input files does '
            'not match the number of output files.'
        )
        raise pySpextoolError(message)

    #
    # Package up and return
    #

    dict = {
        'input_prefix':input_prefix,
        'input_fullnames':input_fullnames,
        'input_fullpaths':input_fullpaths,
        'output_prefix':output_prefix,
        'output_rootnames':output_rootnames,
        'output_fullnames':output_fullnames,
        'output_fullpaths':output_fullpaths,
        'readmode':readmode,
        'nfiles':len(input_fullnames)
    }

    return dict

    
def reorder_irtf_files(
        fullpaths:str | list):

    """
    reorder_irtf_files


    Parameters
    ----------
    fullpaths : str or list
        The fullpaths of IRTF FITS files

    Returns
    -------
    tuple
         tuple[0] : A list fullpaths names ordered such that the beams are 
                    ababab...

         tuple[1] : A npdarray index array ordered such that the beams are 
                    ababab...
        
    """

    #
    # Check parameters
    #
    
    check_parameter('reorder_irtf_files', 'fullpaths', fullpaths,
                    ['str','list'])

    #
    # Check a few things
    #
    
    if isinstance(fullpaths, str):
        fullpaths = [fullpaths]
    
    nfiles = len(fullpaths)

    if nfiles % 2 !=0:

        message = '`fullpaths` must contain an even number of images.'
        raise pySpextoolError(message)

    #
    # Create index array
    #

    indices = np.arange(nfiles)

    #
    # Now do the loop
    #
    
    for i in range(nfiles//2):

        # Pull the beam label from the file name
        
        position = fullpaths[i*2].rfind('.fits')
        beam = fullpaths[i*2][position-1]

        
        # If it is 'b', switch the filesnames
        
        if beam == 'b':

            tmp1 = fullpaths[i*2] 
            fullpaths[i*2] = fullpaths[i*2+1]
            fullpaths[i*2+1] = tmp1

            tmp2 = indices[i*2]
            indices[i*2] = indices[i*2+1]
            indices[i*2+1] = tmp2
            
    return fullpaths, indices
    


