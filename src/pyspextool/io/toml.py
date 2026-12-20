from typing import Any

from pyspextool.io.check import check_parameter
from pyspextool.pyspextoolerror import pySpextoolError


def compare_user2toml(
        toml_dictionary:dict,
        *args):

    """
    Returns either the user or toml value for a given parameter.

    Parameters
    ----------
    toml_dictionary : dict
        A dictionary created from a .toml file.  Assumes either double 
        or triple nested.

    *args : dict
        A dictionary whose key is the full toml table key structure, 
        e.g., key1.key2.key3 and the user value.

    Returns
    -------
    dict 

    'key3' : value

    """

    # Define an empty output dictionary
        
    output = {}

    # Loop over each value passed via *args

    for dict in args:
            
        key = list(dict)[0]
        keys = key.split('.')

        if dict[key] is not None:
                
            # The user passed a value, so pass it along.
            
            output.update({keys[-1]:dict[key]})    
            
        else:

            # The user did not pass a value and so get the default value
            
            value = toml_dictionary

            for key in keys:

                value = value[key]
                    
            output.update({keys[-1]:value})    
            
    return output

def update_tomldict(
        toml_dictionary:dict,
        *args):

    """
    Returns either the user or toml value for a given parameter.

    Parameters
    ----------
    toml_dictionary : dict
        A dictionary created from a .toml file.

    *args : dict
        A dictionary whose key is the full toml table key structure, 
        e.g., xxxx.yyyy.zzzz and the user value.

    Returns
    -------
    dict 

    """

    for dict in args:
        
        key = list(dict)[0]
        keys = key.split('.')

        if dict[key] is not None:
            
            if len(keys) == 2:
                toml_dictionary[keys[0]][keys[1]] = dict[key]

            if len(keys) == 3:
                toml_dictionary[keys[0]][keys[1]][keys[2]] = dict[key]

    return toml_dictionary


def compare_toml_dictionaries(
    package_toml_dictionary:dict,
    user_toml_dictionary:dict,
):

    """
    Returns parameter_toml_dictionary with values from user_toml_dictionary.

    Parameters
    ----------
    package_toml_dictionary : dict
        A dictionary created from the pySpextool parameter.toml package file.
        The first key must be 'toml_fullpath' and contain the fullpath to the 
        toml file.  

    user_toml_dictionary : dict
        A dictionary created from a pySpextool user .toml file.  The first 
        key must be 'toml_fullpath' and contain the fullpath to the toml file.  

    Returns
    -------
    dict 
       The same dictionary as `anchor_toml_dictionary` but with values updated
       from `update_toml_dictionary` if given.

    Notes
    -----
    This was written by Claude Opus 5.5 to avoid having to think too hard.

    """

    # 
    # Do standard checks
    #

    # fmt: off

    check_parameter('compare_toml_dictionary', 'package_toml_dictionary', 
                    package_toml_dictionary, 'dict')

    check_parameter('compare_toml_dictionary', 'user_toml_dictionary', 
                    user_toml_dictionary, 'dict')
    
    # fmt: on


    toml_fullpath = user_toml_dictionary['toml_fullpath']

    update = dict(list(user_toml_dictionary.items())[1:]) 
    stack = [(package_toml_dictionary, update, '')]

    while stack:
        b, n, path = stack.pop()
        for key, value in n.items():
            here = f'{path}.{key}' if path else key
            if key not in b:
                message = (
                    f"Unknown parameter '{here}' in user toml file "+
                    toml_fullpath
                )
                raise pySpextoolError(message)

            if isinstance(value, dict) and isinstance(b.get(key), dict):
                stack.append((b[key], value, here))   # handle this sub-table later
            else:
                b[key] = value

    return package_toml_dictionary




#def get_tomlparameter(
#    parameter_name:list | str,
#    default_toml:dict,
#    user_toml:dict | None,
#    user_value):
#
#    """
#    To return the value from the user, user toml file, or default toml file.
#
#    Parameters
#    ----------
#    parameter_name : list or str
#       
#    default_toml : dict
#    
#    user_toml : dict
#
#    user_value : 
#        A value passed by the user for this parameter.
#
#    """
#    
#    #
#    # Check the parameters
#    # 
#
#    check_parameter('get_tomlparameter', 'parameter_name',
#                    parameter_name, ['list', 'str'])
#
#    check_parameter('get_tomlparameter', 'default_toml',
#                    default_toml, 'dict')
#
#    check_parameter('get_tomlparameter', 'user_toml',
#                    user_toml, ['dict','NoneType'])
#
#    #
#    # First check to see if the parameter exists in the default toml
#    #
#
#    default_value = default_toml
#
#    try:
#        for key in parameter_name:
#            default_value = default_value[key]
#
#    except KeyError:
#
#        message = 'The parameter '+".".join(parameter_name)+' does not '+\
#            'exist in '+default_toml['toml_fullpath']+'.'
#        raise pySpextoolError(message)
#        
#    #
#    # Now start the process 
#    #
#
#    if user_value is not None:
#
#        # Return the user value
#
#        return user_value
#
#    if user_toml is not None:
#
#        # Check to see if it is exists
#
#        value = user_toml
#
#        try:
#            for key in parameter_name:
#                value = value[key]
#
#            # Return the user toml value
#
#            return value
#
#        except KeyError:
#
#            # Return the default toml value
#
#            return default_value

        
