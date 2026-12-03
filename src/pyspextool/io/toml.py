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

        
