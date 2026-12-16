from os.path import join
from pyspextool.io import files
from pyspextool.io.files import check_file, extract_filestring, make_full_path
#from pyspextool.io.convert_fits import convert_to_fits, spectrum_isplottable
from pyspextool.io.files import inoutfiles_to_fullpaths
import pytest
from os.path import exists
from pyspextool.pyspextoolerror import pySpextoolError


def test_check_file():

    result = check_file(files.__file__)
    print(result)
    assert exists(result) is True

#    with pytest.raises(ValueError):
#        result = check_file(files.__file__+'a')


def test_extract_filestring():

    files = '1-3,5,7,10-12'
    result = extract_filestring(files, 'index')
    assert result == [1, 2, 3, 5, 7, 10, 11, 12]

    files = 'spec1.fits,spec2.fits'
    result = extract_filestring(files, 'filename')
    assert result == ['spec1.fits', 'spec2.fits']

    files = 'spec1.fits,spec2.fits'
    with pytest.raises(ValueError):
        result = extract_filestring(files, 'filenames')


#def test_make_full_path():
#    files = '626-628'
#    dir = 'test_data/processed/spex-SXD/proc/'
#    result = make_full_path(dir, files, indexinfo={'nint': 4,
#                                                   'prefix': 'spectra',
#                                                   'suffix': '.fits',
#                                                   'extension': ''})
#    print(result)
#    assert result == ['tests/test_data/processed/spex-SXD/proc/spectra0626.fits',
#                      'tests/test_data/processed/spex-SXD/proc/spectra0627.fits',
#                      'tests/test_data/processed/spex-SXD/proc/spectra0628.fits']
#

def test_inoutfiles_to_fullpaths():

    nint = 5

    input_suffix = '.[ab]'
    inputs = ['spc-','1-2']
    input_extension = '.fits'
    input_path = 'tests/test_data/raw/uspex-SXD/data/'

    outputfiles_info = {"function":'test_inoutfiles_to_fullpaths',
                        "variable_name":'test',
                        "value":'spectra',
                        }
    output_path = 'tests/test_data/'

    result = inoutfiles_to_fullpaths(input_path,
                                inputs,
                                nint,
                                input_suffix,
                                input_extension,
                                output_path,
                                outputfiles_info)


    assert result == {'input_prefix':'spc-','input_fullnames': ['spc-00001.a.fits', 'spc-00002.b.fits'], 'input_fullpaths': ['tests/test_data/raw/uspex-SXD/data/spc-00001.a.fits', 'tests/test_data/raw/uspex-SXD/data/spc-00002.b.fits'], 'output_prefix':'spectra', 'output_rootnames': ['spectra00001', 'spectra00002'], 'output_fullnames':['spectra00001.fits', 'spectra00002.fits'], 'output_fullpaths': ['tests/test_data/spectra00001.fits', 'tests/test_data/spectra00002.fits'], 'readmode': 'index', 'nfiles': 2}


    input_suffix = '.[ab]'
    inputs = 'spc-00001.a.fits,spc-00002.b.fits'
    input_extension = '.fits'
    input_path = 'tests/test_data/raw/uspex-SXD/data/'


    outputfiles_info = {"function":'test_inoutfiles_to_fullpaths',
                        "variable_name":'test',
                        "value":'spectra00001, spectra00002',
                        }


    output_path = 'tests/test_data/'

    result = inoutfiles_to_fullpaths(input_path,
                                inputs,
                                nint,
                                input_suffix,
                                input_extension,
                                output_path,
                                outputfiles_info)


    assert result == {'input_prefix':None,'input_fullnames': ['spc-00001.a.fits', 'spc-00002.b.fits'], 'input_fullpaths': ['tests/test_data/raw/uspex-SXD/data/spc-00001.a.fits', 'tests/test_data/raw/uspex-SXD/data/spc-00002.b.fits'], 'output_prefix':None, 'output_rootnames': ['spectra00001', 'spectra00002'], 'output_fullnames':['spectra00001.fits', 'spectra00002.fits'], 'output_fullpaths': ['tests/test_data/spectra00001.fits', 'tests/test_data/spectra00002.fits'], 'readmode': 'filename', 'nfiles': 2}



#    assert result == {'input_filenames': ['spc-00001.a.fits', 'spc-00002.b.fits'], 'input_fullpaths': ['tests/test_data/raw/uspex-SXD/data/spc-00001.a.fits', 'tests/test_data/raw/uspex-SXD/data/spc-00002.b.fits'], 'output_filenames': ['spectra00001', 'spectra00002'], 'output_fullpaths': ['tests/test_data/spectra00001', 'tests/test_data/spectra00002'], 'readmode': 'filename', 'nfiles': 2}

