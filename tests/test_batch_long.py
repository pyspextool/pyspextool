import os

import batch_test_utils
import pytest

from pyspextool.batch import batch

testdatafold = os.path.join('tests','test_data/')
if os.path.exists(testdatafold)==False: testdatafold = os.path.join(batch.CODEDIR,"tests","test_data/")
if os.path.exists(testdatafold)==False:
    raise ValueError('Cannot find test data in {} or {}'.format(os.path.join(batch.CODEDIR,"../../tests/test_data/"),os.path.join(batch.CODEDIR,"tests","test_data/")))

log_test_file = 'log_test.csv'
driver_test_file = 'driver_test_tmp.txt'


@pytest.mark.slow
@pytest.mark.parametrize('inst', ['spex-prism','uspex-prism','spex-SXD','uspex-SXD','spex-LXD','uspex-LXD'])
def test_batch_fullpass_all_instruments(inst,testdatafold=testdatafold,clean=True):
    '''
    Purpose
    -------
    runs a full pass reduction on all instrument/mode combinations (slow; excluded by default, run with -m slow)

    '''
    batch_test_utils.run_fullpass_reduction(inst,testdatafold,log_test_file,driver_test_file,clean=clean)
