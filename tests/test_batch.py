import os

import batch_test_utils
import pandas as pd
import pytest

from pyspextool.batch import batch

testdatafold = os.path.join('tests','test_data/')
if os.path.exists(testdatafold)==False: testdatafold = os.path.join(batch.CODEDIR,"tests","test_data/")
if os.path.exists(testdatafold)==False: 
    raise ValueError('Cannot find test data in {} or {}'.format(os.path.join(batch.CODEDIR,"../../tests/test_data/"),os.path.join(batch.CODEDIR,"tests","test_data/")))

log_test_file = 'log_test.csv'
driver_test_file = 'driver_test_tmp.txt'


def test_acc(accfile=batch.STANDARD_ACC_FILE):
    '''
    Purpose
    -------
    Checks the ACC catalog can be read in successfully

    '''
    assert os.path.exists(accfile), f'Cannot find ACC catalog file {accfile}'
    dp = pd.read_csv(accfile)
    assert isinstance(dp, pd.core.frame.DataFrame), f'ACC file {accfile} is not a pandas dataframe'
    assert len(dp)>0, f'ACC file {accfile} has no entries'
    for x in list(dp.keys()):
        assert x in list(dp.columns), f'Could not find ACC column {x} in ACC file {accfile}'


@pytest.mark.parametrize('inst', ['spex-prism','spex-LXD','spex-SXD','uspex-prism','uspex-LXD','uspex-SXD'])
def test_batch_log(inst,log_file=log_test_file,testdatafold=testdatafold):
    '''
    Purpose
    -------
    Checks that logs can be made and read

    ''' 
# setup
    rfold = os.path.join(testdatafold,'raw', inst)
    pfold = os.path.join(testdatafold, 'processed', inst)
    log_file = os.path.join(pfold, "qa", log_file)

# process folders and write log    
    dp = batch.processFolder(os.path.join(rfold, "data",""),verbose=False)
    batch.writeLog(dp,log_file=log_file,verbose=False)
    batch.log_to_html(log_file)
# tests
    assert os.path.exists(log_file), f'Could not find log file {log_file} after creation'
    assert os.path.exists(log_file.replace('.csv','.html')), 'Could not find log file {} after creation'.format(log_file.replace('.csv','.html'))
    dp = pd.read_csv(log_file)
    assert isinstance(dp, pd.core.frame.DataFrame), f'Log file parameter error: not a pandas dataframe for log file {log_file}'
    assert len(dp)>0, f'Found no lines in {log_file}'
    for x in batch.LOG_PARAMETERS['COLUMNS']:
        assert x in list(dp.columns), f'Could not find required column {x} in log file {log_file}'
    for x in batch.SIMBAD_COLS:
        assert x in list(dp.columns), f'Could not find required SIMBAD column {x} in log file {log_file}'

# cleanup
    os.remove(log_file)
    os.remove(log_file.replace('.csv','.html'))



@pytest.mark.parametrize('inst', ['spex-prism','spex-LXD','spex-SXD','uspex-prism','uspex-LXD','uspex-SXD'])
def test_batch_driver(inst,log_file=log_test_file,driver_file=driver_test_file,testdatafold=testdatafold):
    '''
    Purpose
    -------
    Checks that driver file can be made and read

    ''' 
# setup
    rfold = os.path.join(testdatafold,'raw', inst)
    pfold = os.path.join(testdatafold, 'processed', inst)
    log_file = os.path.join(pfold, "qa", log_file)
    driver_file = os.path.join(pfold, "proc", driver_file)

# note which folders already existed, since create_folders=True below may create new ones
    proc_fold = os.path.join(pfold, "proc")
    qa_fold = os.path.join(pfold, "qa")
    proc_fold_existed = os.path.exists(proc_fold)
    qa_fold_existed = os.path.exists(qa_fold)

# process folders and write log
    dp = batch.processFolder(os.path.join(rfold, "data/"),verbose=False)
    batch.writeLog(dp,log_file=log_file,verbose=False)

# read log and make driver file
    dp = pd.read_csv(log_file)
    batch.writeDriver(dp,driver_file=driver_file,data_folder=os.path.join(rfold, "data"),check=False,create_folders=True,verbose=False)

# tests
    assert os.path.exists(driver_file), f'Could not find driver file {driver_file} after creation'
    par = batch.readDriver(driver_file,verbose=False)
    assert isinstance(par, dict), f'Driver file parameter error: not a dictionary for driver file {driver_file}'
    for x in batch.BATCH_PARAMETERS:
        assert x in list(par.keys()), f'Could not find required parameter {x} in driver file {driver_file}'

# cleanup: only remove what this test created
    os.remove(log_file)
    os.remove(driver_file)
    if not qa_fold_existed and os.path.exists(qa_fold): os.rmdir(qa_fold)
    if not proc_fold_existed and os.path.exists(proc_fold): os.rmdir(proc_fold)


@pytest.mark.parametrize('inst', ['spex-prism'])
def test_batch_fullpass(inst,log_file=log_test_file,driver_file=driver_test_file,testdatafold=testdatafold,clean=True):
    '''
    Purpose
    -------
    runs a full pass reduction on ONLY the spex prism data

    '''
    batch_test_utils.run_fullpass_reduction(inst,testdatafold,log_file,driver_file,clean=clean)

