import pyspextool as ps
from pyspextool.batch import batch
import glob
import os
import pandas as pd
from pathlib import Path
import pytest
import time


testdatafold = os.path.join('tests','test_data/')
if os.path.exists(testdatafold)==False: testdatafold = os.path.join(batch.CODEDIR,"tests","test_data/")
if os.path.exists(testdatafold)==False: 
    raise ValueError('Cannot find test data in {} or {}'.format(os.path.join(batch.CODEDIR,"../../tests/test_data/"),os.path.join(batch.CODEDIR,"tests","test_data/")))

log_test_file = 'log_test.csv'
driver_test_file = 'driver_test.txt'


def test_acc(accfile=batch.STANDARD_ACC_FILE):
    '''
    Purpose
    -------
    Checks the ACC catalog can be read in successfully

    '''
    assert os.path.exists(accfile), 'Cannot find ACC catalog file {}'.format(accfile)
    dp = pd.read_csv(accfile)
    assert isinstance(dp, pd.core.frame.DataFrame), 'ACC file {} is not a pandas dataframe'.format(accfile)
    assert len(dp)>0, 'ACC file {} has no entries'.format(accfile)
    for x in list(dp.keys()):
        assert x in list(dp.columns), 'Could not find ACC column {} in ACC file {}'.format(x,accfile)
    return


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
    assert os.path.exists(log_file), 'Could not find log file {} after creation'.format(log_file)
    assert os.path.exists(log_file.replace('.csv','.html')), 'Could not find log file {} after creation'.format(log_file.replace('.csv','.html'))
    dp = pd.read_csv(log_file)
    assert isinstance(dp, pd.core.frame.DataFrame), 'Log file parameter error: not a pandas dataframe for log file {}'.format(log_file)
    assert len(dp)>0, 'Found no lines in {}'.format(log_file)
    for x in batch.LOG_PARAMETERS['COLUMNS']:
        assert x in list(dp.columns), 'Could not find required column {} in log file {}'.format(x,log_file)
    for x in batch.SIMBAD_COLS:
        assert x in list(dp.columns), 'Could not find required SIMBAD column {} in log file {}'.format(x,log_file)

# cleanup
    os.remove(log_file)
    os.remove(log_file.replace('.csv','.html'))
    return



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

# process folders and write log
    dp = batch.processFolder(os.path.join(rfold, "data/"),verbose=False)
    batch.writeLog(dp,log_file=log_file,verbose=False)

# read log and make driver file
    dp = pd.read_csv(log_file)
    batch.writeDriver(dp,driver_file=driver_file,data_folder=os.path.join(rfold, "data"),check=False,create_folders=True,verbose=False)

# tests
    assert os.path.exists(driver_file), 'Could not find driver file {} after creation'.format(driver_file)
    par = batch.readDriver(driver_file,verbose=False)
    assert isinstance(par, dict), 'Driver file parameter error: not a dictionary for driver file {}'.format(driver_file)
    for x in batch.BATCH_PARAMETERS:
        assert x in list(par.keys()), 'Could not find required parameter {} in driver file {}'.format(x,driver_file)

# cleanup
    os.remove(log_file)
    os.remove(driver_file)

    return

@pytest.mark.parametrize('inst', ['spex-prism'])
def test_batch_fullpass(inst,log_file=log_test_file,driver_file=driver_test_file,testdatafold=testdatafold,clean=True):
    '''
    Purpose
    -------
    runs a full pass reduction on ONLY the spex prism data

    ''' 

# set cutoff time of files present for later removal - older than 1 day in past
    cutoff = time.time()-(24*3600)

# set up
    basefold = os.path.join(testdatafold,'raw',inst)
    assert os.path.exists(basefold), 'Could not find base folder {}'.format(basefold)
    datafold = os.path.join(basefold,batch.REDUCTION_FOLDERS[0])
    assert os.path.exists(datafold), 'Could not find data folder {}'.format(datafold)
    calsfold = os.path.join(basefold,batch.REDUCTION_FOLDERS[1])
    if os.path.exists(calsfold)==False: os.mkdir(calsfold)
    assert os.path.exists(calsfold)==True, 'Could not find cals folder {}'.format(calsfold)
    procfold = os.path.join(basefold,batch.REDUCTION_FOLDERS[2])
    if os.path.exists(procfold)==False: os.mkdir(procfold)
    assert os.path.exists(procfold)==True, 'Could not find proc folder {}'.format(procfold)
    qafold = os.path.join(basefold,batch.REDUCTION_FOLDERS[3])
    if os.path.exists(qafold)==False: os.mkdir(qafold)
    assert os.path.exists(qafold)==True, 'Could not find QA folder {}'.format(qafold)
    log_file = os.path.join(qafold, log_file)
    driver_file = os.path.join(procfold, driver_file)

# make log
    dp = batch.processFolder(datafold)
    batch.writeLog(dp,log_file=log_file)
    batch.log_to_html(log_file)
    assert os.path.exists(log_file), 'Could not find log file {} after creation'.format(log_file)
    assert os.path.exists(log_file.replace('.csv','.html')), 'Could not find log file {} after creation'.format(log_file.replace('.csv','.html'))

# make driver
    dp = pd.read_csv(log_file)
    batch.writeDriver(dp,driver_file=driver_file,data_folder=datafold,verbose=False)
    assert os.path.exists(driver_file), 'Could not find driver file {} after creation'.format(driver_file)

# setup parameters and run reduction
    par = batch.readDriver(driver_file)
    par['DRIVER_FILE'] = driver_file
    par['LOG_FILE'] = log_file
    par['OVERWRITE'] = True
    par['PROFILE-CHECK'] = False
    batch.batchReduce(par,verbose=True)

# check main QA outputs are present
    assert os.path.exists(os.path.join(qafold,batch.BATCH_PARAMETERS['QA_IMAGE_FOLDER']))==True
    assert os.path.exists(os.path.join(qafold,batch.BATCH_PARAMETERS['QA_SPECTRA_FOLDER']))==True
    assert os.path.exists(os.path.join(qafold,batch.QA_PARAMETERS['FILENAME']))==True
# check calibration data are present
    for x in ['wavecal','flat']:
        files = glob.glob(os.path.join(calsfold,'{}*.fits'.format(x)))
        assert len(files)>0, 'Could not find any {} files in cals folder'.format(x)
        files = glob.glob(os.path.join(qafold,'images','{}*.png'.format(x)))
        assert len(files)>0, 'Could not find any {} files in qa image folder'.format(x)
# check intermediate outputs are present
    for x in ['SPECTRA_FILE_PREFIX','COMBINED_SPECTRA_FILE_PREFIX','TELLURIC_FILE_PREFIX','CALIBRATED_FILE_PREFIX']:
        files = glob.glob(os.path.join(procfold,'{}*.fits'.format(batch.BATCH_PARAMETERS[x])))
        assert len(files)>0, 'Could not find any {} files in proc folder'.format(batch.BATCH_PARAMETERS[x])
        if x != 'TELLURIC_FILE_PREFIX':
            files = glob.glob(os.path.join(qafold,'images','{}*.png'.format(batch.BATCH_PARAMETERS[x])))
            assert len(files)>0, 'Could not find any {} files in qa image folder'.format(batch.BATCH_PARAMETERS[x])
        if x == 'CALIBRATED_FILE_PREFIX':
            files = glob.glob(os.path.join(qafold,'spectra','{}*.fits'.format(batch.BATCH_PARAMETERS[x])))
            assert len(files)>0, 'Could not find any {} files in qa spectra folder'.format(batch.BATCH_PARAMETERS[x])            
# check final spectra are present
    files = glob.glob(os.path.join(procfold,'{}*.fits'.format(inst)))
    assert len(files)>0, 'Could not find any {} files in proc folder'.format(inst)
    files = glob.glob(os.path.join(qafold,'images','{}*.png'.format(inst)))
    assert len(files)>0, 'Could not find any {} files in qa image folder'.format(inst)
    files = glob.glob(os.path.join(qafold,'spectra','{}*.fits'.format(inst)))
    assert len(files)>0, 'Could not find any {} files in qa spectra folder'.format(inst)

# clean up
    if clean==True:
        for f in Path(basefold).rglob('*'):
            if f.is_file() and f.stat().st_mtime > cutoff: 
                f.unlink()
        for f in Path(basefold).rglob('*'):
            if f.is_dir() and f.name not in batch.REDUCTION_FOLDERS and f.stat().st_mtime > cutoff: 
                if next(f.iterdir(),None) is None: f.rmdir()
# sticky file
        if os.path.exists(os.path.join(qafold,'qa.css')): os.remove(os.path.join(qafold,'qa.css'))
    return

