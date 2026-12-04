import pyspextool as ps
from pyspextool.batch import batch
import os
import pandas as pd
import logging


testdatafold = os.path.join('tests','test_data/')
if os.path.exists(testdatafold)==False: testdatafold = os.path.join(batch.CODEDIR,"tests","test_data/")
if os.path.exists(testdatafold)==False: 
    raise ValueError('Cannot find test data in {} or {}'.format(os.path.join(batch.CODEDIR,"../../tests/test_data/"),os.path.join(batch.CODEDIR,"tests","test_data/")))

rawfold = os.path.join(testdatafold, "raw/")
procfold = os.path.join(testdatafold, "processed/")


def test_batch_log(testdatafold=testdatafold,rawfold=rawfold,procfold=procfold,verbose=batch.ERROR_CHECKING):
    '''
    Purpose
    -------
    Checks that logs can be made and read

    ''' 
# process files and generate a test log
    test_instruments = ['spex-prism','spex-LXD','spex-SXD','uspex-prism','uspex-LXD','uspex-SXD']
    log_test_file = 'log_test.csv'
    driver_test_file = 'driver_test.txt'
    if verbose==True: logging.info('...checking that code can generate log')
    for inst in test_instruments:
        rfold = os.path.join(rawfold, inst)
        pfold = os.path.join(procfold, inst)
        logfile = os.path.join(pfold, "qa", log_test_file)
        print(inst,rfold,pfold,logfile)
        dp = batch.processFolder(os.path.join(rfold, "data/"),verbose=False)
        batch.writeLog(dp,logfile,verbose=False)
        assert os.path.exists(logfile), 'Could not find log file {} after creation'.format(logfile)
        dp = pd.read_csv(logfile)
        assert isinstance(dp, pd.core.frame.DataFrame), 'Log file parameter error: not a pandas dataframe for log file {}'.format(logfile)
        assert len(dp)>0
        for x in batch.LOG_PARAMETERS['COLUMNS']:
            assert x in list(dp.columns), 'Could not find required column {} in log file {}'.format(x,logfile)
        for x in batch.SIMBAD_COLS:
            assert x in list(dp.columns), 'Could not find required SIMBAD column {} in log file {}'.format(x,logfile)
        if verbose==True: logging.info('\t{}: PASS'.format(inst))

# CLEANUP
# remove generated files
        os.remove(logfile)

def test_batch_driver(testdatafold=testdatafold,rawfold=rawfold,procfold=procfold,verbose=batch.ERROR_CHECKING):
    '''
    Purpose
    -------
    Checks that driver file can be made and read

    ''' 
# process files and generate a test log
    test_instruments = ['spex-prism','spex-LXD','spex-SXD','uspex-prism','uspex-LXD','uspex-SXD']
    log_test_file = 'log_test.csv'
    driver_test_file = 'driver_test.txt'
    if verbose==True: logging.info('...checking that code can generate log')
    for inst in test_instruments:
        rfold = os.path.join(rawfold, inst)
        pfold = os.path.join(procfold, inst)
# make log firs
        logfile = os.path.join(pfold, "qa", log_test_file)
        driverfile = os.path.join(pfold, "proc", driver_test_file)
        dp = batch.processFolder(os.path.join(rfold, "data/"),verbose=False)
        batch.writeLog(dp,logfile,verbose=False)
# read log and make driver file
        dp = pd.read_csv(logfile)
        batch.writeDriver(dp,driverfile,data_folder=os.path.join(rfold, "data"),check=False,create_folders=False,verbose=False)
        assert os.path.exists(driverfile), 'Could not find driver file {} after creation'.format(driverfile)
# check driver file parameters
        par = batch.readDriver(driverfile,verbose=False)
        assert isinstance(par, dict), 'Driver file parameter error: not a dictionary for driver file {}'.format(driverfile)
        for x in batch.BATCH_PARAMETERS:
            assert x in list(par.keys()), 'Could not find required parameter {} in driver file {}'.format(x,driverfile)
        if verbose==True: logging.info('\t{}: PASS'.format(inst))

# CLEANUP
# remove generated files
        os.remove(logfile)
        os.remove(driverfile)

    return

def test_batch_fullpass(testdatafold=testdatafold,rawfold=rawfold,procfold=procfold,verbose=batch.ERROR_CHECKING):
    '''
    Purpose
    -------
    runs a full pass reduction

    ''' 
    test_instruments = ['spex-prism']
    log_test_file = 'log_test.csv'
    driver_test_file = 'driver_test.txt'
    pass


def test_standard_blocks_match_combined_spectra(tmp_path, monkeypatch):
    monkeypatch.setattr(ps, 'pyspextool_setup', lambda *args, **kwargs: None)
    monkeypatch.setitem(batch.setup.state, 'nint', 4)
    data = tmp_path / 'data'
    data.mkdir()
    rows = []

    def add_frames(numbers, name, kind, mode='Prism', bmag=7.1, vmag=7.0):
        for number in numbers:
            rows.append({
                'FILE': f'spc{number:04d}.a.fits', 'INSTRUMENT': 'spex',
                'UT_DATE': '2024-01-01', 'OBSERVER': 'observer', 'PROGRAM': 'program',
                'TARGET_NAME': name, 'TARGET_TYPE': kind, 'MODE': mode,
                'RA': '01:00:00', 'DEC': '+10:00:00', 'AIRMASS': 1.0,
                'MJD': 60000 + number / 1000, 'LIT_SPT': 'A0V',
                'LIT_BMAG': bmag, 'LIT_VMAG': vmag,
            })

    add_frames(range(1, 5), batch.FLAT_NAME, 'calibration')
    add_frames(range(10, 14), 'standard', 'standard')
    add_frames(range(20, 22), 'target1', 'target')
    add_frames(range(30, 34), batch.FLAT_NAME, 'calibration')
    add_frames(range(40, 44), 'standard', 'standard', bmag=8.1, vmag=8.0)
    add_frames(range(50, 52), 'target2', 'target')
    add_frames(range(60, 62), 'standard', 'standard', mode='SXD')
    add_frames(range(70, 72), 'target3', 'target', mode='SXD')

    parameters = batch.writeDriver(
        pd.DataFrame(rows), str(tmp_path / 'driver.txt'), data_folder=str(data),
        create_folders=True, check=True, verbose=False,
    )
    standards = parameters['STANDARDS']
    targets = parameters['TARGETS']
    assert standards['FILES'] == ['10-13', '40-43', '60-61']
    assert standards['FLAT_FILE'] == ['flat1-4.fits', 'flat30-33.fits', 'flat1-4.fits']
    assert targets['STD_FILES'] == ['10-13', '40-43', '60-61']
    assert [standards['BMAG'][standards['FILES'].index(files)]
            for files in targets['STD_FILES']] == [7.1, 8.1, 7.1]
    assert [standards['VMAG'][standards['FILES'].index(files)]
            for files in targets['STD_FILES']] == [7.0, 8.0, 7.0]

    combined = []
    tellurics = []
    monkeypatch.setattr(ps.combine, 'combine',
                        lambda inputs, output, **kwargs: combined.append(output))
    monkeypatch.setattr(ps.telluric, 'telluric',
                        lambda *args, **kwargs: tellurics.append(args))
    for row in rows:
        if row['TARGET_TYPE'] != 'calibration':
            (tmp_path / 'proc' / row['FILE'].replace('spc', 'spectra').replace('.a.fits', '.fits')).touch()
    parameters.update({key: False for key in
                       ['CALIBRATIONS', 'PROFILE-CHECK', 'EXTRACT', 'MERGE', 'RENAME']})
    parameters.update({'COMBINE': True, 'FLUXTELL': True, 'QA_CONTINUOUS': False})
    batch.batchReduce(parameters, verbose=False)
    assert [call[1] for call in tellurics] == [
        'combspec10-13.fits', 'combspec40-43.fits', 'combspec60-61.fits']
    assert all(call[1].removesuffix('.fits') in combined for call in tellurics)
    assert [(call[2]['bmag'], call[2]['vmag']) for call in tellurics] == [
        (7.1, 7.0), (8.1, 8.0), (7.1, 7.0)]


def test_standard_blocks_exclude_isolated_frames(tmp_path, monkeypatch):
    monkeypatch.setattr(ps, 'pyspextool_setup', lambda *args, **kwargs: None)
    monkeypatch.setitem(batch.setup.state, 'nint', 4)
    data = tmp_path / 'data'
    data.mkdir()
    rows = []
    for number, name, kind, mode in [
        (1, batch.FLAT_NAME, 'calibration', 'Prism'),
        (2, batch.FLAT_NAME, 'calibration', 'Prism'),
        (3, batch.FLAT_NAME, 'calibration', 'Prism'),
        (11, 'standard', 'standard', 'Prism'),
        (10, 'standard', 'standard', 'Prism'),
        (20, 'target', 'target', 'Prism'),
        (30, 'standard', 'standard', 'Prism'),
        (40, 'other', 'standard', 'SXD'),
        (42, 'other', 'standard', 'SXD'),
        (50, 'target2', 'target', 'SXD'),
    ]:
        rows.append({
            'FILE': f'spc{number:04d}.a.fits', 'INSTRUMENT': 'spex',
            'UT_DATE': '2024-01-01', 'OBSERVER': 'observer', 'PROGRAM': 'program',
            'TARGET_NAME': name, 'TARGET_TYPE': kind, 'MODE': mode,
            'RA': '01:00:00', 'DEC': '+10:00:00', 'AIRMASS': 1.0,
            'MJD': 60000 + number / 1000, 'LIT_SPT': 'A0V',
            'LIT_BMAG': 7.1, 'LIT_VMAG': 7.0,
        })
    parameters = batch.writeDriver(
        pd.DataFrame(rows), str(tmp_path / 'driver.txt'), data_folder=str(data),
        create_folders=True, check=True, verbose=False,
    )
    assert parameters['STANDARDS']['FILES'] == ['10-11']
    assert parameters['TARGETS']['STD_FILES'] == ['10-11', 'UNKOWN']
