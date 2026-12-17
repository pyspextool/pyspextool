"""Shared helpers for the full-pass batch reduction tests in test_batch.py and test_batch_long.py."""
import glob
import os
from pathlib import Path

import pandas as pd

from pyspextool.batch import batch


def snapshot_paths(basefold):
    """Return the set of all paths (files and folders) currently under basefold."""
    return set(Path(basefold).rglob('*'))


def cleanup_new_paths(basefold, before):
    """Remove whatever is under basefold now that wasn't present in `before` (from snapshot_paths),
    deepest paths first so now-empty parent folders can be removed too."""
    after = snapshot_paths(basefold)
    new_paths = sorted(after - before, key=lambda p: len(p.parts), reverse=True)
    for p in new_paths:
        if p.is_file():
            p.unlink()
    for p in new_paths:
        if p.is_dir() and next(p.iterdir(), None) is None:
            p.rmdir()
    # sticky file: shared across instruments, written on first run, not caught by the snapshot diff
    qafold = os.path.join(basefold, batch.REDUCTION_FOLDERS[3])
    if os.path.exists(os.path.join(qafold, 'qa.css')):
        os.remove(os.path.join(qafold, 'qa.css'))


def run_fullpass_reduction(inst, testdatafold, log_file, driver_file, clean=True):
    """Run a full-pass batch reduction on a single instrument's test data and check outputs."""

# set up
    basefold = os.path.join(testdatafold,'raw',inst)
    assert os.path.exists(basefold), f'Could not find base folder {basefold}'
    datafold = os.path.join(basefold,batch.REDUCTION_FOLDERS[0])
    assert os.path.exists(datafold), f'Could not find data folder {datafold}'
    calsfold = os.path.join(basefold,batch.REDUCTION_FOLDERS[1])
    if os.path.exists(calsfold)==False: os.mkdir(calsfold)
    assert os.path.exists(calsfold)==True, f'Could not find cals folder {calsfold}'
    procfold = os.path.join(basefold,batch.REDUCTION_FOLDERS[2])
    if os.path.exists(procfold)==False: os.mkdir(procfold)
    assert os.path.exists(procfold)==True, f'Could not find proc folder {procfold}'
    qafold = os.path.join(basefold,batch.REDUCTION_FOLDERS[3])
    if os.path.exists(qafold)==False: os.mkdir(qafold)
    assert os.path.exists(qafold)==True, f'Could not find QA folder {qafold}'
# snapshot after the top-level reduction folders exist, so they're always kept
# even if this run created them fresh - only their newly-written contents get cleaned up
    before = snapshot_paths(basefold)
    log_file = os.path.join(qafold, log_file)
    driver_file = os.path.join(procfold, driver_file)

# make log
    dp = batch.processFolder(datafold)
    batch.writeLog(dp,log_file=log_file)
    batch.log_to_html(log_file)
    assert os.path.exists(log_file), f'Could not find log file {log_file} after creation'
    assert os.path.exists(log_file.replace('.csv','.html')), 'Could not find log file {} after creation'.format(log_file.replace('.csv','.html'))

# make driver
    dp = pd.read_csv(log_file)
    batch.writeDriver(dp,driver_file=driver_file,data_folder=datafold,verbose=False)
    assert os.path.exists(driver_file), f'Could not find driver file {driver_file} after creation'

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
        files = glob.glob(os.path.join(calsfold,f'{x}*.fits'))
        assert len(files)>0, f'Could not find any {x} files in cals folder'
        files = glob.glob(os.path.join(qafold,'images',f'{x}*.png'))
        assert len(files)>0, f'Could not find any {x} files in qa image folder'
# check intermediate outputs are present
    for x in ['SPECTRA_FILE_PREFIX','COMBINED_SPECTRA_FILE_PREFIX','TELLURIC_FILE_PREFIX','CALIBRATED_FILE_PREFIX']:
        files = glob.glob(os.path.join(procfold,f'{batch.BATCH_PARAMETERS[x]}*.fits'))
        assert len(files)>0, f'Could not find any {batch.BATCH_PARAMETERS[x]} files in proc folder'
        if x != 'TELLURIC_FILE_PREFIX':
            files = glob.glob(os.path.join(qafold,'images',f'{batch.BATCH_PARAMETERS[x]}*.png'))
            assert len(files)>0, f'Could not find any {batch.BATCH_PARAMETERS[x]} files in qa image folder'
        if x == 'CALIBRATED_FILE_PREFIX':
            files = glob.glob(os.path.join(qafold,'spectra',f'{batch.BATCH_PARAMETERS[x]}*.fits'))
            assert len(files)>0, f'Could not find any {batch.BATCH_PARAMETERS[x]} files in qa spectra folder'
# check final spectra are present
    files = glob.glob(os.path.join(procfold,f'{inst.lower()}*.fits'))
    assert len(files)>0, f'Could not find any {inst.lower()} files in proc folder'
    files = glob.glob(os.path.join(qafold,'images',f'{inst.lower()}*.png'))
    assert len(files)>0, f'Could not find any {inst.lower()} files in qa image folder'
    files = glob.glob(os.path.join(qafold,'spectra',f'{inst.lower()}*.fits'))
    assert len(files)>0, f'Could not find any {inst.lower()} files in qa spectra folder'

# clean up
    if clean==True:
        cleanup_new_paths(basefold, before)
