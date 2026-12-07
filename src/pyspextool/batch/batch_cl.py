# pyspextool batch driver function
# usage methods
#
# >> python batch_driver.py [base folder] 
# >> python batch_driver.py [data folder] [cal folder] [proc folder] [qa folder]
# >> python batch_driver.py --reduce-only [base folder]
# >> python batch_driver.py --qa-only [base folder]
#

import argparse
import copy
import logging
logger = logging.getLogger(__name__)
import os
import pandas as pd
from pathlib import Path
import shutil
import sys

from pyspextool.batch import batch, qa
from pyspextool.pyspextoolerror import pySpextoolError

LOG_FILE_PREFIX_DEFAULT = 'log'
DRIVER_FILE_PREFIX_DEFAULT = 'driver'
VERSION = batch.VERSION
AUTHORS = [
	'Adam Burgasser',
	'Vivian Liu'
	'Jean Marroquin',
	'Evan Watson']

# quick file check
def file_status(file):
	stat = Path(file).stat()
	return (stat.st_mtime,stat.st_size)

class runBatch():
	def __init__(self):
		parser = argparse.ArgumentParser(description='Runs the batch mode for pyspextool')
		parser.add_argument('inputs', nargs='*',
			help='main inputs, with the following options:'+\
			'\n\t(1) no inputs assumes user is in currently in a base folder that contains a "data" folder with raw files, in which "cals", "proc", and "qa" folders exist or will be created;'+\
			'\n\t(2) single input giving the path to a base folder that contains the "data" folder and optionally "cals", "proc", and "qa" folders;'+\
			'\n\t(3) two inputs giving the path to the data folder and then a path to a base folder in which "cals", "proc", and "qa" folders exist or will be created; or'+\
			'\n\t(4) three or four inputs giving the paths to the "data", "cals", "proc", and optionally "qa" folders, in that order')
		parser.add_argument('-l', metavar='log-file-prefix', nargs=1, default='',
			required=False, help='set log file prefix (default is "log")')
		parser.add_argument('-d', metavar='driver-filename', nargs=1, default='',
			required=False, help='set driver file name (default is "driver.txt")')
		parser.add_argument('-f', metavar='folder-name', nargs=1, default='',
			required=False, help='set to folder to be expanded (default is {} for legacy and {} for irsa'.format(batch.LEGACY_FOLDER,batch.IRSA_FOLDER))
# removed Nov 2026
		# parser.add_argument('--test', action='store_true',default=False,
		# 	required=False, help='set to test the pyspextool installation')
		parser.add_argument('--organize', action='store_true',default=False,
			required=False, help='organize the legacy archive download data files')
		parser.add_argument('--organize-legacy', action='store_true',default=False,
			required=False, help='organize the legacy archive download data files')
		parser.add_argument('--organize-irsa', action='store_true',default=False,
			required=False, help='organize the IRSA archive download data files')
		parser.add_argument('--only-log', action='store_true',default=False,
			required=False, help='set to just save a log file')
		parser.add_argument('--rebuild-log', action='store_true',default=False,
			required=False, help='set to rebuild the log file')
		parser.add_argument('--update-log', action='store_true',default=False,
			required=False, help='set to update the log html file (e.g., if a change is made to log csv file)')
		parser.add_argument('--only-driver', action='store_true',default=False,
			required=False, help='set to just generate driver file')
		parser.add_argument('--rebuild-driver', action='store_true',default=False,
			required=False, help='set to rebuild the driver file from the log')
		parser.add_argument('--only-cals', action='store_true',default=False,
			required=False, help='set to just process calibration files (skip log or driver generation, spectra reduction)')
		parser.add_argument('--no-cals', action='store_true',default=False,
			required=False, help='set to skip calibration file creation (otherwise happens by default')
		parser.add_argument('--only-profile', action='store_true',default=False,
			required=False, help='set to just extract the profiles (skip skip log or driver generation, extraction, flux/telluric calibration, merging)')
		parser.add_argument('--no-profile', action='store_true',default=False,
			required=False, help='set to skip profile check (happens by default)')
		parser.add_argument('--only-extract', action='store_true',default=False,
			required=False, help='set to just reduce spectra (skip log or driver generation, combining, flux/telluric calibration, merging)')
		parser.add_argument('--no-extract', action='store_true',default=False,
			required=False, help='set to skip spectral extraction (otherwise happens by default)')
		parser.add_argument('--re-extract', action='store_true',default=False,
			required=False, help='set to re-extract spectra (skip log, driver, and calibration generation), overwriting prior extractions)')
		parser.add_argument('--only-combine', action='store_true',default=False,
			required=False, help='set to just combined reduced spectra (skip log or driver generation, extraction, flux/telluric calibration, merging)')
		parser.add_argument('--no-combine', action='store_true',default=False,
			required=False, help='set to skip spectral file combination (otherwise happens by default)')
		parser.add_argument('--re-combine', action='store_true',default=False,
			required=False, help='set to recombine individual files (skip extraction) overwriting prior combined spectra')
		parser.add_argument('--only-fluxtell', action='store_true',default=False,
			required=False, help='set to just apply flux and telluric calibration (skip log or driver generation, extraction, combining, merging, renaming)')
		parser.add_argument('--no-fluxtell', action='store_true',default=False,
			required=False, help='set to skip flux and telluric calibration (otherwise happens by default)')
		parser.add_argument('--re-fluxtell', action='store_true',default=False,
			required=False, help='set to recalibrate, merge, and rename (skip extraction and combining), overwriting prior calibrated spectra')
		parser.add_argument('--only-calibrate', action='store_true',default=False,
			required=False, help='set to just apply flux and telluric calibration (skip log or driver generation, extraction, combining, merging, renaming)')
		parser.add_argument('--no-calibrate', action='store_true',default=False,
			required=False, help='set to skip flux and telluric calibration (otherwise happens by default)')
		parser.add_argument('--re-calibrate', action='store_true',default=False,
			required=False, help='set to recalibrate, merge, and rename (skip extraction and combining), overwriting prior calibrated spectra')
		parser.add_argument('--only-stitch', action='store_true',default=False,
			required=False, help='set to just apply merge orders (skip log or driver generation, extraction, combining, flux/telluric calibration, renaming)')
		parser.add_argument('--no-stitch', action='store_true',default=False,
			required=False, help='set to skip order merging (otherwise happens by default)')
		parser.add_argument('--only-merge', action='store_true',default=False,
			required=False, help='set to just apply merge orders (skip log or driver generation, extraction, combining, flux/telluric calibration, renaming)')
		parser.add_argument('--no-merge', action='store_true',default=False,
			required=False, help='set to skip order merging (otherwise happens by default)')
		parser.add_argument('--only-rename', action='store_true',default=False,
			required=False, help='set to just rename final calibrated files (skip log or driver generation, extraction, combining, flux/telluric calibration, merging)')
		parser.add_argument('--no-rename', action='store_true',default=False,
			required=False, help='set to skip file renaming (otherwise happen by default)')
		parser.add_argument('--only-qa', action='store_true',default=False,
			required=False, help='set to just generate QA page')
		parser.add_argument('--no-qa', action='store_true',default=False,
			required=False, help='set to skip QA page making (otherwise happens by default)')
		# parser.add_argument('--reset-qa', action='store_true',default=False,
		# 	required=False, help='set to remake the QA page from scratch (deletes current index.html)')
		# parser.add_argument('--base', action='store_true',default=False,
		# 	required=False, help='set to establish a base folder with data, proc and cals folder within (cals and proc are created if they do not exist)')
		parser.add_argument('--qaplot-off', action='store_false',default=True,
			required=False, help='set to turn OFF QA plots')
		parser.add_argument('--overwrite', action='store_true',default=False,
			required=False, help='set to automatically overwrite files, including log and driver')
		parser.add_argument('--no-pause', action='store_true',default=False,
			required=False, help='set to remove all pauses for user input')
		# parser.add_argument('--verbose', action='store_true',default=False,
		# 	required=False, help='set to return verbose feedback')
		parser.add_argument('--quiet', action='store_true',default=False,
			required=False, help='set to return minimal feedback')
		parser.add_argument('--version', action='store_true',default=False,
			required=False, help='report version number of batch reduction code')

		args = vars(parser.parse_args())
		folders = args['inputs']
		driver_file = args['d']
		log_file_prefix = args['l'].replace('.html','').replace('.txt','').replace('.csv','')
		base_folder = ''

# give version number (only)
		if args['quiet']==False: logger.info('\npyspextool batch reduction code version {}\n'.format(VERSION))
		if args['version']==True: return

# some defaults
#		if args['reset_qa']==True: args['only_qa'] = True

# test - REMOVED
		# if args['test']==True: 
		# 	batch.test()
		# 	return


#####################
## ORGANIZE INPUTS ##
#####################

# if nothing passed, assume we are using the local folder as the base folder
		if len(folders)==0: 
			base_folder='./'
			folders = [base_folder]

# one input - assume to be base folder 
		if len(folders) == 1:
			if base_folder=='': base_folder=folders[0]
			if os.path.exists(base_folder)==False: raise pySpextoolError('Cannot find base folder {}'.format(base_folder))
			folders[0] = os.path.join(base_folder,batch.REDUCTION_FOLDERS[0])

# two inputs - assume to be data folder and base folder 
		if len(folders) == 2:
			if os.path.exists(folders[0])==False: raise pySpextoolError('Cannot find data folder {}'.format(folders[0]))
			if os.path.exists(folders[1])==False: raise pySpextoolError('Cannot find base folder {}'.format(folders[1]))
			if base_folder=='': base_folder = copy.deepcopy(folders[1])
			folders = [folders[0]]

##############################
## ORGANIZE DOWNLOADED DATA ##
##############################

# organize legacy data?
		if args['organize']==True or args['organize_legacy']==True:
			batch.organizeLegacy(base_folder,verbose=(not args['quiet']),overwrite=args['overwrite'],makecopy=True)
			if args['quiet']==False: logger.info(' Finished IRTF Legacy archive file organization\n\n')
			return

# organize irsa data?
		if args['organize_irsa']==True:
			batch.organizeIRSA(base_folder,verbose=(not args['quiet']),overwrite=args['overwrite'],makecopy=True)
			if args['quiet']==False: logger.info(' Finished IRTF IRSA archive file organization\n\n')
			return

#################################
## SETUP FOLDERS FOR REDUCTION ##
#################################

# set or create data, cals, proc, and qa folders 
# NOTE: this might be done already inside batch
		for i,nm in enumerate(batch.REDUCTION_FOLDERS):
			nfold = os.path.join(base_folder,nm+'/')
			if len(folders) <= i: folders.append(nfold)
#			folders[i] = os.path.abspath(folders[i])
			if os.path.exists(folders[i])==False and args['only_qa']==False:
				try: os.mkdir(folders[i])
				except: raise pySpextoolError(' Could not make folder {}; check your permissions'.format(folders[i]))
				if args['quiet']==False: logger.info(' Created {} folder {}'.format(nm,folders[i]))

# create inner qa folders 
# NOTE: this might be done already inside batch
		if os.path.exists(folders[-1]):
			for x in ['QA_IMAGE_FOLDER','QA_SPECTRA_FOLDER']:
				if x in list(batch.BATCH_PARAMETERS.keys()):
					if batch.BATCH_PARAMETERS[x] != '':
						if os.path.exists(os.path.join(folders[-1],batch.BATCH_PARAMETERS[x]))==False:
							os.mkdir(os.path.join(folders[-1],batch.BATCH_PARAMETERS[x]))
			if os.path.exists(os.path.join(folders[-1],batch.QA_PARAMETERS['CSS_FILE']))==False:
				shutil.copy2(batch.QA_PARAMETERS['CSS_FILE'],folders[-1])

# check folders 
#		folders = [os.path.abspath(f) for f in folders]
		if args['only_qa']==False:
			for i,f in enumerate(folders):
				if f=='': raise pySpextoolError('Empty path name for {} folder'.format(batch.REDUCTION_FOLDERS[i]))
				if os.path.exists(f)==False: raise pySpextoolError('Cannot find {} folder {}'.format(batch.REDUCTION_FOLDERS[i],f)) 


##################
## GENERATE LOG ##
##################

# generate log csv and html files and put in qa folder
		if log_file_prefix=='': log_file_prefix = '{}_{}'.format(LOG_FILE_PREFIX_DEFAULT,(os.path.abspath(base_folder)).split(os.sep)[-1])
		else: log_file_prefix = log_file_prefix[0]
		log_file = os.path.join(folders[3],log_file_prefix+'.csv')
		# makelog = not os.path.exists(log_file)
		# if makelog==False and args['rebuild_log']==True and args['only_driver']==False and args['only_cals']==False and args['only_extract']==False and args['only_fluxtell']==False and args['only_calibrate']==False and args['only_qa']==False: makelog=True
		if os.path.exists(log_file)==False or args['rebuild_log']==True:
				dp = batch.processFolder(folders[0])
				batch.writeLog(dp,log_file=log_file)
				batch.log_to_html(log_file)

# query to pause and check log
				if args['no_pause']==False and args['only_log']==False:
					state0 = file_status(log_file)
					txt = input('\n\nCheck the LOG FILES {} and {} and press return when you are ready to proceed, or type CNTL-C to abort...\n\n'.format(log_file_prefix+'.csv',log_file_prefix+'.html'))
					if file_status(log_file) != state0: batch.log_to_html(log_file)

		else: logger.info(' log file {} already exists; use --rebuild-log to rebuild'.format(log_file))

# make html if needed
		if os.path.exists(log_file.replace('.csv','.html'))==False or args['update_log']==True: batch.log_to_html(log_file)

# only log ==> quit
		if args['only_log']==True: 
			logger.info('\n\nLog files {} and {} created.'.format(logfile,log_file.replace('.csv','.html')))
			return

#####################
## GENERATE DRIVER ##
#####################

# generate driver file and put in proc folder
		if driver_file=='': driver_file = '{}_{}.txt'.format(DRIVER_FILE_PREFIX_DEFAULT,(os.path.abspath(base_folder)).split(os.sep)[-1])
		if isinstance(driver_file,list): driver_file = driver_file[0]
		driver_file = os.path.join(folders[2],driver_file)
		if os.path.exists(driver_file)==False or args['rebuild_driver']==True:
		# makedriver = not os.path.exists(driver_file)
		# if makedriver==False and args['rebuild_driver']==True and args['only_cals']==False and args['only_extract']==False and args['only_fluxtell']==False and args['only_calibrate']==False and args['only_qa']==False: makedriver=True
		# if makedriver==True:
				if os.path.exists(log_file)==True: 
					dp = pd.read_csv(log_file)
				else:
					dp = batch.processFolder(folders[0])
					logger.info('\nWARNING: could not find log file {}, this may be a problem later'.format(log_file))
				batch.writeDriver(
					dp,
					driver_file,
					data_folder=folders[0],
					options={'CALS_FOLDER':folders[1],'PROC_FOLDER':folders[2],'QA_FOLDER':folders[3]},
					create_folders=True,
					check=True,
					verbose=(not args['quiet']))

# query to pause and check driver
				if args['no_pause']==False and args['only_driver']==False: 
					txt = input('\n\nCheck the DRIVER FILE {} and press return when you are ready to proceed, or type CNTL-C to abort...\n\n'.format(driver_file))

		else: logger.info(' driver file {} already exists; use --rebuild-driver to rebuild'.format(driver_file))

# only driver ==> quit
		if args['only_driver']==True: 
			logger.info('\n\nDriver file {} created.'.format(driver_file))
			return

###########################
## PREPARE FOR REDUCTION ##
###########################

##
## NOTE - SOMETHING WEIRD HERE WHERE CALIBRATION FILE CREATION BREAKS IF VERBOSE IS NOT SET
##
		if args['only_qa']==False:
			if os.path.exists(driver_file)==False: raise pySpextoolError('Cannot find driver file {}'.format(driver_file)) 
			par = batch.readDriver(driver_file)
			par['DRIVER_FILE'] = driver_file
			par['LOG_FILE'] = log_file

# add in additional keywords for specific reduction steps:
			par['PAUSE'] = False
			if args['no_pause']==False: par['PAUSE'] = True
			if args['no_cals']==True: 
				par['CALIBRATIONS']=False
				for x in ['PROFILE-CHECK','EXTRACT','COMBINE','FLUXTELL','MERGE','RENAME']: par[x] = True
			if args['no_extract']==True: 
				par['EXTRACT']=False
				for x in ['CALIBRATIONS','PROFILE-CHECK','COMBINE','FLUXTELL','MERGE','RENAME']: par[x] = True
			if args['no_profile']==True: 
				par['PROFILE-CHECK']=False
				for x in ['CALIBRATIONS','EXTRACT','COMBINE','FLUXTELL','MERGE','RENAME']: par[x] = True
			if args['no_combine']==True: 
				par['COMBINE']=False
				for x in ['CALIBRATIONS','PROFILE-CHECK','EXTRACT','FLUXTELL','MERGE','RENAME']: par[x] = True
			if args['no_fluxtell']==True: 
				par['FLUXTELL']=False
				for x in ['CALIBRATIONS','PROFILE-CHECK','EXTRACT','COMBINE','MERGE','RENAME']: par[x] = True
			if args['no_calibrate']==True: 
				par['FLUXTELL']=False
				for x in ['CALIBRATIONS','PROFILE-CHECK','EXTRACT','COMBINE','MERGE','RENAME']: par[x] = True
			if args['no_stitch']==True: 
				par['MERGE']=False
				for x in ['CALIBRATIONS','PROFILE-CHECK','EXTRACT','COMBINE','FLUXTELL','RENAME']: par[x] = True
			if args['no_rename']==True: 
				par['RENAME']=False
				for x in ['CALIBRATIONS','PROFILE-CHECK','EXTRACT','COMBINE','FLUXTELL','MERGE']: par[x] = True
			if args['only_cals']==True: 
				par['CALIBRATIONS']=True
				for x in ['PROFILE-CHECK','EXTRACT','COMBINE','FLUXTELL','MERGE','RENAME']: par[x] = False
			if args['only_profile']==True: 
				par['PROFILE-CHECK']=True
				for x in ['CALIBRATIONS','EXTRACT','COMBINE','FLUXTELL','MERGE','RENAME']: par[x] = False
			if args['only_extract']==True: 
				par['EXTRACT']=True
				for x in ['CALIBRATIONS','PROFILE-CHECK','COMBINE','FLUXTELL','MERGE','RENAME']: par[x] = False
			if args['only_combine']==True: 
				par['COMBINE']=True
				for x in ['CALIBRATIONS','PROFILE-CHECK','EXTRACT','FLUXTELL','MERGE','RENAME']: par[x] = False
			if args['only_calibrate']==True: 
				par['FLUXTELL']=True
				for x in ['CALIBRATIONS','PROFILE-CHECK','EXTRACT','COMBINE','MERGE','RENAME']: par[x] = False
			if args['only_fluxtell']==True: 
				par['FLUXTELL']=True
				for x in ['CALIBRATIONS','PROFILE-CHECK','EXTRACT','COMBINE','MERGE','RENAME']: par[x] = False
			if args['only_stitch']==True: 
				par['MERGE']=True
				for x in ['CALIBRATIONS','PROFILE-CHECK','EXTRACT','COMBINE','FLUXTELL','RENAME']: par[x] = False
			if args['only_rename']==True: 
				par['RENAME']=True
				for x in ['CALIBRATIONS','PROFILE-CHECK','EXTRACT','COMBINE','FLUXTELL','MERGE']: par[x] = False
			if args['overwrite']==True: par['OVERWRITE']=True
			if args['re_extract']==True: 
				for x in ['CALIBRATIONS','PROFILE-CHECK']: par[x] = False
				for x in ['EXTRACT','COMBINE','FLUXTELL','MERGE','RENAME','OVERWRITE']: par[x] = True
			if args['re_combine']==True: 
				for x in ['CALIBRATIONS','PROFILE-CHECK','EXTRACT']: par[x] = False
				for x in ['COMBINE','FLUXTELL','MERGE','RENAME','OVERWRITE']: par[x] = True
			if args['re_calibrate']==True: 
				for x in ['CALIBRATIONS','PROFILE-CHECK','EXTRACT','COMBINE']: par[x] = False
				for x in ['FLUXTELL','MERGE','RENAME','OVERWRITE']: par[x] = True
			if args['re_fluxtell']==True: 
				for x in ['CALIBRATIONS','PROFILE-CHECK','EXTRACT','COMBINE']: par[x] = False
				for x in ['FLUXTELL','MERGE','RENAME','OVERWRITE']: par[x] = True
			par['QA_CONTINUOUS']=True
			if args['no_qa']==True: par['QA_CONTINUOUS']=False
			if args['quiet']==False: logger.info('\n\nReducing spectra\n\n')

# RUN IT!
			batch.batchReduce(par,verbose=(not args['quiet']))

##############
## QA PLOTS ##
##############

		if args['no_qa']==True: 
			if args['quiet']==False: logger.info('\n\nReduction completed!\n\n')
			return

		if os.path.exists(driver_file)==True and os.path.exists(log_file)==True: 
# run twice if QA page is not yet made
			qa_file = os.path.join(folders[3],qa.QA_PARAMETERS['FILENAME'])
#			if args['reset_qa']==True and os.path.exists(qa_file)==True: os.remove(qa_file)
#			if os.path.exists(qa_file)==False: qa.makeQApage(driver_file,log_file=log_file,verbose=(not args['quiet']))
			qa.makeQApage(driver_file,log_file=log_file,verbose=(not args['quiet']))
			if args['quiet']==False: logger.info('\n\n Batch reduction complete; see final reductions on {}\n\n'.format(qa_file))
		else:
			logger.warning(' Unable to make QA page missing driver file {} or log file {}\n\n'.format(driver_file,log_file))

		return

if __name__ == '__main__':
	app = runBatch()
