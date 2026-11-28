# Functions for qa page generation for pyspextool batch reduction

# standard packages
import copy
#from datetime import datetime
#import getpass
import glob
#from io import StringIO
import logging
logger = logging.getLogger(__name__)
import os
#import re
import shutil
#import sys
import warnings
#import yaml

# external packages
from astropy.coordinates import SkyCoord,match_coordinates_sky
#from astropy.coordinates import Angle,SkyCoord,Galactic,BarycentricTrueEcliptic,match_coordinates_sky,search_around_sky
#from astropy.io import fits
#from astroquery.simbad import Simbad
#Simbad.TIMEOUT = 60
#from astropy.table import Table
#from astropy.time import Time
from astropy.utils.exceptions import AstropyWarning
warnings.simplefilter('ignore', category=AstropyWarning)
#from astroquery.xmatch import XMatch
#XMatch.TIMEOUT = 180 # time out for XMatch search
import astropy.units as u
#import ast
import numpy as np
import pandas as pd
pd.set_option('mode.chained_assignment',None) # suppress pandas warnings

# imports from other parts of pyspextool
import pyspextool as ps
from pyspextool import config as setup
from pyspextool.batch import batch
from pyspextool.io.simbad_mirrors import select_simbad_mirror
simbad_url = select_simbad_mirror()
from pyspextool.io.files import extract_filestring,make_full_path
# from pyspextool.io.read_spectra_fits import read_spectra_fits
# from pyspextool.utils.arrays import numberList
# from pyspextool.io.simbad_mirrors import simbad_available

#VERSION = '2026 Nov 27'

DIR = os.path.dirname(os.path.abspath(__file__))
ERROR_CHECKING = True
DRIVER_DEFAULT_FILENAME = 'driver.txt'
QA_IMAGE_FOLDER = 'images'
QA_SPECTRA_FOLDER = 'spectra'
QA_PARAMETERS = {
	'FOLDER': 'qa',
	'FILENAME': 'index.html',
	'TEMPLATE_FILE': os.path.join(DIR,'qa_template.html'),
	'SOURCE_TEMPLATE_FILE': os.path.join(DIR,'qa_source_template.html'),
	'SINGLE_PLOT_TEMPLATE_FILE': os.path.join(DIR,'qa_singleplot_template.html'),
	'DOUBLE_PLOT_TEMPLATE_FILE': os.path.join(DIR,'qa_doubleplot_template.html'),
	'CSS_FILE' : os.path.join(DIR,'qa.css'),
	'PLOT_TYPE': '.png',
	'NIMAGES': 3,
	'IMAGE_WIDTH': 300,
	'MKWC_ARCHIVE_URL': 'http://mkwc.ifa.hawaii.edu/forecast/mko/archive/index.cgi',
	'HTML_TABLE_HEAD': '<table width=100%>\n <tr>\n',
	'HTML_TABLE_TAIL': ' </tr>\n</table>\n',
}
SOURCE_PARAMETERS = {
	'NAME': '',
	'FILES':'',
	'COORDINATE': '',
	'SPT': '',
	'AIRMASS': '',
	'MODE': '',
	'SLIT': '',
	'FIX-MOVE': 'fixed',
	'PS-EX': 'ps',
	}

# these are required parameters for target sequences
TARGET_PARAMETERS_REQUIRED = {
	'KEY': 'SCI_SET',
	'MODE': 'SXD',
	'SLIT': '0.8x15',
	'FIX-MOVE': 'fixed',
	'PS-EX': 'ps',
	'NOD': 'A-B',
	'NAME': 'target',
	'PREFIX': 'spc',
	'FILES': '1-2',
	'FLAT_FILE': 'flat.fits',
	'WAVECAL_FILE': 'wavecal.fits',
	'STD_NAME': 'standard',
	'STD_SPT': 'standard',
	'STD_FILES': '3-4',
#	'DIFF_AIRMASS': 0.0,
	'OPTIONS': 'None',
	}




#############################
##### QUALITY ASSURANCE #####
#############################

def makeQApage(
	driver_input,
	log_file:str='',
	image_folder:str=QA_IMAGE_FOLDER,
	spectra_folder:str=QA_SPECTRA_FOLDER,
	log_html_name:str='',
	options:dict={},
#	show_options:bool=False,
	update:bool=True,
	setup_only:bool=False,
	cals_only:bool=False,
	overwrite:bool=False,
	verbose:bool=ERROR_CHECKING):
	'''
	Purpose
	-------
	Generates the quality assurance page to evaluate a night of reduced data

	Parameters
	----------
	driver_input : str or dict
		either the full path to the batch driver file or the dict output of readDriver()

	log_input : str 
		full path to the log csv file 

	output_folder : str, default=''
		by default the page is saved in QA folder; this option specifies the full path 
		to an alternate output folder (e.g. public www folder); where the entire contents 
		of the QA folder is copied; use carefully!

	log_html_name : str, default=''
		full path to the log html file

	options : dict, default = {}
		options for driver parameter that override defaults given in QA_PARAMETERS

	verbose : bool, default=ERROR_CHECKING
		set to True to return verbose output

	Outputs
	-------
	No explicit output, generates an html page for QA review


	Example
	-------
	TBD
		
	Dependencies
	------------
	copy
	numpy
	os.path
	pandas
	readDriver()
	'''

# update default parameters with options
	qa_parameters = copy.deepcopy(QA_PARAMETERS)
	qa_parameters.update(options)

# if necessary read in driver
	if isinstance(driver_input,str)==True:
		if os.path.exists(driver_input)==False: logger.error('Cannot find driver file {}'.format(driver_input))
		try: driver = batch.readDriver(driver_input)
		except: logger.error('Unable to read in driver file {}'.format(driver_input))
	elif isinstance(driver_input,dict)==True:
		driver = copy.deepcopy(driver_input)
	else: logger.error('Do not recognize format of driver input {}'.format(driver_input))
	for x in ['DATA_FOLDER','CALS_FOLDER','PROC_FOLDER','QA_FOLDER']: 
		if x in list(driver.keys()): qa_parameters[x] = driver[x]
		else: logger.warning(' input driver file does not contain name of {x} folder')

# set up pyspextool parameters
	ps.pyspextool_setup(
		driver['INSTRUMENT'],
		raw_path=driver['DATA_FOLDER'],
		cal_path=driver['CALS_FOLDER'],
		proc_path=driver['PROC_FOLDER'],
		qa_path=driver['QA_FOLDER'],
		qa_extension=qa_parameters['PLOT_TYPE'])

# updating existing index.html or starting over
	outfile = os.path.join(qa_parameters['QA_FOLDER'],qa_parameters['FILENAME'])
	if os.path.exists(outfile)==True and setup_only==False: 
		f = open(outfile,'r')
		tmp = f.readlines()
		f.close()
		output_text = ''.join(tmp)
		logger.info(' updating existing QA index page at {}'.format(outfile))
		setup_only=False
	else: setup_only = True

################################
### IMAGES & SPECTRA FOLDERS ###
################################

# if needed set up image folder
	if image_folder!='':
		if os.path.exists(os.path.join(qa_parameters['QA_FOLDER'],image_folder))==False:
			try: os.mkdir(os.path.join(qa_parameters['QA_FOLDER'],image_folder))
			except:
				logger.warning(' Could not generate image folder {}; reverting to qa folder {}'.format(image_folder,qa_parameters['QA_FOLDER']))
				image_folder = ''

# MOVE qa images into image folder if not present
	imfiles = glob.glob(os.path.join(qa_parameters['QA_FOLDER'],'*{}'.format(qa_parameters['PLOT_TYPE'])))
	if image_folder!='':
		for im in imfiles:
#			if os.path.exists(im.replace(qa_parameters['QA_FOLDER'],os.path.join(qa_parameters['QA_FOLDER'],image_folder,'')))==False or overwrite==True:
			shutil.move(im,im.replace(qa_parameters['QA_FOLDER'],os.path.join(qa_parameters['QA_FOLDER'],image_folder,'')))

# if needed set up spectra folder
	if spectra_folder!='':
		if os.path.exists(os.path.join(qa_parameters['QA_FOLDER'],spectra_folder))==False:
			try: os.mkdir(os.path.join(qa_parameters['QA_FOLDER'],spectra_folder))
			except:
				logger.info(' Could not generate spectra folder {}; reverting to qa folder {}'.format(spectra_folder,qa_parameters['QA_FOLDER']))
				spectra_folder = ''



#############################
### INITIAL SETUP OF PAGE ###
#############################

	if setup_only==True:
		logger.info(' Running initial setup of QA page')

# read in templates and split index
		if os.path.exists(qa_parameters['TEMPLATE_FILE'])==False: logger.error('Cannot find QA html template file {}'.format(qa_parameters['TEMPLATE_FILE']))
		with open(qa_parameters['TEMPLATE_FILE'],'r') as f: output_text = f.read()
#			output_text,index_bottom = index_txt.split('<!--[SOURCES]-->')

# replace relevant global parameters in top of index
		output_text = output_text.replace('[CSS_FILE]',os.path.basename(qa_parameters['CSS_FILE']))
		output_text = output_text.replace('[WEATHER_HTML]',qa_parameters['MKWC_ARCHIVE_URL'])
		for x in list(driver.keys()):
			output_text = output_text.replace('[{}]'.format(x),str(driver[x]))

# list of modes
		imodes = []
		for x in ['STANDARDS','TARGETS']:
			if x not in list(driver.keys()): logger.error(' Cannot find keyword {} in driver file data'.format(x))
			else: 
				if 'MODE' in list(driver[x].keys()): imodes.extend(list(set(list(driver[x]['MODE']))))
				else: logger.error(' Cannot find MODE keyword in driver file {} information'.format(x))
		imodes = list(set(imodes))
		imodes.sort()
		imodes = [x+',' for x in imodes]
		output_text = output_text.replace('[INSTRUMENT_MODES]',(''.join(imodes))[:-1])

# add in CSS file
		if os.path.exists(os.path.join(qa_parameters['QA_FOLDER'],qa_parameters['CSS_FILE']))==False or overwrite==True:
			shutil.copy2(qa_parameters['CSS_FILE'],qa_parameters['QA_FOLDER'])

# add in log - read in if necessary
		lfiles = {'BFOLD': os.path.dirname(log_file), 'HTML': '', 'CSV': ''}
		if log_file.split('.')[-1] == 'csv': 
			lfiles['CSV'] = os.path.basename(log_file)
			lfiles['HTML'] = lfiles['CSV'].replace('.csv','.html')
		else:
			lfiles['HTML'] = os.path.basename(log_file)
			lfiles['CSV'] = lfiles['HTML'].replace('.html','.csv').replace('.htm','.csv')
		for x in ['HTML','CSV']:
			if os.path.exists(os.path.join(lfiles['BFOLD'],lfiles[x]))==False: logger.warning(' Cannot find log file {}'.format(os.path.join(lfiles['BFOLD'],lfiles[x])))
			else:
				if os.path.exists(os.path.join(qa_parameters['QA_FOLDER'],lfiles[x]))==False: 
					shutil.copy2(os.path.join(lfiles['BFOLD'],lfiles[x]),qa_parameters['QA_FOLDER'])
				output_text = output_text.replace('[LOG_{}]'.format(x),lfiles[x])

# save off if this is all
		try: 
			with open(outfile,'w') as f: f.write(output_text)
			logger.info(' Saved QA page to {}'.format(outfile))
		except: logger.error('Unable to write QA page to {}; check path and permissions'.format(outfile))
		return


#########################
### CALIBRATION FILES ###
#########################

# insert calibrations
	cal_sets = str(driver['CAL_SETS']).split(',')

# flats - show only locateorders
	loopstr = '<table>\n <tr>\n'
	cnt=0
	for cs in cal_sets:
		for x in ['locateorders']:
			imfile = glob.glob(os.path.join(qa_parameters['QA_FOLDER'],image_folder,'flat{}_{}{}'.format(cs,x,str(qa_parameters['PLOT_TYPE']))))
#			if len(imfile)==0: imfile = glob.glob(os.path.join(qa_parameters['QA_FOLDER'],image_folder,'flat{}_{}{}'.format(cs,x,str(qa_parameters['PLOT_TYPE']))))
			if len(imfile)>0: 
				imfile.sort()
				if qa_parameters['PLOT_TYPE']=='.pdf': loopstr+='  <td align="center">\n   <embed src="{}" width={}>\n   <br>{}\n   </td>\n'.format(os.path.join(image_folder,os.path.basename(imfile[0])),str(qa_parameters['IMAGE_WIDTH']),os.path.join(image_folder,os.path.basename(imfile[0])))
				else: loopstr+='  <td align="center">\n   <img src="{}" width={}>\n   <br>{}\n   </td>\n'.format(os.path.join(image_folder,os.path.basename(imfile[0])),qa_parameters['IMAGE_WIDTH'],os.path.basename(imfile[0]))
				cnt+=1
				if np.mod(cnt,qa_parameters['NIMAGES'])==0: loopstr+=' </tr>\n <tr> \n'
	loopstr+=' </tr>\n</table>\n\n'
	if len(loopstr)<50: output_text = output_text.replace('[FLATS]','No flat field images to show')
	else: output_text = output_text.replace('<!-- [FLATS] -->',loopstr)

# wavecals
# note: only PDF			
	loopstr = '<table>\n <tr>\n'
	cnt=0
	for cs in cal_sets:
		for x in ['_pixelshift','_residuals']:
			imfile = glob.glob(os.path.join(qa_parameters['QA_FOLDER'],image_folder,'wavecal{}{}{}'.format(cs,x,str(qa_parameters['PLOT_TYPE']))))
#			if len(imfile)==0: imfile = glob.glob(os.path.join(qa_parameters['QA_FOLDER'],image_folder,'wavecal{}{}{}'.format(cs,x,str(qa_parameters['PLOT_TYPE']))))
			if len(imfile)>0: 
				imfile.sort()
				loopstr+='  <td align="center">\n   <embed src="{}" width={}>\n   <br>{}\n   </td>\n'.format(os.path.join(image_folder,os.path.basename(imfile[0])),str(qa_parameters['IMAGE_WIDTH']),os.path.basename(imfile[0]))
				cnt+=1
				if np.mod(cnt,qa_parameters['NIMAGES'])==0: loopstr+=' </tr>\n <tr> \n'
	loopstr+=' </tr>\n</table>\n'
	if len(loopstr)<50: output_text = output_text.replace('[WAVECALS]','No wavelength calibration images to show')
	else: output_text = output_text.replace('<!-- [WAVECALS] -->',loopstr)

# save off if this is all
	if cals_only==True:
		try: 
			with open(outfile,'w') as f: f.write(output_text)
			logger.info(' Saved QA page to {}'.format(outfile))
		except: logger.error('Unable to write QA page to {}; check path and permissions'.format(outfile))
		return



###########################
### SOURCES & STANDARDS ###
###########################

# html templates for sources and plots
	with open(qa_parameters['SOURCE_TEMPLATE_FILE'],'r') as f: source_txt = f.read()
	with open(qa_parameters['SINGLE_PLOT_TEMPLATE_FILE'],'r') as f: single_txt = f.read()
	with open(qa_parameters['DOUBLE_PLOT_TEMPLATE_FILE'],'r') as f: double_text = f.read()
	added_text = ''

# COPY reduced spectra into spectra folder if not already present
# in order: named, merged, calibrated
	for ftype in ['.fits','.csv']:

		for x in [driver['INSTRUMENT'],driver['MERGED-ORDERS_FILE_PREFIX'],driver['CALIBRATED_FILE_PREFIX']]:
			spfiles = glob.glob(os.path.join(qa_parameters['PROC_FOLDER'],'{}*{}'.format(x,ftype)))		
			for im in spfiles:
				if os.path.exists(im.replace(qa_parameters['PROC_FOLDER'],os.path.join(qa_parameters['QA_FOLDER'],spectra_folder,'')))==False or overwrite==True:
					shutil.copy2(im,im.replace(qa_parameters['PROC_FOLDER'],os.path.join(qa_parameters['QA_FOLDER'],spectra_folder,'')))

		# spfiles = glob.glob(os.path.join(qa_parameters['PROC_FOLDER'],'{}*{}'.format(driver['MERGED-ORDERS_FILE_PREFIX'],ftype)))
		# for im in spfiles:
		# 	if os.path.exists(im.replace(qa_parameters['PROC_FOLDER'],os.path.join(qa_parameters['QA_FOLDER'],spectra_folder,'')))==False or overwrite==True:
		# 		shutil.copy2(im,im.replace(qa_parameters['PROC_FOLDER'],os.path.join(qa_parameters['QA_FOLDER'],spectra_folder,'')))

		# spfiles = glob.glob(os.path.join(qa_parameters['PROC_FOLDER'],'{}*{}'.format(driver['CALIBRATED_FILE_PREFIX'],ftype)))
		# for im in spfiles:
		# 	if os.path.exists(im.replace(qa_parameters['PROC_FOLDER'],os.path.join(qa_parameters['QA_FOLDER'],spectra_folder,'')))==False or overwrite==True:
		# 		shutil.copy2(im,im.replace(qa_parameters['PROC_FOLDER'],os.path.join(qa_parameters['QA_FOLDER'],spectra_folder,'')))


# load in log information if available
	if os.path.exists(log_file)==False:
		log_file = os.path.join(qa_parameters['QA_FOLDER'],os.path.basename(log_file))
	if os.path.exists(log_file)==True:
		try: 
			obslog = pd.read_csv(log_file)
		except: 
			obslog = pd.DataFrame()
			for k in batch.LOG_PARAMETERS: obslog[k] = ['']
			logger.warning(' Could not load in log file {}, QA page will miss informaiton'.format(log_file))
		obslog['FILEPREFIX'] = [x.replace('.a.fits','').replace('.b.fits','') for x in obslog['FILE']]

# cycle through each of the science sets to fill in source information
	if 'TARGETS' in list(driver.keys()) and 'STANDARDS' in list(driver.keys()):
		source_insert = ''
		for fcntr,fset in enumerate(driver['TARGETS']['FILES']):
			fnum = extract_filestring(fset,'index')
			snum = extract_filestring(driver['TARGETS']['STD_FILES'][fcntr],'index')
			stxt = copy.deepcopy(source_txt)
			for k in list(SOURCE_PARAMETERS.keys()):
				if k in list(driver['TARGETS'].keys()): stxt = stxt.replace('[TARGET_{}]'.format(k),str(driver['TARGETS'][k][fcntr]))
			for k in list(SOURCE_PARAMETERS.keys()):
				if 'STD_{}'.format(k) in list(driver['TARGETS'].keys()): stxt = stxt.replace('[STANDARD_{}]'.format(k),str(driver['TARGETS']['STD_{}'.format(k)][fcntr]))
			stxt = stxt.replace('[STANDARD_SIMBAD_URL]',\
				'[<a href="https://{}/simbad/sim-id?Ident={}&NbIdent=1&Radius=2&Radius.unit=arcmin&submit=submit+id" target="_blank">SIMBAD</a>]'.format(simbad_url,driver['TARGETS']['STD_NAME'][fcntr].replace('_','')))

# bring in target information from log - match by filename
			indexinfo = {'nint': setup.state['nint'], 'prefix': driver['TARGETS']['PREFIX'][fcntr],'suffix': '', 'extension': ''}
			filebase = make_full_path('', fnum, indexinfo=indexinfo,exist=False)[0]
			sci_log = obslog[obslog['FILEPREFIX']==filebase]
			tz = 0.
			if len(sci_log)>0:
				sci_log.reset_index(inplace=True)
				logname = str(sci_log.loc[0,'TARGET_NAME'])
				sci_log = obslog[obslog['TARGET_NAME']==logname]
			if len(sci_log)>0:
				sci_log.reset_index(inplace=True)
				for x in ['AIRMASS','SLIT','MODE']:
					stxt = stxt.replace('[TARGET_{}]'.format(x),str(sci_log.loc[0,x]))
				tz = np.nanmean(sci_log['AIRMASS'])
				srccoord = SkyCoord(sci_log.loc[0,'RA']+' '+sci_log.loc[0,'DEC'], unit=(u.hourangle, u.deg))
				coord = srccoord.to_string('hmsdms',sep=':')
				desig = 'J'+srccoord.to_string('hmsdms',sep='',pad=True).replace('.','').replace(' ','')
				stxt = stxt.replace('[TARGET_DESIGNATION]',desig)
				stxt = stxt.replace('[UT_START]',str(sci_log.loc[0,'UT_TIME']).split('.')[0])
				stxt = stxt.replace('[UT_END]',str(sci_log.loc[len(sci_log)-1,'UT_TIME']).split('.')[0])
				stxt = stxt.replace('[TARGET_INTEGRATION]','{:.1f}'.format(np.nansum(sci_log['INTEGRATION'])))
				if 'fixed' in driver['TARGETS']['FIX-MOVE'][fcntr]:
					stxt = stxt.replace('[TARGET_COORDINATE]',coord)
					stxt = stxt.replace('[TARGET_ALADIN_URL]',\
						'[<a href="https://aladin.cds.unistra.fr/AladinLite/?target={}&fov=0.12&survey=CDS%2FP%2F2MASS%2Fcolor" target="_blank">Aladin</a>]'.format(desig.replace('+','%2B').replace(' ','++')))
					stxt = stxt.replace('[TARGET_SIMBAD_URL]',\
						'[<a href="https://{}/simbad/sim-coo?Coord={}&CooFrame=FK5&CooEpoch=2000&CooEqui=2000&CooDefinedFrames=none&Radius=2&Radius.unit=arcmin&submit=submit+query&CoordList=" target="_blank">SIMBAD</a>]'.format(simbad_url,desig.replace('+','%2B').replace(' ','++')))
					stxt = stxt.replace('[SBDB]','')
				else:
					stxt = stxt.replace('[COORDINATE]','{} at MJD {}'.format(coord,str(sci_log.loc[0,'MJD'])))
					stxt = stxt.replace('[TARGET_ALADIN_URL]','')
					stxt = stxt.replace('[TARGET_SIMBAD_URL]','')
					stxt = stxt.replace('[SBDB]','[<a href="https://ssd.jpl.nasa.gov/tools/sbdb_lookup.html#/?sstr={}" target="_blank">JPL SBDB</a>]'.format(driver['TARGETS']['NAME'][fcntr].replace(' ','')))
			else:
				logger.warning(' Unable to find {} with filename {}*.fits in log file {}'.format(driver['TARGETS']['NAME'][i].replace('_',' '),filebase,log_file))
				if 'fixed' in driver['TARGETS']['FIX-MOVE'][i]:
					stxt = stxt.replace('[TARGET_SIMBAD_URL]',\
						'[<a href="https://{}/simbad/sim-id?Ident={}&NbIdent=1&Radius=2&Radius.unit=arcmin&submit=submit+id" target="_blank">SIMBAD</a>]'.format(simbad_url,driver['TARGETS']['NAME'][fcntr].replace('_','')))
					stxt = stxt.replace('[SBDB]','')
				else:
					stxt = stxt.replace('[TARGET_SIMBAD_URL]','')
					stxt = stxt.replace('[SBDB]','[<a href="https://ssd.jpl.nasa.gov/tools/sbdb_lookup.html#/?sstr={}" target="_blank">JPL SBDB</a>]'.format(driver['TARGETS']['NAME'][fcntr].replace(' ','')))
# bring in standard information from log - match by filename
#			indexinfo = {'nint': setup.state['nint'], 'prefix': driver['TARGETS']['PREFIX'][i],'suffix': '', 'extension': '.fits'}
			filebase = make_full_path('', extract_filestring(driver['TARGETS']['STD_FILES'][fcntr],'index'), indexinfo=indexinfo,exist=False)[0]
			sci_log = obslog[obslog['FILEPREFIX']==filebase]
			if len(sci_log)>0:
				sci_log.reset_index(inplace=True)
				logname = str(sci_log.loc[0,'TARGET_NAME'])
				sci_log = obslog[obslog['TARGET_NAME']==logname]
			if len(sci_log)>0:
				sci_log.reset_index(inplace=True)
				for x in ['AIRMASS','SLIT','MODE']:
					stxt = stxt.replace('[STANDARD_{}]'.format(x),str(sci_log.loc[0,x]))
				if tz>0.: stxt = stxt.replace('[DELTA_AIRMASS]','{:.2f}'.format(np.nanmean(sci_log['AIRMASS'])-tz))
				else: stxt = stxt.replace('[DELTA_AIRMASS]','N/A')
				for x in ['SPT','BMAG','VMAG']:
					if 'LIT_{}'.format(x) in list(sci_log.keys()): 
						stxt = stxt.replace('[STANDARD_{}]'.format(x),str(sci_log.loc[0,'LIT_{}'.format(x)]))
				stdcoord = SkyCoord(sci_log.loc[0,'RA']+' '+sci_log.loc[0,'DEC'], unit=(u.hourangle, u.deg))
				sep = stdcoord.separation(srccoord).degree
				stxt = stxt.replace('[DELTA_ANGLE]','{:.2f} deg'.format(sep))

# insert target and calibrator files
			filenums = {'TARGET': fnum, 'STANDARD': snum}
			fsets = {'TARGET': fset, 'STANDARD': driver['TARGETS']['STD_FILES'][fcntr]}
			for x in ['TARGET','STANDARD']:	
# images and profiles
				ptxt0 = copy.deepcopy(qa_parameters['HTML_TABLE_HEAD'])
				cnt = 0
				indexinfo = {'nint': setup.state['nint'], 'prefix': driver['TARGETS']['PREFIX'][fcntr],'suffix': '', 'extension': '.fits'}
				filenames = make_full_path(os.path.join(qa_parameters['QA_FOLDER'],image_folder), filenums[x], indexinfo=indexinfo,exist=False)
				for file in filenames:
					ptxt=copy.deepcopy(double_text)
					for i,yyy in enumerate(['image','profiles']):
						imfile = glob.glob(file.replace('.fits','*_{}{}'.format(yyy,qa_parameters['PLOT_TYPE'])))
#						print(file.replace('.fits','*_{}{}'.format(yyy,qa_parameters['PLOT_TYPE'])),imfile)
						if len(imfile)>0: 
							ptxt=ptxt.replace('[IMAGE{:.0f}]'.format(i+1),os.path.join(image_folder,os.path.basename(imfile[0])))
							ptxt=ptxt.replace('[IMAGE_NAME{:.0f}]'.format(i+1),yyy)
							cnt+=0.5
							if int(cnt)>0 and np.mod(int(cnt),qa_parameters['NIMAGES'])==0: ptxt+=' </tr>\n <tr> \n'
					if len(ptxt)!=len(double_text):
							ptxt=ptxt.replace('[IMAGE_WIDTH]',str(qa_parameters['IMAGE_WIDTH']))
							ptxt=ptxt.replace('[TITLE]',os.path.basename(imfile[0]).replace(driver['TARGETS']['PREFIX'][fcntr],'').replace('.fits',''))
							ptxt0+=ptxt
				if len(ptxt0)>len(qa_parameters['HTML_TABLE_HEAD']):
					ptxt0+=copy.deepcopy(qa_parameters['HTML_TABLE_TAIL'])
					stxt = stxt.replace('[{}_TRACE_APERTURE_FILES]'.format(x),ptxt0)

# individual extracted files
				indexinfo = {'nint': setup.state['nint'], 'prefix': driver['SPECTRA_FILE_PREFIX'],'suffix': '', 'extension': qa_parameters['PLOT_TYPE']}
				files = make_full_path(os.path.join(qa_parameters['QA_FOLDER'],image_folder),filenums[x],indexinfo=indexinfo,exist=False)
				files = list(filter(lambda x: os.path.exists(x),files))
				files.sort()
				ptxt0 = copy.deepcopy(qa_parameters['HTML_TABLE_HEAD'])
				for kkk,f in enumerate(files):
					ptxt=copy.deepcopy(single_txt)
					ptxt=ptxt.replace('[IMAGE]',os.path.join(image_folder,os.path.basename(f)))
					ptxt=ptxt.replace('[IMAGE_WIDTH]',str(qa_parameters['IMAGE_WIDTH']))
					ptxt=ptxt.replace('[IMAGE_NAME]',os.path.basename(f))
					fitsfile = os.path.join(qa_parameters['QA_FOLDER'],spectra_folder,os.path.basename(f).replace(qa_parameters['PLOT_TYPE'],'.fits'))
					if os.path.exists(fitsfile)==True:
						ptxt = ptxt.replace('[FITS]','[<a href="{}" download="{}">{}</a>]'.format(os.path.join(spectra_folder,os.path.basename(fitsfile)),os.path.basename(fitsfile),os.path.basename(fitsfile)))
					else: ptxt=ptxt.replace('[FITS]','')
					csvfile = os.path.join(qa_parameters['QA_FOLDER'],spectra_folder,os.path.basename(f).replace(qa_parameters['PLOT_TYPE'],'.csv'))
					if os.path.exists(csvfile)==True:
						ptxt = ptxt.replace('[CSV]','[<a href="{}" download="{}">{}</a>]'.format(os.path.join(spectra_folder,os.path.basename(csvfile)),os.path.basename(csvfile),os.path.basename(csvfile)))
					else: ptxt=ptxt.replace('[CSV]','')
					if np.mod(kkk+1,qa_parameters['NIMAGES'])==0: ptxt+=' </tr>\n <tr> \n'
					ptxt0+=ptxt
				if len(ptxt0)>len(qa_parameters['HTML_TABLE_HEAD']):
					ptxt0+=copy.deepcopy(qa_parameters['HTML_TABLE_TAIL'])
					stxt = stxt.replace('[{}_SPECTRA_FILES]'.format(x),ptxt0)

# add in combined & calibrated files
				ptxt0 = copy.deepcopy(qa_parameters['HTML_TABLE_HEAD'])
				imfiles = glob.glob(os.path.join(qa_parameters['QA_FOLDER'],image_folder,'{}{}_scaled{}'.format(driver['COMBINED_SPECTRA_FILE_PREFIX'],fsets[x],qa_parameters['PLOT_TYPE'])))
				if len(imfiles)>0:
					ptxt=copy.deepcopy(single_txt)
					ptxt=ptxt.replace('[IMAGE]',os.path.join(image_folder,os.path.basename(imfiles[0])))
					ptxt=ptxt.replace('[IMAGE_WIDTH]',str(qa_parameters['IMAGE_WIDTH']))
					ptxt=ptxt.replace('[IMAGE_NAME]',os.path.basename(imfiles[0]))
					fitsfile = os.path.join(qa_parameters['QA_FOLDER'],spectra_folder,os.path.basename(imfiles[0]).replace(qa_parameters['PLOT_TYPE'],'.fits'))
					if os.path.exists(fitsfile)==True:
						ptxt = ptxt.replace('[FITS]','[<a href="{}" download="{}">{}</a>]'.format(os.path.join(spectra_folder,os.path.basename(fitsfile)),os.path.basename(fitsfile),os.path.basename(fitsfile)))
					else: ptxt=ptxt.replace('[FITS]','')
					csvfile = os.path.join(qa_parameters['QA_FOLDER'],spectra_folder,os.path.basename(imfiles[0]).replace(qa_parameters['PLOT_TYPE'],'.csv'))
					if os.path.exists(csvfile)==True:
						ptxt = ptxt.replace('[CSV]','[<a href="{}" download="{}">{}</a>]'.format(os.path.join(spectra_folder,os.path.basename(csvfile)),os.path.basename(csvfile),os.path.basename(csvfile)))
					else: ptxt=ptxt.replace('[CSV]','')
					ptxt0+=ptxt
				imfiles = glob.glob(os.path.join(qa_parameters['QA_FOLDER'],image_folder,'{}{}{}'.format(driver['CALIBRATED_FILE_PREFIX'],fsets[x],qa_parameters['PLOT_TYPE'])))
				if len(imfiles)>0:
					ptxt=copy.deepcopy(single_txt)
					ptxt=ptxt.replace('[IMAGE]',os.path.join(image_folder,os.path.basename(imfiles[0])))
					ptxt=ptxt.replace('[IMAGE_WIDTH]',str(qa_parameters['IMAGE_WIDTH']))
					ptxt=ptxt.replace('[IMAGE_NAME]',os.path.basename(imfiles[0]))
					fitsfile = os.path.join(qa_parameters['QA_FOLDER'],spectra_folder,os.path.basename(imfiles[0]).replace(qa_parameters['PLOT_TYPE'],'.fits'))
					if os.path.exists(fitsfile)==True:
						ptxt = ptxt.replace('[FITS]','[<a href="{}" download="{}">{}</a>]'.format(os.path.join(spectra_folder,os.path.basename(fitsfile)),os.path.basename(fitsfile),os.path.basename(fitsfile)))
					else: ptxt=ptxt.replace('[FITS]','')
					csvfile = os.path.join(qa_parameters['QA_FOLDER'],spectra_folder,os.path.basename(imfiles[0]).replace(qa_parameters['PLOT_TYPE'],'.csv'))
					if os.path.exists(csvfile)==True:
						ptxt = ptxt.replace('[CSV]','[<a href="{}" download="{}">{}</a>]'.format(os.path.join(spectra_folder,os.path.basename(csvfile)),os.path.basename(csvfile),os.path.basename(csvfile)))
					else: ptxt=ptxt.replace('[CSV]','')
					ptxt0+=ptxt
				if len(ptxt0)>len(qa_parameters['HTML_TABLE_HEAD']):
					ptxt0+=copy.deepcopy(qa_parameters['HTML_TABLE_TAIL'])
					stxt = stxt.replace('[{}_COMBINED_FILES]'.format(x),ptxt0)

# telluric correction files
			cnt=0
			ptxt0 = copy.deepcopy(qa_parameters['HTML_TABLE_HEAD'])
			for k in ['shifts','snr']:
				imfile = glob.glob(os.path.join(qa_parameters['QA_FOLDER'],image_folder,'{}{}_{}{}'.format(driver['CALIBRATED_FILE_PREFIX'],fset,k,qa_parameters['PLOT_TYPE'])))
				if len(imfile)>0: 
					ptxt=copy.deepcopy(single_txt)
					ptxt=ptxt.replace('[IMAGE]',os.path.join(image_folder,os.path.basename(imfile[0])))
					ptxt=ptxt.replace('[IMAGE_WIDTH]',str(qa_parameters['IMAGE_WIDTH']))
					ptxt=ptxt.replace('[IMAGE_NAME]',os.path.basename(imfile[0]))
					for yyy in ['[FITS]','[CSV]']: ptxt=ptxt.replace(yyy,'')
					cnt+=1
					ptxt0+=ptxt
			for k in ['dec0','ewadjust']:
				imfiles = glob.glob(os.path.join(qa_parameters['QA_FOLDER'],image_folder,'{}{}_{}*{}'.format(driver['TELLURIC_FILE_PREFIX'],driver['TARGETS']['STD_FILES'][fcntr],k,qa_parameters['PLOT_TYPE'])))
				if len(imfile)>0: 
					imfiles.sort()
					for f in imfiles:
						ptxt=copy.deepcopy(single_txt)
						ptxt=ptxt.replace('[IMAGE]',os.path.join(image_folder,os.path.basename(f)))
						ptxt=ptxt.replace('[IMAGE_WIDTH]',str(qa_parameters['IMAGE_WIDTH']))
						if k=='ewadjust': ptxt=ptxt.replace('[IMAGE_NAME]','EW Adjust '+((os.path.basename(f).split('_'))[-1]).replace(qa_parameters['PLOT_TYPE'],''))
						else: ptxt=ptxt.replace('[IMAGE_NAME]',os.path.basename(f))
						for yyy in ['[FITS]','[CSV]']: ptxt=ptxt.replace(yyy,'')
						cnt+=1
						if np.mod(cnt,qa_parameters['NIMAGES'])==0: ptxt+=' </tr>\n <tr> \n'
						ptxt0+=ptxt
			if len(ptxt0)>len(qa_parameters['HTML_TABLE_HEAD']):
				ptxt0+=copy.deepcopy(qa_parameters['HTML_TABLE_TAIL'])
				stxt = stxt.replace('[STANDARD_TELLURIC_FILES]'.format(x),ptxt0)


# flux calibrated file
# try in order: named+merged, named, merged, calibrated, combined
			imfiles = glob.glob(os.path.join(qa_parameters['QA_FOLDER'],image_folder,'{}-{}*{}-{}{}'.format(driver['INSTRUMENT'],driver['TARGETS']['MODE'][fcntr].lower(),fset,driver['MERGED-ORDERS_FILE_PREFIX'],qa_parameters['PLOT_TYPE'])))
			if len(imfiles)==0:
				imfiles = glob.glob(os.path.join(qa_parameters['QA_FOLDER'],image_folder,'{}-{}*{}{}'.format(driver['INSTRUMENT'],driver['TARGETS']['MODE'][fcntr].lower(),fset,qa_parameters['PLOT_TYPE'])))
			if len(imfiles)==0:
				imfiles = glob.glob(os.path.join(qa_parameters['QA_FOLDER'],image_folder,'{}{}{}'.format(driver['MERGED-ORDERS_FILE_PREFIX'],fset,qa_parameters['PLOT_TYPE'])))
			if len(imfiles)==0:
				imfiles = glob.glob(os.path.join(qa_parameters['QA_FOLDER'],image_folder,'{}{}{}'.format(driver['CALIBRATED_FILE_PREFIX'],fset,qa_parameters['PLOT_TYPE'])))
			if len(imfiles)==0:
				imfiles = glob.glob(os.path.join(qa_parameters['QA_FOLDER'],image_folder,'{}{}{}'.format(driver['COMBINED_SPECTRA_FILE_PREFIX'],fset,qa_parameters['PLOT_TYPE'])))
			if len(imfiles)>0:
				ptxt=copy.deepcopy(single_txt)
				ptxt = ptxt.replace('[IMAGE]',os.path.join(image_folder,os.path.basename(imfiles[0])))
				ptxt = ptxt.replace('[IMAGE_WIDTH]',str(qa_parameters['IMAGE_WIDTH']))
				ptxt = ptxt.replace('[IMAGE_NAME]',os.path.basename(imfiles[0]))
				fitsfile = os.path.join(qa_parameters['QA_FOLDER'],spectra_folder,os.path.basename(imfiles[0]).replace(qa_parameters['PLOT_TYPE'],'.fits'))
				if os.path.exists(fitsfile)==True:
					ptxt = ptxt.replace('[FITS]','[<a href="{}" download="{}">{}</a>]'.format(os.path.join(spectra_folder,os.path.basename(fitsfile)),os.path.basename(fitsfile),os.path.basename(fitsfile)))
				else: ptxt=ptxt.replace('[FITS]','')
				csvfile = os.path.join(qa_parameters['QA_FOLDER'],spectra_folder,os.path.basename(imfiles[0]).replace(qa_parameters['PLOT_TYPE'],'.csv'))
				if os.path.exists(csvfile)==True:
					ptxt = ptxt.replace('[CSV]','[<a href="{}" download="{}">{}</a>]'.format(os.path.join(spectra_folder,os.path.basename(csvfile)),os.path.basename(csvfile),os.path.basename(csvfile)))
				else: ptxt=ptxt.replace('[CSV]','')
			else: ptxt=''
			stxt = stxt.replace('[CALIBRATED_FILE]',ptxt)

			source_insert+=stxt

# nothing to do here!
	else: logger.warning(' No sources listed in driver file - no output')
	output_text=output_text.replace('<!-- [SOURCES] -->',source_insert)


# WRITE OUT HTML FILE
	try: 
		with open(outfile,'w') as f: f.write(output_text)
		logger.info(' Saved QA page to {}'.format(outfile))
	except: logger.error('Unable to write QA page to {}; check path and permissions'.format(outfile))


# copy entire tree to a separate output folder if specified
# RIGHT NOW JUST COPIES ENTIRE FOLDER; COULD BE DONE MORE SURGICALLY
	# if qa_parameters['FOLDER']!='' and output_folder!=qa_parameters['QA_FOLDER']:
	# 	if os.path.exists(output_folder)==True: 
	# 		try: shutil.copytree(qa_parameters['QA_FOLDER'],output_folder)
	# 		except: 
	# 			logger.warning(' Could not copy contents of {} into {}; check path or permissions'.format(qa_parameters['QA_FOLDER'],output_folder))
	# 			output_folder = qa_parameters['QA_FOLDER']
	# 	else: output_folder = qa_parameters['QA_FOLDER']

	if verbose==True: 
		logger.info('\nAccess QA page at {}\n'.format(os.path.join(qa_parameters['QA_FOLDER'],qa_parameters['FILENAME'])))

	return




# # std data from the observing log
# 		sci_log = obslog[obslog['TARGET_NAME']==sci_param['STD_NAME']]
# 		sci_log.reset_index(inplace=True)
# 		if len(sci_log)>0:
# 			stxt = stxt.replace('[STD_AIRMASS]','{:.2f}'.format(float(sci_log.loc[0,'AIRMASS'])))
# 			stxt = stxt.replace('[STD_TYPE]','({})'.format(str(sci_log.loc[0,'LIT_SPT'])))
# 			if tz>0: stxt = stxt.replace('[DELTA_AIRMASS]','{:.2f}'.format(float(sci_log.loc[0,'AIRMASS'])-tz))
# 			else: stxt = stxt.replace('[DELTA_AIRMASS]','N/A')
# 			stdcoord = SkyCoord(sci_log.loc[0,'RA']+' '+sci_log.loc[0,'DEC'], unit=(u.hourangle, u.deg))
# 			sep = stdcoord.separation(srccoord).degree
# 			stxt = stxt.replace('[DELTA_ANGLE]','{:.2f} deg'.format(sep))



# 	scikeys = list(filter(lambda x: OBSERVATION_PARAMETERS_REQUIRED['KEY'] in x,list(driver.keys())))
# 	scikeys.sort()
# 	imodes = []
# 	for sci in scikeys:
# 		stxt = copy.deepcopy(source_txt)
# 		sci_param = driver[sci]
# 		imodes.append(sci_param['MODE'])
# # data from the driver file		
# 		for x in list(OBSERVATION_PARAMETERS_REQUIRED.keys()):
# 			stxt = stxt.replace('['+x+']',str(sci_param[x]))
# # target data from the observing log
# 		sci_log = obslog[obslog['TARGET_NAME']==sci_param['TARGET_NAME']]
# 		sci_log.reset_index(inplace=True)
# 		tz = 0.
# 		if len(sci_log)>0:
# 			for x in ['RA','DEC','SLIT']:
# 				stxt = stxt.replace('['+x+']',str(sci_log.loc[0,x]))
# 			tz = float(sci_log.loc[0,'AIRMASS'])
# 			stxt = stxt.replace('[AIRMASS]','{:.2f}'.format(tz))
			
# # nicer coordinates
# 			srccoord = SkyCoord(sci_log.loc[0,'RA']+' '+sci_log.loc[0,'DEC'], unit=(u.hourangle, u.deg))
# 			coord = srccoord.to_string('hmsdms',sep=':')
# 			desig = 'J'+srccoord.to_string('hmsdms',sep='',pad=True).replace('.','').replace(' ','')
# 			stxt = stxt.replace('[DESIGNATION]',desig)
# 			if 'fixed' in sci_param['TARGET_TYPE']:
# 				stxt = stxt.replace('[COORDINATE]',coord)
# 				stxt = stxt.replace('[TARGET_ALADIN_URL]',\
# 					'[<a href="https://aladin.cds.unistra.fr/AladinLite/?target={}&fov=0.12&survey=CDS%2FP%2F2MASS%2Fcolor" target="_blank">Aladin</a>]'.format(desig.replace('+','%2B').replace(' ','++')))
# 				stxt = stxt.replace('[TARGET_SIMBAD_URL]',\
# 					'[<a href="https://simbad.cds.unistra.fr/simbad/sim-coo?Coord={}&CooFrame=FK5&CooEpoch=2000&CooEqui=2000&CooDefinedFrames=none&Radius=2&Radius.unit=arcmin&submit=submit+query&CoordList=" target="_blank">SIMBAD</a>]'.format(desig.replace('+','%2B').replace(' ','++')))
# 				stxt = stxt.replace('[SBDB]','')
# 			else:
# 				stxt = stxt.replace('[COORDINATE]','{} at MJD {}'.format(coord,str(sci_log.loc[0,'MJD'])))
# 				stxt = stxt.replace('[TARGET_ALADIN_URL]','')
# 				stxt = stxt.replace('[TARGET_SIMBAD_URL]','')
# 				stxt = stxt.replace('[SBDB]','[<a href="https://ssd.jpl.nasa.gov/tools/sbdb_lookup.html#/?sstr={}" target="_blank">JPL SBDB</a>]'.format(sci_param['TARGET_NAME'].replace(' ','')))
# 			stxt = stxt.replace('[STD_SIMBAD_URL]',\
# 				'[<a href="https://simbad.u-strasbg.fr/simbad/sim-id?Ident={}&NbIdent=1&Radius=2&Radius.unit=arcmin&submit=submit+id" target="_blank">SIMBAD</a>]'.format(sci_param['STD_NAME'].replace('+','%2B').replace(' ','++')))
# 			stxt = stxt.replace('[DESIGNATION_URL]',desig.replace('+','%2B'))
# 			stxt = stxt.replace('[UT_START]',str(sci_log.loc[0,'UT_TIME']).split('.')[0])
# 			stxt = stxt.replace('[UT_END]',str(sci_log.loc[len(sci_log)-1,'UT_TIME']).split('.')[0])
# #			sci_log['TINT'] = [sci_log.loc['INTEGRATION',i]*sci_log.loc['COADDS',i] for i in range(len(sci_log))]
# # NOTE: THIS CURRENTLY DOESN'T TAKE INTO ACCOUNT COADDS AS THE COMMAND ABOVE HAD AN ERROR
# 			stxt = stxt.replace('[INTEGRATION]','{:.1f}'.format(np.nansum(sci_log['INTEGRATION'])))

# # std data from the observing log
# 		sci_log = obslog[obslog['TARGET_NAME']==sci_param['STD_NAME']]
# 		sci_log.reset_index(inplace=True)
# 		if len(sci_log)>0:
# 			stxt = stxt.replace('[STD_AIRMASS]','{:.2f}'.format(float(sci_log.loc[0,'AIRMASS'])))
# 			stxt = stxt.replace('[STD_TYPE]','({})'.format(str(sci_log.loc[0,'LIT_SPT'])))
# 			if tz>0: stxt = stxt.replace('[DELTA_AIRMASS]','{:.2f}'.format(float(sci_log.loc[0,'AIRMASS'])-tz))
# 			else: stxt = stxt.replace('[DELTA_AIRMASS]','N/A')
# 			stdcoord = SkyCoord(sci_log.loc[0,'RA']+' '+sci_log.loc[0,'DEC'], unit=(u.hourangle, u.deg))
# 			sep = stdcoord.separation(srccoord).degree
# 			stxt = stxt.replace('[DELTA_ANGLE]','{:.2f} deg'.format(sep))



# DIR = os.path.dirname(os.path.abspath(__file__))
# CODEDIR = ps.__path__[0]

# MOVING_MAXSEP = 15. # max separation for fixed target in arcsec
# MOVING_ANGRATE = 15. # max moving rate for fixed target in arcsec/hr
# MOVING_MINTIME = 0.2 # min time for moving rate for fixed target in arcsec/hr
# SKIP_ANGSTEP = 3600. # separation in arcsec indicating this is a movement without change in name
# INSTRUMENT_DATE_SHIFT = Time('2014-07-01').mjd # date spex --> uspex
# ARC_NAME = 'arc lamp'
# FLAT_NAME = 'flat lamp'
# # STANDARD_SET_KEYWORD = 'STD_SET'
# # TARGET_SET_KEYWORD = 'SCI_SET'
#OBSERVATION_SET_KEYWORD = 'OBS_SET' 
# BACKUP_INSTRUMENT_DATA_URL = 'https://drive.google.com/drive/folders/1hxWS9a4G41qh9d_tk_eAx2aOmJrKvPe6?usp=sharing'
# BACKUP_REDUCTION_DATA_URL = 'https://drive.google.com/drive/folders/1fK345gOCKHtffluiFjPLUuRYbS7tK_yl?usp=sharing'

# modes to ignore
# # IGNORE_MODES = ['LongSO','LowRes60','ShortSO']
# # IGNORE_SLITS = ['0.3x60','0.5x60','0.8x60','1.6x60','3.0x60','Mirror']

# # this is the data to extract from header, with options for header keywords depending on when file was written
# HEADER_DATA={
# 	'UT_DATE': ['DATE_OBS'],
# 	'UT_TIME': ['TIME_OBS'],
# #	'MJD': ['MJD_OBS'],
# 	'TARGET_NAME': ['OBJECT','TCS_OBJ'],
# 	'RA': ['RA','TCS_RA'],
# 	'DEC': ['DEC','TCS_DEC'],
# 	'HA': ['HA','TCS_HA'],
# 	'PA': ['POSANGLE'],
# 	'AIRMASS': ['AIRMASS','TCS_AM'],
# 	'INTEGRATION': ['ITIME'],
# 	'COADDS': ['CO_ADDS'],
# 	'SLIT': ['SLIT'],
# 	'MODE': ['GRAT'],
# 	'BEAM': ['BEAM'],
# 	'PARALLACTIC': ['TCS_PA'],
# 	'PROGRAM': ['PROG_ID'],
# 	'OBSERVER': ['OBSERVER'],
# 	'TARGET_TYPE': ['DATATYPE'],
# }

# # these are default parameters for generating the log
# LOG_PARAMETERS = {
# 	'FILENAME': 'log.csv',
# 	'COLUMNS' : ['FILE','BEAM','TARGET_NAME','TARGET_TYPE','FIX-MOVE','PS-EX','RA','DEC','SHORTNAME',\
# 		'UT_DATE','UT_TIME','MJD','AIRMASS','INTEGRATION','COADDS','INSTRUMENT','SLIT','MODE','PROGRAM','OBSERVER',\
# 		'LIT_SEP','LIT_NAME','LIT_SPT','LIT_BMAG','LIT_VMAG','LIT_JMAG','LIT_HMAG','LIT_KMAG'],
# #	'SIMBAD': True,
# 	'HTML_TEMPLATE_FILE' : os.path.join(DIR,'log_template.txt'),
# 	'BASE_HTML': r'<!DOCTYPE html>\n<html lang="en">\n\n<head>\n<title>SpeX Log</title>\n</head>\n\n<body>\n<h1>SpeX Log</h1>\n\n[TABLE]\n\n</body>\n</html>',	
# }

# these are default batch reduction parameters applied to all reductions for a given dataset

# EXTRACTION_NODS = ['A-B','A','A-SKY']

# # NEW DRIVER FORMAT
# # these are required parameters for standard sequences
# STANDARD_PARAMETERS_REQUIRED = {
# 	'KEY': 'STD_SET',
# 	'MODE': 'SXD',
# 	'SLIT': '0.8x15',
# 	'FIX-MOVE': 'fixed',
# 	'PS-EX': 'ps',
# 	'NOD': 'A-B',
# 	'NAME': 'target',
# 	'SPT': 'A0V',
# 	'BMAG': -99,
# 	'VMAG': -99.,
# 	'PREFIX': 'spc',
# 	'FILES': '1-2',
# 	'FLAT_FILE': 'flat.fits',
# 	'WAVECAL_FILE': 'wavecal.fits',
# 	'OPTIONS': 'None',
# 	}

# # these are required parameters for target sequences
# TARGET_PARAMETERS_REQUIRED = {
# 	'KEY': 'SCI_SET',
# 	'MODE': 'SXD',
# 	'SLIT': '0.8x15',
# 	'FIX-MOVE': 'fixed',
# 	'PS-EX': 'ps',
# 	'NOD': 'A-B',
# 	'NAME': 'target',
# 	'PREFIX': 'spc',
# 	'FILES': '1-2',
# 	'FLAT_FILE': 'flat.fits',
# 	'WAVECAL_FILE': 'wavecal.fits',
# 	'STD_NAME': 'standard',
# 	'STD_SPT': 'standard',
# 	'STD_FILES': '3-4',
# #	'DIFF_AIRMASS': 0.0,
# 	'OPTIONS': 'None',
# 	}

# # OLD DRIVER FORMAT
# # these are required parameters for target-calibration sequences
# # kept for backwards capability
# OBSERVATION_PARAMETERS_REQUIRED = {
# 	'KEY': 'OBS_SET',
# 	'MODE': 'SXD',
# 	'TARGET_TYPE': 'fixed-ps',
# 	'TARGET_REDUCTION_MODE': 'A-B',
# 	'TARGET_NAME': 'target',
# 	'TARGET_PREFIX': 'spc',
# 	'TARGET_FILES': '1-2',
# 	'TARGET_FLAT_FILE': 'flat.fits',
# 	'TARGET_WAVECAL_FILE': 'wavecal.fits',
# 	'STD_REDUCTION_MODE': 'A-B',
# 	'STD_NAME': 'standard',
# 	'STD_SPT': '',
# 	'STD_B': -99,
# 	'STD_V': -99.,
# 	'STD_PREFIX': 'spc',
# 	'STD_FILES': '1-2',
# 	'STD_FLAT_FILE': 'flat.fits',
# 	'STD_WAVECAL_FILE': 'wavecal.fits',
# 	'OPTIONS': 'None',
# 	}

# # these are optional parameters applied to individual targets
# EXTRACTION_PARAMETERS_OPTIONAL = {
# #	'USE_STORED_SOLUTION': False,
# 	'INDIVIDUAL': {'alt':['IND','EACH','SINGLE'], 'default':True},
# 	'IMCOMBINE': {'alt':['COMBINEIMAGE','COMBIMAGE','COMBIM','IMAGECOMBINE','IMCOMB'], 'default':False},
# 	'ORDERS': {'alt':['ORDER','ORD'], 'default':None},
# 	'SCALE_ORDER': {'alt':['SCLORDER','SCALE','SORDER','SCLORD'], 'default':None},
# 	'SCALE_WAVELENGTH_RANGE': {'alt':[], 'default':None},
# 	'NAPS': {'alt':['NSRC','NSOURCES','NPEAKS'], 'default':2},
# 	'APERTURE_METHOD': {'alt':[], 'default':'auto'},
# 	'APERTURE_POSITIONS': {'alt':[], 'default':[3.7,11.2]},
# 	'APERTURE': {'alt':['APER','AP'], 'default':1.5},
# 	'PSF_RADIUS': {'alt':['PSF','PSF_WIDTH','WIDTH'], 'default':1.5},
# 	'BACKGROUND_RADIUS': {'alt':['BACKGROUND','BACK'], 'default':2.5},
# 	'BACKGROUND_WIDTH': {'alt':[], 'default':4.},
# 	'SCALE_RANGE': {'alt':[], 'default':[1.0,1.5]},
# 	'SKY': {'alt':[], 'default':None},
# }




# columns to grab from SIMBAD - note these are out of date
# SIMBAD_COLS = {
# 	'SIMBAD_SEP': 'angDist',
# 	'SIMBAD_NAME': 'main_id',
# 	'SIMBAD_TYPE': 'sp_type',
# 	'SIMBAD_BMAG': 'Bmag',
# 	'SIMBAD_VMAG': 'Vmag',
# 	'SIMBAD_GMAG': 'Gmag',
# 	'SIMBAD_JMAG': 'Jmag',
# 	'SIMBAD_HMAG': 'Hmag',
# 	'SIMBAD_KMAG': 'Kmag',
# }

# SIMBAD COLS - first value is the votable name, second value is the returned name
# SIMBAD_COLS = {
# #	'SIMBAD_SEP': ['angDist','SEP'], # not returned by SIMBAD; added in later
# 	'LIT_NAME': ['main_id','MAIN_ID'],
# 	'LIT_SPT': ['sp_type','SP_TYPE'],
# #	'SIMBAD_CLASS': ['otype','OTYPE'],
# 	'LIT_BMAG': ['B','FLUX_B'],
# 	'LIT_VMAG': ['V','FLUX_V'],
# #	'LIT_GMAG': ['G','FLUX_G'],
# 	'LIT_JMAG': ['J','FLUX_J'],
# 	'LIT_HMAG': ['H','FLUX_H'],
# 	'LIT_KMAG': ['K','FLUX_K'],
# 	# 'NAME': ['main_id','MAIN_ID'],
# 	# 'TYPE': ['sptype','SP_TYPE'],
# 	# 'CLASS': ['otype','OTYPE'],
# 	# 'BMAG': ['fluxdata(B)','FLUX_B'],
# 	# 'VMAG': ['fluxdata(V)','FLUX_V'],
# 	# 'GMAG': ['fluxdata(G)','FLUX_G'],
# 	# 'JMAG': ['fluxdata(J)','FLUX_J'],
# 	# 'HMAG': ['fluxdata(H)','FLUX_H'],
# 	# 'KMAG': ['fluxdata(K)','FLUX_K'],
# }

# # All-sky Compiled Catalog v3 from Karchenko 2001
# STANDARD_ACC_FILE = os.path.join(DIR,'../data','acc.csv')
# ACC_COLS = {
# 	'LIT_SEP': 'SEPARATION',
# 	'LIT_NAME': 'NAME',
# 	'LIT_SPT': 'SPT',
# 	'LIT_BMAG': 'BMAG',
# 	'LIT_VMAG': 'VMAG',
# 	'LIT_JMAG': 'JMAG',
# 	'LIT_HMAG': 'HMAG',
# 	'LIT_KMAG': 'KMAG',
# }
# what to exclude when searching for standard information
# SIMBAD_EXCLUDE = ['Planet','Galaxy','QSO','Cluster*','Association','Stream','MouvGroup','GlobCluster','OpenCluster','BrightestCG','RadioG','LowSurfBrghtG','BlueCompactG','StarburstG','StarburstG','EmissionG','AGN','Seyfert','Seyfert1','Seyfert2','LINER','InteractingG','PairG','GroupG','Compact_Gr_G','ClG','protoClG','SuperClG','Void','Transient','HI','Maser','gammaBurst','PartofG','Unknown','Region','**']
# SIMBAD_RADIUS = 30*u.arcsecond

# # legacy download constants
# LEGACY_FOLDER = 'irtfdata.ifa.hawaii.edu'
# IRSA_FOLDER = 'IRTF'
# IRSA_PREFIX = 'sbd.'
# REDUCTION_FOLDERS = ['data','cals','proc','qa']
# DEFAULT_TARGET_NAMES = ['','Object_Observed']
# OBSERVER_SCHEDULE_FILE = os.path.join(DIR,'observer_schedule.csv')
#TYCHO_FILE = os.path.join(DIR,'tycho.csv')

# BATCH_PARAMETERS = {
# 	'INSTRUMENT': 'spex',
# 	'DATA_FOLDER': '',
# 	'CALS_FOLDER': '',
# 	'PROC_FOLDER': '',
# 	'QA_FOLDER': '',
# 	'QA_IMAGE_FOLDER': 'images',
# 	'QA_SPECTRA_FOLDER': 'spectra',
# 	'FLAT_FILE_PREFIX': 'flat',
# 	'ARC_FILE_PREFIX': 'arc',
# 	'SCIENCE_FILE_PREFIX': 'spc',
# 	'SPECTRA_FILE_PREFIX': 'spectra',
# 	'COMBINED_IMAGE_FILE_PREFIX': 'combim',
# 	'COMBINED_SPECTRA_FILE_PREFIX': 'combspec',
# 	'COMBINED_SPECTRA_IMAGE_FILE_PREFIX': 'spectra-combim',
# 	'TELLURIC_FILE_PREFIX': 'telluric',
# 	'CALIBRATED_FILE_PREFIX': 'calspec',
# 	'CALIBRATED_FILE_SUFFIX': 'comb',
# 	'MERGED-ORDERS_FILE_PREFIX': 'merged-orders',
# 	'MERGED-ORDERS_FILE_SUFFIX': 'merged-orders',
# 	'PROGRAM': '',
# 	'OBSERVER': '',
# 	# 'qa_write': True,
# 	# 'qa_show': False, 
# 	'PLOT_TYPE': '.png', 
# 	'CALIBRATIONS': True,
# 	'EXTRACT': True,
# 	'COMBINE': True,
# 	'FLUXTELL': True,
# #	'REREDUCE': False,
# 	'MERGE': True,
# 	'RENAME': True,
# 	'OVERWRITE': False,
# }



# # individual calibrated files
# # have to do a little reorg on files here
# 			indexinfo = {'nint': setup.state['nint'], 'prefix': driver['CALIBRATED_FILE_PREFIX'],'suffix': '', 'extension': qa_parameters['PLOT_TYPE']}
# # in qa folder ==> move to image folder
# 			files = make_full_path(os.path.join(qa_parameters['QA_FOLDER'],image_folder),sci_param['{}_FILES'.format(x)], indexinfo=indexinfo,exist=False)
# 			files = list(filter(lambda x: os.path.exists(x),files))
# 			if len(files)>0:
# 			# if len(files)==0:
# 			# 	files = make_full_path(os.path.join(qa_parameters['QA_FOLDER'],image_folder),sci_param['{}_FILES'.format(x)], indexinfo=indexinfo,exist=False)
# 			# 	files = list(filter(lambda x: os.path.exists(x),files))
# #			print(files)
# # 			if len(files)>0:
# # 				for f in files: shutil.move(f,f.replace(qa_parameters['QA_FOLDER'],os.path.join(qa_parameters['QA_FOLDER'],image_folder)))
# # # in proc folder ==> move to image folder
# # 			files = make_full_path(qa_parameters['PROC_FOLDER'],sci_param['{}_FILES'.format(x)], indexinfo=indexinfo,exist=False)
# # 			files = list(filter(lambda x: os.path.exists(x),files))
# # 			if len(files)>0:
# # 				for f in files: shutil.move(f,f.replace(qa_parameters['PROC_FOLDER'],os.path.join(qa_parameters['QA_FOLDER'],image_folder)))
# # # plot everything in image folder
# # 			files = make_full_path(os.path.join(qa_parameters['QA_FOLDER'],image_folder),sci_param['{}_FILES'.format(x)], indexinfo=indexinfo,exist=False)
# # 			files = list(filter(lambda x: os.path.exists(x),files))
# 			# 	files = make_full_path(os.path.join(qa_parameters['QA_FOLDER'],image_folder),sci_param['{}_FILES'.format(x)], indexinfo=indexinfo,exist=False)
# 			# 	files = list(filter(lambda x: os.path.exists(x),files))
# 			# if len(files)==0:
# 			# 	files = make_full_path(os.path.join(qa_parameters['PROC_FOLDER']),sci_param['{}_FILES'.format(x)], indexinfo=indexinfo,exist=False)
# 			# 	files = list(filter(lambda x: os.path.exists(x),files))
# 			# 	if len(files)>0:
# 			# 		for f in files: shutil.move(f,f.replace(qa_parameters['PROC_FOLDER'],os.path.join(qa_parameters['QA_FOLDER'],image_folder)))
# 			# 	files = make_full_path(os.path.join(qa_parameters['QA_FOLDER'],image_folder),sci_param['{}_FILES'.format(x)], indexinfo=indexinfo,exist=False)
# 			# 	files = list(filter(lambda x: os.path.exists(x),files))
# 				files.sort()
# 				ptxt0 = copy.deepcopy(qa_parameters['HTML_TABLE_HEAD'])
# 				for i,f in enumerate(files):
# 					ptxt = ''
# 					if i>0 and np.mod(i,qa_parameters['NIMAGES'])==0: ptxt=' </tr>\n <tr> \n'
# 					ptxt+=copy.deepcopy(single_txt).replace('[IMAGE]',os.path.join(image_folder,os.path.basename(f))).replace('[IMAGE_WIDTH]',str(qa_parameters['IMAGE_WIDTH']))
# 					fitsfile = os.path.join(qa_parameters['QA_FOLDER'],spectra_folder,os.path.basename(f).replace(qa_parameters['PLOT_TYPE'],'.fits'))
# 					if os.path.exists(fitsfile)==True:
# 						fitsfile = os.path.basename(fitsfile)
# 						ptxt = ptxt.replace('[FITS]','[<a href="{}" download="{}">{}</a>]'.format(os.path.join(spectra_folder,fitsfile),fitsfile,fitsfile))
# 					else: ptxt=ptxt.replace('[FITS]','')
# 					csvfile = os.path.join(qa_parameters['QA_FOLDER'],spectra_folder,os.path.basename(f).replace(qa_parameters['PLOT_TYPE'],'.csv'))
# 					if os.path.exists(csvfile)==True:
# 						csvfile = os.path.basename(csvfile)
# 						ptxt = ptxt.replace('[CSV]','[<a href="{}" download="{}">{}</a>]'.format(os.path.join(spectra_folder,csvfile),csvfile,csvfile))
# 					else: ptxt=ptxt.replace('[CSV]','')
# 					ptxt0+=ptxt
# 				ptxt0+=copy.deepcopy(qa_parameters['HTML_TABLE_TAIL'])
# 				stxt = stxt.replace('[{}_CALIBRATED_FILES]'.format(x),ptxt0)
# 			else: stxt = stxt.replace('[{}_CALIBRATED_FILES]'.format(x),'')



# 	output_text+=index_bottom
# 	outfile = os.path.join(qa_parameters['QA_FOLDER'],qa_parameters['FILENAME'])
# 	try: 
# 		with open(outfile,'w') as f: f.write(output_text)
# 	except: raise ValueError('Unable to write QA page to {}; check path and permissions'.format(outfile))

# # move all the image files into image folder
# 	if image_folder != '':
# 		imfiles = glob.glob(os.path.join(qa_parameters['QA_FOLDER'],'*{}'.format(qa_parameters['PLOT_TYPE'])))
# 		for f in imfiles: 
# #			print('\n',qa_parameters['QA_FOLDER'],image_folder,f,os.path.join(qa_parameters['QA_FOLDER'],image_folder,f))
# 			shutil.move(f,os.path.join(qa_parameters['QA_FOLDER'],image_folder,os.path.basename(f)))

