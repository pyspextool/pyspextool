# Functions for qa page generation for pyspextool batch reduction

# standard packages
import copy
import glob
import logging
logger = logging.getLogger(__name__)
import os
import shutil
import warnings

# external packages
from astropy.coordinates import SkyCoord,match_coordinates_sky
from astropy.utils.exceptions import AstropyWarning
warnings.simplefilter('ignore', category=AstropyWarning)
import astropy.units as u
import numpy as np
import pandas as pd
pd.set_option('mode.chained_assignment',None) # suppress pandas warnings

# imports from other parts of pyspextool
import pyspextool as ps
from pyspextool import config as setup
from pyspextool.batch import batch
from astroquery.simbad import Simbad
from pyspextool.io.files import extract_filestring,make_full_path
from pyspextool.pyspextoolerror import pySpextoolError

DIR = os.path.dirname(os.path.abspath(__file__))
ERROR_CHECKING = True
QA_PARAMETERS = {
	'FOLDER': 'qa',
	'FILENAME': 'index.html',
	'IMAGE_FOLDER': 'images',
	'SPECTRA_FOLDER': 'spectra',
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
ALADIN_URL = 'aladin.cds.unistra.fr/AladinLite'

def nicedate(
	ut_date:str=''):

	months = ['Jan','Feb','Mar','Apr','May','Jun','Jul','Aug','Sep','Oct','Nov','Dec']	
	sep = ut_date.split('-')
	output = copy.deepcopy(ut_date)
	if len(sep)!=3: sep = ut_date.split('/')
	if len(sep)!=3: sep = ut_date.split(' ')
	if len(sep)==3:
		if int(sep[0])>1900 and int(sep[1])<12: 
# Y-M-D	
			try: output = '{:.0f} {} {:.0f}'.format(int(sep[0]),months[int(sep[1])-1],int(sep[2]))
			except: pass
		else: 
# D/M/Y		
			try: output = '20{:.0f} {} {:.0f}'.format(int(sep[2]),months[int(sep[0])-1],int(sep[1]))
			except: pass
	if output==ut_date: logger.warning(' nicedate cannot covert UT date {}'.format(ut_date))
	return output

#############################
##### QUALITY ASSURANCE #####
#############################

def makeQApage(
	driver_input,
	log_file:str='',
	image_folder:str=QA_PARAMETERS['IMAGE_FOLDER'],
	spectra_folder:str=QA_PARAMETERS['SPECTRA_FOLDER'],
	log_html_name:str='',
	options:dict={},
#	show_options:bool=False,
	update:bool=True,
	# setup_only:bool=False,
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

	logger.info(' Writing QA page \n--------------------\n')

	# SIMBAD mirror for the page's links: read it now, not at import, so it is
	# the mirror Simbad.find_mirror() picked in query_simbad()
	simbad_url = Simbad.server

# update default parameters with options
	qa_parameters = copy.deepcopy(QA_PARAMETERS)
	qa_parameters.update(options)

# if necessary read in driver
	if isinstance(driver_input,str)==True:
		if os.path.exists(driver_input)==False: raise pySpextoolError('Cannot find driver file {}'.format(driver_input))
		try: driver = batch.readDriver(driver_input)
		except: raise pySpextoolError('Unable to read in driver file {}'.format(driver_input))
	elif isinstance(driver_input,dict)==True:
		driver = copy.deepcopy(driver_input)
	else: raise pySpextoolError('Do not recognize format of driver input {}'.format(driver_input))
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

	outfile = os.path.join(qa_parameters['QA_FOLDER'],qa_parameters['FILENAME'])

	# if os.path.exists(outfile)==True and setup_only==False: 
	# 	f = open(outfile,'r')
	# 	tmp = f.readlines()
	# 	f.close()
	# 	output_text = ''.join(tmp)
	# 	logger.info(' updating existing QA index page at {}'.format(outfile))
	# 	setup_only=False
	# else: setup_only = True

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

#	if setup_only==True:
	logger.info(' Running initial setup of QA page')

# read in templates and split index
	if os.path.exists(qa_parameters['TEMPLATE_FILE'])==False: raise pySpextoolError('Cannot find QA html template file {}'.format(qa_parameters['TEMPLATE_FILE']))
	with open(qa_parameters['TEMPLATE_FILE'],'r') as f: output_text = f.read()
#			output_text,index_bottom = index_txt.split('<!--[SOURCES]-->')

# replace relevant global parameters in top of index
	output_text = output_text.replace('[CSS_FILE]',os.path.basename(qa_parameters['CSS_FILE']))
	output_text = output_text.replace('[WEATHER_HTML]',qa_parameters['MKWC_ARCHIVE_URL'])
	for x in list(driver.keys()):
		output_text = output_text.replace('[{}]'.format(x),str(driver[x]))

# nice data format
	output_text = output_text.replace('[NICE_DATE]',nicedate(str(driver['UT_DATE'])))

# list of modes
	imodes = []
	for x in ['STANDARDS','TARGETS']:
		if x not in list(driver.keys()): raise pySpextoolError(' Cannot find keyword {} in driver file data'.format(x))
		else: 
			if 'MODE' in list(driver[x].keys()): imodes.extend(list(set(list(driver[x]['MODE']))))
			else: raise pySpextoolError(' Cannot find MODE keyword in driver file {} information'.format(x))
	imodes = list(set(imodes))
	imodes.sort()
	imodes = [x+', ' for x in imodes]
	output_text = output_text.replace('[INSTRUMENT_MODES]',(''.join(imodes))[:-2])

# add in CSS file
	if os.path.exists(os.path.join(qa_parameters['QA_FOLDER'],os.path.basename(qa_parameters['CSS_FILE'])))==False:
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
		# try: 
		# 	with open(outfile,'w') as f: f.write(output_text)
		# 	logger.info(' Saved QA page to {}'.format(outfile))
		# except: raise pySpextoolError('Unable to write QA page to {}; check path and permissions'.format(outfile))
#		return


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
		except: raise pySpextoolError('Unable to write QA page to {}; check path and permissions'.format(outfile))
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
# some naming swap outs based on old stuff
	for x in ['TARGET_NAME','TARGET_TYPE']:
		if x in list(obslog.columns): obslog.rename(columns={x:x.split('_')[-1]},inplace=True)
	obslog['NAME'] = [x.replace(' ','_') for x in obslog['NAME']]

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
				logname = str(sci_log['NAME'].iloc[0])
				sci_log = obslog[obslog['NAME']==logname]
			if len(sci_log)>0:
				sci_log.reset_index(inplace=True)
				for x in ['AIRMASS','SLIT','MODE']:
					stxt = stxt.replace('[TARGET_{}]'.format(x),str(sci_log[x].iloc[0]))
				tz = np.nanmean(sci_log['AIRMASS'])
				srccoord = SkyCoord(sci_log['RA'].iloc[0]+' '+sci_log['DEC'].iloc[0], unit=(u.hourangle, u.deg))
				coord = srccoord.to_string('hmsdms',sep=':')
				desig = 'J'+srccoord.to_string('hmsdms',sep='',pad=True).replace('.','').replace(' ','')
				stxt = stxt.replace('[TARGET_DESIGNATION]',desig)
				stxt = stxt.replace('[UT_START]',str(sci_log['UT_TIME'].iloc[0]).split('.')[0])
				stxt = stxt.replace('[UT_END]',str(sci_log['UT_TIME'].iloc[len(sci_log)-1]).split('.')[0])
				stxt = stxt.replace('[TARGET_INTEGRATION]','{:.1f}'.format(np.nansum(sci_log['INTEGRATION'])))
				if 'fixed' in driver['TARGETS']['FIX-MOVE'][fcntr]:
					stxt = stxt.replace('[TARGET_COORDINATE]',coord)
					stxt = stxt.replace('[TARGET_ALADIN_URL]',\
						'[<a href="https://{}/?ra={}&dec={}&fov=0.12&hips=https%3A%2F%2Fskies.esac.esa.int%2F2MASSColor" target="_blank">Aladin</a>]'.format(ALADIN_URL,srccoord.ra.deg,srccoord.dec.deg))
					stxt = stxt.replace('[TARGET_SIMBAD_URL]',\
						'[<a href="https://{}/simbad/sim-coo?Coord={}&CooFrame=FK5&CooEpoch=2000&CooEqui=2000&CooDefinedFrames=none&Radius=2&Radius.unit=arcmin&submit=submit+query&CoordList=" target="_blank">SIMBAD</a>]'.format(simbad_url,desig.replace('+','%2B').replace(' ','++')))
					stxt = stxt.replace('[SBDB]','')
				else:
					stxt = stxt.replace('[TARGET_COORDINATE]','{} at MJD {}'.format(coord,str(sci_log['MJD'].iloc[0])))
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
# bring in standard information from log - match by name
			# indexinfostd = {'nint': setup.state['nint'], 'prefix': driver['TARGETS']['PREFIX'][i],'suffix': '', 'extension': '.fits'}
			# filebase = make_full_path('', extract_filestring(driver['TARGETS']['STD_FILES'][fcntr],'index'), indexinfo=indexinfo,exist=False)[0]
			# sci_log = obslog[obslog['FILEPREFIX']==filebase]
			# print(fcntr,driver['TARGETS']['STD_FILES'][fcntr],filebase,sci_log,obslog[['FILE','FILEPREFIX']])
			# raise
			# if len(sci_log)>0:
			# 	sci_log.reset_index(inplace=True)
			# 	logname = str(sci_log['NAME'].iloc[0])
			sci_log = obslog[obslog['NAME']==str(driver['TARGETS']['STD_NAME'][fcntr])]
			if len(sci_log)>0:
				sci_log.reset_index(inplace=True)
				for x in ['AIRMASS','SLIT','MODE']:
					stxt = stxt.replace('[STANDARD_{}]'.format(x),str(sci_log[x].iloc[0]))
				if tz>0.: stxt = stxt.replace('[DELTA_AIRMASS]','{:.2f}'.format(np.nanmean(sci_log['AIRMASS'])-tz))
				else: stxt = stxt.replace('[DELTA_AIRMASS]','N/A')
				for x in ['SPT','BMAG','VMAG']:
					if 'LIT_{}'.format(x) in list(sci_log.keys()): 
						stxt = stxt.replace('[STANDARD_{}]'.format(x),str(sci_log['LIT_{}'.format(x)].iloc[0]))
				stdcoord = SkyCoord(sci_log['RA'].iloc[0]+' '+sci_log['DEC'].iloc[0], unit=(u.hourangle, u.deg))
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
					title=''
					ptxt=copy.deepcopy(double_text)
# trace or image					
					imfile = glob.glob(file.replace('.fits','*_trace{}'.format(qa_parameters['PLOT_TYPE'])))
					if len(imfile)==0: imfile = glob.glob(file.replace('.fits','*_image{}'.format(qa_parameters['PLOT_TYPE'])))
					if len(imfile)>0: 
						title = os.path.basename(imfile[0].replace(driver['TARGETS']['PREFIX'][fcntr],'').replace('.fits',''))
						ptxt=ptxt.replace('[IMAGE1]',os.path.join(image_folder,os.path.basename(imfile[0])))
						ptxt=ptxt.replace('[IMAGE_NAME1]','image')
						cnt+=0.5
# extracted profiles or profiles					
					imfile = glob.glob(file.replace('.fits','*_extractedprofiles{}'.format(qa_parameters['PLOT_TYPE'])))
					if len(imfile)==0: imfile = glob.glob(file.replace('.fits','*_profiles{}'.format(qa_parameters['PLOT_TYPE'])))
					if len(imfile)>0: 
						ptxt=ptxt.replace('[IMAGE2]',os.path.join(image_folder,os.path.basename(imfile[0])))
						ptxt=ptxt.replace('[IMAGE_NAME2]','profiles')
						cnt+=0.5
# this spacing isn't quite working out
					if int(cnt)>0 and np.mod(int(cnt),qa_parameters['NIMAGES'])==0: 
						ptxt+=' </tr>\n <tr> \n'
						cnt=0
# 					for i,yyy in enumerate(['image','profiles']):
# 						imfile = glob.glob(file.replace('.fits','*_{}{}'.format(yyy,qa_parameters['PLOT_TYPE'])))
# 						if len(imfile)>0: 
# 							ptxt=ptxt.replace('[IMAGE{:.0f}]'.format(i+1),os.path.join(image_folder,os.path.basename(imfile[0])))
# 							ptxt=ptxt.replace('[IMAGE_NAME{:.0f}]'.format(i+1),yyy)
# 							cnt+=0.5
# 						if int(cnt)>0 and np.mod(int(cnt),qa_parameters['NIMAGES'])==0: ptxt+=' </tr>\n <tr> \n'
					if len(ptxt)!=len(double_text):
							ptxt=ptxt.replace('[IMAGE_WIDTH]',str(qa_parameters['IMAGE_WIDTH']))
							ptxt=ptxt.replace('[TITLE]',title)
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

# combined & calibrated files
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


# show best file available
# try in order: named+merged, named, merged, calibrated, combined, single
			tmp = fset.split(',')
			fsetf = tmp[0].split('-')[0]+'-'+tmp[-1].split('-')[-1]
#			print(os.path.join(qa_parameters['QA_FOLDER'],image_folder,'{}-{}_*_{}-{}{}'.format(driver['INSTRUMENT'],driver['TARGETS']['MODE'][fcntr].lower(),fsetf,driver['MERGED-ORDERS_FILE_PREFIX'],qa_parameters['PLOT_TYPE'])))
			imfiles = glob.glob(os.path.join(qa_parameters['QA_FOLDER'],image_folder,'{}-{}_*_{}-{}{}'.format(driver['INSTRUMENT'],driver['TARGETS']['MODE'][fcntr].lower(),fsetf,driver['MERGED-ORDERS_FILE_PREFIX'],qa_parameters['PLOT_TYPE'])))
			label = 'final merged spectrum'
			if len(imfiles)==0:
#				print(os.path.join(qa_parameters['QA_FOLDER'],image_folder,'{}-{}*{}{}'.format(driver['INSTRUMENT'],driver['TARGETS']['MODE'][fcntr].lower(),fsetf,qa_parameters['PLOT_TYPE'])))
				imfiles = glob.glob(os.path.join(qa_parameters['QA_FOLDER'],image_folder,'{}-{}*{}{}'.format(driver['INSTRUMENT'],driver['TARGETS']['MODE'][fcntr].lower(),fsetf,qa_parameters['PLOT_TYPE'])))
				label = 'final spectrum'
			if len(imfiles)==0:
#				print(os.path.join(qa_parameters['QA_FOLDER'],image_folder,'{}{}{}'.format(driver['MERGED-ORDERS_FILE_PREFIX'],fsetf,qa_parameters['PLOT_TYPE'])))
				imfiles = glob.glob(os.path.join(qa_parameters['QA_FOLDER'],image_folder,'{}{}{}'.format(driver['MERGED-ORDERS_FILE_PREFIX'],fsetf,qa_parameters['PLOT_TYPE'])))
				label = 'final merged spectrum'
			if len(imfiles)==0:
#				print(glob.glob(os.path.join(qa_parameters['QA_FOLDER'],image_folder,'{}{}{}'.format(driver['CALIBRATED_FILE_PREFIX'],fsetf,qa_parameters['PLOT_TYPE']))))
				imfiles = glob.glob(os.path.join(qa_parameters['QA_FOLDER'],image_folder,'{}{}{}'.format(driver['CALIBRATED_FILE_PREFIX'],fsetf,qa_parameters['PLOT_TYPE'])))
				label = 'calibrated spectrum'
			if len(imfiles)==0:
#				print(os.path.join(qa_parameters['QA_FOLDER'],image_folder,'{}{}{}'.format(driver['COMBINED_SPECTRA_FILE_PREFIX'],fsetf,qa_parameters['PLOT_TYPE'])))
				imfiles = glob.glob(os.path.join(qa_parameters['QA_FOLDER'],image_folder,'{}{}{}'.format(driver['COMBINED_SPECTRA_FILE_PREFIX'],fsetf,qa_parameters['PLOT_TYPE'])))
				label = 'combined spectrum'
			if len(imfiles)==0:
				indexinfo = {'nint': setup.state['nint'], 'prefix': driver['SPECTRA_FILE_PREFIX'],'suffix': '', 'extension': qa_parameters['PLOT_TYPE']}
				imfiles = make_full_path(os.path.join(qa_parameters['QA_FOLDER'],image_folder),fnum,indexinfo=indexinfo,exist=False)
				imfiles = list(filter(lambda x: os.path.exists(x),imfiles))
				label = 'single spectrum'
#				print(imfiles)
			if len(imfiles)>0:
				ptxt=copy.deepcopy(single_txt)
				ptxt = ptxt.replace('[IMAGE]',os.path.join(image_folder,os.path.basename(imfiles[0])))
				ptxt = ptxt.replace('[IMAGE_WIDTH]',str(qa_parameters['IMAGE_WIDTH']))
				ptxt = ptxt.replace('[IMAGE_NAME]',label)
				fitsfile = os.path.join(qa_parameters['QA_FOLDER'],spectra_folder,os.path.basename(imfiles[0]).replace(qa_parameters['PLOT_TYPE'],'.fits'))
				if os.path.exists(fitsfile)==True:
					ptxt = ptxt.replace('[FITS]','[<a href="{}" download="{}">{}</a>]'.format(os.path.join(spectra_folder,os.path.basename(fitsfile)),os.path.basename(fitsfile),os.path.basename(fitsfile)))
				else: ptxt=ptxt.replace('[FITS]','')
				csvfile = os.path.join(qa_parameters['QA_FOLDER'],spectra_folder,os.path.basename(imfiles[0]).replace(qa_parameters['PLOT_TYPE'],'.csv'))
				if os.path.exists(csvfile)==True:
					ptxt = ptxt.replace('[CSV]','[<a href="{}" download="{}">{}</a>]'.format(os.path.join(spectra_folder,os.path.basename(csvfile)),os.path.basename(csvfile),os.path.basename(csvfile)))
				else: ptxt=ptxt.replace('[CSV]','')
			else: 
				ptxt=''
			stxt = stxt.replace('[BEST_FILE]',ptxt)

			source_insert+=stxt

# nothing to do here!
	else: logger.warning(' No sources listed in driver file - no output')
	output_text=output_text.replace('<!-- [SOURCES] -->',source_insert)


# WRITE OUT HTML FILE
	try: 
		with open(outfile,'w') as f: f.write(output_text)
		logger.info(' Saved QA page to {}'.format(outfile))
	except: raise pySpextoolError('Unable to write QA page to {}; check path and permissions'.format(outfile))


# copy entire tree to a separate output folder if specified
# RIGHT NOW JUST COPIES ENTIRE FOLDER; COULD BE DONE MORE SURGICALLY
	# if qa_parameters['FOLDER']!='' and output_folder!=qa_parameters['QA_FOLDER']:
	# 	if os.path.exists(output_folder)==True: 
	# 		try: shutil.copytree(qa_parameters['QA_FOLDER'],output_folder)
	# 		except: 
	# 			logger.warning(' Could not copy contents of {} into {}; check path or permissions'.format(qa_parameters['QA_FOLDER'],output_folder))
	# 			output_folder = qa_parameters['QA_FOLDER']
	# 	else: output_folder = qa_parameters['QA_FOLDER']

	# if verbose==True: 
	# 	logger.info('Access QA page at {}\n'.format(os.path.join(qa_parameters['QA_FOLDER'],qa_parameters['FILENAME'])))

	return


