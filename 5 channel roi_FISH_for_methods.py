# TrackMate Core
import fiji.plugin.trackmate.Model as Model
import fiji.plugin.trackmate.Settings as Settings
import fiji.plugin.trackmate.TrackMate as TrackMate
import fiji.plugin.trackmate.features.FeatureFilter as FeatureFilter
import fiji.plugin.trackmate.features.track.TrackDurationAnalyzer as TrackDurationAnalyzer
import fiji.plugin.trackmate.features.track.TrackSpotQualityFeatureAnalyzer as TrackSpotQualityFeatureAnalyzer
import fiji.plugin.trackmate.detection.LogDetectorFactory as LogDetectorFactory
import fiji.plugin.trackmate.tracking.jaqaman.SparseLAPTrackerFactory as SparseLAPTrackerFactory
from fiji.plugin.trackmate import SelectionModel
from fiji.plugin.trackmate.gui.displaysettings import DisplaySettingsIO
from fiji.plugin.trackmate.visualization.hyperstack import HyperStackDisplayer

# ImageJ Tools
from ij import IJ, ImagePlus
from ij.plugin import ChannelSplitter, ImageCalculator
from ij.gui import GenericDialog, WaitForUserDialog
from ij.io import OpenDialog

# Java/Python Utilities
import java.util.ArrayList as ArrayList
import csv
import os
import sys
#----------------------------------------------------------------------------------------

def folder_process():
	od = OpenDialog("Time Laps Images", "")
	
	firstDir = od.getDirectory()
	fileList = os.listdir(firstDir)
	outputDir = firstDir+'image_output/' 
	
	print(firstDir)
	
	WaitForUserDialog("Enter the strain and time in the following format: strain_time_channel_probe").show()
	gd1 = GenericDialog("File Name")
	gd1.addStringField('csv_name:', "")
	gd1.showDialog()
	if gd1.wasCanceled():
   		pass
	else:
		csvName = gd1.getNextString()
	print(csvName)
	
	if "image_output" in fileList:  
	    print(fileList)  
	else:            #make a new folder to save data
		os.mkdir(outputDir)
	
	if "DisplaySettings.json" in fileList:
	    fileList.remove("DisplaySettings.json")
	if ".DS_Store" in fileList:  
	    fileList.remove(".DS_Store") 
	if "image_output" in fileList:  
	    fileList.remove("image_output")  
	
	fileList.sort()
	print(fileList)
	check=0
	Inclusion=1
	for fileName in fileList:
	    currentFile = firstDir + fileName
	    print(currentFile)
	    print(Inclusion)
	    IJ.run("Bio-Formats Importer", "open=[" + currentFile + "] color_mode=Composite view=Hyperstack stack_order=XYCZT")
	    im_process(outputDir, check, csvName, Inclusion)
	    check = check + 1
	    Inclusion = Inclusion + 1
	
#-----------------------------------------------------------------------------------------#
def im_process(saveDir, check, csvName, Inclusion):
	imp = IJ.getImage()
	orgtitle = imp.getTitle()
	dimentions = imp.getDimensions()
	numZ, nChannels, numframes  = dimentions[3], dimentions[2], dimentions[4]
	channels = ChannelSplitter.split(imp)
	imp_DAPI = channels[0]
	imp_GFP = channels[1]
	imp_RFP = channels[2]
	imp_FISH = channels[3]
	imp_all = ImageCalculator.run(imp_GFP, imp_RFP, "Add create 32-bit stack") #adds GFP and RFP
	imp_all.setPosition(1,numZ/2,1) #sets the stack to middle
	IJ.resetMinAndMax(imp_all)
	IJ.run(imp_all, "Enhance Contrast", "saturated=0.35")
	IJ.run(imp_all, "16-bit", "")
	imp_GFP.setTitle('GFP')
	imp_RFP.setTitle('RFP')
	imp_DAPI.setTitle('DAPI')
	imp_FISH.setTitle('FISH')
	imp_all.setTitle('result')
	imp_GFP.show()
	imp_RFP.show()
	imp_DAPI.show()
	imp_FISH.show()
	imp_all.show()
	
	IJ.run("Merge Channels...", "c1=DAPI c2=GFP c3=RFP c4=FISH c5=result create")  #merges all 5 into new imp
	IJ.selectWindow(orgtitle)
	IJ.run('Close')
	IJ.selectWindow('Composite')
	IJ.run("Set Scale...", "distance=0")
	IJ.run("Re-order Hyperstack ...", "channels=[Channels (c)] slices=[Frames (t)] frames=[Slices (z)]")
	
	imp_comp = IJ.getImage()
	dimentions_2 = imp_comp.getDimensions()
	numZ_2, nChannels_2, numframes_2  = dimentions_2[3], dimentions_2[2], dimentions_2[4]
	print(numframes_2)
	IJ.setTool("freehand")
	imp_comp.setPosition(1,1, numframes_2/2)
	WaitForUserDialog("Circle Inclusion, then click OK.").show()
	im_track(saveDir, check, csvName, Inclusion)

#-----------------------------------------------------------------------------------------#

def im_track(saveDir, check, csvName, Inclusion):
	imp_comp = IJ.getImage()
	orgtitle = imp_comp.getTitle()
	dimentions = imp_comp.getDimensions()
	numZ, nChannels, numframes  = dimentions[3], dimentions[2], dimentions[4]
	print(nChannels)
	
	# Setup settings for TrackMate
	settings = Settings(imp_comp)
	
	# Spot analyzer: we want the multi-C intensity analyzer.
	settings.addAllAnalyzers() 
	
	Targ_Channel = 4 #1=DAPI, 2=GFP, 3=RFP, 4=FISH
	Radius = 3.8 #size of cell, RBs are bigger then EBs
	Threshold = 250.5 #empirically determined. 25.5 for both RFP and GFP, FISH = 250	
	
	# Spot detector.
	settings.detectorFactory = LogDetectorFactory()
	settings.detectorSettings = settings.detectorFactory.getDefaultSettings()
	settings.detectorSettings['TARGET_CHANNEL'] = Targ_Channel
	settings.detectorSettings['RADIUS'] = Radius
	settings.detectorSettings['THRESHOLD'] = Threshold 
	
	# Spot tracker.
	# Configure tracker - We don't want to allow merges or splits
	settings.trackerFactory = SparseLAPTrackerFactory()
	settings.trackerSettings = settings.trackerFactory.getDefaultSettings() # almost good enough
	settings.trackerSettings['ALLOW_TRACK_SPLITTING'] = False
	settings.trackerSettings['ALLOW_TRACK_MERGING'] = False
	settings.trackerSettings['LINKING_MAX_DISTANCE'] = 1.5
	settings.trackerSettings['GAP_CLOSING_MAX_DISTANCE'] = 1.5
	settings.trackerSettings['MAX_FRAME_GAP'] = 0
	
	# Configure track filters
	settings.addTrackAnalyzer(TrackDurationAnalyzer())
	settings.addTrackAnalyzer(TrackSpotQualityFeatureAnalyzer()) #dont use but leaving just in case its needed
	
	filter1 = FeatureFilter('TRACK_DURATION', 2, True) #we count a cell if it shows up in at least 2 slices
	settings.addTrackFilter(filter1)
	
	# Run TrackMate and store data into Model.
	model = Model()
	trackmate = TrackMate(model, settings)
	
	ok = trackmate.checkInput()
	if not ok:
	    sys.exit(str(trackmate.getErrorMessage()))
	print('hey')        
	ok = trackmate.process()
	if not ok:
	    sys.exit(str(trackmate.getErrorMessage()))
	
	#----------------
	# Display results
	#----------------
	selectionModel = SelectionModel(model)
	ds = DisplaySettingsIO.readUserDefault()
	displayer =  HyperStackDisplayer(model, selectionModel, imp_comp, ds)
	displayer.render()
	displayer.refresh()
	
	IJ.log('TrackMate completed successfully.')
	IJ.log('Found %d spots in %d tracks.' % (model.getSpots().getNSpots(True) , model.getTrackModel().nTracks(True)))
	
	# Print results in the console.
	headerStr = '%10s %10s %10s %10s %10s %10s' % ('Spot_ID', 'Track_ID', 'Frame', 'X', 'Y', 'Z')
	rowStr = '%10d %10d %10d %10.1f %10.1f %10.1f'
	for i in range(nChannels):
	    headerStr += ('%10s' % ('C' + str(i+1)))
	    rowStr += ('%10.1f')
	    
	if (check==0) :
		WaitForUserDialog("How is it looking? scroll around, then enter 0 to continue or 1 to cancel!").show()
		gd = GenericDialog("0 to continue, 1 to cancel")
		gd.addNumericField("Number:", 0, 0)
		gd.showDialog()
		if gd.wasCanceled():
    		# user clicked cancel
   			pass
		else:
			num = gd.getNextNumber()
		if (num==1):
			sys.exit("Processing cancelled by user")
	#open a file to save results
	myfile = open(saveDir + csvName + '_' + str(Inclusion) + '.csv', 'wb')
	print(myfile)
	wr = csv.writer(myfile, quoting=csv.QUOTE_ALL)
	#writes thd data out row by row
	wr.writerow(['Spot_ID', 'Track_ID', 'Frame', 'X', 'Y', 'Z', 'Channel_1', 'Channel_2', 'Channel_3', 'Channel_4', 'Channel_5', 'Inclusion'])
	
	IJ.log('\n')
	IJ.log(headerStr)
	tm = model.getTrackModel()
	trackIDs = tm.trackIDs(True)
	
	for trackID in trackIDs:
	    spots = tm.trackSpots(trackID)
	    
	    # Let's sort them by frame
	    ls = ArrayList(spots)
	    #ls.sort(Spot.frameComparator)
	    
	    for spot in ls:
	        values = [spot.ID(), trackID, spot.getFeature('FRAME'), \
	            spot.getFeature('POSITION_X'), spot.getFeature('POSITION_Y'), spot.getFeature('POSITION_Z')]
	        
	        for i in range(nChannels):
	            IJ.log(str(i+1))
	            #values.append(spot.getFeature('MEAN_INTENSITY%02d' % (i+1))
	            values.append(spot.getFeature('MEAN_INTENSITY_CH{}'.format(i+1)))
	            
	        IJ.log(str(values))
	        IJ.log(rowStr % tuple(values))
	        l1 = (values[0], values[1], values[2], values[3], values[4], values[5], values[6], values[7], values[8], values[9], values[10], Inclusion)
	        wr.writerow(l1)
	myfile.close()
	IJ.selectWindow(orgtitle)
	IJ.run("Close")

#-----------------------------------------------------------------------------------------#
#-----------------------------------------------------------------------------------------#
folder_process() #use this to start the script in the fiji script window
