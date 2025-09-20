Introduction
------------

This code is what was used to generate the figures for "Estimating transition frequency and duration of cyclic crop rotations through deterministic labeling".

It used the v23 of CSB and the v2025.0.1 of the cyclic-crop-rotation package. 

If you are interested in the data which makes the figures, uncompress the archive. This has the summary data which is primarily used to generate the figures (some additional processing might be done to get some of the averages). The compressed archive does not have the data for the cumulative label and transition frequencies for Yan and Roy because of the size of the dataset (~1GB). This contains more data than what is used in the paper, as the paper only presents one CSB and in some cases only one algorithm. 

Use
-------

To replicate the figures and statistics:
1. Download the repository and configure a python environment to with the required packages:
- cyclic-crop-rotation
- re
- scipy
- statistics
- numpy
- pandas
- geopandas
- matplotlib
- geoplot
2. Unzip FigureCSV.7z, alter the config_default.ini to have the correct locations of folders. You may have to specify another county boundary file and alter the state and county fips columns. 
3. Run ```generate_stats.py``` and ```generate_figures.py```.  

To reproduce the findings:
1. Download CSB, CDL, and Yan and Roy field definitions for 2010 (or other field datasets). 
2. Fill out the config.ini file with the locations and settings. 
3. Run ```data_prep/csb.py``` and ```data_prep/yan_and_roy.py```. This step relies on an ArcGIS license. The enviornment which has arcpy installed on it may not be compatible with the environment used in step 4. 
4. Run ```generate_stats.py``` and ```generate_figures.py```. This will require the same enviornment listed in replicating findings. 