import arcpy
import os
import pandas as pd

from utils.config import GetConfig,GetConfigItem

if '__main__' in __name__:
    cfg = GetConfig('default')
    yr_folder = GetConfigItem(cfg,'data','yr_img_folder')
    cdl_folder = GetConfigItem(cfg,'data','cdl_folder')
    years = list(range(2008,2025))
    csv_out_folder = GetConfigItem(cfg,'data','csv_folder')
    cnty_shp = GetConfigItem(cfg,'data','cnty_file')
    if not os.path.exists(f'{csv_out_folder}/YR/WELD'):
        os.makedirs(f'{csv_out_folder}/YR/WELD')
    gdb = (f'{csv_out_folder}/YR', f"YRPoly")
    # Get all the Y&R files
    yr_features = {}
    for WELD in os.listdir(yr_folder):
        file = f"{yr_folder}/{WELD}/WELD_{WELD}_2010_field_segments"
        if os.path.exists(f'{file}.img'):
            yr_features[WELD] = f'{file}.img'
        elif os.path.exists(file):
            os.rename(file,f'{file}.img')
            yr_features[WELD] = f'{file}.img'

    # Get all of the CDLs
    cdl_files = cdl_files =[f'{cdl_folder}\\{year}_30m_cdls\\{year}_30m_cdls.tif' for year in years]
    # Determine the crop per WELD image. 
    for WELD,file in yr_features.items():  
        if not os.path.exists(f'{csv_out_folder}/YR/WELD/{WELD}.csv'):
            # Generate the CDL raster for the weld. 
            CDL_Rasters = [arcpy.sa.ZonalStatistics(file, "Value", CDL_file,
                                            "MAJORITY", "DATA") for CDL_file in cdl_files]
            # Combine all of the rasters
            raster = arcpy.sa.Combine([file]+CDL_Rasters)
            df = pd.DataFrame(raster.RAT)
            df = df.rename(columns={i:j for i,j in zip(df.columns[4:],[f'R{y-2000:02}' for y in years])})
            df = df.rename(columns={df.columns[3]:'Id'})
            df['WELD']=WELD
            df = df[df[f'Id']!=0]
            df.to_csv(f'{csv_out_folder}/YR/WELD/{WELD}.csv')
    # Make a polygon version to determine which county each field belongs to
    if not os.path.exists(f'{gdb[0]}/{gdb[1]}.gdb'):
        arcpy.CreateFileGDB_management(out_folder_path= gdb[0],
                                    out_name=f"{gdb[1]}.gdb",
                                    out_version="CURRENT")
    aggreate_feature = f'{gdb[0]}/{gdb[1]}.gdb/WELD_ALL'
    agg_cnty_feature = f'{gdb[0]}/{gdb[1]}.gdb/WELD_FIPS'
    if not arcpy.Exists(aggreate_feature):
        out_features = []
        for WELD,file in yr_features.items():
            out_feature = f'{gdb[0]}/{gdb[1]}.gdb/{WELD}'
            out_features.append(out_feature)
            if not arcpy.Exists(out_feature):
                arcpy.conversion.RasterToPolygon(file, out_feature, "NO_SIMPLIFY")
                arcpy.management.AddField(out_feature, "WELD", "TEXT")
                arcpy.management.CalculateField(out_feature, "WELD", f"'{WELD}'")
        arcpy.management.Merge(out_features, aggreate_feature)
        for layer in out_features:
            arcpy.management.Delete(layer)
    if not arcpy.Exists(agg_cnty_feature):
        arcpy.analysis.SpatialJoin(aggreate_feature,cnty_shp, agg_cnty_feature, "JOIN_ONE_TO_ONE", "KEEP_ALL", "", "HAVE_THEIR_CENTER_IN")
    if os.path.exists(f'{csv_out_folder}/YR/CNTY_YR.pickle'):
        df = pd.read_pickle(f'{csv_out_folder}/YR/CNTY_YR.pickle')
    else: 
        arr = arcpy.da.FeatureClassToNumPyArray(agg_cnty_feature,['Id','gridcode','WELD','STATEFP','COUNTYFP'])
        df = pd.DataFrame(arr)
        df.to_pickle(f'{csv_out_folder}/YR/CNTY_YR.pickle')
    results = []
    for WELD,file in yr_features.items():  
        if os.path.exists(f'{csv_out_folder}/YR/WELD/{WELD}.csv'):
            results.append(pd.read_csv(f'{csv_out_folder}/YR/WELD/{WELD}.csv'))
    df_1 = pd.concat(results)
    df_2 = pd.merge(df,df_1,left_on=['gridcode','WELD'],right_on=['Id','WELD'])
    df_3 = df_2[['gridcode','WELD','STATEFP','COUNTYFP','Count']+[f'R{y-2000:02}' for y in years]]
    df_3 =df_3.rename(columns={'gridcode':'Id','Count':'PIXELS','STATEFP':'STATEFIPS','COUNTYFP':'CNTYFIPS'})
    df_3.to_csv(f'{csv_out_folder}/YR/YR_CDL_CNTY.csv')