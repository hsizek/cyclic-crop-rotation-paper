import arcpy
import os
import pandas as pd
import re
from utils.config import GetConfig,GetConfigItem

if '__main__' in __name__:
    cfg = GetConfig('default')
    csb_folder = GetConfigItem(cfg,'data','csb_folder')
    csv_out_folder = GetConfigItem(cfg,'data','csv_folder')
    if not os.path.exists(f'{csv_out_folder}/CSB'):
        os.makedirs(f'{csv_out_folder}/CSB')
    for f in os.listdir(csb_folder):
        match = re.match(r'NationalCSB_20(\d{2})\-20(\d{2})_rev23',f)
        if match:
            y1 = match[1]
            y2 = match[2]
            csb_feature = f'{csb_folder}/NationalCSB_20{y1}-20{y2}_rev23/NationalCSB_20{y1}-20{y2}_rev23/CSB{y1}{y2}.gdb/national{y1}{y2}'
            if arcpy.Exists(csb_feature) and not os.path.exists(f'{csv_out_folder}/CSB/CSB{y1}{y2}.csv'):
                fields = [i.name for i in arcpy.ListFields(csb_feature)]
                keep_fields = [i for i in fields if 'CDL' in i]+['STATEFIPS','CNTYFIPS','Shape_Area','CSBID']
                arr = arcpy.da.FeatureClassToNumPyArray(csb_feature,keep_fields)
                df = pd.DataFrame(arr)
                df.to_csv(f'{csv_out_folder}/CSB/CSB{y1}{y2}.csv')
            else:
                print('Can\'t find:')
                print(csb_feature)