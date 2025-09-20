# This file exists to consistently open data files and pre-process them. 
import pandas as pd
import re
from utils.config import GetConfig,GetConfigItem

def Yan_Roy_Open(file,exclude_NCLD=True):
    config = GetConfig()
    df = pd.read_csv(file)
    renames = {}
    for i in df.columns:
        m = re.match(r'CDL20(\d{2})',i)
        if m: renames[i]=f'R{m[1]}'
    df = df.rename(columns=renames)
    if exclude_NCLD:
        grp = [i for i in df.columns if re.search(r'R\d\d',i)]
        crop_class = GetConfigItem(config,'Parameters','crop_class')
        # Clean out data ncld data
        df[grp] = df[grp].replace(crop_class['ncld_class'],[0 for _ in crop_class['ncld_class']]) # type: ignore
        df = df[(df[grp]==0).all(axis=1)==False]
        # If just 0s and non-crop labels, remove row
        df = df[(df[grp].isin(crop_class['non_crops'])).all(axis=1)==False] # type: ignore
    # Convert measures to hectares
    if 'PIXELS' in df.columns:
        df['Shape_Area']=df['PIXELS']*(30**2)/(100**2)
    elif 'Shape_Area' in df.columns:
        df['Shape_Area']=df['Shape_Area']/(100**2)
    else:
        raise NameError('Unfamilular Shape Area')
    return df

def CDL_colors():
    config = GetConfig()
    return pd.read_csv(GetConfigItem(config,'data','cdl_colors')) # type: ignore
    