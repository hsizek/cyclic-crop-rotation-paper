import re
from utils.config import GetConfig,GetConfigItem
from paperstats.open_data import Yan_Roy_Open

def Mean_CSB_Field_Counts(area=True,exclude_NCLD=True):
    config = GetConfig()
    seq_files = GetConfigItem(config,'data','seq_CSB_files')
    results = []
    for file in seq_files: # type: ignore
        df = Yan_Roy_Open(file,exclude_NCLD)
        if area:
            results.append(sum(df['Shape_Area']))
        else:
            results.append(df.shape[0])
    return sum(results)/len(results)

def Yan_Roy_Field_Counts(exclude_NCLD=False,area=True):
    config = GetConfig()
    file = GetConfigItem(config,'data','seq_YR_files')[0] # type: ignore
    df = Yan_Roy_Open(file,exclude_NCLD)
    if area:
        return sum(df['Shape_Area'])
    else:
        return df.shape[0]

def Mean_CSB_Sequence_Count():
    config = GetConfig()
    seq_files = GetConfigItem(config,'data','seq_CSB_files')
    results = []
    for file in seq_files: # type: ignore
        df = Yan_Roy_Open(file)
        grp = [i for i in df.columns if re.search(r'R\d\d',i)]
        results.append(df[grp].drop_duplicates().shape[0])
    return sum(results)/len(results)

def Yan_Roy_Sequence_Count(exclude_NCLD=False):
    config = GetConfig()
    file = GetConfigItem(config,'data','seq_YR_files')[0] # type: ignore
    df = Yan_Roy_Open(file,exclude_NCLD)
    grp = [i for i in df.columns if re.search(r'R\d\d',i)]
    return df[grp].drop_duplicates().shape[0]