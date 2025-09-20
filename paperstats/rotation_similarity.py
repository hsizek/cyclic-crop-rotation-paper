import pandas as pd
import re
from cyclic_crop_rotation import all_seqs
from utils.config import GetConfig,GetConfigItem
from utils.sequences import get_normalize
from utils.rotation import rotation_table
from paperstats.open_data import Yan_Roy_Open


def Algorithm_Labeling_Consistency(df,grp):
    seq_len=len(grp)
    algorithms = ['FO',"GR",'RP']
    rot_range=range(min(2,seq_len//2),(seq_len//2)+1)
    repeats=(True,False)
    rot_tuples = [(a,m,r) for a in algorithms for m in rot_range for r in repeats]
    df_alg,grp_alg = rotation_table(df,grp,rot_tuples=rot_tuples)
    df_c = df_alg[grp+grp_alg+['repeat','max_rot']].drop_duplicates().groupby(['repeat','max_rot']+grp).agg(count=(grp_alg[0],'count')).reset_index()
    df_c['ConsistentRot'] = df_c['count']==1
    return df_c[grp+['repeat','max_rot','ConsistentRot']]

def Consistency_Table(seq_len=8,area=''):
    config = GetConfig()
    seq_files = GetConfigItem(config,'data','seq_CSB_files')
    # Generate crop rotation data
    grp_norm = [f'N{i:02}' for i in range(0,seq_len)]
    df = pd.DataFrame(all_seqs(seq_len),columns=grp_norm)
    t_seq = df.shape[0]
    df_const = Algorithm_Labeling_Consistency(df,grp_norm)
    # Open Real data
    results=[]
    for file in seq_files: # type: ignore
        df = Yan_Roy_Open(file,exclude_NCLD=True)
        t_area = sum(df[area])
        t_count = df.shape[0]
        grp = [i for i in df.columns if re.search(r'R\d\d',i)]
        df_g = df.groupby(grp).agg(
            area=(area,'sum'),
            count=(area,'count')
        ).reset_index()
        # Generate normalized table
        df_g,grp_n = get_normalize(df_g,grp)
        df_g = df_g.groupby(grp_n).agg(
            area = ('area','sum'),
            count=('count','sum')
        ).reset_index()
        df_g = pd.merge(df_g,df_const,left_on=grp_n,right_on=grp_norm)
        df_c = df_g.groupby(['repeat','max_rot','ConsistentRot']).agg(
            area=('area','sum'),
            count=('count','sum'),
            seqCount=('count','count')
        ).reset_index()
        df_c['pArea'] = df_c['area']/t_area
        df_c['pCount'] = df_c['count']/t_count
        results.append(df_c[df_c['ConsistentRot']==True][['repeat','max_rot','ConsistentRot','pArea','pCount','seqCount']])
    df = pd.concat(results).groupby(['repeat','max_rot']).agg(
        area = ('pArea','sum'),
        count=('pCount','sum'),
        seqCount=('seqCount','sum')
    ).reset_index()
    df[['Area','Count','Seq']]=df[['area','count','seqCount']]/len(results)
    df = df.melt(id_vars=['repeat','max_rot'],value_vars=['Area','Count','Seq'],var_name='agg', value_name='value',)
    return df

if '__main__' in __name__:
    Consistency_Table(seq_len=7)