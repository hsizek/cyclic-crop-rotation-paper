import pandas as pd
from cyclic_crop_rotation import specific2normalize

def get_normalize(df,grp):
    '''
    Normalizes a dataframe of sequences, so that the sequence's observed values increment by one. 
    Inputs:
    - df: dataframe of interest
    - grp: list of columns which corespond to the sequence
    Output:
    - df with the same columns as inputed, with the additional normalization columns and a reset index. 
    '''
    grp_norm = [f'N{i:02}' for i in range(len(grp))]
    df_a = specific2normalize(df,grp)
    df_a.index = df.index
    df[grp_norm] = df_a
    return df,grp_norm

def is_ordered_seq(df_norm,grp_norm):
    '''
    Returns a T/F series for if a crop sequence is an ordered sequence
    '''
    results = []
    for i,j in zip(grp_norm[:-1],grp_norm[1:]):
        results.append(df_norm[j]>=df_norm[i])
    return pd.concat(results,axis=1).all(axis=1)
def is_partially_ordered(df,grp,max_rot=0):
    '''
    Determines if sequence is partially ordered given a specific rotation length. 
    For example, if 0,1,1,2,0 and the max rotation is 3 it is partially ordered, if 4 it is not. 
    '''
    # Generate test conditions
    results = []
    for i in range(2,len(grp)):
        pre = grp[i-1]
        dif = grp[max(0,i-max_rot):i-1]
        results.append(
            pd.concat(
                [df[pre]==df[grp[i]],
                    pd.concat([(df[d]!=df[grp[i]]) for d in dif],axis=1).all(axis=1)],
                axis=1
            ).any(axis=1)
        )
    return pd.concat(results,axis=1).all(axis=1)

def seq_mod(row=pd.DataFrame(),grp=[],filler_col='',seq=[],filler=None,insertion=False,substitution=False, deletion=False):
    '''
    Returns df and grp names of sequences with one insertion, substittuion, or deletion from origional sequence. 
    If deletion is True, you must provide a filler value for the sequence. 
    '''
    if seq==[]:
        seq = list(row[grp])
    if filler_col:
        filler = row[filler_col]
    ls= [seq]
    for k in range(max(seq)+2):
        for j in range(len(seq)):
            if insertion:
                ls.append(seq[:j]+[k]+seq[j:-1])
            if substitution and k!=seq[j]:
                ls.append(seq[:j]+[k]+seq[j+1:])
    if deletion and filler!='':
        for j in range(len(seq)):
            ls.append(seq[:j]+seq[j+1:]+[filler])
    df = pd.DataFrame(ls).drop_duplicates()
    df_n,grp_n = get_normalize(df, grp= list(df.columns))
    return df_n[grp_n].drop_duplicates().values.tolist()
