import pandas as pd
    
def diff_rotation(seq):
    '''
    Returns a list of if two neighboring rotations are the same (True) or not (False)
    '''
    return [(seq[i-1][0],(seq[i-1][1]+1)%(len(seq[i-1][0])))==seq[i] for i in range(1,len(seq))]

def diff_rotation_specific(seq):
    '''
    If the rotations are different returns the type of transition
    else returns None
    '''
    returns = []
    for a,b in zip(seq[:-1],seq[1:]):
        # Keep the same rotation
        if (a[0],(a[1]+1)%(len(a[0])))==b:
            returns.append(None)
        # Keep the same rotation but shift it
        elif a[0]==b[0]:
            returns.append('Same')
        # If all the same crops are used
        elif set(b[0])<=set(a[0]):
            returns.append('SameCrop')
        # If there is overlap in the crops
        elif set(b[0])&set(a[0]):
            returns.append('SomeCrop')
        # If there are only new crops
        else:
            returns.append('NewCrop')
    return returns

def diff_window(seq):
    '''
    Seq is the window sequences [(0,1),...]
    Returns a list if two neighboring windows are the same, (True) or not (False)
    '''
    win_size = len(seq[0])
    return [seq[i-1]==seq[i][-1:]+seq[i][:-1] for i in range(1,len(seq))]
def diff_window_specific(seq):
    '''
    If the rotations are different returns the type of transition
    else returns None
    '''
    returns = []
    win_size = len(seq[0])
    for a,b in zip(seq[:1],seq[:-1]):
        if a==b[-1:]+b[:-1]:
            returns.append(None)
        elif sorted(a)==sorted(b):
            returns.append('Same')
        elif set(b)<=set(a):
            returns.append('SameCrop')
        elif set(b)&set(a):
            returns.append('SomeCrop')
        else:
            returns.append('NewCrop') 
    return [seq[i-1]==seq[i][-1:]+seq[i][:-1] for i in range(1,len(seq))]
def diff_rotation_df(df,grp,window=False,specific=False):
    '''
    Returns a dataframe of if two neighboring rotations are the same (True) or not (False)
    Note the DF will have one fewer columns than the length of grp_rot.
    If window is true, calculates for windows instead of for rotations
    '''
    results= []
    for i,j in zip(grp[:-1],grp[1:]):
        df_a = df[[i,j]].drop_duplicates()
        if specific and window:
            df_a[f'{i}_{j}'] = df_a.apply(lambda x: diff_window_specific(list(x))[0],axis=1)    
        elif window:
            df_a[f'{i}_{j}'] = df_a.apply(lambda x: diff_window(list(x))[0],axis=1)    
        elif specific:
            df_a[f'{i}_{j}'] = df_a.apply(lambda x: diff_rotation_specific(list(x))[0],axis=1)
        else:
            df_a[f'{i}_{j}'] = df_a.apply(lambda x: diff_rotation(list(x))[0],axis=1)
        results.append(pd.merge(df,df_a,on=[i,j],how='left')[f'{i}_{j}'])
    return pd.concat(results,axis=1)


def sort_index(seq,idx=None):
    '''
    Sorts the given sequence. 
    '''
    if idx is None:
        if len(seq)==1:
            return seq
        return min([tuple(seq[i:]+seq[:i]) for i in range(len(seq))])
    else:
        if len(seq)==1:
            return tuple(seq),idx
        return min([(tuple(seq[i:]+seq[:i]),(len(seq)-c+idx)%len(seq)) for c,i in enumerate(range(len(seq)))], key=lambda x: x[0])

def number_of_tokens(df,grp,index=False,window=0,transient=False):
    '''
    Returns the number of tokens that are in a sequence (grp dictates the sequence)
    Inputs:
        df: dataframe with crop sequences, one in each row
        grp: list of columns which are the order of the crop values/rotation tokens
        window (int): if not zero, will use windows of that size. 
        index (bool): If False, the ordering of the window or the position in the rotation will not be accounted for. 
           For example, (0,1) would be different from (1,0). 
        transient (bool): If True, transient rotation tokens are considered different than monocrop rotations. 
            This has no effect if index is True.
    Returns:
        Dataframe the same number of rows as the input dataframe, with a numberic value of the number of tokens in each row.
    '''
    if window and index:
        # results = [list(zip(*[df[grp[i+w]].values for w in range(window)])) for i in range(0,len(grp)-window+1)]
        # return pd.DataFrame(results).nunique(axis=0)
        return get_windows(df,grp,window).nunique(axis=1)
    elif window:
        # results = [list(zip(*[df[grp[i+w]].values for w in range(window)])) for i in range(0,len(grp)-window+1)]
        # return pd.DataFrame(results).map(sort_index).nunique(axis=0)
        return get_windows(df,grp,window,sorted=True).nunique(axis=1)
    elif index==True:
        return df[grp].nunique(axis=1)
    elif transient==True:
        return df[grp].applymap(lambda x: (x[0],0) if x[1]!=-1 else x).nunique(axis=1)
    else:
        return df[grp].applymap(lambda x: x[0]).nunique(axis=1)
def number_of_transitions(df,grp,window=0):
    '''
    Inputs:
        df: dataframe with crop sequences, one in each row
        grp: list of columns which are the order of the crop values/rotation tokens
        window (int): if not zero, will use windows of that size. 
    Returns: 
        Dataframe the same number of rows as the input dataframe, with a numberic value of the number of transitions between tokens in each row.
    '''
    if window:
        df_g = get_windows(df,grp,window,sorted=False)
        df_h = diff_rotation_df(df_g,df_g.columns,window=True)
    else:
        df_h = diff_rotation_df(df,grp,window=False)
    return df_h.applymap(lambda x: not x).sum(axis=1)

def get_windows(df,grp,window,sorted=False):
    '''
    Generates the windows as rotation tuples, but optimized for dataframes
    These will be of length len(seq)-window+1
    The position value is the last position in the window. This means that transitions will be read forward in time.
    '''
    df_d = df[grp].drop_duplicates()
    grp_win = [f'W{i:02}' for i in range(window-1,len(grp))]
    results = []
    for pos,wpos in zip([grp[i:i+window] for i in range(len(grp)-window+1)],grp_win):
        df_a = df_d[pos].drop_duplicates() 
        if sorted:
            df_a[wpos] = df_a.apply(lambda x: tuple(sort_index(tuple(x[pos]))),axis=1)
        else:
            df_a[wpos] = df_a.apply(lambda x: tuple(x[pos]),axis=1)
        results.append(pd.merge(df_d,df_a,on=pos).set_index(grp)[wpos])
    return pd.merge(df,pd.concat(results,axis=1),left_on=grp,right_index=True)[grp_win]
    
def get_specific_window(win_seq,norm_map):
    dt = norm_map
    return [tuple(norm_map[i] for i in win) for win in win_seq]
def get_specific_windows(df,grp_win=[]):
    return df.apply(lambda x: get_specific_window(x[grp_win],x['norm_map']),axis=1,result_type='expand')
    
