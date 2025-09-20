import pandas as pd
from scipy.stats import entropy
from matplotlib import pyplot as plt
from cyclic_crop_rotation import normalize2specific
from utils.windows import get_windows, sort_index
from utils.sequences import get_normalize
from utils.helpers import parallel_function

def get_new_calcs(df,df_alg,grp,grp_norm,grp_alg):
    grp_spc = [f'_{i}' for i in range(len(grp))]
    df,grp_norm = get_normalize(df,grp)
    df_a = df_alg[grp_norm+grp_alg].drop_duplicates()
    df_b = pd.merge(df,df_a,on=grp_norm)
    df_c = normalize2specific(df_b,grp,grp_norm,grp_alg)
    # df_c = parallel_function(df_b,normalize2specific,grp_seq=grp,grp_norm=grp_norm,grp_tok=grp_alg)
    # Rotations
    df_b['Set_Rot_idx'] = df_c.apply(lambda x: tuple(sorted(set(x))),axis=1)
    df_b['Set_Rot'] = df_b['Set_Rot_idx'].map(lambda x: tuple(sorted({i[0] for i in x})))
    # Merge back to get the algorithms
    df_d = pd.merge(df_alg,df_b,on=grp_alg)[grp+['algorithm','repeat','max_rot','Set_Rot_idx','Set_Rot']]
    df_e = df_d.pivot(index=grp,columns=['algorithm','max_rot','repeat'],values=['Set_Rot','Set_Rot_idx'])
    df_e.columns = [col[1:]+((True,) if 'idx' in col[0] else (False,)) for col in df_e.columns.values]
    df = pd.merge(df,df_e.reset_index(),on=grp)
    # Windows
    for window in [2,3]:
        df_win = get_windows(df,grp,window=window)
        df[('WI',window,False,True)] = df_win.apply(lambda x: tuple(sorted(set(x))),axis=1)
        df_win_norm = df_win.applymap(sort_index)
        df[('WI',window,False,False)] = df_win_norm.apply(lambda x: tuple(sorted(set(x))),axis=1)
    # Crop
    df[('WI',1,False,False)] = df[grp].apply(lambda x: tuple(sorted(set(x))),axis=1)
    return df

def entropy_cals(df,grp,df_alg,grp_alg,grp_norm,join_ls):
    '''
    Crop centric entropy calculation
    Eliminates crops and calculates the entropy of the sequences when compressed by the given labels
    '''
    df_crop = df.groupby(grp).agg(area=('Shape_Area','sum'),
        count=('Shape_Area','count')
        ).reset_index(
        ).melt(value_vars=grp,id_vars=['area','count']
        ).groupby('value'
        ).agg(area=('area','sum'),count=('count','sum')
        ).reset_index(
        ).sort_values('area')
    # Get rid of the zero crop which is the no data from the cleaning process. 
    df_crop = df_crop[df_crop['value']!=0]
    df_c = df.groupby(grp).agg(area=('Shape_Area','sum'),count=('Shape_Area','count')).reset_index()
    
    df_old = None
    results = []
    results_cnts = []
    results_cnts_ele = []
    replace_ls = []
    for c,crop in enumerate(df_crop['value'].values):
        result ={'pos':df_crop.shape[0]-c,'crop':crop}
        replace_ls.append(crop)
        if c not in [
            *range(0,df_crop.shape[0]-50,10),
            *range(df_crop.shape[0]-50,df_crop.shape[0]-20,5),
            *range(df_crop.shape[0]-20,df_crop.shape[0]-10,2),
            *range(df_crop.shape[0]-10,df_crop.shape[0],1)]:
            continue
        df_c[grp] = df_c[grp].replace(to_replace=replace_ls,value=0)
        replace_ls = []
        df_c = df_c.groupby(grp).agg(area=('area','sum'),count=('count','sum')).reset_index()
        # Now we have the dataframe missing one (more) crop and we can calculate the values
        # Only do the new stuff
        df_new = df_c[grp].copy()
        if df_old is not None:
            df_keep = pd.merge(df_new,df_old,on=grp,how='left',indicator=True)
            df_new_calc = df_keep[df_keep['_merge']=='left_only'][grp]
            df_old_merge = df_keep[df_keep['_merge']=='both'][df_old.columns]
        else:
            df_new_calc=df_new
            df_old_merge=pd.DataFrame()
        if df_new_calc.shape[0]!=0:
            df_a = parallel_function(df_new_calc,get_new_calcs,df_alg=df_alg,grp=grp,grp_norm=grp_norm,grp_alg=grp_alg)
            # df_a = get_new_calcs(df_new_calc,df_alg,grp,grp_norm,grp_alg)
            # Merge back in with previous results
            df_a = pd.concat([df_a,df_old_merge]) 
        else:
            df_a = df_a.drop(columns=['area','count'])
        df_old = df_a.copy()
        # Start calculating areas
        set_cols = list(set(df_a.columns)-set(grp)-set(grp_norm)-{'area','count'})
        df_a = pd.merge(df_c,df_a,on=grp)
        # Change the categories to numeric to eliminate issues
        calc_conversion = []
        for col in df_a.columns:
            if col in set_cols:
                try:
                    df_tempa = pd.Series(pd.factorize(df_a[col])[0],name=col)
                    calc_conversion.append(df_tempa)
                except:
                    calc_conversion.append(df_a[col])    
            else:
                calc_conversion.append(df_a[col])
        df_calc = pd.concat(calc_conversion,axis=1)
        # This is how many groups are formed.
        temp = df_calc[set_cols].max(axis=0)
        temp.loc['pos'] = result['pos']
        results_cnts.append(temp)
        # This is how many unique items there are in the sets
        temp = pd.DataFrame(
            [len({j for i in df_a[col].tolist() for j in i}) for col in set_cols],
            index = set_cols)
        temp.loc['pos'] = result['pos']
        results_cnts_ele.append(temp)
        # Entropies
        result[('Seq','Area')]=entropy(df_calc['area'].values)
        result[('Seq','Count')]=entropy(df_calc['count'].values)
        for col in set_cols:
            df_g = df_calc.groupby(col).agg(area=('area','sum'),count=('count','sum'))
            if type(col)==str:
                col = (col,)
            result[(col,'Area',)]=entropy(df_g['area'].values)
            result[(col,'Count')]=entropy(df_g['count'].values)
        # Joint Entropies
        for col_a,col_b in join_ls:
            df_g = df_calc.groupby([col_a,col_b]).agg(area=('area','sum'),count=('count','sum'))
            result[('Joint',col_a,col_b,'Area')]=entropy(df_g['area'].values)
            result[('Joint',col_a,col_b,'Count')]=entropy(df_g['count'].values)
        results.append(result)
    return pd.DataFrame(results),pd.DataFrame(results_cnts),pd.concat(results_cnts_ele,axis=1).T

def get_diffU(df=None,uncertainty=False,inverse=False):
    '''
    Returns either a list of all of the comparisons to be made or calculates the comparisons.
    If Uncertainty:
        Returns U(X|Y)
    If Uncertainty Inverse:
        Returns U(Y|X)
    If neither:
        Returns U(Y|X)-U(X|Y)
    '''
    if df is None:
        join_ls = []
        for a in ['Area','Count']:
            for idx in [False,True]:
                for x  in [('WI',2,False,idx),('WI',3,False,idx)]:
                    for y in [(alg,3,False,idx) for alg in ['GR','FO','RP']]+[('GR',3,True,idx),('WI',3 if x[1]==2 else 2,False,idx),('WI',1,False,False)]:
                        join_ls.append((x,y))
        return join_ls
    diffU={}
    for a in ['Area','Count']:
        for idx in [False,True]:
            for x  in [('WI',2,False,idx),('WI',3,False,idx)]:
                diffU[(a,idx,x)]=[]
                for y in [(alg,3,False,idx) for alg in ['GR','FO','RP']]+[('GR',3,True,idx),('WI',3 if x[1]==2 else 2,False,idx),('WI','0',False,False)]:
                    try:
                        if uncertainty and inverse:
                            df[('diffU',x,y)]= (df[(y,a)]+df[(x,a)]-df[('Joint',x,y,a)])/df[(y,a)]
                        elif uncertainty:
                            df[('diffU',x,y)]= (df[(x,a)]+df[(y,a)]-df[('Joint',x,y,a)])/df[(x,a)]
                        else:
                            df[('diffU',x,y)]= -(df[(x,a)]-df[('Joint',x,y,a)])/df[(y,a)]+(df[(y,a)]-df[('Joint',x,y,a)])/df[(x,a)]
                        diffU[(a,idx,x)].append(('diffU',x,y))
                    except:
                        pass
    return df,diffU
def diffU_fig(df,diffU_ls,settings,filename):
    fig,ax=plt.subplots()
    ax.set_xscale('log')
    ax.set_xlabel('Number of Crops')
    ax.set_ylabel('Information Index')
    linestyles = ['--',':','-.',(0, (1, 3)),(0, (3, 2, 1, 2, 1, 2))]
    for col in diffU_ls:
        if col[2][0:3] in settings:
            label = settings[col[2][0:3]]['label']
            color = settings[col[2][0:3]]['color']
            linestyle= settings[col[2][0:3]]['linestyle']
        else:
            label = col[2]
            linestyle = linestyles.pop(0)
            linestyles.append(linestyle)
        ax.plot(df['pos'],df[col],label=label,linestyle=linestyle)
        
    ax.legend()
    plt.savefig(filename,dpi=300)
    plt.close()
    return 
def count_fig(df,settings,filename,y_label):
    fig,ax=plt.subplots()
    ax.set_xscale('log')
    ax.set_yscale('log')
    ax.set_xlabel('Number of Crops')
    ax.set_ylabel(y_label)
    linestyles = ['--',':','-.',(0, (1, 3)),(0, (3, 2, 1, 2, 1, 2))]
    for col in df.columns:
        if col=='pos':
            continue       
        if col[0:3] in settings:
            label = settings[col[0:3]]['label']
            color = settings[col[0:3]]['color']
            linestyle= settings[col[0:3]]['linestyle']
            ax.plot(df['pos'],df[col],label=label,linestyle=linestyle,color=color)
        else:
            label = col[0:3]
            linestyle = linestyles.pop(0)
            linestyles.append(linestyle) 
            ax.plot(df['pos'],df[col],label=label,linestyle=linestyle)
    ax.legend()
    plt.savefig(filename,dpi=300)
    plt.close()
    return
def entropy_fig(df,settings,filename,legend=True):
    fig,ax=plt.subplots()
    ax.set_xscale('log')
    ax.set_xlabel('Number of Crops')
    ax.set_ylabel('Entropy (Bits)')
    linestyles = ['--',':','-.',(0, (1, 3)),(0, (3, 2, 1, 2, 1, 2))]
    for col in df.columns:
        if col=='pos':
            continue       
        if col[0][0:3] in settings:
            label = settings[col[0][0:3]]['label']
            color = settings[col[0][0:3]]['color']
            linestyle= settings[col[0][0:3]]['linestyle']
            ax.plot(df['pos'],df[col],label=label,linestyle=linestyle,color=color)
        else:
            label = col[0][0:3]
            linestyle = linestyles.pop(0)
            linestyles.append(linestyle) 
            ax.plot(df['pos'],df[col],label=label,linestyle=linestyle)
    if legend:
        ax.legend()
    plt.savefig(filename,dpi=300)
    plt.close()
    return