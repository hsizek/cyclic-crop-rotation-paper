import re
import os
import pickle
from scipy.stats import zscore
import pandas as pd
import numpy as np
from ast import literal_eval
from matplotlib import colormaps
from matplotlib import pyplot as plt, cm, colors
from scipy.stats import zscore
from cyclic_crop_rotation import all_seqs,normalize2specific,token2standardtoken
from figures.county_map import getconusData
from figures.max_rot import rotation_max_eval_figure, rotation_max_eval
from figures.win_rot_compare import transitions_figure
from utils.config import GetConfig,GetConfigItem
from utils.windows import  diff_rotation_df, get_windows, number_of_tokens, number_of_transitions, sort_index
from utils.sequences import get_normalize, seq_mod
from utils.rotation import next_crop, rotation_table
from figures.word_length import combined_word_figure, transition_fig, transition_prob, word_length
from figures.entropy import count_fig, diffU_fig, entropy_cals, entropy_fig, get_diffU
from paperstats.open_data import CDL_colors, Yan_Roy_Open
try:
    from figures.county_map import countrymap,countrymap_cat
except:
    pass

def get_attributes():
    attributes =  {
        'Seq':{'color':'#999999','linestyle':(0,()),'label':'Sequence'},
        ('GR',3,True):{'color':'#e41a1c','linestyle':(0,()),'label':'Repeat','pos':3},
        ('GR',3,False):{'color':'#377eb8','linestyle':(0,()),'label':'Greedy','pos':0},
        ('FO',3,False):{'color':'#4daf4a','linestyle':(0,()),'label':'1st Obs','pos':1},
        ('RP',3,False):{'color':'#984ea3','linestyle':(0,()),'label':'Long Rep','pos':2},
        ('WI',1,False):{'color':'#999999','linestyle':(0,(1,3)),'label':'Crops','pos':-1},
        ('WI',2,False):{'color':'#a65628','linestyle':(0,(2,1)),'label':'Window 2','pos':4},
        ('WI',3,False):{'color':'#ff7f00','linestyle':(1,(2,1)),'label':'Window 3','pos':-1},
    }
    rot_tuples = [i for i in attributes.keys() if i[0] in ['GR','FO','RP']]
    return attributes,rot_tuples

# Reviewed
def dataSyllableWord(path,rot_tuples,csb_files,csb_names):
    dt= {}
    if os.path.exists(f'{path}/SyllableNorm.csv'):
        for j in csb_names+['Norm','CSBALL']:
            df_w = pd.read_csv(f'{path}/Word{j}.csv') 
            df_s = pd.read_csv(f'{path}/Syllable{j}.csv')
            df_fig = pd.read_csv(f'{path}/Trans{j}.csv') 
            dt[j]= (df_w,df_s,df_fig)
        return dt        
    seq_len=8
    ag_year = 4
    grp_norm = [f'N{i:02}' for i in range(0,seq_len)]
    df = pd.DataFrame(all_seqs(seq_len),columns=grp_norm)
    df_alg,grp_alg = rotation_table(df,grp_norm,rot_tuples=rot_tuples)
    #  Launch into figure making
    ## First just what happens if there is no bias between sequences
    df['Shape_Area']=1
    df_w = word_length(df,df_alg,grp_norm,grp_alg,syllable=False)
    df_s = word_length(df,df_alg,grp_norm,grp_alg,syllable=True)
    df_w_win2 = word_length(df,df_alg,grp_norm,grp_alg,syllable=False,window=2)
    df_w_win2[['algorithm','repeat','max_rot']]=['WI',False,2]
    df_w = pd.concat([df_w,df_w_win2])
    df_fig = transition_prob(df,df_alg,grp_norm,grp_alg)
    dt['Norm'] = (df_w,df_s,df_fig)
    dt_results = {'word':[],'syllable':[],'trans':[]}
    for csb_file, csb_name in zip(csb_files,csb_names):
        df = Yan_Roy_Open(csb_file)
        df['Shape_Area']=df['Shape_Area']/10**6
        # Combined word figure
        df_w = word_length(df,df_alg,grp_norm,grp_alg,syllable=False)
        df_s = word_length(df,df_alg,grp_norm,grp_alg,syllable=True) 
        df_w_win2 = word_length(df,df_alg,grp_norm,grp_alg,syllable=False,window=2)
        df_w_win2[['algorithm','repeat','max_rot']]=['WI',False,2]
        df_w = pd.concat([df_w,df_w_win2])
        y = df_w['variable'].drop_duplicates().values[ag_year]
        dt_results['word'].append(df_w[df_w['variable']==y])
        y = df_s['variable'].drop_duplicates().values[ag_year]
        dt_results['syllable'].append(df_s[df_s['variable']==y])
        df_fig = transition_prob(df,df_alg,grp_norm,grp_alg)
        dt_results['trans'].append(df_fig[df_fig['variable']==y])
        dt[csb_name] = (df_w,df_s,df_fig)
    dt['CSBALL'] = (pd.concat(dt_results['word']),pd.concat(dt_results['syllable']),pd.concat(dt_results['trans']))
    for j in dt.keys():
        df_w,df_s,df_fig = dt[j]
        df_w.to_csv(f'{path}/Word{j}.csv') 
        df_s.to_csv(f'{path}/Syllable{j}.csv')
        df_fig.to_csv(f'{path}/Trans{j}.csv') 
    return dt
def figureSyllableWord():
    '''
    Syllable word figure
    '''
    # Colors and stuff
    attributes,rot_tuples = get_attributes()
    # Get configuration
    config = GetConfig()
    csb_files = GetConfigItem(config,'data','seq_CSB_files')
    csb_names = GetConfigItem(config,'data','seq_CSB_names')
    figure_folder = GetConfigItem(config,'data','figure_folder')
    data_folder = GetConfigItem(config,'data','data_folder')

    # Get crop rotations
    dt = dataSyllableWord(data_folder,rot_tuples,csb_files,csb_names)
    filepath=f'{figure_folder}/norm_word_length.png'
    df_w,df_s,df_fig = dt['Norm']
    combined_word_figure(
            df_w,
            df_s,
            columns=['algorithm','max_rot','repeat'],settings=attributes,filepath=filepath,
            y_axis_label='Count of Normalized Sequences'
        )
    filepath=f'{figure_folder}/norm_transition_area.png'
    transition_fig(df_fig,columns=['algorithm','max_rot','repeat'],settings=attributes,filepath=filepath,y_axis_labels=('Count of Normalized Sequences','Percent of Normalized Sequences'))
    ##
    #
    for csb_file, csb_name in zip(csb_files,csb_names):
        df_w,df_s,df_fig = dt[csb_name]
        # Combined word figure
        filepath= f'{figure_folder}/{csb_name}_word_syllable.png'
        combined_word_figure(
            df_w,
            df_s,
            columns=['algorithm','max_rot','repeat'],settings=attributes,filepath=filepath,
            vert_line=4,
        )
        filepath=f'{figure_folder}/{csb_name}_transition_area.png'
        transition_fig(df_fig,columns=['algorithm','max_rot','repeat'],settings=attributes,filepath=filepath,vert_line=3)
    # 2abc
    df_w,df_s,df_fig = dt['CSBALL']
    filepath = f'{figure_folder}/CSB_All_word_syllable.png'
    combined_word_figure(df_w,df_s,columns=['algorithm','max_rot','repeat'],settings=attributes,filepath=filepath)
    filepath = f'{figure_folder}/CSB_All_transition_area.png'
    transition_fig(df_fig,columns=['algorithm','max_rot','repeat'],settings=attributes,filepath=filepath)
    return 
# Reviewed    
def figureSyllableWordYR():
    # Colors and stuff
    attributes,rot_tuples = get_attributes()
    # Get configuration
    config = GetConfig()
    figure_folder = GetConfigItem(config,'data','figure_folder')
    figure_folder = f'{figure_folder}'
    # Generate the figures with YR data
    yr_file = GetConfigItem(config,'data','seq_YR_files')[0]
    yr_name = GetConfigItem(config,'data','seq_YR_names')[0]
    data_file = GetConfigItem(config,'data','data_folder')
    if os.path.exists(f'{data_file}/SyllableYR.csv'):
        df_w = pd.read_csv(f'{data_file}/WordYR.csv')
        df_s = pd.read_csv(f'{data_file}/SyllableYR.csv')
        df_fig = pd.read_csv(f'{data_file}/TransYR.csv')
    else:
        # Open YR file
        df = Yan_Roy_Open(yr_file,exclude_NCLD=True)
        df['Shape_Area']=df['Shape_Area']/10**6 # millions of hectares
        # Get normalized YR
        grp = [i for i in df.columns if re.search(r'R\d\d',i)]
        # # For doing smaller runs
        df_a = df.groupby(grp).agg(Shape_Area=('Shape_Area','sum')).reset_index()
        df_norm,grp_norm = get_normalize(df_a,grp)
        df_norm = df_norm.groupby(grp_norm).agg(Shape_Area=('Shape_Area','sum')).reset_index()
        df_norm = df_norm.sort_values('Shape_Area',ascending=False)[grp_norm]
        # get rotations of normalized
        df_alg,grp_alg = rotation_table(df_norm,grp_norm,rot_tuples=rot_tuples)
        df_w = word_length(df,df_alg,grp_norm,grp_alg,syllable=False)
        df_s = word_length(df,df_alg,grp_norm,grp_alg,syllable=True)
        df_w_win2 = word_length(df,df_alg,grp_norm,grp_alg,syllable=False,window=2)
        df_w_win2[['algorithm','repeat','max_rot']]=['WI',False,2]
        df_w = pd.concat([df_w,df_w_win2]) 
        df_fig = transition_prob(df,df_alg,grp_norm,grp_alg)
        df_w.to_csv(f'{data_file}/WordYR.csv')
        df_s.to_csv(f'{data_file}/SyllableYR.csv')
        df_fig.to_csv(f'{data_file}/TransYR.csv')
    filepath=f'{figure_folder}/{yr_name}_word_syllable.png'
    combined_word_figure(
        df_w,
        df_s,
        columns=['algorithm','max_rot','repeat'],settings=attributes,filepath=filepath
    )
    filepath=f'{figure_folder}/{yr_name}_transition_area.png'
    transition_fig(df_fig,columns=['algorithm','max_rot','repeat'],settings=attributes,filepath=filepath)
    return

# Reviewed
def dataTransitionCum(path,rot_tuples,csb_files,csb_names):
    seq_len=8
    grp_norm = [f'N{i:02}' for i in range(0,seq_len)]
    df = pd.DataFrame(all_seqs(seq_len),columns=grp_norm)
    df_alg,grp_alg = rotation_table(df,grp_norm,rot_tuples=rot_tuples)
    # Calculate the transitions for each different set
    # For windows
    win_results= {('WI',2,False): [df[grp_norm],
                  number_of_tokens(df,grp_norm,window=2,index=False),
                  number_of_tokens(df,grp_norm,window=2,index=True),
                  number_of_transitions(df,grp_norm,window=2),
                ],
                ('WI',3,False):[df[grp_norm],
                  number_of_tokens(df,grp_norm,window=3,index=False),
                  number_of_tokens(df,grp_norm,window=3,index=True),
                  number_of_transitions(df,grp_norm,window=3),
                ]
            }
    columns = grp_norm+['NTok','NTokIdx','NTrans']
    win_results ={g: pd.concat(v,axis=1) for g,v in win_results.items()}
    for v in win_results.values():
        v.columns = columns
    # For Algorithms
    alg_results = {g:[df_g[grp_norm],
                    df_g[grp_alg],
                  number_of_tokens(df_g,grp_alg,index=False,transient=False),
                  number_of_tokens(df_g,grp_alg,index=False,transient=True),
                  number_of_tokens(df_g,grp_alg,index=True,transient=False),
                  number_of_transitions(df_g,grp_alg)
                  ]
                  for g,df_g in df_alg.groupby(['algorithm','max_rot','repeat'])} 
    columns = grp_norm+grp_alg+['NTok','NTokTrans','NTokIdx','NTrans']
    # For some reason ignore_index did not work... :(
    alg_results = {g: pd.concat([i.reset_index(drop=True) for i in v],axis=1) for g,v in alg_results.items()}
    for v in alg_results.values():
        v.columns = columns
    results = {**win_results,**alg_results}
    
    dt = {}
    for csb_file, csb_name in zip(csb_files,csb_names):
        if os.path.exists(f'{path}/TransCum{csb_name}.csv'):
            dt[csb_name] = pd.read_csv(f'{path}/TransCum{csb_name}.csv')
        else:
            df = Yan_Roy_Open(csb_file)
            df['Shape_Area'] = df['Shape_Area']/10**6
            grp = [i for i in df.columns if re.search(r'R\d\d',i)]
            # Aggrigate Data
            df_norm,grp_n = get_normalize(
                df.groupby(grp).agg(
                    area=('Shape_Area','sum'),
                    count=('Shape_Area','count')).reset_index(),
                grp)
            df_norm = df_norm.groupby(grp_n).agg(
                    area=('area','sum'),
                    count=('count','sum')).reset_index()
            dt[csb_name] = df_norm
            df_norm.to_csv(f'{path}/TransCum{csb_name}.csv')
    return results,alg_results,dt
def figureTransitionCum():
    '''
    Line figure, The number of transitions and tokens in each sequences ordered by area. 
    '''
    # Colors and stuff
    attributes,rot_tuples = get_attributes()
    # Get configuration
    config = GetConfig()
    csb_files = GetConfigItem(config,'data','seq_CSB_files')
    csb_names = GetConfigItem(config,'data','seq_CSB_names')
    figure_folder = GetConfigItem(config,'data','figure_folder')
    data_folder = GetConfigItem(config,'data','data_folder')
    results,alg_results,dt = dataTransitionCum(data_folder,rot_tuples,csb_files,csb_names)
    seq_len = 8
    grp_norm = [f'N{i:02}' for i in range(0,seq_len)]
    for csb_name in csb_names:
        # 3a
        df_norm = dt[csb_name]
        grp_n = grp_norm
        y_axes = ['Number of Labels', 'Number of Labels, Including Index', 'Number of Transtions']
        for column,y_axis in zip(['NTok','NTokIdx','NTrans'],y_axes):
            filename=f'{figure_folder}/{csb_name}_{column}.png'
            transitions_figure(df_norm,grp_n,results,grp_norm,column=column,area='area',settings=attributes,filename=filename,y_axis=y_axis)
            filename=f'{figure_folder}/{csb_name}_{column}Cum.png'
            transitions_figure(df_norm,grp_n,results,grp_norm,column=column,area='area',settings=attributes,cumulative=True,filename=filename,y_axis=y_axis)
        for column,y_axis in zip(['NTokTrans'],['Number of Labels, Distinguishing Transient']):
            filename=f'{figure_folder}/{csb_name}_{column}.png'
            transitions_figure(df_norm,grp_n,alg_results,grp_norm,column=column,area='area',settings=attributes,filename=filename,y_axis=y_axis)
            filename=f'{figure_folder}/{csb_name}_{column}Cum.png'
            transitions_figure(df_norm,grp_n,alg_results,grp_norm,column=column,area='area',settings=attributes,cumulative=True,filename=filename,y_axis=y_axis)
    return

# Reviewed    
def figureTransitionCumYR():
    # Colors and stuff
    attributes,rot_tuples = get_attributes()
    # Get configuration
    config = GetConfig()
    yr_file = GetConfigItem(config,'data','seq_YR_files')[0]
    yr_name = GetConfigItem(config,'data','seq_YR_names')[0]
    figure_folder = GetConfigItem(config,'data','figure_folder')
    data_folder = GetConfigItem(config,'data','data_folder')
    if os.path.exists(f'{data_folder}/TransCumYR.csv'):
        df_norm = pd.read_csv(f'{data_folder}/TransCumYR.csv')
        grp_norm = [i for i in df_norm.columns if re.search(r'N\d\d',i)]
        with open(f'{data_folder}/TransCumYRresults.pickle','rb') as file:
            results = pickle.load(file) 
        with open(f'{data_folder}/TransCumYRalgresults.pickle','rb') as file:
            alg_results = pickle.load(file)
        print("HERE")
    else:
        # Expensive step: Get Crop rotations for CSB
        df = Yan_Roy_Open(yr_file)
        df['Shape_Area']= df['Shape_Area']/10**6
        grp = [i for i in df.columns if re.search(r'R\d\d',i)]
        df = df.groupby(grp).agg(area=('Shape_Area','sum'),count=('Shape_Area','count')).reset_index()
        df_a,grp_norm = get_normalize(df,grp)
        df = df_a.groupby(grp_norm).agg(area=('area','sum'),count=('count','sum')).reset_index()
        
        df_alg,grp_alg = rotation_table(df,grp_norm,rot_tuples=rot_tuples)
        # Calculate the transitions for each different set
        # For windows
        win_results= {('WI',2,False): [df[grp_norm],
                    number_of_tokens(df,grp_norm,window=2,index=False),
                    number_of_tokens(df,grp_norm,window=2,index=True),
                    number_of_transitions(df,grp_norm,window=2),
                    ],
                    ('WI',3,False):[df[grp_norm],
                    number_of_tokens(df,grp_norm,window=3,index=False),
                    number_of_tokens(df,grp_norm,window=3,index=True),
                    number_of_transitions(df,grp_norm,window=3),
                    ]
                }
        columns = grp_norm+['NTok','NTokIdx','NTrans']
        win_results ={g: pd.concat(v,axis=1) for g,v in win_results.items()}
        for v in win_results.values():
            v.columns = columns
        # For Algorithms
        alg_results = {g:[df_g[grp_norm],
                        df_g[grp_alg],
                    number_of_tokens(df_g,grp_alg,index=False,transient=False),
                    number_of_tokens(df_g,grp_alg,index=False,transient=True),
                    number_of_tokens(df_g,grp_alg,index=True,transient=False),
                    number_of_transitions(df_g,grp_alg)
                    ]
                    for g,df_g in df_alg.groupby(['algorithm','max_rot','repeat'])} 
        columns = grp_norm+grp_alg+['NTok','NTokTrans','NTokIdx','NTrans']
        alg_results = {g: pd.concat([i.reset_index(drop=True) for i in v],axis=1) for g,v in alg_results.items()}
        for v in alg_results.values():
            v.columns = columns
        results = {**win_results,**alg_results}   
        y_axes = ['Number of Labels', 'Number of Labels, Including Index', 'Number of Transtions']
        df_norm = df
        df_norm.to_csv(f'{data_folder}/TransCumYR.csv')
        results = {k:df_t.set_index(grp_norm).astype('category') for k,df_t in results.items()}
        with open(f'{data_folder}/TransCumYRresults.pickle','wb') as file:
            pickle.dump(results,file) 
        alg_results = {k:df_t.set_index(grp_norm).astype('category') for k,df_t in alg_results.items()}
        with open(f'{data_folder}/TransCumYRalgresults.pickle','wb') as file:
            pickle.dump(alg_results,file)
    grp_n = grp_norm
    for column,y_axis in zip(['NTok','NTokIdx','NTrans'],y_axes):
        filename=f'{figure_folder}/{yr_name}_{column}.png'
        transitions_figure(df_norm,grp_n,results,grp_norm,column=column,area='area',settings=attributes,filename=filename,y_axis=y_axis)
        # if 'NTrans'==column:
        filename=f'{figure_folder}/{yr_name}_{column}Cum.png'
        transitions_figure(df_norm,grp_n,results,grp_norm,column=column,area='area',settings=attributes,cumulative=True,filename=filename,y_axis=y_axis)
    for column,y_axis in zip(['NTokTrans'],['Number of Labels, Distinguishing Transient']):
        filename=f'{figure_folder}/{yr_name}_{column}.png'
        transitions_figure(df_norm,grp_n,alg_results,grp_norm,column=column,area='area',settings=attributes,filename=filename,y_axis=y_axis)
        filename=f'{figure_folder}/{yr_name}_{column}Cum.png'
        transitions_figure(df_norm,grp_n,alg_results,grp_norm,column=column,area='area',settings=attributes,cumulative=True,filename=filename,y_axis=y_axis)
    return

# Entropy Figure
def figureEntropy():
    config = GetConfig()
    csb_files = GetConfigItem(config,'data','seq_CSB_files')
    csb_names = GetConfigItem(config,'data','seq_CSB_names')
    figure_folder = GetConfigItem(config,'data','figure_folder')
    data_folder = GetConfigItem(config,'data','data_folder')
    #
    seq_len=8
    attributes,rot_tuples = get_attributes()
    grp_norm = [f'N{i:02}' for i in range(0,seq_len)]
    df = pd.DataFrame(all_seqs(seq_len),columns=grp_norm)
    df_alg,grp_alg = rotation_table(df,grp_norm,rot_tuples=rot_tuples)
    # 
    for csb_file, csb_name in zip(csb_files,csb_names):
        join_ls = get_diffU(df=None)
        filename=f'{data_folder}/Entropy{csb_name}.csv'
        if os.path.exists(filename):
            results = pd.read_csv(filename)
            results.columns = list(results.columns[:3]) + [literal_eval(i) for i in results.columns[3:]]
            df_cnts = pd.read_csv(f'{data_folder}/EntropyCNTS{csb_name}.csv')
            df_cnts.columns = [df_cnts.columns[0]]+[literal_eval(i) for i in df_cnts.columns[1:-1]]+[df_cnts.columns[-1]]
            df_cnts_ele = pd.read_csv(f'{data_folder}/EntropyCNTSele{csb_name}.csv')
            df_cnts_ele.columns = [df_cnts_ele.columns[0]]+[literal_eval(i) for i in df_cnts_ele.columns[1:-1]]+[df_cnts_ele.columns[-1]]
        else:
            df =Yan_Roy_Open(csb_file)
            grp = [i for i in df.columns if re.search(r'R\d\d',i)]
            df = df.groupby(grp).agg(Shape_Area=('Shape_Area','sum')).reset_index()
            df = df.sort_values('Shape_Area',ascending=False)
            results,df_cnts,df_cnts_ele = entropy_cals(df,grp,df_alg,grp_alg,grp_norm,join_ls)
            results.to_csv(filename)
            df_cnts.to_csv(f'{data_folder}/EntropyCNTS{csb_name}.csv')
            df_cnts_ele.to_csv(f'{data_folder}/EntropyCNTSele{csb_name}.csv')
        for a in ['Area','Count']:
            for idx in [True,False]:
                ls = ['pos',('Seq',a),(('WI',1,False,False),a),(('GR',3,True,idx),a)
                    ]+[(('WI',w,False,idx),a) for w in [2,3]
                    ]+[((w,3,False,idx),a) for w in ['GR','FO','RP']]
                filename=f'{figure_folder}/All_entropy_{csb_name}_{"Idx" if idx else "NIdx"}_{a}.png'
                entropy_fig(results[ls],attributes,filename)
                ls = ['pos',('WI',1,False,False),('GR',3,True,idx)
                    ]+[('WI',w,False,idx) for w in [2,3]
                    ]+[(w,3,False,idx) for w in ['GR','FO','RP']]
                filename=f'{figure_folder}/All_ent_count_{csb_name}_{"Idx" if idx else "NIdx"}.png'
                count_fig(df_cnts[ls],attributes,filename,'Number of Sets')
                filename=f'{figure_folder}/All_ent_count_items_{csb_name}_{"Idx" if idx else "NIdx"}.png'
                count_fig(df_cnts_ele[ls],attributes,filename,'Number of Labels')
        df_diffU,diffs = get_diffU(results,uncertainty=True,inverse=True)
        for key,diffU_ls in diffs.items():
            a,idx,x = key
            filename=f'{figure_folder}/diffU_Uncertianty_inverse_{csb_name}_{"Idx" if idx else "NIdx"}_{a}_{x[0]}{x[1]}.png'
            diffU_fig(df_diffU,diffU_ls,attributes,filename)
        df_diffU,diffs = get_diffU(results,uncertainty=True,inverse=False)
        for key,diffU_ls in diffs.items():
            a,idx,x = key
            filename=f'{figure_folder}/diffU_Uncertianty_{csb_name}_{"Idx" if idx else "NIdx"}_{a}_{x[0]}{x[1]}.png'
            diffU_fig(df_diffU,diffU_ls,attributes,filename)
    return

# Reviewed
def figureConstRotMap():
    '''
    What proportion of the data is just consistent rotations of some sort/of specific type
    By county, Map
    '''
    config = GetConfig()
    csb_files = GetConfigItem(config,'data','seq_CSB_files')
    csb_names = GetConfigItem(config,'data','seq_CSB_names')
    figure_folder = GetConfigItem(config,'data','figure_folder')
    data_folder = GetConfigItem(config,'data','data_folder')
    agg_cols = ['STATEFIPS','CNTYFIPS']
    n = 8
    # Gets all of the sequences which have a repeating pattern # this bit of code might be useful for another analysis
    rots = {}
    for i in range(1,n//2+1):
        seqs = {tuple(j) for j in all_seqs(i)}
        remove = {tuple(k)*(i//j) for j in range(1,i) if i%j == 0 for k in all_seqs(j)}
        rots[i] = [list(j) for j in seqs-remove]
    # Gets all of the sequences which have a insertion deletion or substitution of a single member.
    seq_dt_mod = {}
    for ins in [False]:
        for dels in [False]:
            for subs in [True,False]:
                ls_seqs_all = []
                for k in rots.keys():
                    seqs = [(r*(n//len(r)+1))[0:n] for r in rots[k]] 
                    fillers = [r[(n+1)%k] for r in rots[k]]
                    seqs_mod = [i for seq,filler in zip(seqs,fillers) for i in seq_mod(seq=seq,filler=filler,insertion=ins,substitution=subs,deletion=dels) ]
                    ls_seqs_all = ls_seqs_all+seqs_mod
                    seq_dt_mod[(k,ins,dels,subs)] = seqs_mod
                seq_dt_mod[('All',ins,dels,subs)] = ls_seqs_all 
    for csb_file, csb_name in zip(csb_files,csb_names):
        for rot,seqs in seq_dt_mod.items():
            str_rot = f'{rot[0]}_{"Ins_" if rot[1] else ""}{"Del_" if rot[2] else ""}{"Subs_" if rot[3] else ""}'
            if os.path.exists(f'{data_folder}/Map_Const_Rot_{str_rot}{csb_name}.csv'):
                df_b = pd.read_csv(f'{data_folder}/Map_Const_Rot_{str_rot}{csb_name}.csv')
                filepath = f'{figure_folder}/Map_Const_Rot_{str_rot}{csb_name}.png'
                countrymap(df_b,value='Agg_p',county='CNTYFIPS',state='STATEFIPS',vmin=0,vmax=1,filepath=filepath,color_label='Proportion of Field Area',cmap='Blues')
            else:
                df =Yan_Roy_Open(csb_file)
                grp = [i for i in df.columns if re.search(r'R\d\d',i)]
                df['Shape_Area']=df['Shape_Area']/10**6
                df = df.groupby(grp+agg_cols).agg(area=('Shape_Area','sum'),count=('Shape_Area','count')).reset_index()        
                df_n,grp_n = get_normalize(df,grp)
                df_a = df_n.groupby(grp_n+agg_cols).agg(area=('area','sum'),count=('count','sum')).reset_index()
                df_a['Agg_Area'] = df_a.groupby(agg_cols)['area'].transform(sum)
                for rot,seqs in seq_dt_mod.items():
                    df_s = pd.DataFrame(seqs,columns=grp_n).drop_duplicates()
                    df_b = pd.merge(df_a,df_s,on=grp_n)
                    df_b['Agg_Area_lim'] = df_b.groupby(agg_cols)['area'].transform(sum)
                    df_b['Agg_p']= df_b['Agg_Area_lim']/df_b['Agg_Area']
                    df_b = df_b[agg_cols+['Agg_p']].drop_duplicates()
                    df_b = pd.merge(df_a[agg_cols].drop_duplicates(),df_b,on=agg_cols,how='left').fillna(0)
                    str_rot = f'{rot[0]}_{"Ins_" if rot[1] else ""}{"Del_" if rot[2] else ""}{"Subs_" if rot[3] else ""}'
                    df_b.to_csv(f'{data_folder}/Map_Const_Rot_{str_rot}{csb_name}.csv')
                    filepath = f'{figure_folder}/Map_Const_Rot_{str_rot}{csb_name}.png'
                    countrymap(df_b,value='Agg_p',county='CNTYFIPS',state='STATEFIPS',vmin=0,vmax=1,filepath=filepath,color_label='Proportion of Field Area',cmap='Blues')
    return

def figureAgAreaMap():         
    '''
    Area of Ag by area of county
    '''
    sqmile_2_sqHectare = 258.9988
    geoData=getconusData()
    agg_cols = ['STATEFIPS','CNTYFIPS']
    config = GetConfig()
    csb_files = GetConfigItem(config,'data','seq_CSB_files')
    csb_names = GetConfigItem(config,'data','seq_CSB_names')
    figure_folder = GetConfigItem(config,'data','figure_folder')
    data_folder = GetConfigItem(config,'data','data_folder')
    for csb_file, csb_name in zip(csb_files,csb_names):
        if os.path.exists(f'{data_folder}/AgArea{csb_name}.csv'):
            df_a = pd.read_csv(f'{data_folder}/AgArea{csb_name}.csv')
        else:
            df =Yan_Roy_Open(csb_file)
            df['Shape_Area']=df['Shape_Area']/sqmile_2_sqHectare
            df_a = df.groupby(agg_cols)['Shape_Area'].sum().reset_index()
            df_a =pd.merge(df_a,geoData,left_on=agg_cols,right_on=['STATE','COUNTY'])
            df_a['pArea'] = df_a['Shape_Area']/df_a['CENSUSAREA']
            df_a = df_a[agg_cols+['pArea']]
            df_a.to_csv(f'{data_folder}/AgArea{csb_name}.csv')
        filepath = f'{figure_folder}/Map_Crop_Area_{csb_name}.png'
        countrymap(df_a[agg_cols+['pArea']],value='pArea',county='CNTYFIPS',state='STATEFIPS',filepath=filepath,color_label='Proportion of County Area in Cropland',cmap='Blues')
    return

def figureMaxRotation():
    '''
    Max Rotation figure
    The proportion of crop area on y, the length of crop sequence on x.
    The stack is the length of crop rotation. 
    '''
    config = GetConfig()
    csb_files = GetConfigItem(config,'data','seq_CSB_files')
    csb_names = GetConfigItem(config,'data','seq_CSB_names')
    figure_folder = GetConfigItem(config,'data','figure_folder')
    data_folder = GetConfigItem(config,'data','data_folder')
    # #
    for csb_file, csb_name in zip(csb_files,csb_names):
        if os.path.exists(f'{data_folder}/MaxRotationSubsFalse{csb_name}.csv'):
            sub_results = [pd.read_csv(f'{data_folder}/MaxRotationSubsFalse{csb_name}.csv'),pd.read_csv(f'{data_folder}/MaxRotationSubsTrue{csb_name}.csv')]
        else:
            df =Yan_Roy_Open(csb_file)
            grp = [i for i in df.columns if re.search(r'R\d\d',i)]
            df = df.groupby(grp).agg(area=('Shape_Area','sum'),count=('Shape_Area','count')).reset_index()
            df_n,grp_n = get_normalize(df,grp)
            df_n = df_n.groupby(grp_n).agg(area=('area','sum'),count=('count','sum')).reset_index()
            sub_results = []
            for subs in [False,True]:
                results =[]
                for pos in range(1,len(grp_n)+1):
                    df_t = pd.concat([df_n,rotation_max_eval(df_n,grp_n[:pos],substitution=subs).rename('rot_size')],axis=1)
                    df_s = df_t.groupby('rot_size').agg(area=('area','sum'),count=('count','sum')).reset_index()
                    df_s['pos'] = pos
                    results.append(df_s)
                sub_results.append(pd.concat(results))
            for i,tf in zip(sub_results,['False','True']):
                i.to_csv(f'{data_folder}/MaxRotationSubs{tf}{csb_name}.csv')
        filename = f'{figure_folder}/rotation_max_eval_subs_{csb_name}.png'
        rotation_max_eval_figure(sub_results,['No Substitution', 'Single Substitution'],filepath=filename)
    # Repeat for YR    
    yr_file = GetConfigItem(config,'data','seq_YR_files')[0]
    yr_name = GetConfigItem(config,'data','seq_YR_names')[0]    
    if os.path.exists(f'{data_folder}/MaxRotationSubs{tf}YR.csv'):
        sub_results = sub_results = [pd.read_csv(f'{data_folder}/MaxRotationSubsFalseYR.csv'),pd.read_csv(f'{data_folder}/MaxRotationSubsTrueYR.csv')]
    else:
        df =Yan_Roy_Open(yr_file)
        grp = [i for i in df.columns if re.search(r'R\d\d',i)]
        df = df.groupby(grp).agg(area=('Shape_Area','sum'),count=('Shape_Area','count')).reset_index()
        df_n,grp_n = get_normalize(df,grp)
        df_n = df_n.groupby(grp_n).agg(area=('area','sum'),count=('count','sum')).reset_index()
        sub_results = []
        for subs in [False,True]:
            results =[]
            for pos in range(1,len(grp_n)+1):
                df_t = pd.concat([df_n,rotation_max_eval(df_n,grp_n[:pos],substitution=subs).rename('rot_size')],axis=1)
                df_s = df_t.groupby('rot_size').agg(area=('area','sum'),count=('count','sum')).reset_index()
                df_s['pos'] = pos
                results.append(df_s)
            sub_results.append(pd.concat(results))
        for i,tf in zip(sub_results,['False','True']):
            i.to_csv(f'{data_folder}/MaxRotationSubs{tf}YR.csv')
    filename = f'{figure_folder}/rotation_max_eval_subs_{yr_name}.png'
    rotation_max_eval_figure(sub_results,['No Substitution', 'Single Substitution'],filepath=filename)
    return

def dataTransitionMatrix(data_folder,rot_tuples,csb_files,csb_names):
    attributes,rot_tuples= get_attributes()
    seq_len=8
    grp_norm = [f'N{i:02}' for i in range(0,seq_len)]
    df = pd.DataFrame(all_seqs(seq_len),columns=grp_norm)
    df_alg,grp_alg = rotation_table(df,grp_norm,rot_tuples=rot_tuples)
    for csb_file, csb_name in zip(csb_files,csb_names):
        if csb_name!='CSB1522':
            continue
        df = Yan_Roy_Open(csb_file)
        grp = [i for i in df.columns if re.search(r'R\d\d',i)]
        grp_rot_spc = [f'{i}_rot' for i in grp]
        df = df[df['STATEFIPS']==19]
        df = df.groupby(grp).agg(area=('Shape_Area','sum'),count=('Shape_Area','count')).reset_index()
        df_n,grp_n = get_normalize(df[grp].drop_duplicates(),grp)
        df_a = pd.merge(df_n,df_alg,on=grp_n)
        df_a[grp_rot_spc] = normalize2specific(df_a,grp,grp_norm,grp_alg).applymap(token2standardtoken)
        for g,df_g in df_a.groupby(['algorithm','max_rot','repeat']):
            df_g['a'] = df_g[grp_rot_spc[3]]
            df_g['b'] = df_g[grp_rot_spc[4]]
            df_c = pd.merge(df_g,df,on=grp).groupby(['a','b']).agg(area=('area','sum'),count=('count','sum')).reset_index()
            # Select out a handful of high propensity crop rotations
            df_c['a_rot'] = df_c['a'].map(lambda x: x[0])
            df_c['b_rot'] = df_c['b'].map(lambda x: x[0])
            df_keep = df_c.groupby('a_rot')['area'].sum().sort_values(ascending=False)[0:25].reset_index().reset_index()[['index','a_rot']]
            df_e = pd.merge(df_c,df_keep,on='a_rot',how='outer')
            df_e = pd.merge(df_e,df_keep.rename(columns={'a_rot':'b_rot','index':'column'}),on='b_rot',how='outer',suffixes=['','_bad'])
            df_e.loc[pd.isna(df_e['index']),'a'] = -1
            df_e.loc[pd.isna(df_e['column']),'b'] = -1
            df_e[['a','b']] = df_e[['a','b']].applymap(lambda x: ((-1,),0) if x==-1 else x) # type: ignore 
            df_e = df_e.groupby(['a','b']).agg(area=('area','sum'),count=('count','sum')).reset_index()
            df_f = pd.concat([df_e['a'],df_e['b']]).drop_duplicates()
            df_d = pd.merge(df_f.rename('a'),df_f.rename('b'),how='cross')
            df_d['a_next'] = df_d['a'].map(lambda x: x[0][(1+x[1])%len(x[0])])
            df_d['b_current']= df_d['b'].map(lambda x: x[0][x[1]])
            df_d['a_rot']= df_d['a'].map(lambda x: x[0])
            df_d['b_rot']= df_d['b'].map(lambda x: x[0])
            df_d['same_rot']=df_d['a_rot']==df_d['b_rot']
            df_d['same_crop']=df_d['a_next']==df_d['b_current']
            df_d = pd.merge(df_d,df_keep,on='a_rot',how='outer')
            df_d = pd.merge(df_d,df_keep.rename(columns={'index':'column','a_rot':'b_rot'}),on='b_rot',how='outer')
            # set index and column columns na's to the max value so it is the last column/row
            df_d['index'] = df_d['index'].fillna(max(df_d['index'].dropna())+1)            
            df_d['column'] = df_d['column'].fillna(max(df_d['column'].dropna())+1)            
            # get area/count
            df_d = pd.merge(df_d,df_e,on=['a','b'],how='outer')
            # Set rows where we can't actually transition to -1
            df_d.loc[(df_d['same_rot']==False)&(df_d['same_crop']==True),'area']=-1
            df_d.loc[(df_d['same_rot']==False)&(df_d['same_crop']==True),'count']=-1
            # rest of NANs are not observed get zeros
            df_d = df_d.fillna(0).replace(-1,np.nan)
            # Order columns properly
            df_h=df_d.sort_values('index')['a'].drop_duplicates().reset_index(drop=True).reset_index().rename(columns={'index':'nindex'})     
            df_d = pd.merge(df_d,df_h,on='a')
            df_d = pd.merge(df_d,df_h.rename(columns={'nindex':'ncolumn','a':'b'}),on='b')
            df_p = df_d.pivot(index='nindex',columns='ncolumn',values='area')
            df_prob = df_p.div(df_p.sum(axis=1)+0.001,axis=0)
            df_prob = df_prob.fillna(np.nan)
            df_prob.to_csv(f'{data_folder}/TransMatrixIL{csb_name}_{attributes[g]["label"]}.csv')
    return
def figureTransitionMatrix(done=False):
    '''
    Transition matrix figure. 
    '''
    # Colors and stuff
    attributes,rot_tuples = get_attributes()
    # Get configuration
    config = GetConfig()
    csb_files = GetConfigItem(config,'data','seq_CSB_files')
    csb_names = GetConfigItem(config,'data','seq_CSB_names')
    figure_folder = GetConfigItem(config,'data','figure_folder')
    data_folder = GetConfigItem(config,'data','data_folder')
    for csb_file, csb_name in zip(csb_files,csb_names):
        for g in attributes.keys():
            if os.path.exists(f'{data_folder}/TransMatrixIL{csb_name}_{attributes[g]["label"]}.csv'):
                df_prob= pd.read_csv(f'{data_folder}/TransMatrixIL{csb_name}_{attributes[g]["label"]}.csv')
                fig, ax = plt.subplots()
                cmap = colormaps.get_cmap('Oranges')
                cmap.set_bad(color='black')
                im = ax.imshow(df_prob,cmap=cmap)
                ax.set_ylabel('Previous Crop Rotation')
                ax.set_xlabel('Current Crop Rotation')
                ax.set_xticks([])
                ax.set_yticks([])
                # fig.subplots_adjust(left=0.05,right=0.9)
                cbar_ax = fig.add_axes([0.82,0.12,0.03,0.75])
                fig.text(0.92,0.5,'Marginal Transition Probability',rotation='vertical',ha='center',va='center')
                fig.colorbar(cm.ScalarMappable(norm=colors.Normalize(vmin=0,vmax=1),cmap=cmap),cax=cbar_ax,cmap=cmap)
                filename = f"{figure_folder}/Trans_Matrix_{csb_name}_{attributes[g]['label']}_25.png"
                plt.savefig(filename,dpi=300)
                plt.close()
                done=True
    if done==False:
        dataTransitionMatrix(data_folder,rot_tuples,csb_files,csb_names)
        figureTransitionMatrix(done=True)
    return

def dataTransitionRateZscore(config):
    csb_files = GetConfigItem(config,'data','seq_CSB_files')
    csb_names = GetConfigItem(config,'data','seq_CSB_names')
    figure_folder = GetConfigItem(config,'data','figure_folder')
    data_folder = GetConfigItem(config,'data','data_folder')
    attributes,rot_tuples = get_attributes()
    position = 4
    # Get rotations and windows
    grp_norm = [f'N{i:02}' for i in range(8)]
    df_norm = pd.DataFrame(all_seqs(8), columns=grp_norm)
    dt_rots = {}
    df_algs,grp_algs = rotation_table(df_norm,grp_norm,rot_tuples=rot_tuples)
    for g,df_g in df_algs.groupby(['algorithm','max_rot','repeat']):
        df_a = pd.concat([df_g.reset_index(drop=True),diff_rotation_df(df_g,grp_algs,window=False)],axis=1)
        dt_rots[g]=(df_a,grp_algs)
    # Windows
    for window in [2,3]:
        df_win = df_norm.copy(deep=True)
        grp_win = [f'W{i:02}' for i in range(window-1,len(grp_norm))]
        df_win[grp_win] = get_windows(df_win,grp_norm,window=window,sorted=False)
        df_win = pd.concat([df_win,diff_rotation_df(df_win,grp_win,window=True)],axis=1)
        dt_rots[('WI',window,False)] = (df_win,grp_win)
    dt_probs = {g:[] for g in dt_rots.keys()}
    for csb_file,csb_name in zip(csb_files,csb_names):
        df = Yan_Roy_Open(csb_file)
        grp = [i for i in df.columns if re.search(r'R\d\d',i)]
        df_a = df.groupby(grp+['STATEFIPS','CNTYFIPS']).agg(area=('Shape_Area','sum'),count=('Shape_Area','count')).reset_index()
        df_a,grp_norm = get_normalize(df_a,grp)
        df_b = df_a.groupby(grp_norm+['STATEFIPS','CNTYFIPS']).agg(area=('area','sum'),count=('count','sum')).reset_index()
        for g in dt_rots.keys():
            df_g = dt_rots[g][0]
            grp_g = dt_rots[g][1]
            df_c = pd.merge(df_b,df_g,on=grp_norm)
            if g[0]=='WI':
                grp_pos = f'{grp_g[position-g[1]]}_{grp_g[position-g[1]+1]}'
            else:
                grp_pos = f'{grp_g[position-1]}_{grp_g[position]}'
            df_d = df_c.groupby(['STATEFIPS','CNTYFIPS',grp_pos]).agg(area=('area','sum'),count=('count','sum')).reset_index()
            # calc probability
            df_d['tot_area']= df_d.groupby(['STATEFIPS','CNTYFIPS'])['area'].transform('sum')
            df_d['p_area'] = df_d['area']/df_d['tot_area']
            # Save off individual transition year map
            vmax = 1
            # vmax = df_d['p_area'].quantile(q=0.90)
            df_d.to_csv(f'{data_folder}/TransRateZScore{csb_name}{attributes[g]["label"]}{grp_pos}.csv')
            # filepath = f'{figure_folder}/Map_Trans_{csb_name}_{attributes[g]["label"]}_{grp_pos}.png'
            # countrymap(df_d[df_d[grp_pos]==False],value='p_area',county='CNTYFIPS',state='STATEFIPS',vmin=0,vmax=vmax,filepath=filepath,cmap='Blues',color_label='Proportion of Cropland')
            # Put into new dataframe
    return 
def figureTransitionRateZscore():
    '''
    Transition probability overall and z-scores. 
    '''
    config = GetConfig()
    csb_files = GetConfigItem(config,'data','seq_CSB_files')
    csb_names = GetConfigItem(config,'data','seq_CSB_names')
    figure_folder = GetConfigItem(config,'data','figure_folder')
    data_folder = GetConfigItem(config,'data','data_folder')
    attributes,rot_tuples = get_attributes()
    
    position = 4
    # Get rotations and windows
    grp_norm = [f'N{i:02}' for i in range(8)]
    dt_probs = {}
    for f in os.listdir(data_folder):    
        if 'TransRateZScore' in f:
            df_d = pd.read_csv(f'{data_folder}/{f}')
            csb_name = f[15:22]
            if '_rot_' in f:
                grp_pos = f[-19:-4]
                label = f[22:-19]
            else: 
                grp_pos = f[-11:-4]
                label = f[22:-11]
            vmax = 1
            # f'{data_folder}/TransRateZScore{csb_name}{attributes[g]["label"]}{grp_pos}.csv'
            filepath = f'{figure_folder}/Map_Trans_{csb_name}_{label}_{grp_pos}.png'
            countrymap(df_d[df_d[grp_pos]==False],value='p_area',county='CNTYFIPS',state='STATEFIPS',vmin=0,vmax=vmax,filepath=filepath,cmap='Blues',color_label='Proportion of Cropland')
            # Put into new dataframe
            df_e = df_d[df_d[grp_pos]==False][['STATEFIPS','CNTYFIPS','area','tot_area']]
            df_e['transition'] = f'{csb_name}_{position}'
            g = [i for  i,j in attributes.items() if j["label"]==label][0]
            if g in dt_probs:
               dt_probs[g].append(df_e)
            else:
                dt_probs[g] = [df_e]
    # If we havent saved off data yet
    if dt_probs=={}:
        dataTransitionRateZscore(config)
        figureTransitionRateZscore()
        return
    for g in dt_probs.keys():
        df_a = pd.concat(dt_probs[g]) #.pivot(columns='transition',values='area',index=['STATEFIPS','CNTYFIPS'])
        df_a['zscore'] = df_a.dropna().groupby(['STATEFIPS','CNTYFIPS'])['area'].transform(zscore)
        vmax = max(abs(min(df_a['zscore'])),max(df_a['zscore']))  
        # Save off individual transition zscore year map
        for t,df_g in df_a.groupby('transition'):
            filepath = f'{figure_folder}/Map_Trans_zscore_{t}_{attributes[g]["label"]}.png'
            countrymap(df_g,value='zscore',county='CNTYFIPS',state='STATEFIPS',vmin=-vmax,vmax=vmax,filepath=filepath,cmap='PiYG',color_label='Z-Score of Crop Area Under Transition')
    # Distribution of Z-Scores for a gut check that they are not normally distributed.
    fig,ax = plt.subplots()
    for g in dt_probs.keys():
        df_a = pd.concat(dt_probs[g]) #.pivot(columns='transition',values='area',index=['STATEFIPS','CNTYFIPS'])
        df_a['zscore'] = df_a.dropna().groupby(['STATEFIPS','CNTYFIPS'])['area'].transform(zscore)
        ax.hist(df_a['zscore'],weights=df_a['tot_area'],bins=30,histtype='step',label=attributes[g]["label"],color=attributes[g]['color'])
    ax.vlines([0],ax.get_ybound()[0],ax.get_ybound()[1],color='gray',linestyles='dotted')
    ax.legend()
    ax.set_ylabel('Fields Weighted by Area')
    ax.set_xlabel('Z-Score')
    filepath = f'{figure_folder}/Distribution_zscore_CSB_ALL.png'
    plt.savefig(filepath)
    return
def figureTransitionTypes():
    '''
    The variation of what if we care about the types of transitions
    '''
    config = GetConfig()
    csb_files = GetConfigItem(config,'data','seq_CSB_files')
    csb_names = GetConfigItem(config,'data','seq_CSB_names')
    figure_folder = GetConfigItem(config,'data','figure_folder')
    data_folder = GetConfigItem(config,'data','data_folder')
    attributes,rot_tuples = get_attributes()
    done=False
    for f in os.listdir(data_folder):
        if "TransType" in f:
            df_e = pd.read_csv(f'{data_folder}/{f}')
            s = f.split('_') 
            csb_name= s[1]
            label = s[2]
            grp_pos = '_'.join(s[3:-1])
            e = s[-1][:-4]
            # f'{data_folder}/TransType_{csb_name}_{attributes[g]["label"]}_{grp_pos}_{e}.csv'
            filepath = f'{figure_folder}/Map_Trans_{csb_name}_{label}_{grp_pos}_{e}.png'
            vmax = 1
            countrymap(df_e,value='p_area',county='CNTYFIPS',state='STATEFIPS',vmin=0,vmax=vmax,filepath=filepath,cmap='Blues',color_label='Proportion of Transitioned Cropland')
            done = True
    if done: return
    position = 4
    # Get rotations and windows
    grp_norm = [f'N{i:02}' for i in range(8)]
    df_norm = pd.DataFrame(all_seqs(8), columns=grp_norm)
    dt_rots = {}
    df_algs,grp_algs = rotation_table(df_norm,grp_norm,rot_tuples=rot_tuples)
    for g,df_g in df_algs.groupby(['algorithm','max_rot','repeat']):
        df_a = pd.concat([df_g.reset_index(drop=True),diff_rotation_df(df_g,grp_algs,window=False,specific=True)],axis=1)
        dt_rots[g]=(df_a,grp_algs)
    # Windows
    for window in [2,3]:
        df_win = df_norm.copy(deep=True)
        grp_win = [f'W{i:02}' for i in range(window-1,len(grp_norm))]
        df_win[grp_win] = get_windows(df_win,grp_norm,window=window,sorted=False)
        df_win = pd.concat([df_win,diff_rotation_df(df_win,grp_win,window=True,specific=True)],axis=1)
        dt_rots[('WI',window,False)] = (df_win,grp_win)
    dt_probs = {g:[] for g in dt_rots.keys()}
    for csb_file,csb_name in zip(csb_files,csb_names):
        df = Yan_Roy_Open(csb_file)
        grp = [i for i in df.columns if re.search(r'R\d\d',i)]
        df_a = df.groupby(grp+['STATEFIPS','CNTYFIPS']).agg(area=('Shape_Area','sum'),count=('Shape_Area','count')).reset_index()
        df_a,grp_norm = get_normalize(df_a,grp)
        df_b = df_a.groupby(grp_norm+['STATEFIPS','CNTYFIPS']).agg(area=('area','sum'),count=('count','sum')).reset_index()
        for g in dt_rots.keys():
            df_g = dt_rots[g][0]
            grp_g = dt_rots[g][1]
            df_c = pd.merge(df_b,df_g,on=grp_norm)
            if g[0]=='WI':
                grp_pos = f'{grp_g[position-g[1]]}_{grp_g[position-g[1]+1]}'
            else:
                grp_pos = f'{grp_g[position-1]}_{grp_g[position]}'
            # Here all of the nones get filtered out.
            df_d = df_c.groupby(['STATEFIPS','CNTYFIPS',grp_pos]).agg(area=('area','sum'),count=('count','sum')).reset_index()
            # calc probability
            df_d['tot_area']= df_d.groupby(['STATEFIPS','CNTYFIPS'])['area'].transform('sum')
            df_d['p_area'] = df_d['area']/df_d['tot_area']
            # Save off individual transition year map
            vmax = 1
            # vmax = df_d['p_area'].quantile(q=0.90)
            for e,df_e in df_d.groupby(grp_pos):
                df_e.to_csv(f'{data_folder}/TransType_{csb_name}_{attributes[g]["label"]}_{grp_pos}_{e}.csv')
                filepath = f'{figure_folder}/Map_Trans_{csb_name}_{attributes[g]["label"]}_{grp_pos}_{e}.png'
                countrymap(df_e,value='p_area',county='CNTYFIPS',state='STATEFIPS',vmin=0,vmax=vmax,filepath=filepath,cmap='Blues',color_label='Proportion of Transitioned Cropland')
    return
def figureModeCropMap():
    '''
    Most common crop that was transitioned to, breaking rotation, 
    Most common crop that was avoided by breaking rotation
    '''
    # The same initial steps of figure12 in code
    config = GetConfig()
    csb_files = GetConfigItem(config,'data','seq_CSB_files')
    csb_names = GetConfigItem(config,'data','seq_CSB_names')
    figure_folder = GetConfigItem(config,'data','figure_folder')
    data_folder = GetConfigItem(config,'data','data_folder')
    attributes,rot_tuples = get_attributes()
    position = 4
    done=False
    legend_filepath=f'{figure_folder}/Legend_{attributes[("GR",3,False)]["label"]}_transition_to_{position}.png'
    for f in os.listdir(data_folder):
        if 'MostFrequTransTo' in f:
            df_c =pd.read_csv(f)
            label,col,position = f.split('_')[-3:] 
            position = position[:-4]
            # f'{data_folder}/MostFreqTransTo_{attributes[g]["label"]}_{df_a.columns[0]}_{position}.csv')    
            filepath= f'{figure_folder}/Most_Freq_Trans_To_{label}_{col}_{position}.png'
            if 'mode' in filepath:
                countrymap_cat(df_c,value='Name',county='CNTYFIPS',state='STATEFIPS',filepath=filepath,colors='Color',legend_filepath=legend_filepath)
            else:
                countrymap_cat(df_c,value='Name',county='CNTYFIPS',state='STATEFIPS',filepath=filepath,colors='Color')
            done=True
        elif 'MostFreqTransAvoided' in f:
            df_c.to_csv(f)
            label,col,position = f.split('_')[-3:]
            position = position[:-4]
            filepath= f'{figure_folder}/Most_Freq_Trans_Avoided_{label}_{col}_{position}.png'
            countrymap_cat(df_c,value='Name',county='CNTYFIPS',state='STATEFIPS',filepath=filepath,colors='Color')
        elif 'MostFreqAvoidedTo' in f:
            df_c.to_csv(f)
            label,col,position = f.split('_')[-3:]
            position = position[:-4]
            filepath= f'{figure_folder}/Most_Freq_Avoided_To_{label}_{col}_{position}.png'
            countrymap_cat(df_c,value='Name',county='CNTYFIPS',state='STATEFIPS',filepath=filepath,colors='Color')
    if done==True:
        return    
    # Get rotations and windows
    grp_norm = [f'N{i:02}' for i in range(8)]
    df_norm = pd.DataFrame(all_seqs(8), columns=grp_norm)
    dt_rots = {}
    df_algs,grp_algs = rotation_table(df_norm,grp_norm,rot_tuples=rot_tuples)
    for g,df_g in df_algs.groupby(['algorithm','max_rot','repeat']):
        df_a = pd.concat([df_g.reset_index(drop=True),diff_rotation_df(df_g,grp_algs,window=False)],axis=1)
        dt_rots[g]=(df_a,grp_algs)
    # Windows
    for window in [2,3]:
        df_win = df_norm.copy(deep=True)
        grp_win = [f'W{i:02}' for i in range(window-1,len(grp_norm))]
        df_win[grp_win] = get_windows(df_win,grp_norm,window=window,sorted=False)
        df_win = pd.concat([df_win,diff_rotation_df(df_win,grp_win,window=True)],axis=1)
        dt_rots[('WI',window,False)] = (df_win,grp_win)
    dt_mode_to = {g:[] for g in dt_rots.keys()}
    dt_mode_avoid = {g:[] for g in dt_rots.keys()}
    for csb_file,csb_name in zip(csb_files,csb_names):
        df = Yan_Roy_Open(csb_file)
        grp = [i for i in df.columns if re.search(r'R\d\d',i)]
        df_a = df.groupby(grp+['STATEFIPS','CNTYFIPS']).agg(area=('Shape_Area','sum'),count=('Shape_Area','count')).reset_index()
        df_a,grp_norm = get_normalize(df_a,grp)
        df_b = df_a.groupby(grp_norm+['STATEFIPS','CNTYFIPS']).agg(area=('area','sum'),count=('count','sum')).reset_index()
        for g in dt_rots.keys():
            df_g = dt_rots[g][0]
            grp_g = dt_rots[g][1]
            if g[0]=='WI':
                grp_pos = f'{grp_g[position-g[1]]}_{grp_g[position-g[1]+1]}'
            else:
                grp_pos = f'{grp_g[position-1]}_{grp_g[position]}'
            # Merge specific crop table with the fields which transitioned in target year. 
            df_c = pd.merge(df_a,df_g[df_g[grp_pos]==False],on=grp_norm,how='inner')
            # The most common crop transitioned to is just the value in the transition position year of the grp. 
            df_d = df_c.groupby(['STATEFIPS','CNTYFIPS',grp[position]]).agg(area=('area','sum'),count=('count','sum')).reset_index()
            df_d['max_v'] = df_d.groupby(['STATEFIPS','CNTYFIPS'])['area'].transform(max)
            df_e = df_d[df_d['max_v']==df_d['area']][['STATEFIPS','CNTYFIPS',grp[position]]].set_index(['STATEFIPS','CNTYFIPS'])
            dt_mode_to[g].append(df_e)
            # The most common crop avoid in rotation
            if g[0]=='WI':
                # if windows, it is just the position in the past, offset by the window
                df_d = df_c.groupby(['STATEFIPS','CNTYFIPS',grp[position-g[1]]]).agg(area=('area','sum'),count=('count','sum')).reset_index()
                df_d['max_v'] = df_d.groupby(['STATEFIPS','CNTYFIPS'])['area'].transform(max)
                df_e = df_d[df_d['max_v']==df_d['area']][['STATEFIPS','CNTYFIPS',grp[position-g[1]]]].set_index(['STATEFIPS','CNTYFIPS'])
            else:
                # if crop rotations, I have to get the value of the next crop in the sequence. 
                df_c['exp_crop'] = df_c[grp_g[position-1]].map(next_crop)
                df_d = pd.concat([df_c['exp_crop']]*len(grp),axis=1)
                df_d.columns=grp_norm
                df_e = df_c[grp_norm]==df_d
                df_e.columns=grp
                df_c['exp_spec_crop']=df_c[grp].where(df_e).max(axis=1)
                df_f = df_c.groupby(['STATEFIPS','CNTYFIPS','exp_spec_crop']).agg(area=('area','sum'),count=('count','sum')).reset_index()
                df_f['max_v']= df_f.groupby(['STATEFIPS','CNTYFIPS'])['area'].transform(max)
                df_e = df_f[df_f['max_v']==df_f['area']][['STATEFIPS','CNTYFIPS','exp_spec_crop']].set_index(['STATEFIPS','CNTYFIPS'])
            df_e.columns = [f'{csb_name}_{position}']
            dt_mode_avoid[g].append(df_e)
    # select the most frequently avoided/transitioned to crops
    # I'm going to do the greedy bc that is what is going to be in the main text of the paper
    
    g = ('GR',3,False)
    crops = pd.concat(dt_mode_to[g],axis=1).mode(axis=1)[0].value_counts().reset_index().loc[0:20][0].rename('value')
    legend_filepath=f'{figure_folder}/Legend_{attributes[("GR",3,False)]["label"]}_transition_to_{position}.png'
    for g in dt_mode_to.keys():
        # Each Year
        for df_a in dt_mode_to[g]:
            # merge with crop
            df_b = pd.merge(df_a.reset_index(),crops,how='left',left_on=df_a.columns[0],right_on='value')
            df_c = pd.merge(df_b,CDL_colors(),left_on='value',right_on='Number')
            df_c.to_csv(f'{data_folder}/MostFreqTransTo_{attributes[g]["label"]}_{df_a.columns[0]}_{position}.csv')    
            filepath= f'{figure_folder}/Most_Freq_Trans_To_{attributes[g]["label"]}_{df_a.columns[0]}_{position}.png'
            countrymap_cat(df_c,value='Name',county='CNTYFIPS',state='STATEFIPS',filepath=filepath,colors='Color')
        # Mode of all
        df_b = pd.concat(dt_mode_to[g],axis=1).mode(axis=1)[0]
        df_c = pd.merge(df_b.reset_index(),crops,how='inner',left_on=0,right_on='value')
        df_c = pd.merge(df_c,CDL_colors(),left_on='value',right_on='Number')
        df_c.to_csv(f'{data_folder}/MostFreqTransTo_{attributes[g]["label"]}_mode_{position}.csv')
        filepath= f'{figure_folder}/Most_Freq_Trans_To_{attributes[g]["label"]}_mode_{position}.png'
        countrymap_cat(df_c,value='Name',county='CNTYFIPS',state='STATEFIPS',filepath=filepath,colors='Color',legend_filepath=legend_filepath)
    for g in dt_mode_avoid.keys():
        # Each Year
        for df_a in dt_mode_avoid[g]:
            # merge with crop
            df_b = pd.merge(df_a.reset_index(),crops,how='left',left_on=df_a.columns[0],right_on='value')
            df_c = pd.merge(df_b,CDL_colors(),left_on='value',right_on='Number')
            df_c.to_csv(f'{data_folder}/MostFreqTransAvoided_{attributes[g]["label"]}_{df_a.columns[0]}_{position}.csv')
            filepath= f'{figure_folder}/Most_Freq_Trans_Avoided_{attributes[g]["label"]}_{df_a.columns[0]}_{position}.png'
            countrymap_cat(df_c,value='Name',county='CNTYFIPS',state='STATEFIPS',filepath=filepath,colors='Color')
        # Mode of all
        df_b = pd.concat(dt_mode_avoid[g],axis=1).mode(axis=1)[0]
        df_c = pd.merge(df_b.reset_index(),CDL_colors(),left_on=0,right_on='Number')
        df_c.to_csv(f'{data_folder}/MostFreqAvoidedTo_{attributes[g]["label"]}_mode_{position}.csv')
        filepath= f'{figure_folder}/Most_Freq_Avoided_To_{attributes[g]["label"]}_mode_{position}.png'
        countrymap_cat(df_c,value='Name',county='CNTYFIPS',state='STATEFIPS',filepath=filepath,colors='Color')
    return 
def main():
    figureConstRotMap()
    figureSyllableWord()
    figureTransitionCum()
    figureAgAreaMap()
    figureMaxRotation()
    figureTransitionMatrix()
    figureTransitionRateZscore()
    figureTransitionTypes()
    figureModeCropMap()
    figureSyllableWordYR()
    # figureTransitionCumYR() # Note this figure's data is not in the archive. 
    figureEntropy()
    return
if '__main__' in __name__:
    main()