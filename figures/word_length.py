import re
import pandas as pd
import numpy as np
from matplotlib import pyplot as plt
from matplotlib.ticker import PercentFormatter
from utils.sequences import get_normalize
from utils.windows import diff_rotation_df, get_windows
from scipy.stats import median_abs_deviation
from statistics import median

def zmadscore(values):
    mad = median_abs_deviation(values)
    md = median(values)
    # 1.4826 is the scale factor for a normal distribution. 
    rvals= (values-md)/(mad*1.4826)
    return rvals.replace([np.inf,-np.inf],np.nan)

def find_word_length(seq):
    # get syllable lengths
    sy_lens= [len(i[0]) for i in seq]
    # get 
    t=1
    ls = []
    i=1
    while i<len(seq):
        if (seq[i-1][0],(seq[i-1][1]+1)%(len(seq[i-1][0])))==seq[i]:
            t= t+ 1
        else: 
            for _ in range(t):
                ls.append(t)
            t=1 
        i= i + 1
    for _ in range(t):
        ls.append(t) 
    return ls

def find_word_length_window(seq,win_size):
    windows = [tuple(seq[i:i+win_size]) for i in range(len(seq)-win_size+1)]
    ls = []
    win = windows.pop(0)
    # The minimum word length for a window is however long that window spans.
    word_len = 1
    while windows:    
        for p,win_c in enumerate(windows):
            if win == win_c[(p+1)%win_size:]+win_c[:(p+1)%win_size]:
                word_len +=1
                if p == len(windows)-1:
                    ls.append(word_len)
                    windows = []
            else: 
                ls.append(word_len)
                windows = windows[p:]
                win = windows.pop(0)
                if windows==[]:
                    ls.append(1)
                word_len = 1
                break
    return [i for i in ls for j in range(i)]

def word_length(df,df_alg,grp_norm,grp_alg,syllable=False,window=0,area='Shape_Area'):
    '''
    Returns dataframe of model parameters (algorithm,repeat,max_rot), 
        the year position (variable), the word length (value) ,
        and the area and count of those fields
    If Syllable is true, will return the syllable length rather than word length
    '''
    grp = [i for i in df.columns if re.search(r'[RN]\d\d',i)]
    # Get word length
    if window:
        grp_len= [f'\'{i[1:3]}' for i in grp[window-1:]]
        df_n = df.groupby(grp).agg(
            area= (area,'sum'),
            count=(area,'count')).reset_index()
        df_n,grp_n=get_normalize(df_n,grp)
        df_n = df_n.groupby(grp_n).agg(
            area= ('area','sum'),
            count=('count','sum')).reset_index()
        df_n[grp_len]=df_n.apply(lambda x: find_word_length_window(list(x[grp_n]),win_size=window),axis=1,result_type='expand')
        return df_n.melt(id_vars=['area','count'],value_vars=grp_len
            ).groupby(['variable','value']).agg(
                area=('area','sum'),
                count=('count','sum')
            ).reset_index()
    else:
        grp_len= [f'\'{i[1:3]}' for i in grp]
        df_a = df_alg[grp_alg].drop_duplicates()
        if syllable:
            df_a[grp_len]=df_a.applymap(lambda x: -1 if x[1]==-1 else len(x[0]))
        else:
            df_a[grp_len]=df_a.apply(lambda x: find_word_length(list(x[grp_alg])),axis=1,result_type='expand')

        df_alg = pd.merge(df_alg,df_a,on=grp_alg)
        # match the df with df_alg
        df_n = df.groupby(grp).agg(
            area= (area,'sum'),
            count=(area,'count')).reset_index()
        df_n,grp_n=get_normalize(df_n,grp)
        df_n = df_n.groupby(grp_n).agg(
            area= ('area','sum'),
            count=('count','sum')).reset_index()
        return (pd.merge(df_n,df_alg,left_on=grp_n,right_on=grp_norm)
            ).melt(id_vars=['algorithm','repeat','max_rot','area','count'],value_vars=grp_len
            ).groupby(['algorithm','repeat','max_rot','variable','value']).agg(
                area=('area','sum'),
                count=('count','sum')
            ).reset_index()

def syllable_length(df,df_alg,grp_norm,grp_alg,area='Shape_Area'):
    return word_length(df,df_alg,grp_norm,grp_alg,syllable=True,area=area)

def transition_prob(df,df_alg,grp_norm,grp_alg,area='Shape_Area',grp_area=[]):
    grp = [i for i in df.columns if re.search(r'[RN]\d\d',i)]
    # Get word length
    grp_len= [f'\'{i[1:3]}' for i in grp][1:]
    df_a = df_alg[grp_alg].drop_duplicates().reset_index(drop=True)
    df_a[grp_len] = diff_rotation_df(df_a,grp_alg,window=False,specific=False)
    df_alg = pd.merge(df_alg,df_a,on=grp_alg)
    grp_win = [f'W2_{i:02}' for i in range(len(grp_norm)-1)]
    df_a_w = df_alg[grp_norm].drop_duplicates().reset_index(drop=True)
    df_a_w[grp_win] = get_windows(df_a_w,grp_norm,2)
    df_a_w[grp_len[1:]] = diff_rotation_df(df_a_w,grp_win,window=True,specific=False)
    df_a_w[['algorithm','repeat','max_rot']]=['WI',False,2]
    df_alg = pd.concat([df_alg,df_a_w])
    
    # match the df with df_alg
    df_n = df.groupby(grp+grp_area).agg(
        area= (area,'sum'),
        count=(area,'count')).reset_index()
    df_n,grp_n=get_normalize(df_n,grp)
    df_n = df_n.groupby(grp_n+grp_area).agg(
        area= ('area','sum'),
        count=('count','sum')).reset_index()
    df_n = pd.merge(df_n,df_alg,left_on=grp_n,right_on=grp_norm)
    df_g = df_n.melt(id_vars=['algorithm','repeat','max_rot','area','count']+grp_area,value_vars=grp_len)
    df_t = df_g.groupby(['algorithm','repeat','max_rot','variable','value']+grp_area).agg(
        area=('area','sum'),
        count=('count','sum')
    ).reset_index()
    df_j = df_t.pivot(index=['algorithm','repeat','max_rot','variable']+grp_area,columns=['value'],values=['area','count']).reset_index()
    df_j['transarea']=df_j[('area',False)]/(df_j[('area',False)]+df_j[('area',True)])
    df_j['transcount']=df_j[('count',False)]/(df_j[('count',False)]+df_j[('count',True)])
    df_j['farea']=df_j[('area',False)]
    df_j['fcount']=df_j[('count',False)]
    df_j['pos'] = df_j['variable'].map({i:c for c,i in enumerate(grp_len)})
    return df_j[['algorithm','repeat','max_rot','variable','pos','farea','fcount','transarea','transcount']+grp_area]

def word_figure(df,columns,settings,filepath,stack=False):
    '''
    Columns are the columns to group by. 
    settings is a dictionary organized by the values of the column pairs which results in the generated lines 
    '''
    fig,ax = plt.subplots()
    vs = df['value'].drop_duplicates().values
    # algs = df['algorithm'].drop_duplicates.values
    alphas ={v:0.25+0.75*(c%3)/3 for c,v in enumerate(vs)}
    colors_ls = ['#e41a1c','#377eb8','#4daf4a','#984ea3','#ff7f00','#ffff33','#a65628','#f781bf']
    colors ={(v):colors_ls[c%len(colors_ls)] for c,v in enumerate(vs)}
    linestyles_ls = ['--',':','-.',(0, (1, 3)),(0, (3, 2, 1, 2, 1, 2))]
    linestyles ={(v):linestyles_ls[c%len(linestyles_ls)] for c,v in enumerate(vs)}
    first_time=True
    for g,df_g in df.groupby(columns):
        if g in settings:
            df_g = df_g.sort_values(['variable','value'],ascending=(True,False)).reset_index(drop=True)
            df_g['cumarea'] = df_g.groupby('variable').apply(lambda x: x.sort_values('value',ascending=False)['area'].cumsum()).reset_index(drop=True)
            # df_g['cumcount'] = df_g.groupby('variable').apply(lambda x: x.sort_values('value',ascending=False)['count'].cumsum()).reset_index(drop=True)        
            # df_g['cumarea'] = df_g.groupby('variable').apply(lambda x: x.sort_values('value',ascending=False)['area']).reset_index(drop=True)
            max_y = max(df_g['cumarea'])
            if stack:
                df_v = df_g.pivot(index='value',columns='variable',values='area').sort_index(ascending=False)
                ax.stackplot(df_v.columns,df_v,baseline='zero',colors=[colors[i] for i in df_v.index])
                y_pos=0
                for v,pos in zip(df_v.index,df_v[df_v.columns[-1]].values):
                    y_pos=y_pos+pos
                    ax.text(df_v.columns[-1], y_pos, f'{"T" if v==-1 else v}',verticalalignment='top',color=colors[v])
            else:
                for v,df_v in df_g.groupby('value'):
                    if v==min(vs):
                        # ax.plot(df_v['variable'],df_v['cumarea'],alpha=alphas[v],**settings[g])
                        # ax.plot(df_v['variable'],df_v['cumarea'],linestyle=linestyles[v],color=settings[g]['color'],label=settings[g]['label'],alpha=0.8)
                        ax.plot(df_v['variable'],df_v['cumarea'],linestyle=settings[g]['linestyle'],color=colors[v],label=settings[g]['label'],alpha=0.5)
                    else:   
                        # ax.plot(df_v['variable'],df_v['cumarea'],alpha=alphas[v],color=settings[g]['color'],linestyle=settings[g]['linestyle'])
                        # ax.plot(df_v['variable'],df_v['cumarea'],linestyle=linestyles[v],color=settings[g]['color'],alpha=0.8)
                        ax.plot(df_v['variable'],df_v['cumarea'],linestyle=settings[g]['linestyle'],color=colors[v],alpha=0.5)
                    if first_time: 
                        # down arrow \u2193
                        ax.text(df_v['variable'].iloc[-1], df_v['cumarea'].iloc[-1], f'{"T" if v==-1 else v}',verticalalignment='top',color=colors[v])
                first_time=False
    ax.set_xlabel('Year')
    ax.set_ylabel('Cumulative Area')
    ax.set_ylim(bottom=0,top=max_y)
    ax2 = ax.twinx()
    ax2.set_ylabel('Percent Cumulative Area')
    ax2.set_ylim(*ax.get_ylim())
    ax2.yaxis.set_major_formatter(PercentFormatter(max_y))
    ax.legend(ncol=2)
    plt.savefig(filepath)
    plt.close()
    return

def transition_fig(df,columns,settings,filepath,y_axis_labels = ('Area (Million Hectares)','Percent Area'),vert_line=None):
    fig,ax = plt.subplots()
    for g,df_g in df.groupby(columns):
        if g in settings:
            ax.plot(df_g['variable'],df_g['farea'],color=settings[g]['color'],label=settings[g]['label'],linestyle=settings[g]['linestyle'])
    ax.set_xlabel('Transitions in Year')
    ax.set_ylabel(y_axis_labels[0])
    ax.set_ylim(bottom=0)
    if vert_line:
        ax.vlines(vert_line,0,ax.get_ylim()[1],color='black',linestyle='dotted',lw=1)
    ax2 = ax.twinx()
    ax2.set_ylabel(y_axis_labels[1])
    ax2.set_ylim(*ax.get_ylim())
    ax2.yaxis.set_major_formatter(PercentFormatter(df['farea'].iloc[0]/df['transarea'].iloc[0],decimals=0))
    handles, labels = ax.get_legend_handles_labels()
    if handles:
        ax.legend(loc='lower left',ncol=2)
    plt.savefig(filepath,dpi=400)
    plt.close()
    return

def combined_word_figure(df_w,df_s,columns,settings,filepath,figsize=[6.4,4.8],y_axis_label = 'Cumulative Area (Million Hectares)',vert_line=None):
    fig,axs = plt.subplots(2,5,gridspec_kw={'wspace': 0.05, 'hspace': 0.05})
    for y_ax,df in zip([0,1],[df_w,df_s]):
        # word stuff
        vs = df['value'].drop_duplicates().values
        colors_ls = ['#e41a1c','#377eb8','#4daf4a','#984ea3','#ff7f00','#c9c92a','#a65628','#f781bf']
        colors ={(v):colors_ls[c%len(colors_ls)] for c,v in enumerate(vs)}
        for g,df_g in df.groupby(columns):
            if g in settings:
                df_g = df_g.sort_values(['variable','value'],ascending=(True,False)).reset_index(drop=True)
                df_g['cumarea'] = df_g.groupby('variable').apply(lambda x: x.sort_values('value',ascending=False)['area'].cumsum()).reset_index(drop=True)
                max_y = max(df_g['cumarea'])
                df_v = df_g.pivot(index='value',columns='variable',values='area').sort_index(ascending=False)
                ax = axs[y_ax,settings[g]['pos']]
                ax.stackplot(df_v.columns,df_v,baseline='zero',colors=[colors[i] for i in df_v.index])
                ax.set_ylim(bottom=0,top=max_y)
                ax.spines['top'].set_visible(False)
                ax.spines['right'].set_visible(False)
                ax.spines['left'].set_visible(False)
                ax.spines['bottom'].set_visible(False)
                if vert_line:
                    ax.vlines(vert_line,0,max_y,color='black',linestyle='dotted',lw=1)
                if (settings[g]['pos']==3):
                    if y_ax==0:
                        pos_temp = 4
                        ax_temp = axs[y_ax,pos_temp]
                    else: 
                        ax_temp = ax
                    ls_pos = [(1+i)/(df_v.shape[0]+1)*max_y for i in range(df_v.shape[0])]
                    for v,pos in zip(df_v.index,ls_pos):
                        ax_temp.text(df_v.columns[-1], pos, f'{"T" if v==-1 else v}',verticalalignment='center',color=colors[v])
                ax.set_yticklabels([])
                if y_ax==1:
                    ax.tick_params(axis='x', rotation=-90)
                    ax.set_xlabel(f"Year")
                    if len(ax.get_xticklabels())==8:
                        interval = [1,0,1,0,1,0,1,0]
                    elif len(ax.get_xticklabels())==9:
                        interval = [1,0,1,0,1,0,1,0,1]
                    elif len(ax.get_xticklabels())==10:
                        interval = [1,0,1,0,1,0,1,0,0,1]
                    elif len(ax.get_xticklabels())==16:
                        interval = [1,0,0,1,0,0,1,0,0,1,0,0,1,0,0,1]
                    elif len(ax.get_xticklabels())==17:
                        interval = [1,0,0,1,0,0,1,0,0,1,0,0,1,0,1,0,1]
                    else:
                        interval = [1]*len(ax.get_xticklabels())
                    ax.set_xticklabels([j if i==1 else '' for j,i in zip(ax.get_xticklabels(),interval)])
                else: 
                    ax.set_title(settings[g]['label'])
                    ax.set_xticklabels([])
    ax = axs[1,4]
    ax.axis('off')
    fig.text(0.04, 0.5, y_axis_label, va='center', rotation='vertical')
    fig.savefig(filepath,dpi=400)
    plt.close()
    return


if '__main__' in __name__:
    print(find_word_length_window([0,0,0,0,0],2))
    print(find_word_length_window([0,0,0,1,0],2))
    print(find_word_length_window([0,1,2,1,3,1],2))
    print(find_word_length_window([0,1,2,1,3,1],3))
