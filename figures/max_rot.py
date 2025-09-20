import pandas as pd
from matplotlib import pyplot as plt
import numpy as np

def rotation_max_eval(df_n,grp_norm,substitution=False):
    if len(grp_norm)==1:
        return pd.Series([1]*df_n.shape[0])
    results = []
    for i in range(1,len(grp_norm)+1):
        # Whole components
        if (len(grp_norm)//i)>=2:
            df_a = pd.concat([df_n[grp_norm[0:i]].rename(columns={_i:_j for _j,_i in enumerate(grp_norm[0:i])})==df_n[grp_norm[j:j+i]].rename(columns={_i:_j for _j,_i in enumerate(grp_norm[j:j+i])}) for j in range(i,len(grp_norm)-len(grp_norm)%i,i)],axis=1)
        else:
            df_a = pd.DataFrame()
        # Partial component
        if len(grp_norm)%i:
            df_b = df_n[grp_norm[0:(len(grp_norm)%i)]].rename(columns={_i:_j for _j,_i in enumerate(grp_norm[0:(len(grp_norm)%i)])})==(df_n[grp_norm[-(len(grp_norm)%i):]].rename(columns={_i:_j for _j,_i in enumerate(grp_norm[-(len(grp_norm)%i):])}))
            df_a = pd.concat([df_a,df_b],axis=1)
        if substitution:
            count = len(grp_norm)-1-i
        else:
            count = len(grp_norm)-i
        df_c = df_a.sum(axis=1)>=count
        results.append(df_c.mask(df_c,i).mask(df_c==False,len(grp_norm)))
    return pd.concat(results,axis=1).min(axis=1)

def rotation_max_eval_figure(dfs,titles=[],filepath=''):
    fig,axs = plt.subplots(1,len(dfs),gridspec_kw={'wspace': 0.05, 'hspace': 0.05})
    for pos,df in enumerate(dfs):
        vs = df['rot_size'].drop_duplicates().values
        colors_ls = ['#e41a1c','#377eb8','#4daf4a','#984ea3','#ff7f00','#c9c92a','#a65628','#f781bf']
        colors ={(v):colors_ls[c%len(colors_ls)] for c,v in enumerate(vs)}
        hatches_ls = [None, r'//\\', '..']
        hatches  = {(v):hatches_ls[c//len(colors_ls)] for c,v in enumerate(vs)}
        df_g = df.sort_values(['pos','rot_size'],ascending=(True,False)).reset_index(drop=True)
        df_g['cumarea'] = df_g.groupby('pos').apply(lambda x: x.sort_values('rot_size',ascending=False)['area'].cumsum()).reset_index(drop=True)
        max_y = max(df_g['cumarea'])
        df_v = df_g.pivot(index='rot_size',columns='pos',values='area').sort_index(ascending=False)
        df_v = df_v.fillna(0)
        if len(dfs)==1:
            ax=axs
        else:
            ax = axs[pos]
        data = df_v.values
        categories = df_v.columns
        # Plot each segment as a bar, stacking them cumulatively
        for i in range(data.shape[0]):
            ax.bar(
                categories,
                data[i],
                bottom=np.sum(data[:i], axis=0),
                color=colors[df_v.index[i]],  # Use colors based on index
                hatch=hatches[df_v.index[i]], # use hatches based on index
                label=df_v.index[i]
            )        
        # ax.stackplot(df_v.columns,df_v,baseline='zero',colors=[colors[i] for i in df_v.index])
        ax.set_ylim(bottom=0,top=max_y)
        ax.spines['top'].set_visible(False)
        ax.spines['right'].set_visible(False)
        ax.spines['left'].set_visible(False)
        ax.spines['bottom'].set_visible(False)
        ax.set_title(titles[pos])
        # ax.tick_params(axis='x', rotation=-90)
        ax.set_xlabel(f"Length of Sequence")
        if pos == 0:
            ax.set_ylabel('Area Covered by Single Rotation (Hectares)')
        else: 
            ax.set_yticklabels([])
        if pos == len(dfs)-1:
            max_rot = max(max(df['rot_size']) for df in dfs) 
            ls_pos = [(1+i)/(max_rot+1)*max_y for i in range(max_rot)]
            for v,pos in zip(range(max_rot,0,-1),ls_pos):
                ax.text(df_v.columns[-1]+0.5, pos, f'{"T" if v==-1 else v}',verticalalignment='center',color=colors_ls[(v-1)%len(colors_ls)])
            ax2 = ax.twinx()
            ax2.set_yticklabels([])
            ax2.set_yticks([])
            ax2.spines['top'].set_visible(False)
            ax2.spines['right'].set_visible(False)
            ax2.spines['left'].set_visible(False)
            ax2.spines['bottom'].set_visible(False)
            ax2.set_ylabel('Rotation Size (colors)')
    plt.savefig(filepath,dpi=300)
    plt.close()
    return