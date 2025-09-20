import pandas as pd
from matplotlib import pyplot as plt

def transitions_figure(df,grp,dt,grp_norm,filename='',area='area',column='NTok',y_axis='Number of Tokens',settings={},comparison='',cumulative=False):
    fig,ax = plt.subplots()
    off_int = 0.75/len(settings)
    off= 0.37
    vert_size = 0.04
    for k,v in dt.items():
        if k in settings:
            df_t = pd.merge(df,v,left_on=grp,right_on=grp_norm)
            if comparison:
                df_t = pd.merge(df_t,dt[comparison],on=grp_norm,suffixes=('','_C'))
                df_t['Comp'] = df_t[f'{column}_C']-df_t[column]
            else:
                df_t['Comp'] = df_t[column]
            if cumulative==True:
                df_t = df_t.sort_values(['Comp',area],ascending=[True,False])
                df_t['carea'] = df_t[area].cumsum()
                for comp,df_g in df_t.groupby('Comp'):
                    try:
                        xmin = max(df_t[df_t['Comp']==comp-1]['carea'])
                    except:
                        xmin = 0
                    xmax = max(df_g['carea'])
                    if comp==1:
                        ax.hlines(comp+off,xmin = xmin,xmax= xmax,color=settings[k]['color'],alpha=0.7,label=settings[k]['label'],lw=2)
                    else:
                        ax.hlines(comp+off,xmin = xmin,xmax= xmax,color=settings[k]['color'],alpha=0.7,lw=3)
                    ax.vlines(df_g['carea'],ymin=comp+off-vert_size,ymax=comp+off+vert_size,color=settings[k]['color'],alpha=1,lw=0.5)    
            else:
                ax.scatter(df_t[area],df_t['Comp']+off,color=settings[k]['color'],label=settings[k]['label'],marker="|",alpha=0.7,s=4)
            off= off - off_int
    ax.legend(markerscale=2,loc='upper left')
    ax.set_xlabel('Cumulative Area of Normalized Sequences (Million Hectares)' if cumulative else 'Area of Normalized Sequence (Million Hectares)')
    ax.set_ylabel(y_axis)
    if not cumulative:
        ax.set_xscale('log')
    plt.savefig(filename,dpi=400)
    plt.close()
    return