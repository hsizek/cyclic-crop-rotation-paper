import geopandas as gpd
import geoplot as gplt
from matplotlib import pyplot as plt, cm, colors
from matplotlib.patches import Patch

def getconusData():
    fileloc='Plot/US-counties.geojson'
    try:
        geoData = gpd.read_file(fileloc)
    except:
        geoData = gpd.read_file('https://raw.githubusercontent.com/holtzy/The-Python-Graph-Gallery/master/static/data/US-counties.geojson')
        geoData.to_file(fileloc, driver="GeoJSON")
    # Make sure the "id" column is an integer
    geoData.id = geoData.id.astype(str).astype(int)
    # Remove Alaska, Hawaii and Puerto Rico.
    stateToRemove = ['02', '15', '72']
    geoData = geoData[~geoData.STATE.isin(stateToRemove)]
    geoData = geoData.astype({i:int for i in ['COUNTY','STATE']})
    return geoData

def countrymap(df,value='',county='countyfips',state='statefips',vmin=0,vmax=1,title='',filepath='',cmap='viridis',color_label=''):
    geoData=getconusData()
    states = geoData.dissolve(by='STATE')
    if county=='':
        geoData = geoData.merge(df,how='left',left_on=['STATE'],right_on=[state])
    else:
        geoData = geoData.merge(df,how='left',left_on=['COUNTY','STATE'],right_on=[county,state])    
    fig,ax = plt.subplots(ncols=1,nrows=1)
    fig.set_size_inches(6.4,3.1)
    gyt= geoData.plot(ax=ax,
        column=value,
        missing_kwds={'color': 'lightgrey'},
        vmin=vmin,
        vmax=vmax,
        cmap=cmap,
    )
    base = states.plot(ax=ax,edgecolor='black',facecolor='none')
    ax.get_xaxis().set_visible(False)
    ax.get_yaxis().set_visible(False)
    for i in ax.spines:
        ax.spines[i].set_visible(False)
    fig.subplots_adjust(left=0.05,right=0.86)
    cbar_ax = fig.add_axes([0.78,0.14,0.03,0.7])
    fig.text(0.88,0.5,color_label,rotation='vertical',ha='center',va='center')
    fig.colorbar(cm.ScalarMappable(norm=colors.Normalize(vmin=vmin,vmax=vmax),cmap=cmap),cax=cbar_ax,cmap=cmap)
    if title:
        fig.suptitle(title)
    if '.png' in filepath:
        plt.savefig(filepath,dpi=400)
    else:
        plt.savefig(filepath)
    plt.close()
    return

def countrymap_cat(df,value='',county='countyfips',state='statefips',filepath='',filepathlegend='',title='',colors='color',legend_filepath=''):
    geoData=getconusData()
    states = geoData.dissolve(by='STATE')
    geoData = geoData.merge(df,how='left',left_on=['COUNTY','STATE'],right_on=[county,state])
    geoData[colors]= geoData[colors].fillna('lightgrey')
    ## Separate out figure and legend into two different files
    fig,ax = plt.subplots()
    fig.set_size_inches(6.4,3.6)
    gyt= geoData.plot(ax=ax,
        # column=value,
        categorical=True,
        # legend=True,
        color = geoData[colors],
        # cmap='tab20',
        missing_kwds={'color': 'lightgrey'},
    )
    base = states.plot(ax=ax,edgecolor='black',facecolor='none')
    handles, labels = ax.get_legend_handles_labels()
    if value != '':
        hl = sorted([(str(i),j) for i,j in geoData[[value,colors]].drop_duplicates().iloc()], key = lambda x: x[0])
        legend_elements = [Patch(facecolor=j, label=i) for i,j in hl]
    ax.get_xaxis().set_visible(False)
    ax.get_yaxis().set_visible(False)
    for i in ax.spines:
        ax.spines[i].set_visible(False)
    fig.suptitle(title)
    fig.savefig(filepath,dpi=400)
    # Save Legend
    if legend_filepath:
        fig_leg = plt.figure()
        fig_leg.add_subplot(111)
        plt.axis('off')
        fig_leg.legend(*ax.get_legend_handles_labels(),
                        loc='center',handles=legend_elements, 
                        ncol=2, fontsize=12)
        fig_leg.savefig(legend_filepath,dpi=400)
    # Save Figure
    plt.close()
    ##
    return