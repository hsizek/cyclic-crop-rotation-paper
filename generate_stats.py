import pandas as pd
from utils.config import GetConfig,GetConfigItem
from paperstats.field_count import Mean_CSB_Field_Counts,Yan_Roy_Field_Counts,Mean_CSB_Sequence_Count,Yan_Roy_Sequence_Count
from paperstats.rotation_similarity import Consistency_Table


def main():
    
    # Get CSB File dictionary
    config = GetConfig()
    out_file = GetConfigItem(config,'data','stats_file')
    dict_stats = {}
    # CSB general stats for methods
    stat= '/Method/CSB/MeanFieldCountMillion'
    dict_stats[stat] = f"{Mean_CSB_Field_Counts(area=False,exclude_NCLD=False)/1000000:.2f}"
    stat= '/Method/CSB/MeanFieldxNCLDCountMillion'
    dict_stats[stat] = f"{Mean_CSB_Field_Counts(area=False,exclude_NCLD=True)/1000000:.2f}"
    stat= '/Method/CSB/MeanFieldAreaHectaresMillion'
    dict_stats[stat] = f"{Mean_CSB_Field_Counts(area=True,exclude_NCLD=False)/1000000:.2f}"
    stat= '/Method/CSB/MeanFieldxNCLDAreaHectaresMillion'
    dict_stats[stat] = f"{Mean_CSB_Field_Counts(area=True,exclude_NCLD=True)/1000000:.2f}"
    stat = '/Method/CSB/MeanSequenceCountMillion'
    dict_stats[stat] = f"{Mean_CSB_Sequence_Count()/1000000:.2f}"
    # YR general stats for methods    
    stat = '/Method/YR/FieldCountMillion'
    dict_stats[stat] = f"{Yan_Roy_Field_Counts(area=False,exclude_NCLD=False)/1000000:.2f}"
    stat = '/Method/YR/FieldxNCLDCountMillion'
    dict_stats[stat] = f"{Yan_Roy_Field_Counts(area=False,exclude_NCLD=True)/1000000:.2f}"
    stat = '/Method/YR/FieldAreaHectareMillion'
    dict_stats[stat] = f"{Yan_Roy_Field_Counts(area=True,exclude_NCLD=False)/1000000:.2f}"
    stat = '/Method/YR/FieldxNCLDAreaHectareMillion'
    dict_stats[stat] = f"{Yan_Roy_Field_Counts(area=True,exclude_NCLD=True)/1000000:.2f}" 
    stat = '/Method/YR/SequenceCountMillion'
    dict_stats[stat]= f"{Yan_Roy_Sequence_Count(exclude_NCLD=True)/1000000:.2f}"
    # For the consistency table
    stat_ls = [(f'/Results/CR/Table/Rot{rot}Rep{"T" if repeat else "F"}{agg}',rot,repeat,agg) for rot in range(2,5) 
            for repeat in (True,False)
            for agg in ('Seq','Count','Area')]
    df = Consistency_Table(area='Shape_Area')
    df_stat = pd.DataFrame(stat_ls,columns=['stat','max_rot','repeat','agg'])
    df = pd.merge(df,df_stat,on=['max_rot','repeat','agg'])
    for k,v in df[['stat','value']].to_records(index=False):
        if 'Seq' in k:
            dict_stats[k]=f'{int(v)}'
        else:
            dict_stats[k]=f'{v*100:.1f}'
    # Replace old content with new content
    lines = ['\\pgfkeys{']
    for k,v in dict_stats.items():
        lines.append(f'{k}/.initial={v},\n')
    lines.append('}')
    with open(out_file,'w') as f:
        for l in lines:
            f.write(l)

if "__main__" in __name__:
    main()