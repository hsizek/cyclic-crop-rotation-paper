import pandas as pd
import os
from utils.helpers import parallel_general
from cyclic_crop_rotation import greedy_set_cover,longest_repetition_cover,first_observed_cover,post_selection,get_valid_blocks,block2token,token2standardtoken

def next_rotation(rotation):
    if rotation[1]==-1:
        return rotation
    return (rotation[0],(rotation[1]+1)%len(rotation[0]))
def next_crop(rotation):
    return rotation[0][(rotation[1]+1)%len(rotation[0])]

def algorithm_dict(seq,rot_tuples):
    '''
    For a given sequence, runs all combinations of algorithms, rotation ranges, and if full repeats are required.
    Inputs:
        seq: (list) the input sequence
        rot_tuples: [(algorithm,max_rot,repeats)]
            algorithms: 'GR','FO','RP' the algorithms that will be used
            max_rot (int):  the maximum rotation length to be sampled.
            repeats (bool):  if repeats are required or not.
    Output:
        list of runs, where each entry in the dictionary contains:
            algorithm: the algorithm used
            repeat: if a single full repeat was required for all rotations
            max_rot: the value for the maximum rotation length allowed
            seq: the initial sequence
            rot_seq: the rotation sequence produced 

    '''
    seq = [int(i) for i in seq]
    ls = [] 
    dt = {}
    for algorithm,max_rot,repeat in rot_tuples:
        if (max_rot,repeat) in dt:
            dt[(max_rot,repeat)].append(algorithm)
        else: dt[(max_rot,repeat)]=[algorithm]
    for max_rot,repeat in dt.keys():
        df = get_valid_blocks(seq,max_rot_size=max_rot,repeat=repeat)
        for algorithm in dt[(max_rot,repeat)]:
            if algorithm=='FO':
                seq1 = block2token(seq,post_selection(first_observed_cover(df)))
            elif algorithm=='GR':
                seq1 = block2token(seq,post_selection(greedy_set_cover(df)))
            elif algorithm =='RP':
                seq1 = block2token(seq,post_selection(longest_repetition_cover(df)))
            else:
                raise NameError('Did you want to make a new selection algorithm?')
                # ADD in new algorithms above this point.
            ls.append({'algorithm':algorithm,
                    'repeat':repeat,
                    'max_rot':max_rot,
                    'seq':tuple(seq),
                    'rot_seq':seq1,
                    })
    return ls

def rotation_table(df,grp,rot_tuples,num_cores=0):
    saves = []
    for tup in rot_tuples:
        savefile = f'data/Sequences/{len(grp)}/Rotation_{tup[0]}_{tup[1]}_{tup[2]}.pickle'
        savedir = f'data/Sequences/{len(grp)}'
        if not os.path.exists(savedir):
            os.makedirs(savedir)
        grp_norm = [f'N{i:02}' for i in range(len(grp))]
        grp_alg = [f'{i}_rot' for i in grp_norm]
        try:
            df_save = pd.read_pickle(savefile)
        except:
            # Can't read the past state 
            df_save= pd.DataFrame(columns=grp_norm+grp_alg+['algorithm','repeat','max_rot'])
            df_save[grp_norm] = df[grp]
            df_save['algorithm'] = tup[0]
            df_save['max_rot']=tup[1]
            df_save['repeat']=tup[2]
            df_save = df_save.set_index(grp_norm)
        saves.append(df_save)
    df_save = pd.concat(saves)
    df_algs = pd.merge(df.set_index(grp),df_save,left_index=True,right_index=True,how='left')
    df_todo = df_algs[pd.isna(df_algs[grp_alg[0]])].reset_index()[grp].drop_duplicates()
    rot_tuples_todo = list(df_algs[pd.isna(df_algs[grp_alg[0]])][['algorithm','max_rot','repeat']].drop_duplicates().to_records(index=False))
    grp_rot = [f'{i}_rot' for i in grp]
    if df_todo.shape[0]!=0:
        df_todo['algs']=parallel_general(df_todo,algorithm_dict,rot_tuples=rot_tuples_todo,num_cores=num_cores)
        df_todo = pd.DataFrame.from_records(df_todo['algs'].explode('algs'))
        df_todo[grp]=pd.DataFrame(df_todo['seq'].tolist(),index=df_todo.index)
        df_todo[grp_rot]=pd.DataFrame(df_todo['rot_seq'].tolist(),index=df_todo.index)
        df_todo[grp_rot] = df_todo[grp_rot].applymap(token2standardtoken)
        df_todo = df_todo.set_index(grp)[grp_alg+['algorithm','repeat','max_rot']]
        df_merge = pd.concat([df_save[pd.notna(df_save[grp_rot]).any(axis=1)],df_todo])
        for tup,df_g in df_merge.groupby(['algorithm','max_rot','repeat']):
            savefile = f'data/Sequences/{len(grp)}/Rotation_{tup[0]}_{tup[1]}_{tup[2]}.pickle'
            df_c = df_g.copy().drop_duplicates()
            df_c = df_c.astype('category')
            df_c.to_pickle(savefile)
        df_algs = pd.merge(df,df_merge,left_on=grp,right_index=True) 
    else:
        df_algs = df_algs.reset_index()
    return df_algs,grp_rot
