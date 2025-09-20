from functools import partial
import multiprocessing
import pandas as pd

def chunk_general(chunk,func,*args,**kwargs):
    lambda_alg = lambda row: func(row,*args,**kwargs)
    return chunk.apply(lambda_alg,axis=1)
def parallel_general(df,func,num_cores=0,*args,**kwargs):
    if num_cores == 0: 
        num_cores = multiprocessing.cpu_count()-1
        if num_cores==0: num_cores=1
        if df.shape[0]<1000: num_cores=1
    chunk_size = len(df) // num_cores
    chunks = [df[i:i + chunk_size] for i in range(0, len(df), chunk_size)]
    if num_cores==1:
        results = [chunk_general(chunks[0],func=func,*args,**kwargs)]
    else:
        with multiprocessing.Pool(num_cores) as pool:
            results = pool.map(partial(chunk_general,func=func,*args,**kwargs), chunks)
    return pd.concat(results)

def parallel_function(df,func,num_cores=0,*args,**kwargs):
    if num_cores == 0: 
        num_cores = multiprocessing.cpu_count()-1
        if num_cores==0: num_cores=1
        if df.shape[0]<1000: num_cores=1
    chunk_size = len(df) // num_cores
    chunks = [df[i:i + chunk_size] for i in range(0, len(df), chunk_size)]
    if num_cores==1:
        results = [func(chunks[0],*args,**kwargs)]
    else:
        with multiprocessing.Pool(num_cores) as pool:
            results = pool.map(partial(func,*args,**kwargs), chunks)
    return pd.concat(results)