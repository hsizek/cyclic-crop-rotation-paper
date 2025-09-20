import os
import configparser
from ast import literal_eval

def GetConfig(config_arg='default'):
    config_dir = f'{os.getcwd()}/config'

    if config_arg == 'default':
        config_file = f'{config_dir}/config_default.ini'
    else:
        config_file = f'{config_dir}/{config_arg}'   
 
    config = configparser.ConfigParser()
    config.read(config_file)
    return config 

def GetConfigItem(config,*args):
    for i in args:
        config = config[i]
    if args in [('data','seq_YR_files'),('data','seq_YR_names'),
                ('data','seq_CSB_files'),('data','seq_CSB_names'),
                ('Parameters','crop_class')]:
        return literal_eval(config)
    return config
