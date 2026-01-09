import pandas as pd
import yaml
import subprocess
import os   
from typing import Dict
import asyncio
from concurrent.futures import ProcessPoolExecutor 
from functools import partial
import polars as pl
import json
from pathlib import Path
from os.path import join
import logging
from rdkit.Chem import CanonSmiles
logger = logging.getLogger(__name__)

def subp(index:int, config: Dict, num_gpus: int, project_dir: str, json_dir: str):
    '''Subprocess of boltz for one data point
    
    Parameters
    ----------
    index: int
        index of data
    data: dict
        config used in yaml file
    num_gpus: int
        number of availabe GPUs (default: 4)
    '''
    gpu_index = index % num_gpus
    env = os.environ.copy()
    # Define GPU to be used
    env["CUDA_VISIBLE_DEVICES"] = str(gpu_index)
    
    # Write the data to a YAML file named affinity_1.yaml, affinity_2.yaml, etc.
    yamlFilePath = join(project_dir,f'affinity_{gpu_index}.yaml')

    with open(yamlFilePath, 'w') as yamlfile:
        yaml.dump(config, yamlfile, default_flow_style=False)

    # run boltz2 with created yaml
    subprocess.run(['boltz', 'predict', yamlFilePath, 
                        '--use_msa_server',
                         '--override', 
                        '--cache', './cache/',
                        '--out_dir', project_dir],
                   env=env)
        
    result_file = f'{project_dir}/boltz_results_affinity_{gpu_index}/predictions/affinity_{gpu_index}/affinity_affinity_{gpu_index}.json'
    if os.path.exists(result_file):
        os.rename(result_file, join(json_dir,f'{index}.json'))
    else:
        logger.warning('file does not exist.')
        
    print(f'row {index} completed')

def canonicalize(smiles:str):
    try:
        smiles = CanonSmiles(smiles)
        return smiles
    except:
        return smiles
    
def get_config(smiles: str, sequence:str):
    '''
    Define the config structure for the YAML file'''
    
    config = {
        'version': 1,
        'sequences': [
            {'protein': {'id': 'A', 'sequence': sequence}},
            {'ligand': {'id': 'B', 'smiles': smiles}}
        ],
        'properties': [
            {'affinity': {'binder': 'B'}}
        ]
    }
    return config
        
async def batch_run(filepath: str, json_dir: str) -> None:
    '''Run boltz along 4 GPUs
    
    Parameters
    ----------
    
    filepath: str
        path of file with columns sequence and smiles
        
    project_dir: str
        
    '''
    
    project_dir = os.path.dirname(json_dir)
    
    # Maximum gpu num: 4
    num_gpus = 4
    # Read the tab-separated CSV file into a DataFrame
    df = pd.read_csv(filepath)
    loop = asyncio.get_running_loop()

    if not os.path.exists(project_dir):
        os.mkdir(project_dir)
    
    if not os.path.exists(json_dir):
        os.mkdir(json_dir)    

    with ProcessPoolExecutor(max_workers=num_gpus) as pool:
        tasks = []
        # Iterate over each row in the DataFrame
        for index, row in df.iterrows():
            sequence = row['sequence']  # Extract the protein sequence
            smiles = canonicalize(row['smiles'])      # Extract the ligand SMILES
            
            # Define the config structure for the YAML file
            config = get_config(smiles, sequence)
            
            func = partial(subp,index,config,num_gpus,project_dir,json_dir) # pass parameters to function subp without calling it
            tasks.append(loop.run_in_executor(pool, func)) # call function subp in executor assigned 
        await asyncio.gather(*tasks)
        
def combine_result(filepath: str, json_dir: str):
    """
        Combine the boltz json result, and save to a new csv file
        
        Parameters
        ----------
        filename: str
            The name of the input file
        
        json_dir: str
            The directory storing boltz result

    """
    assert os.path.exists(json_dir)
    
    filename = Path(filepath).stem
    # lendir = len(os.listdir(json_dir))
    project_dir = os.path.dirname(json_dir)
    smi_df = pl.read_csv(filepath, encoding='utf-8')
    data_l = []
    
    # load json file and append to a list of dict
    for i in range(smi_df.shape[0]):
        try:
            with open(join(json_dir,f'{i}.json')) as f:
                data = json.load(f)
        except:
            data = {}
            
        data_l.append(data)
            
    # convert the list of dict into dataframe
    df = pl.from_dicts(data_l)
    
    # concat smi_df with boltz result
    df = pl.concat([smi_df,df],how='horizontal')
    
    try:
        finalFilePath = join(project_dir,f'{filename}_boltz_result.csv')
        df.write_csv(finalFilePath)
        print(f"Result file is saved at {finalFilePath}")
    except:
        logger.warning(f'Fail to output CSV file')

if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser()
    
    parser.add_argument('filepath',
                        type=str,
                        help='csv file path with columns smiles and sequence')
    parser.add_argument('--output-csv-only','-o',
                        action='store_true',
                        help='jump to output csv file if boltz result has been generated')
            
    args = parser.parse_args()
    filepath = args.filepath
    filename = Path(filepath).stem
    outputcsv_only = args.output_csv_only
    project_dir = f'{filename}_boltz_result'
    json_dir = join(project_dir,'json_result')
    try:
        # run boltz
        if not outputcsv_only:
            asyncio.run(batch_run(filepath,json_dir))
            
        # combine result and save it as csv file
        combine_result(filepath,json_dir) 
    except KeyboardInterrupt as e:
        print(e)
    finally:
        for f in os.listdir(project_dir):
            _, ext = os.path.splitext(f)
            if '.yaml' == ext:
                os.remove(join(project_dir,f))
        
