import pandas as pd 
import re
import numpy as np 
import glob 
import os 


def bbmap_load_summary(data_dir:str):
    '''Load the summaries for the metatranscriptome mapping for each genome in each sample. Expects a data_dir structure 
    where each subdirectory corresponds to a particular sample, and mapping results for each genome are written to a separate
    output file.'''
    bbmap_summary_df = list()
    sample_dirs = [path for path in glob.glob(os.path.join(data_dir, '*')) if os.path.isdir(path)]
    for sample_dir in sample_dirs:
        for path in glob.glob(f'{sample_dir}/*summary'):
            df = pd.read_csv(path, sep='\t', header=None, index_col=0, skiprows=1).transpose()
            df = df[['Unassigned_NoFeatures', 'Assigned']]
            df = df.rename(columns={'Unassigned_NoFeatures':'num_unassigned', 'Assigned':'read_count'})
            df['sample_id'] = os.path.basename(sample_dir)
            df['genome_id'] = os.path.basename(path).replace('_read_counts.tsv.summary', '')
            df = df.drop(columns=['num_unassigned']) # This column is not helpful because it is including all the reads mapped in the BAM file.
            bbmap_summary_df.append(df)
    return pd.concat(bbmap_summary_df)


def bbmap_load(data_dir:str, read_length:int=150):
    bbmap_df = list()
    for path in glob.glob(os.path.join(data_dir, '*tsv')):
        if 'summary' in path:
            continue
        df = pd.read_csv(path, sep='\t', comment='#', skiprows=2, header=None, names=['gene_id', 'contig_id', 'start', 'end', 'strand', 'length', 'read_count'])
        df['sample_id'] = os.path.basename(path).replace('_read_counts.tsv', '')
        bbmap_df.append(df)
    
    bbmap_df = pd.concat(bbmap_df).reset_index(drop=True)
    bbmap_df['genome_id'] = [gene_id.split('.')[0] for gene_id in bbmap_df.gene_id]
    bbmap_df['coverage'] = read_length * bbmap_df.read_count / bbmap_df.length
    bbmap_df['detected'] = bbmap_df.read_count > 0
    return bbmap_df
