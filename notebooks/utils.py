import sys
sys.path.append('../src/files')
sys.path.append('../src/')

import pandas as pd 
import numpy as np 
import os
from bbduk import bbduk_load
from coverm import coverm_load, coverm_group, coverm_filter
from bbmap import bbmap_load_summary, bbmap_load
from genbank import GenBankFile
from fasta import FASTAFile, fasta_get_sequence, fasta_get_ids
import matplotlib.pyplot as plt 
import seaborn as sns
import glob 
import matplotlib.colors
import subprocess
from Bio.Seq import Seq
import re
from scipy.stats import norm

from matplotlib.colors import Normalize
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.colors import LinearSegmentedColormap, to_hex

reverse_complement = lambda seq : str(Seq(seq).reverse_complement())

PLOT_SAMPLE_ID_MAP = dict()
PLOT_SAMPLE_ID_MAP['ch4_bottom_2024'] = r'CH$_4$ 2024 bottom'
PLOT_SAMPLE_ID_MAP['ch4_bottom_2025'] = r'CH$_4$ 2025 bottom'
PLOT_SAMPLE_ID_MAP['ch4_middle_2025'] = r'CH$_4$ 2025 middle'
PLOT_SAMPLE_ID_MAP['ch4_top_2025'] = r'CH$_4$ 2025 top'
PLOT_SAMPLE_ID_MAP['no3_bottom_2024'] = r'NO$_3^-$ 2024 bottom'
PLOT_SAMPLE_ID_MAP['no3_middle_2024'] = r'NO$_3^-$ 2024 middle'
PLOT_SAMPLE_ID_MAP['no3_top_2024'] = r'NO$_3^-$ 2024 top'
PLOT_SAMPLE_ID_MAP['no3_bottom_2025'] = r'NO$_3^-$ 2025 bottom'
PLOT_SAMPLE_ID_MAP['no3_middle_2025'] = r'NO$_3^-$ 2025 middle'
PLOT_SAMPLE_ID_MAP['no3_top_2025'] = r'NO$_3^-$ 2025 top'

PLOT_LOCATION_MAP = dict()
PLOT_LOCATION_MAP['ch4_bottom'] = r'CH$_4$ bottom'
PLOT_LOCATION_MAP['ch4_top'] = r'CH$_4$ top'
PLOT_LOCATION_MAP['ch4_middle'] = r'CH$_4$ middle'
PLOT_LOCATION_MAP['no3_bottom'] = r'NO$_3^-$ bottom'
PLOT_LOCATION_MAP['no3_middle'] = r'NO$_3^-$ middle'
PLOT_LOCATION_MAP['no3_top'] = r'NO$_3^-$ top'

is_mp = lambda df : df.genome_id.str.contains('mp_', regex=True)
is_bioreactor = lambda df : ~df.sample_id.str.startswith('env')

LIBRARY_SIZES = bbduk_load('../data/bbduk').library_size.to_dict()
READ_LENGTH = 150

GENOME_SIZES = dict()
for path in glob.glob('../data/genomes/*fasta'):
    genome_id = os.path.basename(path).replace('.fasta', '')
    if genome_id == 'all':
        continue
    fasta_df = FASTAFile().from_file(path).to_df()
    GENOME_SIZES[genome_id] = fasta_df.seq.apply(len).sum()


cmap_blues = LinearSegmentedColormap.from_list('blues', ['lightgray', 'steelblue', 'midnightblue'])
cmap_browns = LinearSegmentedColormap.from_list('browns', ['lightgray', 'darkkhaki', 'sienna'])

cmap_white_to_blue = LinearSegmentedColormap.from_list('blues', ['white', 'steelblue'])
cmap_grays = LinearSegmentedColormap.from_list('grays', ['lightgray', 'gray'])
cmap_greens = LinearSegmentedColormap.from_list('greens', ["#8FBC8F", "#2E8B57"])
cmap_green_blue = LinearSegmentedColormap.from_list('greens', ['darkseagreen', 'lightgray', 'steelblue'])
cmap_green_brown_blue = LinearSegmentedColormap.from_list('green_brown_blue', ['darkseagreen', 'darkkhaki', 'sienna', 'steelblue'])

def load_blast(path):
    # blast_fields = 'qseqid sseqid pident length evalue bitscore qstart qend sstart send'.split()
    blast_fields = ['query_gene_id', 'subject_gene_id', 'percent_identity', 'length', 'e_value', 'bit_score', 'query_start', 'query_end', 'subject_start', 'subject_end']
    df = pd.read_csv(path, sep='\t', header=None, names=blast_fields)
    return df


def _clean_product(product:str):
    # original_product = product
    product = re.sub(r'[a-z]{3}:[^\s]+' , '', product) # Don't remember what exactly this is replacing. 
    product = re.sub(r'\(EC.*' , '', product)
    product = re.sub(r'\{EC.*' , '', product)
    product = re.sub(';', '', product)
    product = product.replace('PREDICTED: LOW QUALITY PROTEIN:', '')
    product = re.sub(r'\b\w*_\w*\b', '', product) # The \b character represents a word boundary. Removes any word with underscores.
    # product = re.sub(r'\b\w*=\w*\b', '', product) # The \b character represents a word boundary.
    product = re.sub(r'\s*\S*=\S*.*$', '', product) # Remove any word with an equal sign and all words after it. 
    if ('Tax' in product) or ('Uncharacterized protein' in product):
        return 'hypothetical protein'
    product = product.strip()
    if len(product) < 2:
        # print(f'_clean_product: Replacing {original_product} with "hypothetical protein"')
        return 'hypothetical protein'
    # product = product[0].lower() + product[1:]

    return product.strip()



def load_annotations(data_dir:str='../data/annotations', as_df:bool=False):
    df = [GenBankFile.from_file(path).to_df().assign(genome_id=os.path.basename(path).replace('.gbk', '')) for path in glob.glob(os.path.join(data_dir, '*'))]
    df = pd.concat(df).reset_index()
    df['gene_id'] = [f'{row.genome_id}.{row.gene_id}' for row in df.itertuples()]
    df['product'] = [_clean_product(product) for product in df['product']]
    if as_df:
        return df
    return df.set_index('gene_id')['product'].to_dict()


reads_path_pattern = r'/groups/banfield/sequences/2024/SR-VP_07_25_2022_A1_110cm_MG/raw.d/SR-VP_07_25_2022_A1_110cm_MG_trim_clean.PE.1.fastq.gz'

def rename_sample_ids(df:pd.DataFrame, sample_metadata_df:pd.DataFrame=None):
    '''Map the nice sample names to the messy ggKbase sample names.'''
    conditions, categories = list(), list()
    for row in sample_metadata_df[~sample_metadata_df.ggkbase_sample_id.isnull()].itertuples():
        reads_path = os.path.basename(row.reads_path) if (row.reads_path != 'none') else os.path.basename(row.forward_reads_path)
        conditions += [df.reads_path == reads_path]
        categories += [row.sample_id]
    df['sample_id'] = np.select(conditions, categories, default='none')
    return df


def load_bin_analysis(path:str, sample_id_map=dict, gene_name='rps3', drop=['SR-VP_05_06_2024_coassembly']):
    '''Bin analysis files are in an annoying format. Note that identified proteins on the same row are 99% similar, and can reasonably be assumed to be from the 
    same organism. 
    column 0 : Protein identifier in the form {gene_id} | {bin_id}. The gene ID specified here is repeated under the corresponding sample column, so this can be excluded.
    column 1 : Taxonomy, which is not very informative, as well as the confidence of the assignment.
    column 2+ : Column names are the ggKbase sample ID, and entries are of the form "{gene_id} in {bin_id} ({bin_coverage}x) with contig info - feature cnt: {num_genes} | size: {contig_length} | cov: {contig_coverage}x | gc: {contig_gc_percent}%
    '''
    df = pd.read_csv(path, sep='\t').drop(columns=drop)
    print(f'load_bin_analysis: Loaded {len(df)} entries from {path}.')
    df = df.iloc[:, 1:] # Ignore the first column.
    df = df.rename(columns={'phylogeny winner':'taxonomy'})
    df = df.rename(columns=sample_id_map)
    sample_ids = [col for col in df.columns if (col != 'taxonomy')]

    # pattern = r'(?P<ggkbase_gene_id>[^\s]+) in (?P<ggkbase_bin_id>[^\s]+) \((?P<coverage>[^x]+)x\) with contig info - (?P<contig_info>.+)'
    contig_info_pattern = r'feature cnt: (?P<num_genes>[\d]+) \| size: (?P<contig_length>[\d]+) \| cov: (?P<coverage>[^\s]+)x \| gc: (?P<gc_percent>[^\s]+)%'
    pattern = fr'(?P<ggkbase_gene_id>[^\s]+) in (?P<ggkbase_bin_id>[^\s]+) \((?P<bin_coverage>[^x]+)x\) with contig info - {contig_info_pattern}'
    
    df_ = list()    
    for i, row in df.iterrows():
        for sample_id in sample_ids:
            row_ = {'gene_id':f'{gene_name}_{i}', 'sample_id':sample_id, 'taxonomy':row['taxonomy']}
            if type(row[sample_id]) == float: # Check if the value is empty. 
                row_.update({'coverage':0, 'contig_info':None, 'ggkbase_gene_id':None}) 
            else:
                row_.update(re.search(pattern, row[sample_id]).groupdict())
            df_.append(row_)
    df_ = pd.DataFrame(df_)
    df_['coverage'] = df_['coverage'].astype(float)
    gene_id_map = df_.set_index('ggkbase_gene_id').gene_id.to_dict() # Map of original IDs to new ones.
    return df_, gene_id_map


# def binomial_rate_test(df, genome_id:str='mp_18', sample_ids=['no3_top_2024_metat', 'no3_top_2025_metat'], rho:float=0.5, min_read_count:int=100):
#     assert sample_ids[0] in df.sample_id.unique(), f'binomial_rate_test: Sample {sample_ids[0]} is not in the DataFrame.'
#     assert sample_ids[1] in df.sample_id.unique(), f'binomial_rate_test: Sample {sample_ids[1]} is not in the DataFrame.'
#     x = [df[(df.sample_id == sample_id) & (df.genome_id == genome_id)].read_count.iloc[0] for sample_id in sample_ids]
#     n = [LIBRARY_SIZES[sample_id] for sample_id in sample_ids]

#     if np.any(np.array(x) < min_read_count):
#         results = {'n0':n[0], 'n1':n[1], 'x0':x[0], 'x1':x[1], 'genome_id':genome_id}
#         return results  
    
#     r = np.log2((x[1] / n[1]) / (x[0] / n[0]))
#     z = r / np.sqrt(1/x[0] + 1/x[1] + 2 * rho)
#     p = 2 * norm.sf(abs(z))
#     results = {'r':r, 'p':p, 'statistic':z, 'n0':n[0], 'n1':n[1], 'x0':x[0], 'x1':x[1], 'genome_id':genome_id}
#     # results['c1'] = np.log((1e6 * x[1] / n[1]))
#     # results['c0'] = np.log((1e6 * x[0] / n[0]))
#     results['c1'] = (1e6 * x[1] / n[1])
#     results['c0'] = (1e6 * x[0] / n[0])
#     return results

