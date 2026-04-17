import glob 
import pandas as pd 
import numpy as np 
import os 
import re 

# variance: Coverage variance, which is a statistical measure of how uneven the read depth is across a contig or genome.
# trimmed_mean: Trimmed mean coverage per contig, which is essentially the mean depth after removing the lowest and highest 10% of per-base coverage values.
#   Read depth is defined per nucleotide base. 
# rpkm: Reads per kb per million mapped reads.
# tpm: TPM-normalized coverage, which is the RPKM for a specific contig divided by the sum of all RPKM. This controls for both contig length and sequencing depth. 

def coverm_filter(coverm_df:pd.DataFrame, max_cv:float=2):
    # Best way to flag problematic coverage patterns per contig is if coefficient of variation (standard deviation divided by mean coverage) is much larger than one.
    coverm_df['cv'] = np.where(coverm_df.trimmed_mean > 0, np.sqrt(coverm_df.variance) / coverm_df['trimmed_mean'], 0)
    mask = coverm_df.cv > max_cv # Mask contigs which have very uneven coverage (likely mapping artifacts). https://tbb.bio.uu.nl/bvd/MGX_Workshop_2023_26_04.pdf
    print(f'coverm_filter: {mask.sum()} out of {len(coverm_df)} contigs in the DataFrame fail the filter.')
    coverm_df['trimmed_mean'] = np.where(mask, 0, coverm_df.trimmed_mean) 
    coverm_df['covered_bases'] = np.where(mask, 0, coverm_df.covered_bases) 
    coverm_df['read_count'] = np.where(mask, 0, coverm_df.read_count) 
    return coverm_df


def _coverm_group_variance(df:pd.DataFrame):
    '''Computing the grouped variance is slightly more involved. Applying the law of total variance, we have Var(X) = E[Var(X|i)] + Var(E[X|i]).
    In other words, the variance across the entire genome is equal to the expected value of the variance within each contig, with the variance in the 
    expected value of intra-contig variance.'''
    mu = (df.length * df.trimmed_mean).sum() / df.length.sum() # Compute the weighted mean coverage across all contigs. 
    var = (df.length * df.variance).sum() # Compute the total intra-contig variance.
    var += (df.length * (df.trimmed_mean - mu)**2).sum() # Compute the variance in the expected coverages between contigs, again weighted by length. 
    var = var / df.length.sum()
    return var 


def _coverm_group_trimmed_mean(df:pd.DataFrame):
    '''Combine the trimmed mean across all contigs in a single genome. This is basically just a weighted average of the coverage
    across contigs.'''
    return (df.length * df.trimmed_mean).sum() / df.length.sum()


def coverm_group(coverm_df:pd.DataFrame):
    '''Group the contig-level information into genome-level information.'''
    df = coverm_df[['sample_id', 'genome_id']].drop_duplicates().copy().set_index(['sample_id', 'genome_id'])
    df['length'] = coverm_df.groupby(['sample_id', 'genome_id']).length.sum()
    df['trimmed_mean'] = coverm_df.groupby(['sample_id', 'genome_id']).apply(_coverm_group_trimmed_mean, include_groups=False).reindex(df.index)
    assert df.trimmed_mean.isnull().sum() == 0, 'coverm_group: There should not be any NaNs in the trimmed mean column. '
    df['read_count'] = coverm_df.groupby(['sample_id', 'genome_id']).read_count.sum()
    df['variance'] = coverm_df.groupby(['sample_id', 'genome_id']).apply(_coverm_group_variance, include_groups=False).reindex(df.index)
    df['covered_bases'] = coverm_df.groupby(['sample_id', 'genome_id']).covered_bases.sum()
    return df.reset_index()


def coverm_load(path:str):
    '''coverm data has a column per sample and per metric. Columns are of the form {reads_path} {metric}.'''
    metrics = ['Trimmed Mean', 'Mean',  'Covered Bases', 'Variance', 'Read Count', 'RPKM', 'TPM', 'Length']
    column_pattern = r'(?P<input_file>[^\/]+)\/(?P<reads_path>\S+) (?P<metric>.+)$'
    
    df = pd.read_csv(path, sep='\t')
    df = df.rename(columns={'Contig':'contig_id'})
    df = df.melt(id_vars='contig_id', var_name='column', value_name='value').reset_index()
    df = pd.concat([df.drop(columns=['column']).copy(), df['column'].str.extract(column_pattern)], axis=1)
    df = df[df.metric.isin(metrics)].copy() # Some weirdness with duplicate columns (e.g. Mean.1) being created, not sure why. 
    df['metric'] = df['metric'].apply(lambda metric : metric.replace(' ', '_').lower())
    df = df.pivot(values='value', columns='metric', index=['contig_id', 'reads_path']).reset_index()
    df['genome_id'] = [contig_id.split('.')[0] for contig_id in df.contig_id]
    print(f'coverm_load: Loaded data for {df.genome_id.nunique()} genomes.')
    df.columns.name = ''
    return df


# def coverm_group_genomes(coverm_df:pd.DataFrame):
#     coverm_df = coverm_df.copy()
#     coverm_df['genome_size'] = coverm_df.genome_id.map(coverm_df.drop_duplicates(['contig_id']).groupby('genome_id').contig_size.sum())
#     coverm_df['contig_weight'] = coverm_df.contig_size / coverm_df.genome_size 
#     # Weight each of the columns by contig size. 
#     coverm_df['variance'] = coverm_df['variance'] * coverm_df.contig_weight 
#     coverm_df['trimmed_mean'] = coverm_df['trimmed_mean'] * coverm_df.contig_weight 
#     coverm_df['rpkm'] = coverm_df['rpkm'] * coverm_df.contig_weight 
#     agg_funcs = dict()
#     agg_funcs['variance'] = 'mean'
#     agg_funcs['mean'] = 'mean'
#     agg_funcs['trimmed_mean'] = 'mean'
#     agg_funcs['covered_bases'] = 'sum'
#     agg_funcs['read_count'] = 'sum'
#     agg_funcs['genome_size'] = 'first'
#     agg_funcs['rpkm'] = 'mean'
#     coverm_df = coverm_df.groupby(['sample_id', 'genome_id']).agg(agg_funcs).reset_index()
#     return coverm_df
