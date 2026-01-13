import pandas as pd
import dask.dataframe as dd
import dask.bag as db
import numpy as np
import glob
import os
import matplotlib.pyplot as plt
from statistics import geometric_mean, mode
from Bio import SeqIO
import pickle as pkl
from multiprocessing import Pool, cpu_count
import argparse

def get_parser():
    parser = argparse.ArgumentParser(description="Calculate decision thresholds per VF subcategory based on search results")
    parser.add_argument('--data_mode',type=str,choices=['foldseek','mmseqs'],default='mmseqs',help='Type of search data to process')
    parser.add_argument('--input_path1',type=str,help='Path to first search results file (e.g., VFDB self-search results)',required=False)
    parser.add_argument('--input_path2',type=str,help='Path to second search results file (e.g., non-VF search results)',required=False)
    parser.add_argument('--cat_filter',action='store_true',help='Whether to filter by category when processing subcategories')
    return parser


def vfid_query_mapper(vfid_mapping):
    setb = list(SeqIO.parse('/gpfs/data/pirontilab/Students/Madu/bigdreams_dl/vfdb_fastas/VFDB_setB_pro-2.fas','fasta'))
    vfid_vfquery = {}

    # made a reverse of dictionary just b/c it'll be easier to map with
    vfquery_vfid = {}

    for rec in setb:
        i1 = rec.description.find("(VF")
        i2 = rec.description[i1:].find(') ')
        id = rec.description[i1+1:i1+i2]
        assert len(id) == 6, f"Suspicious looking VFID found:{id}"

        if id in vfid_vfquery.keys():
            vfid_vfquery[id].append(rec.id)
        else:
            vfid_vfquery[id] = [rec.id]

        vfquery_vfid[rec.id] = id

        assert id in set(vfid_mapping['VFID']), f"VFID:{id} not found in the mapping file!"
    return vfquery_vfid,vfid_vfquery

def load_combined_search_results(df_path1,df_path2,headers):
    # headers = ["query","qheader","target","theader","prob","qlen","alnlen","qstart","pident","qcov","alntmscore","qtmscore","ttmscore","lddt","bits","evalue"]
    # df_path1 = '/gpfs/data/pirontilab/Students/Madu/bigdreams_dl/vfdb_fastas/signalp_res/setb_secreted_clust/reps/chai_spacedusts_secvfs_reps/selfsearch/fs_searchres.tsv'
    # df_path2 = '/gpfs/data/pirontilab/Students/Madu/bigdreams_dl/validation_set/nonvfs_virulenthunter_protocol/foldseekdb/search/fs_searchres.tsv'
    df1 = dd.read_csv(df_path1,sep="\t",names = headers,low_memory=False).compute().reset_index(drop=True)
    df2 = dd.read_csv(df_path2,sep="\t",names = headers,low_memory=False).compute().reset_index(drop=True)
    df = pd.concat([df1,df2],ignore_index=True)

    df['target'] = df['target'].str.split('.pdb').str[0]
    df['query'] = df['query'].str.split('.pdb').str[0]
    return df

def mod_hit_labels(allvall):
    allvall.loc[(allvall['qvf_category']=='Exotoxin') & (allvall['qvf_subcategory'].isnull()),'qvf_subcategory'] = allvall.loc[(allvall['qvf_category']=='Exotoxin') & (allvall['qvf_subcategory'].isnull()),'qvf_subcategory'].fillna('unknown_Exotoxin_subcat')
    allvall.loc[(allvall['qvf_category']=='Immune modulation') & (allvall['qvf_subcategory'].isnull()),'qvf_subcategory'] = allvall.loc[(allvall['qvf_category']=='Immune modulation') & (allvall['qvf_subcategory'].isnull()),'qvf_subcategory'].fillna('unknown_IM_subcat')
    allvall.loc[(allvall['qvf_category']=='Exoenzyme') & (allvall['qvf_subcategory'].isnull()),'qvf_subcategory'] = allvall.loc[(allvall['qvf_category']=='Exoenzyme') & (allvall['qvf_subcategory'].isnull()),'qvf_subcategory'].fillna('unknown_Exoenzyme_subcat')
    allvall.loc[(allvall['qvf_category']=='Invasion') & (allvall['qvf_subcategory'].isnull()),'qvf_subcategory'] = allvall.loc[(allvall['qvf_category']=='Invasion') & (allvall['qvf_subcategory'].isnull()),'qvf_subcategory'].fillna('unknown_Invasion_subcat')

    allvall.loc[(allvall['tvf_category']=='Exotoxin') & (allvall['tvf_subcategory'].isnull()),'tvf_subcategory'] = allvall.loc[(allvall['tvf_category']=='Exotoxin') & (allvall['tvf_subcategory'].isnull()),'tvf_subcategory'].fillna('unknown_Exotoxin_subcat')
    allvall.loc[(allvall['tvf_category']=='Immune modulation') & (allvall['tvf_subcategory'].isnull()),'tvf_subcategory'] = allvall.loc[(allvall['tvf_category']=='Immune modulation') & (allvall['tvf_subcategory'].isnull()),'tvf_subcategory'].fillna('unknown_IM_subcat')
    allvall.loc[(allvall['tvf_category']=='Exoenzyme') & (allvall['tvf_subcategory'].isnull()),'tvf_subcategory'] = allvall.loc[(allvall['tvf_category']=='Exoenzyme') & (allvall['tvf_subcategory'].isnull()),'tvf_subcategory'].fillna('unknown_Exoenzyme_subcat')
    allvall.loc[(allvall['tvf_category']=='Invasion') & (allvall['tvf_subcategory'].isnull()),'tvf_subcategory'] = allvall.loc[(allvall['tvf_category']=='Invasion') & (allvall['tvf_subcategory'].isnull()),'tvf_subcategory'].fillna('unknown_Invasion_subcat')

    classes_to_skip = ['Others','Antimicrobial activity/Competitive advantage','Stress survival','Biofilm']
    allvall = allvall[~allvall['qvf_category'].isin(classes_to_skip)]
    allvall = allvall[~allvall['tvf_category'].isin(classes_to_skip)]

    allvall.fillna(value='non_vf',inplace=True)

    mask_qcat = allvall['qvf_category'] == 'Effector delivery system' # remove space in vf cat name
    allvall.loc[mask_qcat,'qvf_category'] = allvall.loc[mask_qcat,'qvf_subcategory']

    mask_tcat = allvall['tvf_category'] == 'Effector delivery system'
    allvall.loc[mask_tcat,'tvf_category'] = allvall.loc[mask_tcat,'tvf_subcategory']

    assert allvall[(allvall['qvf_category']=='non_vf') & (allvall['qvf_subcategory']!='non_vf')].shape[0] == 0
    assert allvall[(allvall['qvf_subcategory']=='non_vf') & (allvall['qvf_category']!='non_vf')].shape[0] == 0

    return allvall

# def get_precision(grp,cat,q,metric,threshold):

#     # df_cat = df.sort_values(by=metric,ascending=False).copy()
#     # cat = grp['qvf_category'].iloc[0]

#     TP = 0
#     FP = 0
    
#     grp_thresh = grp[(grp[metric] >= threshold) & (grp['target'] != q)].copy()
#     # qdfgrps = df_cat_thresh.groupby('query')
    
#     # for q,grp in qdfgrps:
#     q_tps = grp_thresh[grp_thresh['tvf_subcategory']==cat].shape[0]
#     if q_tps == 0:
#         return None
#     TP += q_tps
#     FP += grp_thresh.shape[0] - q_tps

#     return TP,FP

def process_grp(q,df,m,t):
    cat = df['qvf_subcategory_low'].iloc[0]
    TP = 0
    FP = 0
    grp_thresh = df[(df[m] >= t) & (df['target'] != q)].copy()
    q_tps = grp_thresh[grp_thresh['tvf_subcategory_low']==cat].shape[0]
    if grp_thresh.shape[0]==0:
        return None
    TP += q_tps
    FP += grp_thresh.shape[0] - q_tps
    return TP,FP
    
def process_subcategory(cat, allvall, subcat_cat_d, metric, cat_filter):
    """Process a single subcategory in parallel"""
    print(f"Processing {cat}")
    
    if cat_filter:
        allvall_sub = allvall[
            (allvall['qvf_subcategory_low'] == cat) & 
            (allvall['tvf_category'] == subcat_cat_d[cat])
        ].copy()
    else:
        allvall_sub = allvall[allvall['qvf_subcategory_low'] == cat].copy()
    
    grpsize = len(set(allvall_sub['query']))
    thresholds = list(
        allvall_sub.sort_values(by=metric, ascending=False)
        .drop_duplicates(subset=metric)[metric]
    )
    allvall_grps = allvall_sub.sort_values(by=metric, ascending=False).groupby('query')
    
    thresh_precision = []
    for t in thresholds:
        TP = 0
        FP = 0
        
        # Simple loop instead of Dask parallelization
        for query, grp in allvall_grps:
            r = process_grp(query, grp, metric, t)
            if r is not None:
                TP += r[0]
                FP += r[1]
        
        if TP + FP == 0:
            continue
        else:
            TP = TP / grpsize
            FP = FP / grpsize
            precision = TP / (TP + FP)
            thresh_precision.append((t, precision))
    
    return (cat, thresh_precision)



if __name__ == "__main__":
    parser = get_parser()
    args = parser.parse_args()
    data_mode = args.data_mode  # 'foldseek' or 'mmseqs'

    vfid_mapping = pd.read_csv("/gpfs/data/pirontilab/Students/Madu/bigdreams_dl/vfdb_fastas/vfdb_mappings/VFID_mapping_specified.tsv",sep="\t")
    vfid_mapping = vfid_mapping.apply(lambda x: x.str.strip() if x.dtype == "object" else x)
    vfquery_vfid,vfid_vfquery = vfid_query_mapper(vfid_mapping)

    vfquery_id = pd.read_csv('/gpfs/data/pirontilab/Students/Madu/bigdreams_dl/vfdb_fastas/vfdb_mappings/vfquery_to_id_tocat.tsv',sep="\t")
    vfid_subcats = pd.read_csv('/gpfs/data/pirontilab/Students/Madu/bigdreams_dl/vfdb_fastas/vfdb_mappings/VFID_mapping_specified.tsv',sep="\t")
    vfquery_id_subcat = pd.merge(vfquery_id,vfid_subcats[['VFID','VF category','vf_category0_subcat1']],on='VFID')
    vfquery_id_subcat['VF subcategory'] = vfquery_id_subcat['VF category'].str.split(';').str[-1]

    # path1 = "/gpfs/data/pirontilab/Students/Madu/bigdreams_dl/vfdb_fastas/signalp_res/setb_secreted_clust/reps/selfsearch/searchres.tsv"
    # path2 = "/gpfs/data/pirontilab/Students/Madu/bigdreams_dl/validation_set/nonvfs_virulenthunter_protocol/mmseqsdb/nonvfs_10_01_2025/search/searchres.tsv"
    if data_mode == 'foldseek':
        headers = ["query","qheader","target","theader","prob","qlen","alnlen","qstart","pident","qcov","alntmscore","qtmscore","ttmscore","lddt","bits","evalue"]
        if not args.input_path1 or not args.input_path2:
            df_path1 = '/gpfs/data/pirontilab/Students/Madu/bigdreams_dl/vfdb_fastas/signalp_res/setb_secreted_clust/reps/chai_spacedusts_secvfs_reps/selfsearch/fs_searchres.tsv'
            df_path2 = '/gpfs/data/pirontilab/Students/Madu/bigdreams_dl/validation_set/nonvfs_virulenthunter_protocol/foldseekdb/search/fs_searchres.tsv'
        else:
            df_path1 = args.input_path1
            df_path2 = args.input_path2
    else:
        if not args.input_path1 or not args.input_path2:
            df_path1 = "/gpfs/data/pirontilab/Students/Madu/bigdreams_dl/vfdb_fastas/signalp_res/setb_secreted_clust/reps/selfsearch/searchres.tsv"
            df_path2 = "/gpfs/data/pirontilab/Students/Madu/bigdreams_dl/validation_set/nonvfs_virulenthunter_protocol/mmseqsdb/nonvfs_10_01_2025/search/searchres.tsv"
        else:
            df_path1 = args.input_path1
            df_path2 = args.input_path2
        headers = "query,target,qheader,theader,evalue,pident,qcov,fident,alnlen,bits".split(",")

    df = load_combined_search_results(df_path1,df_path2,headers)
    print("Loaded combined search results")
    df['VFID'] = df['target'].map(vfquery_vfid)
    df = pd.merge(df,vfid_mapping[['VFID','vf_category0_subcat0','vf_category0_subcat1']],on='VFID',how='left')
    df.rename(columns={'VFID':'tVFID','vf_category0_subcat0':'tvf_category','vf_category0_subcat1':'tvf_subcategory'},inplace=True)
    print("Mapped target VF categories")
    # map labels by query
    df['VFID'] = df['query'].map(vfquery_vfid)
    df = pd.merge(df,vfid_mapping[['VFID','vf_category0_subcat0','vf_category0_subcat1']],on='VFID',how='left')
    df.rename(columns={'VFID':'qVFID','vf_category0_subcat0':'qvf_category','vf_category0_subcat1':'qvf_subcategory'},inplace=True)
    allvall = df.copy()
    allvall = mod_hit_labels(allvall)

    allvall.reset_index(drop=True,inplace=True)
    allvall = pd.merge(allvall,vfquery_id_subcat[['query','VF subcategory']],how='left',on='query')
    allvall.rename(columns={'VF subcategory': 'qvf_subcategory_low'},inplace=True)
    allvall = pd.merge(allvall,vfquery_id_subcat.rename(columns={'query':'target'})[['target','VF subcategory']],how='left',on='target')
    allvall.rename(columns={'VF subcategory': 'tvf_subcategory_low'},inplace=True)
    allvall.fillna('non_vf',inplace=True)

    # compute geometric mean and mean score
    if data_mode == 'foldseek':
        allvall['geo_mean'] = allvall.apply(lambda row: geometric_mean([row['lddt'], row['alntmscore']]), axis=1)
        allvall['mean_score'] = allvall['bits'] * allvall['geo_mean']
        metric = 'geo_mean'
    else:
        metric = 'fident'

    # Main execution
    allvall = allvall[allvall['qvf_category'] != 'non_vf']
    allvall = allvall[allvall['qvf_subcategory'] != 'non_vf']
    subcat_cat_d = dict(zip(allvall['qvf_subcategory_low'], allvall['qvf_category']))
    subcats = list(set(allvall['qvf_subcategory_low']))
    allvall[metric] = allvall[metric].round(3)

    print("Starting threshold calculations per subcategory...")

    # Parallelize the outer loop
    n_cores = cpu_count()  # or set manually, e.g., n_cores = 8
    with Pool(processes=n_cores) as pool:
        results = pool.starmap(
            process_subcategory,
            [(cat, allvall, subcat_cat_d, metric, args.cat_filter) for cat in subcats]
        )

    # Convert results back to dictionary
    cat_res = dict(results)

    pkl.dump(cat_res,open(f'vfsubcat_decisthrsh_lowestsubcat_catfltr{args.cat_filter}_{data_mode}.pkl','wb'))





