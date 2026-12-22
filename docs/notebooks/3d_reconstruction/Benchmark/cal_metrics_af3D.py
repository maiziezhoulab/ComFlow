import csv
import pandas as pd 
import os.path as osp
import numpy as np
import sys
import pickle

directory_evaluation_path = '/home/xiem6/0Functions'
directory_evaluation_path = '/maiziezhou_lab/manfeifei/0Projects/localOT'
sys.path.append(directory_evaluation_path)
import evaluation_visual
import loading
import os.path as osp
import pandas as pd
import numpy as np
from sklearn.metrics import pairwise
import scanpy as sc
import anndata
from pathlib import Path

cluster_key = 'neurotransmitter'
cluster_key = 'cell_type'

def cal_other10_ari(rounds_to_run, pair_index, method_path, method, localDname):
    sub_ari = []
    ARI = []
    for index, j in enumerate(pair_index):
        ari_10 = []
        if 'Hemi' in localDname: 
            section_file = input_dir / f"{slice_ids[index]}_ccf.h5ad"
            adata_1 = anndata.read_h5ad(section_file) 
            adata_1.obsm['spatial'] = adata_1.obsm['spatial'][:, :2]
            # adata_1.obs[cluster_key] = adata_1.obs[cluster_key].cat.add_categories("NaN")
            if "NaN" not in adata_1.obs[cluster_key].cat.categories:
                adata_1.obs[cluster_key] = adata_1.obs[cluster_key].cat.add_categories("NaN")
            # Replace NaN values with the string "NaN"
            adata_1.obs['original_clusters'] = adata_1.obs[cluster_key].fillna("NaN").astype(str)
            s1 = adata_1

            section_file = input_dir / f"{slice_ids[index+1]}_ccf.h5ad"
            adata_1 = anndata.read_h5ad(section_file) 
            adata_1.obsm['spatial'] = adata_1.obsm['spatial'][:, :2]
            # adata_1.obs[cluster_key] = adata_1.obs[cluster_key].cat.add_categories("NaN")
            if "NaN" not in adata_1.obs[cluster_key].cat.categories:
                adata_1.obs[cluster_key] = adata_1.obs[cluster_key].cat.add_categories("NaN")
            # Replace NaN values with the string "NaN"
            adata_1.obs['original_clusters'] = adata_1.obs[cluster_key].fillna("NaN").astype(str)
            s2 = adata_1
        indexR = 0
        for round in rounds_to_run:
            df = pd.read_csv(osp.join(input, method_path, str(round),  method+ '_'+dataN + '_aligned_coordinates_colors.csv'))
            alignment = get_pi(index, dataN, df)
            # alignment=PIs[indexR][index]
            arI = evaluation_visual.compute_alignment_ari(s1, s2, alignment)
            print(arI)
            ari_10.append(arI)
            indexR += 1
        sub_ari.append(sum(ari_10)/len(ari_10)) # list of average
        ARI.append(ari_10) # list of all
    return ARI, sub_ari

def cal_1_ari(pair_index, method_path, method, localDname):
    sub_ari = []
    for index, j in enumerate(pair_index):
        if 'Hemi' in localDname: 
            section_file = input_dir / f"{slice_ids[index]}_ccf.h5ad"
            adata_1 = anndata.read_h5ad(section_file) 
            adata_1.obsm['spatial'] = adata_1.obsm['spatial'][:, :2]
            # adata_1.obs[cluster_key] = adata_1.obs[cluster_key].cat.add_categories("NaN")
            if "NaN" not in adata_1.obs[cluster_key].cat.categories:
                adata_1.obs[cluster_key] = adata_1.obs[cluster_key].cat.add_categories("NaN")
            # Replace NaN values with the string "NaN"
            adata_1.obs['original_clusters'] = adata_1.obs[cluster_key].fillna("NaN").astype(str)
            s1 = adata_1

            section_file = input_dir / f"{slice_ids[index+1]}_ccf.h5ad"
            adata_1 = anndata.read_h5ad(section_file) 
            adata_1.obsm['spatial'] = adata_1.obsm['spatial'][:, :2]
            # adata_1.obs[cluster_key] = adata_1.obs[cluster_key].cat.add_categories("NaN")
            if "NaN" not in adata_1.obs[cluster_key].cat.categories:
                adata_1.obs[cluster_key] = adata_1.obs[cluster_key].cat.add_categories("NaN")
            # Replace NaN values with the string "NaN"
            adata_1.obs['original_clusters'] = adata_1.obs[cluster_key].fillna("NaN").astype(str)
            s2 = adata_1
            
        else: # for embryo 8stages daata
            slice1 = loading.load_Mostaembryo(root_dir=input_real, section_id=slice_ids[index])
            slice1.obs['Ground Truth'] = slice1.obs['original_clusters'].astype('category')
            slice1.obs['original_clusters'] = slice1.obs['Ground Truth']
            s1 = slice1
            slice2 = loading.load_Mostaembryo(root_dir=input_real, section_id=slice_ids[index+1])
            slice2.obs['Ground Truth'] = slice2.obs['original_clusters'].astype('category')
            slice2.obs['original_clusters'] = slice2.obs['Ground Truth']
            s2 = slice2
        df = pd.read_csv(osp.join(method_path, method+ '_'+dataN+ '_aligned_coordinates_colors.csv'))
        alignment = get_pi(index, dataN, df)
        # alignment=PIs[index]
        arI = evaluation_visual.compute_alignment_ari(s1, s2, alignment)
        print(arI)
        sub_ari.append(arI) # list of average
    return sub_ari


def intersect(lst1, lst2):
    """
    Gets and returns intersection of two lists.

    Args:
        lst1: List
        lst2: List

    Returns:
        lst3: List of common elements.
    """

    temp = set(lst2)
    lst3 = [value for value in lst1 if value in temp]
    return lst3

def cal_other10_GEcoor(rounds_to_run, pair_index, method_path, method, localDname):
    sub_GEcoor = []
    PCC = []
    for index, j in enumerate(pair_index):
        GEcoor_10 = []
        sub_GEcoor.append([])
        if 'Hemi' in localDname: 
            section_file = input_dir / f"{slice_ids[index]}_ccf.h5ad"
            adata_1 = anndata.read_h5ad(section_file) 
            adata_1.obsm['spatial'] = adata_1.obsm['spatial'][:, :2]
            # adata_1.obs[cluster_key] = adata_1.obs[cluster_key].cat.add_categories("NaN")
            if "NaN" not in adata_1.obs[cluster_key].cat.categories:
                adata_1.obs[cluster_key] = adata_1.obs[cluster_key].cat.add_categories("NaN")
            # Replace NaN values with the string "NaN"
            adata_1.obs['original_clusters'] = adata_1.obs[cluster_key].fillna("NaN").astype(str)
            s1 = adata_1

            section_file = input_dir / f"{slice_ids[index+1]}_ccf.h5ad"
            adata_1 = anndata.read_h5ad(section_file) 
            adata_1.obsm['spatial'] = adata_1.obsm['spatial'][:, :2]
            # adata_1.obs[cluster_key] = adata_1.obs[cluster_key].cat.add_categories("NaN")
            if "NaN" not in adata_1.obs[cluster_key].cat.categories:
                adata_1.obs[cluster_key] = adata_1.obs[cluster_key].cat.add_categories("NaN")
            # Replace NaN values with the string "NaN"
            adata_1.obs['original_clusters'] = adata_1.obs[cluster_key].fillna("NaN").astype(str)
            s2 = adata_1
  
                # subset for common genes
        common_genes = intersect(s1.var.index, s2.var.index)
        s1 = s1[:, common_genes]
        s2 = s2[:, common_genes]
        indexR = 0
        for round in rounds_to_run:
            df = pd.read_csv(osp.join(input, method_path, str(round),  method+ '_'+dataN + '_aligned_coordinates_colors.csv'))
            alignment = get_pi(index, dataN, df)
            # alignment=PIs[indexR][index]
            GEcoor = evaluation_visual.cal_GEcoor(s1, s2, alignment)
            GEcoor_10.append(GEcoor)
            sub_GEcoor[-1].extend(GEcoor)
            indexR += 1
        PCC.append(GEcoor_10) # list of all
    return PCC, sub_GEcoor

def cal_1_GEcoor(pair_index, method_path, method, localDname):
    sub_GEcoor = []
    for index, j in enumerate(pair_index):
        if 'Hemi' in localDname: 
            section_file = input_dir / f"{slice_ids[index]}_ccf.h5ad"
            adata_1 = anndata.read_h5ad(section_file) 
            adata_1.obsm['spatial'] = adata_1.obsm['spatial'][:, :2]
            # adata_1.obs[cluster_key] = adata_1.obs[cluster_key].cat.add_categories("NaN")
            if "NaN" not in adata_1.obs[cluster_key].cat.categories:
                adata_1.obs[cluster_key] = adata_1.obs[cluster_key].cat.add_categories("NaN")
            # Replace NaN values with the string "NaN"
            adata_1.obs['original_clusters'] = adata_1.obs[cluster_key].fillna("NaN").astype(str)
            s1 = adata_1

            section_file = input_dir / f"{slice_ids[index+1]}_ccf.h5ad"
            adata_1 = anndata.read_h5ad(section_file) 
            adata_1.obsm['spatial'] = adata_1.obsm['spatial'][:, :2]
            # adata_1.obs[cluster_key] = adata_1.obs[cluster_key].cat.add_categories("NaN")
            if "NaN" not in adata_1.obs[cluster_key].cat.categories:
                adata_1.obs[cluster_key] = adata_1.obs[cluster_key].cat.add_categories("NaN")
            # Replace NaN values with the string "NaN"
            adata_1.obs['original_clusters'] = adata_1.obs[cluster_key].fillna("NaN").astype(str)
            s2 = adata_1

        # subset for common genes
        common_genes = intersect(s1.var.index, s2.var.index)
        s1 = s1[:, common_genes]
        s2 = s2[:, common_genes]
        # alignment=PIs[index]
        df = pd.read_csv(osp.join(method_path, method+ '_'+dataN+ '_aligned_coordinates_colors.csv'))
        alignment = get_pi(index, dataN, df)
        GEcoor = evaluation_visual.cal_GEcoor(s1, s2, alignment) # pearson correlation coefficient
        sub_GEcoor.append(GEcoor) # list of average
    return sub_GEcoor


def cal_other10_lba(rounds_to_run, index, lba_index, method_path, method, localDname):
    if 'Hemi' in localDname: 
        section_file = input_dir / f"{slice_ids[index]}_ccf.h5ad"
        adata_1 = anndata.read_h5ad(section_file) 
        adata_1.obsm['spatial'] = adata_1.obsm['spatial'][:, :2]
        # adata_1.obs[cluster_key] = adata_1.obs[cluster_key].cat.add_categories("NaN")
        if "NaN" not in adata_1.obs[cluster_key].cat.categories:
            adata_1.obs[cluster_key] = adata_1.obs[cluster_key].cat.add_categories("NaN")
        # Replace NaN values with the string "NaN"
        adata_1.obs['original_clusters'] = adata_1.obs[cluster_key].fillna("NaN").astype(str)
        s1 = adata_1

        section_file = input_dir / f"{slice_ids[index+1]}_ccf.h5ad"
        adata_1 = anndata.read_h5ad(section_file) 
        adata_1.obsm['spatial'] = adata_1.obsm['spatial'][:, :2]
        # adata_1.obs[cluster_key] = adata_1.obs[cluster_key].cat.add_categories("NaN")
        if "NaN" not in adata_1.obs[cluster_key].cat.categories:
            adata_1.obs[cluster_key] = adata_1.obs[cluster_key].cat.add_categories("NaN")
        # Replace NaN values with the string "NaN"
        adata_1.obs['original_clusters'] = adata_1.obs[cluster_key].fillna("NaN").astype(str)
        s2 = adata_1
    lba_10 = []
    for INDEX, round in enumerate(rounds_to_run):
        df = pd.read_csv(osp.join(input, method_path, str(round),  method+ '_'+dataN + '_aligned_coordinates_colors.csv'))
        alignment = get_pi(index, dataN, df)
        # alignment=PIs[INDEX][index]
        if len(lba_index) == 1:
            lba = evaluation_visual.cal_layer_based_alignment_result_mHypothalamus(alignment, s1, s2)
        else:
            lba = evaluation_visual.cal_layer_based_alignment_result(alignment, s1, s2)
        lba = [element/s1.shape[0] for element in lba]  
        lba_10.append(lba)
    transposed_lba = list(map(list, zip(*lba_10)))
    # Calculate the average for each column
    sub_lba = [sum(column) / len(column) for column in transposed_lba]
    return lba_10, sub_lba

def cal_1_lba(index, lba_index, method_path, method, localDname):
    if 'Hemi' in localDname: 
        section_file = input_dir / f"{slice_ids[index]}_ccf.h5ad"
        adata_1 = anndata.read_h5ad(section_file) 
        adata_1.obsm['spatial'] = adata_1.obsm['spatial'][:, :2]
        # adata_1.obs[cluster_key] = adata_1.obs[cluster_key].cat.add_categories("NaN")
        if "NaN" not in adata_1.obs[cluster_key].cat.categories:
            adata_1.obs[cluster_key] = adata_1.obs[cluster_key].cat.add_categories("NaN")
        # Replace NaN values with the string "NaN"
        adata_1.obs['original_clusters'] = adata_1.obs[cluster_key].fillna("NaN").astype(str)
        s1 = adata_1

        section_file = input_dir / f"{slice_ids[index+1]}_ccf.h5ad"
        adata_1 = anndata.read_h5ad(section_file) 
        adata_1.obsm['spatial'] = adata_1.obsm['spatial'][:, :2]
        # adata_1.obs[cluster_key] = adata_1.obs[cluster_key].cat.add_categories("NaN")
        if "NaN" not in adata_1.obs[cluster_key].cat.categories:
            adata_1.obs[cluster_key] = adata_1.obs[cluster_key].cat.add_categories("NaN")
        # Replace NaN values with the string "NaN"
        adata_1.obs['original_clusters'] = adata_1.obs[cluster_key].fillna("NaN").astype(str)
        s2 = adata_1
 
    else: # for embryo 8stages daata
        slice1 = loading.load_Mostaembryo(root_dir=input_real, section_id=slice_ids[index])
        slice1.obs['Ground Truth'] = slice1.obs['original_clusters'].astype('category')
        slice1.obs['original_clusters'] = slice1.obs['Ground Truth']
        s1 = slice1
        slice2 = loading.load_Mostaembryo(root_dir=input_real, section_id=slice_ids[index+1])
        slice2.obs['Ground Truth'] = slice2.obs['original_clusters'].astype('category')
        slice2.obs['original_clusters'] = slice2.obs['Ground Truth']
        s2 = slice2
    df = pd.read_csv(osp.join(method_path, method+ '_'+dataN+ '_aligned_coordinates_colors.csv'))
    alignment = get_pi(index, dataN, df)
    # alignment=PIs[index]
    if len(lba_index) == 1:
        lba = evaluation_visual.cal_layer_based_alignment_result_mHypothalamus(alignment, s1, s2)
    else:
        lba = evaluation_visual.cal_layer_based_alignment_result(alignment, s1, s2)
    lba = [element/s1.shape[0] for element in lba]  
    sub_lba = lba
    return sub_lba

def get_pi(pair, dataN,  df):
    if 'sim' in dataN:
        filtered_df = df[df['Z'] == 0]
        filtered_df2 = df[df['Z'] == pair + 1]  # compare 73 with each of the simu data
    else:
        filtered_df = df[df['Z'] == pair]
        filtered_df2 = df[df['Z'] == pair + 1]
    
    # Extract the 'X' and 'Y' values
    f1 = filtered_df[['X', 'Y']].values
    f2 = filtered_df2[['X', 'Y']].values

    # Compute alignment
    alignment = pairwise.euclidean_distances(f1, f2)
    alignment = np.exp(-alignment)  
    return alignment
#input_path = osp.join(input, str(ii)+'/alpha'+str(alpha_value)+'_round'+str(ii)+"_localOtLba.csv" )
input = '/maiziezhou_lab/manfeifei/0Projects/localOT/'

alpha_value = 0.1
rounds_to_run = [2024, 1, 2, 3, 4, 10, 11, 12, 13, 14]
local_align = 'localOt_kl_iniPI_paste1' # alignment method in localOT
local_3D = 'spacel_aD/k1n1' # this is 3D method used in the path of localOT
methods_to_run  = ['spateo', 'localOT']
dataN = 'mHypothalamus' # 3D results file name of spateo and localOT

# ### lymph data
# input_real = '/home/xiem6/0Data/merfish_mouse_brain'
# #methods_to_run  = ['spateo']
# methods_to_run  = ['spateo','localOT','moscot','STalign']
# # methods_to_run  = ['localOT']
# methods_to_run  = ['moscot']
# localDname = 'HMlymphNode' # localOT folder name
# dataN = 'lymph' # this is the data name used in the aligned_coordinates_colors.csv file 
# lba_index = [0, 1,2,3,4,5,6]
# lba_index = [0]
# dataName_Spateo = 'lymph' # this is folder name in the path of Spateo
# pair_index = range(32)
# slice_ids_o = range(33)
# slice_ids = [str(x) for x in slice_ids_o]
# slices = []
# for i in range(len(slice_ids)):
#     slice1 = sc.read(osp.join(input_real, 'merfish_mouse_brain_slice'+slice_ids[i]+'.h5ad'))
#     slice1.obsm['spatial'] = slice1.obsm['spatial'].to_numpy()[:, :2]
#     slice1.obs['original_clusters'] = slice1.obs['spa_cluster'].astype('category')
#     slices.append(slice1)

# ### mHemibrain data
# input_real = '/maiziezhou_lab/Datasets/ST_datasets/mHypothalamus'
# data_dir = Path('/maiziezhou_lab/Datasets/ST_datasets/MouseHemibrain/4point2millionCell')
# input_dir = data_dir / 'split_sections'
# # Save to a CSV file in the output directory
# id_file = input_dir / 'section_labels_ccf.csv'
# # Read the CSV file
# section_labels_df = pd.read_csv(id_file)


# methods_to_run  = ['spateo']
# methods_to_run  = ['localOT']
# # methods_to_run  = ['moscot']
# methods_to_run  = ['spateo','localOT','moscot','STalign']
# methods_to_run  = ['spateo','localOT','STalign']
# methods_to_run  = ['localOT','localOT','STalign']
# methods_to_run  = ['spateo']
# methods_to_run  = ['localOT','localOT', 'spateo']
# methods_to_run  = ['localOT', 'spateo']
# methods_to_run  = ['STalign']
# methods_to_run  = ['localOT']
# localDname = 'mHemibrain' # localOT folder name
# dataN = 'mHemi' # this is the data name used in the aligned_coordinates_colors.csv file 
# local_3D = ['spacel_aD/k1n1', 'spacel_aD_Clu_Vclu_slices/1']
# local_3D = ['spacel_aD_Clu_Vclu_slices/1']
# local_3D = ['spacel_aD_Clu_Vclu_slices_0105_26/1']
# # local_3D = ['spacel_aD_Clu_Vclu_slices/1']
# # local_3D = ['spacel_aD_gtClu_Vclu_slices/1']
# lba_index = [0, 1,2,3,4,5,6]
# lba_index = [0]
# # datasetName = 'mHypo' # this is folder name of mglocalOT
# dataName_Spateo = 'mHemi_brain' # this is folder name in the path of Spateo
# pair_index = range(128)
# slice_ids = section_labels_df['brain_section_label'].tolist()
# onetime = 'True' # if calculate one run result of spateo
# oneRun = '1' # which run

# ### embryo8stages data
input_real = '/maiziezhou_lab/Datasets/ST_datasets/MOSTA_embryo'
#methods_to_run  = ['spateo']
methods_to_run  = ['spateo','localOT','moscot','STalign']
methods_to_run  = ['localOT', 'STalign']
methods_to_run  = ['STalign','spateo']
methods_to_run  = ['localOT']
local_3D = ['spacel_Clu_Vclu_dis_sta_0105_26_a10b1/1']
local_3D = ['spacel_Clu_Vclu_dis_sta_0105_26_a100b1/1']
local_3D = ['spacel_Clu_Vclu_dis_sta_0105_26_a1000b1/1']

localDname = 'Embryo8stages' # localOT folder name
dataN = 'embryo_E9.5_E16.5_scaled'# this is the data name used in the aligned_coordinates_colors.csv file 
# dataN = 'embryo_E9.5_E16.5'# this is the data name used in the aligned_coordinates_colors.csv file 
lba_index = [0, 1,2,3,4,5,6]
lba_index = [0]
# datasetName = 'mHypo' # this is folder name of mglocalOT
dataName_Spateo = 'mosta_embryo_8' # this is folder name in the path of Spateo
slice_ids = ["9.5", "10.5", "11.5", "12.5", "13.5", "14.5", "15.5", "16.5"]
slice_ids = [f"E{ele}_E1S1.MOSTA" for ele in slice_ids]
pair_index = range(7)
onetime = 'False' # if calculate one run result of spateo

# Generate column headers using pair_index and slice_ids
column_headers = ","
column_headers += ",".join(f"{slice_ids[i]}_{slice_ids[i+1]}" for i in pair_index)

for INDEX1, method in enumerate(methods_to_run):#INDEX of methods
    print("INDEX", INDEX1, "method", method)
    if 'local' in method:
        print("local_3D", local_3D, "local_3D[INDEX1]", local_3D[INDEX1])
        aRoundpath = osp.join(input, localDname, '3D', local_3D[INDEX1])
    else:
        aRoundpath = osp.join(input, method, dataName_Spateo)
    if "DLPFC" in dataName_Spateo:
        if 'local' in method:
            aRoundpath = osp.join(input, localDname, '3D', local_3D[INDEX1], dataName_Spateo.split('/')[-1])
        else:
            aRoundpath = osp.join(input, method, dataName_Spateo)
    PIs = []
    if 'spateo' in method or 'CAST' in method: # this is for methods that have 10 rounds resultss
        method_path = osp.join(method, dataName_Spateo)
    else:
        method_path = aRoundpath
    # Load the data

    # if dataN == 'mHemi' and cluster_key == 'neurotransmitter':
    #     fileName = "PCC_af3D_neurotransmitter.csv"
    # else:
    #     fileName = "PCC_af3D.csv"
    # if 'spateo' in method: 
    #     PCC, sub_PCC = cal_other10_GEcoor(rounds_to_run, pair_index, method_path, method, localDname)
    #     # print(sub_PCC)
    #     PCC_path = osp.join(input, method_path, fileName)
    # else:
    #     sub_PCC = cal_1_GEcoor(pair_index, method_path, method, localDname)
    #     PCC_path = osp.join(method_path, fileName)
    # # Convert to DataFrame
    # df = pd.DataFrame(sub_PCC)
    # # Add row names from column_headers (splitting to match the row count)
    # row_names = column_headers.split(",")[1:]  # Remove the initial comma
    # # Assign row names
    # df.index = row_names
    # # Save to CSV
    # df.to_csv(PCC_path, header=False)  # Set header=False to exclude numerical column headers

    if dataN == 'mHemi' and cluster_key == 'neurotransmitter':
        fileName = "ARI_af3D_neurotransmitter.csv"
    else:
        fileName = "ARI_af3D.csv"

    if localDname == 'Embryo8stages': 
        if dataN == 'embryo_E9.5_E16.5_scaled':# this is the data name used in the aligned_coordinates_colors.csv file 
            fileName = "ARI_af3D.csv"
        else:
            fileName = "ARI_af3D_unscaled.csv"
    
    #if "STalign" not in method and 'CAST' not in method:
    if 'CAST' not in method:
        if 'spateo' in method: 
            if onetime != 'True':
                ARI, sub_ari = cal_other10_ari(rounds_to_run, pair_index, method_path, method, localDname)
                print(sub_ari)
                ari_path = osp.join(input, method_path, fileName )
            else:
                method_path = osp.join(input, method_path, oneRun)
                sub_ari = cal_1_ari(pair_index, method_path, method, localDname)
                ari_path = osp.join(method_path, fileName )
        else:
            sub_ari = cal_1_ari(pair_index, method_path, method, localDname)
            ari_path = osp.join(method_path, fileName)
        row_labels = 0
        # Combine row labels with sub_ari to form the full data array
        data = [row_labels] + sub_ari  # Flatten sub_ari to a row format
        # Write to CSV
        with open(ari_path, 'w') as f:
            f.write(column_headers + '\n')  # Write headers
            f.write(','.join(map(str, data)) + '\n')  # Write the single row of data

        if dataN == 'mHemi' and cluster_key == 'neurotransmitter':
            fileName = "LAA_af3D_neurotransmitter.csv"
        else:
            fileName = "LAA_af3D.csv"
        if localDname == 'Embryo8stages': # localOT folder name:
            if dataN == 'embryo_E9.5_E16.5_scaled':# this is the data name used in the aligned_coordinates_colors.csv file 
                fileName = "LAA_af3D.csv"
            else:
                fileName = "LAA_af3D_unscaled.csv"

        LAA = []
        LAA_ave = []
        
        for index, j in enumerate(pair_index):
            print("pairindex", index)
            if 'spateo' in method:
                if onetime != 'True':
                    lba_10,sub_lba = cal_other10_lba(rounds_to_run, index, lba_index, method_path, method, localDname)
                    print(sub_lba)
                    LAA.append(lba_10) 
                else:
                    # method_path = osp.join(input, method_path)
                    sub_lba = cal_1_lba(index, lba_index, method_path, method, localDname)
            else:
                sub_lba = cal_1_lba(index, lba_index, method_path, method, localDname)
            LAA_ave.append(sub_lba)
        lba_ave_path = osp.join(input, method_path, fileName)
        row_labels = list(range(len(LAA_ave[0])))  # Row labels based on the number of elements in the first sublist of LAA_ave
        # Combine row labels with LAA_ave such that each row contains the label followed by its respective values
        data = []
        for i in range(len(row_labels)):
            data.append([row_labels[i]] + [LAA_ave[j][i] for j in range(len(LAA_ave))])  # Create row with row label and values from all sublists in LAA_ave
        # Write to CSV
        with open(lba_ave_path, 'w') as f:
            # Write column headers
            f.write(column_headers + '\n')  # Write headers
            
            # Write each row of data
            for row in data:
                f.write(','.join(map(str, row)) + '\n')

    if 'spateo' in method and onetime != 'True':
        for INDEX, round in enumerate(rounds_to_run):
            lba = []
            ari = []
            sna = []
            pcc = []
            for index, j in enumerate(pair_index):
                lba.append(LAA[index][INDEX])
                ari.append(ARI[index][INDEX])
                # pcc.append(PCC[index][INDEX])

            # # Convert to DataFrame
            # df = pd.DataFrame(pcc)
            # # Assign row names
            # df.index = row_names
            # # Save to CSV
            # PCC_path = osp.join(input, method_path, str(round), "PCC_af3D.csv" )
            # df.to_csv(PCC_path, header=False)  # Set header=False to exclude numerical column headers
            if dataN == 'mHemi' and cluster_key == 'neurotransmitter':
                fileName = "ARI_af3D_neurotransmitter.csv"
            else:
                fileName = "ARI_af3D.csv"

            if localDname == 'Embryo8stages': # localOT folder name:
                if dataN == 'embryo_E9.5_E16.5_scaled':# this is the data name used in the aligned_coordinates_colors.csv file 
                    fileName = "ARI_af3D.csv"
                else:
                    fileName = "ARI_af3D_unscaled.csv"

            ari_path = osp.join(input, method_path, str(round), fileName) 
            row_labels = 0
            # Combine row labels with sub_ari to form the full data array
            data = [row_labels] + ari  # Flatten sub_ari to a row format
            # Write to CSV
            with open(ari_path, 'w') as f:
                f.write(column_headers + '\n')  # Write headers
                f.write(','.join(map(str, data)) + '\n')  # Write the single row of data

            if dataN == 'mHemi' and cluster_key == 'neurotransmitter':
                fileName = "LAA_af3D_neurotransmitter.csv"
            else:
                fileName = "LAA_af3D.csv"
            
            if localDname == 'Embryo8stages': # localOT folder name:
                if dataN == 'embryo_E9.5_E16.5_scaled':# this is the data name used in the aligned_coordinates_colors.csv file 
                    fileName = "LAA_af3D.csv"
                else:
                    fileName = "LAA_af3D_unscaled.csv"

            lba_path = osp.join(input, method_path, str(round), fileName) 
            row_labels = list(range(len(lba[0])))  # Row labels based on the number of elements in the first sublist of LAA_ave
            # Combine row labels with LAA_ave such that each row contains the label followed by its respective values
            data = []
            for i in range(len(row_labels)):
                data.append([row_labels[i]] + [lba[j][i] for j in range(len(lba))])  # Create row with row label and values from all sublists in LAA_ave
            # Write to CSV
            with open(lba_path, 'w') as f:
                # Write column headers
                f.write(column_headers + '\n')  # Write headers
                
                # Write each row of data
                for row in data:
                    f.write(','.join(map(str, row)) + '\n')
