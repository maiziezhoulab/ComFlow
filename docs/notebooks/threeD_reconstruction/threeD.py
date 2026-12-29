import warnings
warnings.filterwarnings("ignore")
import math
import pandas as pd
import scipy.sparse as sp
import scipy.linalg
import scanpy as sc
import anndata as ad
import os.path as osp
import numpy as np
import sys
# Add the directory you want to the search path
directory_path = '/home/xiem6/0Softwares/STAligner'
sys.path.append(directory_path)
import STAligner
# the location of R (used for the mclust clustering)
import os
import rpy2.robjects as robjects
import rpy2.robjects.numpy2ri
robjects.r("""
    .libPaths('/home/xiem6/0Virtual_Environment/R4.3_lib/')
    if (!require('mclust')) install.packages('mclust', repos='https://cloud.r-project.org')
""")

import torch
torch.cuda.set_per_process_memory_fraction(0.8)
used_device = torch.device('cuda:1' if torch.cuda.is_available() else 'cpu')
# used_device = torch.device('cpu') # this is for lymph node
#used_device = torch.device('cuda:2' if torch.cuda.is_available() else 'cpu')
#used_device = torch.device('cuda:0' if torch.cuda.is_available() else 'cpu')
from scipy.sparse import csr_matrix
import pickle
import os
import ot
import time
directory_paste_path = '/home/xiem6/0Softwares/paste/src'
sys.path.append(directory_paste_path)
import paste
import comflow as cf
nonExist = 1e6 # non existing cluster 

def integ(subslices, section_ids, output_dir, SEED, Rad_cutoff, knn_neigh, margin, clusterkey, spot_size):
    Batch_list = []
    adj_list = []
    for i in range(len(subslices)):
        adata_1 = subslices[i].copy()
        print(adata_1)
        adata_1.obs['Ground Truth'] = adata_1.obs['original_clusters'].astype('category')
        section_id = section_ids[i]

        # make spot name unique
        adata_1.obs_names = [x+'_'+str(section_id) for x in adata_1.obs_names]
    
        if sp.issparse(adata_1.X):
            adata = adata_1.copy()
        else:
            adata = adata_1.copy()
            adata.X = sp.csr_matrix(adata_1.X)
 
        # Constructing the spatial network
        STAligner.Cal_Spatial_Net(adata, rad_cutoff=Rad_cutoff) # the spatial network are saved in adata.uns[‘adj’]
        # STAligner.Stats_Spatial_Net(adata) # plot the number of spatial neighbors
    
        # Normalization
        sc.pp.normalize_total(adata, target_sum=1e4)
        sc.pp.log1p(adata)
        sc.pp.highly_variable_genes(adata, flavor="seurat_v3", n_top_genes=5000)
        adata = adata[:, adata.var['highly_variable']]

        adj_list.append(adata.uns['adj'])
        Batch_list.append(adata)
    

    stringIds = [str(x) for x in section_ids]
    #adata_concat = ad.concat(Batch_list, label="slice_name", keys=section_ids)
    adata_concat = ad.concat(Batch_list, label="slice_name", keys=stringIds)
    adata_concat.obs['Ground Truth'] = adata_concat.obs['Ground Truth'].astype('category')
    adata_concat.obs["batch_name"] = adata_concat.obs["slice_name"].astype('category')
    print('adata_concat.shape: ', adata_concat.shape)

    adj_concat = np.asarray(adj_list[0].todense())
    for batch_id in range(1,len(section_ids)):
        adj_concat = scipy.linalg.block_diag(adj_concat, np.asarray(adj_list[batch_id].todense()))
    adata_concat.uns['edgeList'] = np.nonzero(adj_concat)

    #original: adata_concat = STAligner.train_STAligner(adata_concat, verbose=True, knn_neigh = 50, device=used_device)
    adata_concat = STAligner.train_STAligner(adata_concat, verbose=True, random_seed = SEED, knn_neigh = knn_neigh, 
                                                        margin=margin, device=used_device) #fei edited

    num_layers = len(adata_concat.obs['Ground Truth'].unique())
    # Clustering 
    sc.pp.neighbors(adata_concat, use_rep='STAligner', random_state=SEED)
    if clusterkey == 'louvain':
        resolution = 0.1
        while True:
            sc.tl.louvain(adata_concat, random_state=SEED, key_added="louvain", resolution=resolution)
            num_clusters = len(adata_concat.obs['louvain'].unique())
            if num_clusters >= num_layers:
                break
            resolution += 0.1
        print(f"Final resolution: {resolution}")
        print(f"Final no. of layers: {num_clusters}")
    else:
        STAligner.mclust_R(adata_concat, num_cluster=num_layers, used_obsm='STAligner', random_seed=SEED) #fei edited
    # sc.tl.louvain(adata_concat, random_state=SEED, key_added="louvain", resolution=0.4) # original
    #Original: STAligner.mclust_R(adata_concat, num_cluster=num_layers, used_obsm='STAligner')
    # original: adata_concat = adata_concat[adata_concat.obs['Ground Truth']!='unknown']

    from sklearn.metrics import adjusted_rand_score as ari_score
    print(clusterkey, ' ARI = %01.3f' % ari_score(adata_concat.obs['Ground Truth'], adata_concat.obs[clusterkey]))
    # original: sc.pp.neighbors(adata_concat, use_rep='STAligner', random_state=666)
    # original: sc.tl.umap(adata_concat, random_state=666)
    sc.tl.umap(adata_concat, random_state=SEED)

    #original: section_color = ['#f8766d', '#7cae00', '#00bfc4', '#c77cff']
    # section_color = ['#f8766d', '#7cae00']
    # section_color_dict = dict(zip(stringIds, section_color))
    # adata_concat.uns['batch_name_colors'] = [section_color_dict[x] for x in adata_concat.obs.batch_name.cat.categories]
    section_color = [
        "#1F77B4", "#FF7F0E", "#2CA02C", "#D62728", "#9467BD", "#8C564B", "#E377C2", "#7F7F7F", 
        "#BCBD22", "#17BECF", "#AEC7E8", "#FFBB78", "#98DF8A", "#FF9896", "#C5B0D5", "#C49C94", 
        "#F7B6D2", "#C7C7C7", "#DBDB8D", "#9EDAE5", "#393B79", "#637939", "#8C6D31", "#843C39", 
        "#7B4173", "#5254A3", "#E7BA52", "#D6616B", "#CE6DBD", "#E7969C", "#31A354", "#3182BD", "#756BB1"
    ]
    num = len(section_ids)
    section_color = section_color[:num]
    section_color_dict = dict(zip(section_ids, section_color))
    adata_concat.uns['batch_name_colors'] = [section_color_dict[x] for x in adata_concat.obs.batch_name.cat.categories]
    adata_concat.obs[clusterkey] = pd.Series(STAligner.match_cluster_labels(adata_concat.obs['Ground Truth'], adata_concat.obs[clusterkey].values), index=adata_concat.obs.index, dtype='category')

    import matplotlib.pyplot as plt
    plt.rcParams['font.sans-serif'] = "Arial"
    plt.rcParams["figure.figsize"] = (3, 3)
    plt.rcParams['font.size'] = 12

    sc.pl.umap(adata_concat, color=['batch_name', 'Ground Truth', clusterkey], ncols=3, wspace=0.5, show=True)
    
    file_name = section_ids[0]+"_"+section_ids[-1]
    file_path1 = osp.join(output_dir, file_name+ '_batch_together.jpeg')
    plt.savefig(file_path1)

    Batch_list = []

    for section_id in stringIds:
        Batch_list.append(adata_concat[adata_concat.obs['batch_name'] == section_id]) 

    import matplotlib.pyplot as plt
    # spot_size = 200
    # title_size = 12
    title_size = 10

    lower_bound = math.floor(len(section_ids) / 2)
    for III in range(lower_bound):
        ARI_list = []
        #original: for bb in range(4):
        for bb in range(2):
            ARI_list.append(round(ari_score(Batch_list[2*III+bb].obs['Ground Truth'], Batch_list[2*III+bb].obs['mclust']), 2))


        fig, ax = plt.subplots(1, 2, figsize=(10, 5), gridspec_kw={'wspace': 0.05, 'hspace': 0.1})
        idx0 = 2 * III + 0
        idx1 = 2 * III + 1
        _sc_0 = sc.pl.spatial(Batch_list[2*III+0], img_key=None, color=['mclust'], title=[''],
                            legend_loc=None, legend_fontsize=12, show=False, ax=ax[0], frameon=False,
                            spot_size=spot_size)
        #_sc_0[0].set_title("ARI=" + str(ARI_list[0]), size=title_size)
        _sc_0[0].set_title(f"{section_ids[idx0]}  |  ARI={ARI_list[0]}", size=title_size)
        _sc_1 = sc.pl.spatial(Batch_list[2*III+1], img_key=None, color=['mclust'], title=[''],
                            legend_loc=None, legend_fontsize=12, show=False, ax=ax[1], frameon=False,
                            spot_size=spot_size)
        #_sc_1[0].set_title("ARI=" + str(ARI_list[1]), size=title_size)
        _sc_1[0].set_title(f"{section_ids[idx1]}  |  ARI={ARI_list[1]}", size=title_size)
        file_name1 = section_ids[2*III+0]+'_'+section_ids[2*III+1]
        #fei added
        file_path2 = osp.join(output_dir, file_name1+'_alignment.jpeg')
        plt.savefig(file_path2)
        plt.close(fig)  # Optional: close figure to free memory
        
    if (len(section_ids) % 2) != 0:
        # Compute ARI
        ARI = round(ari_score(Batch_list[-1].obs['Ground Truth'], Batch_list[-1].obs['mclust']), 2)
        # Create figure
        fig, ax = plt.subplots(figsize=(10, 5))  # Corrected plt usage
        # Plot spatial data
        sc.pl.spatial(Batch_list[-1], img_key=None, color=['mclust'], title=[''],
                    legend_loc=None, legend_fontsize=12, show=False, ax=ax, frameon=False,
                    spot_size=spot_size)

        # Set title
        #ax.set_title(f"ARI={ARI}", size=title_size)  # Use f-string for clarity
        ax.set_title(f"{section_ids[-1]}  |  ARI={ARI_list[1]}", size=title_size)  # Use f-string for clarity
        
        # Generate file path
        file_name1 = section_ids[-1]
        file_path2 = osp.join(output_dir, file_name1 + '_alignment.jpeg')

        # Save figure
        plt.savefig(file_path2)


    Batch_new = Batch_list.copy()
    index = 0
    for section_id in section_ids:
        del Batch_new[index].uns
        Batch_new[index].write_h5ad(
            osp.join(output_dir, file_name+"_"+section_id +'.h5'),
        )
        index =index+1

    return Batch_new

def align(slice1, slice2, alpha_value, clusterkey, output_dir, file_name, used_device):
    bigValue = 10000
    rows = slice1.shape[0]
    cols = slice2.shape[0]
    slice1.obs['spotINdex'] = range(slice1.shape[0])
    slice2.obs['spotINdex'] = range(slice2.shape[0])
    mapping = np.zeros((rows, cols))
    # cluster_matrix = np.ones((rows, cols))*bigValue
    ratios = []
    num_1 = []
    num_2 = []
    my_series = slice1.obs[clusterkey]
    unique_values = my_series.unique()
    my_series2 = slice2.obs[clusterkey]
    unique_values2 = my_series2.unique()
    # Ensure they are Series
    if not isinstance(unique_values, pd.Series):
        unique_values = pd.Series(unique_values)
    if not isinstance(unique_values2, pd.Series):
        unique_values2 = pd.Series(unique_values2)

    # Step 2: Combine both Series
    combined_values = pd.concat([unique_values, unique_values2])

    # Step 3: Get unique values and sort them
    unique_combined_values = sorted(combined_values.unique())
    for i in unique_combined_values:
        subslice1 = slice1[slice1.obs[clusterkey]==i]
        subslice2 = slice2[slice2.obs[clusterkey]==i]
        num_1.append(subslice1.shape[0])
        num_2.append(subslice2.shape[0])
        if subslice1.shape[0]>0 and subslice2.shape[0]>0:
            matched_idx_list = []   
            if used_device == 'cpu':
                UseGPU = False
            else:
                UseGPU = True   
            if subslice1.shape[0]>1 and subslice2.shape[0]>1:
                pi00 = paste.match_spots_using_spatial_heuristic(subslice1.obsm['spatial'], subslice2.obsm['spatial'], use_ot= True)
                G = paste.pairwise_align(subslice1, subslice2, alpha=alpha_value, dissimilarity='kl', norm=True, use_gpu=UseGPU, return_obj=False, verbose=True, G_init=pi00)
            else: # if there is only one spot in a slice, spatial dissimilarity can't be normalized and heuristic initial mapping can't be used (requires Normalizes and centers coordinates at the origin)
                G = paste.pairwise_align(subslice1, subslice2, alpha=alpha_value, dissimilarity='kl', norm=False, use_gpu=UseGPU, return_obj=False, verbose=True)
            for ii in range(subslice1.shape[0]):
                for jj in range(subslice2.shape[0]):
                    rowindex = subslice1.obs['spotINdex'][ii]
                    colindex = subslice2.obs['spotINdex'][jj]
                    mapping[rowindex][colindex] = G[ii][jj]
                    # cluster_matrix[rowindex][colindex] = i # record the cluster number 
            
            for i, elem in enumerate(G):
                matched_idx_list.append(elem.argmax())
            ratios.append(G.shape[0]/len(set(matched_idx_list)))
        else:
           ratios.append(0) 
    sparsePi = csr_matrix(mapping)
    pi_path = osp.join(output_dir, file_name +'_AlignmentPi.pkl')
    with open(pi_path, 'wb') as file:
        pickle.dump(sparsePi, file)

    # sparseCluster = csr_matrix(cluster_matrix)
    # Cluster_path = osp.join(output_dir, file_name +'_Cluster_matrix.pkl')
    # with open(Cluster_path, 'wb') as file:
    #     pickle.dump(sparseCluster, file)
        
    return mapping#, cluster_matrix, ratios, num_1, num_2, unique_combined_values

def run3D(s, slice2, mappingPi, aRatio, b):
    NEWslice = s.copy()
    NEWslice2 = slice2.copy()

    NEWslice.obs['align_link'] = range(s.shape[0])
    NEWslice.obs.spatial_domain = NEWslice.obs.spatial_domain.astype('category')
    adata_list=[]
    adata_list.append(NEWslice)
    NEWslice2.obs['align_link'] = range(slice2.shape[0])
    pi0 = 0
    for j in range(mappingPi.shape[1]):
        pi = mappingPi[:, j]
        if max(pi) != min(pi):
            jj = np.argmax(pi)
            NEWslice2.obs['align_link'][j] = jj
        else:
            NEWslice2.obs['align_link'][j] = nonExist
            pi0 += 1
    print("spots in slice2 aren't aligned to slice1:", pi0)
    NEWslice2.obs.spatial_domain = NEWslice2.obs.spatial_domain.astype('category')
    adata_list.append(NEWslice2)
    ad_list, warp_info = cf.pp.tD.align(adata_list,
        cluster_key='align_link',
        n_neighbors = 1,
        n_threads=10,
        p=2,
        a=aRatio,
        b=b,
        write_loc_path=None#osp.join(output_dir, 'coor_'+file_name+'.csv')
        )   
    return ad_list, warp_info

from typing import List, Dict, Any

def build_groups_items(items: List[str], k: int, overlap: int = 1) -> List[Dict[str, Any]]:
    if k <= 0:
        raise ValueError("k must be > 0")
    if not (0 <= overlap < k):
        raise ValueError("overlap must satisfy 0 <= overlap < k")

    step = k - overlap
    groups = []
    gid = 0
    start = 0
    while start + k <= len(items):
        groups.append({
            "group_id": gid,
            "items": items[start:start + k],
        })
        gid += 1
        start += step
    return groups

def runALL(out, dataname, slice_ids, slices, Rad_cutoff, knn_neigh, margin, clusterkey, spot_sizeStaligner, clu, overlap, alpha_value, aRatio, b, round, GT): 
    seeds_to_run = [2024, 1, 2, 3, 4, 10, 11, 12, 13, 14]
    SEED = seeds_to_run[round]
    localOT_deg = []
    integ_dir = osp.join(out, dataname, str(round+1), "integration")
    align_dir = osp.join(out, dataname, str(round+1),"alignment")
    threeD_dir = osp.join(out, dataname, str(round+1), "threeD")
    if not os.path.exists(integ_dir):
        os.makedirs(integ_dir)
    if not os.path.exists(align_dir):
        os.makedirs(align_dir)
    if not os.path.exists(threeD_dir):
        os.makedirs(threeD_dir)  
    end_no = len(slice_ids)
    print('number of slcies: ', end_no)
    
    new_slices = []
    overalstart_time = time.time()
    groups = build_groups_items(slices, k= clu, overlap=overlap)
    item_lists = [g["items"] for g in groups]
    groups2 = build_groups_items(slice_ids, k= clu, overlap=overlap)
    item_lists2 = [g["items"] for g in groups2]
    idx = {x: i for i, x in enumerate(slice_ids)}
    group_indices = [[idx[x] for x in g] for g in item_lists2]
    for i, section_ids in enumerate(item_lists2):
        subslices = item_lists[i]
        # print(subslices)
        subindex = group_indices[i] # index of the slices in the orignal list 
        # parity = parities[i]
        if GT == "False":
            file_name = str(section_ids[0])+'_'+str(section_ids[-1])
            start_time = time.time()
            Batch_new = integ(subslices, section_ids, integ_dir, SEED, Rad_cutoff, knn_neigh, margin, clusterkey, spot_sizeStaligner)
            saveT=[time.time()-start_time]
            time_path = osp.join(integ_dir, file_name+"_Time.csv" )
            np.savetxt(time_path, saveT, delimiter = ',')
            print('integration run time: ' + str(time.time() - start_time),'s')
        else:
            Batch_new = subslices.copy()
            for j in range(len(section_ids)):
                Batch_new[j].obs[clusterkey] = Batch_new[j].obs['original_clusters']
                section_id = section_ids[j]
                # make spot name unique
                Batch_new[j].obs_names = [x+'_'+str(section_id) for x in Batch_new[j].obs_names]
                
        for j in range(len(section_ids)-1):
            slice1 = Batch_new[j].copy()
            slice2 = Batch_new[j+1].copy()
            file_name = section_ids[j]+'_'+section_ids[j+1]
            
            start_time = time.time()
            mappingPi = align(slice1, slice2, alpha_value, clusterkey, align_dir, file_name, used_device)
            saveT=[time.time()-start_time]
            time_path = osp.join(align_dir, file_name+"_Time.csv" )
            np.savetxt(time_path, saveT, delimiter = ',')
            print('alignment run time: ' + str(time.time() - start_time),'s')
            if subindex[j] == 0:
                rows = slice1.shape[0]
                tX = (1/rows)*(np.ones((rows, 1))).sum(axis=1).dot(slice1.obsm['spatial'])
                X = slice1.obsm['spatial'] - tX
                s = slice1.copy()
                s.obsm['spatial'] = X
                # s.obsm['spatial_aligned'] = X
                # s.obs['align_link'] = range(rows)
                slice1 = s.copy()
                new_slices.append(s.copy())
            else:
                slice1.obsm['spatial'] = new_slices[subindex[j]].obsm['spatial']
            start_time = time.time()
            slice1.obs['spatial_domain'] = slice1.obs[clusterkey]
            slice2.obs['spatial_domain'] = slice2.obs[clusterkey]
            print(slice1)
            print(slice2)
            adata_list, warp_info = run3D(slice1, slice2, mappingPi, aRatio, b)
            adata_list[1].obsm['spatial_aligned'] = adata_list[1].obsm['spatial_aligned'].to_numpy()[:, :2]
            adata_list[1].obsm['spatial'] = adata_list[1].obsm['spatial_aligned']
            new_slices.append(adata_list[1])
            saveT=[time.time()-start_time]
            time_path = osp.join(threeD_dir, file_name+"_Time.csv" )
            np.savetxt(time_path, saveT, delimiter = ',')
            print('3D run time: ' + str(time.time() - start_time),'s')

    gtLabels = []
    coo = pd.DataFrame() 
    for i,L in enumerate(new_slices):
        for lbl in L.obs['original_clusters']:
            gtLabels.append(lbl)
            # cmap_.append(c_dict[lbl])
        loc = pd.DataFrame(new_slices[i].obsm['spatial'].copy(), columns=['X', 'Y'])  # Convert to DataFrame with 'X', 'Y' columns
        loc['Z'] = i
        # Add cell names from adata.obs_names
        loc['cell_name'] = L.obs_names.tolist()
        coo = pd.concat([coo,loc],axis=0)
    # coords = coo.values[:,:3]
    coo['gt_labels'] = gtLabels

    # Set 'cell_name' as the index to replace the default numeric index
    coo.set_index('cell_name', inplace=True)
    if dataname == 'for_mHypothalamus':
        dataname = 'mHypothalamus'
    elif dataname == 'for_paste1sim_noPseudo':
        dataname = 'simu_data'
    elif dataname == 'for_DLPFC_realData':
        if '151507' in slice_ids:
            dataname  = '151507_151510'
        elif '151669' in slice_ids:
            dataname  = '151669_151672'
        else:
            dataname ='151673_151676'
        threeD_dir = osp.join(threeD_dir, dataname)
        dataname = 'DLPFC_'+ dataname
        if not os.path.exists(threeD_dir):
            os.makedirs(threeD_dir)
    elif dataname == 'for_merfish_mouse_brain':
        dataname = 'merfish'
    elif dataname == 'HMlymphNode':
        dataname = 'lymph'
    elif dataname == 'mHemibrain':
        dataname = 'mHemi'
    elif dataname ==  "Embryo8stages":
        dataname = 'embryo_E9.5_E16.5'
    else:
        dataname = dataname
    coo.to_csv(osp.join(threeD_dir, "aligned_spatial.csv")) # this is for 3D visulizer purpose z scale = 1
    
    end_time = time.time()
    saveT=[end_time-overalstart_time]
    time_path = osp.join(out, dataname,str(round+1), "OverallTime.csv" )
    np.savetxt(time_path, saveT, delimiter = ',')

    return saveT
    


