import os 
import numpy as np
import pandas as pd
from multiprocessing import Pool
from scipy.optimize import minimize, differential_evolution
from sklearn.metrics import pairwise_distances
from sklearn.neighbors import BallTree
from copy import deepcopy
import time
from functools import partial
import math

def rotate_loc(x,y,x0,y0,angle):
    angle = angle/(180/np.pi)
    x1=np.cos(angle)*(x-x0)-np.sin(angle)*(y-y0) + x0
    y1=np.cos(angle)*(y-y0)+np.sin(angle)*(x-x0) + y0
    return x1,y1

# Deprecated
def neighbor_simi(source_loc,target_loc, source_cluster, target_cluster, target_p_dis,k,knn_exclude_cutoff):
    dis_knn_exclude_cutoff = np.median(np.partition(target_p_dis,kth=k+knn_exclude_cutoff,axis=1)[:,k+knn_exclude_cutoff])
    p_dis = pairwise_distances(source_loc,target_loc)
    top5_neighbors = np.argpartition(p_dis,kth=k,axis=1)[:,:k]
    n_simi = []
    for i, sc in enumerate(source_cluster):
        tmp_neighbors = list(top5_neighbors[i])
        tmp_neighbors_reversed = tmp_neighbors[::-1]
        for j in tmp_neighbors_reversed:
            if p_dis[i,j] > dis_knn_exclude_cutoff:
                tmp_neighbors.remove(j)
            else:
                break
        if len(tmp_neighbors) != 0: 
            n_simi.append((target_cluster[tmp_neighbors] == sc).sum()/len(tmp_neighbors))
    return np.mean(n_simi) - (len(n_simi)/i-1)**2

def angBseg(A,B,C,D):
    angle1 = math.atan2(A[1] - B[1], A[0] - B[0])
    angle2 = math.atan2(C[1] - D[1], C[0] - D[0])

    # Compute the angle difference in degrees
    angleDegrees = abs((angle1 - angle2) * 360 / (2 * math.pi))
    return angleDegrees

def neighbor_simi_fast(source_loc,target_loc, source_cluster, target_cluster,target_cluster2, source_cluster2,k,knn_exclude_cutoff,p=2,a=1, b=1):
    fakeV = 1e6
    # target_tree = BallTree(target_loc, leaf_size=15, metric='minkowski')
    # t_dis, _ = target_tree.query(target_loc, k=k+knn_exclude_cutoff)
    # dis_knn_exclude_cutoff = np.median(t_dis[:,k+knn_exclude_cutoff-1])
    # s_dis, nearest_neighbors = target_tree.query(source_loc, k=k)
    # nearest_neighbors[s_dis > dis_knn_exclude_cutoff] = -1
    # kept_ind = (nearest_neighbors != -1).sum(1)>0
    # kept_ind[source_cluster == fakeV] = False
    # if kept_ind.sum() > 0:
    #     nearest_neighbors = nearest_neighbors[kept_ind]
    #     neighbors_cluster = deepcopy(nearest_neighbors)
    #     neighbors_cluster[nearest_neighbors!=-1] = target_cluster[nearest_neighbors[nearest_neighbors!=-1]]
    #     simi = (((neighbors_cluster - source_cluster[kept_ind].reshape(-1,1)) == 0).sum(1)/(neighbors_cluster!=-1).sum(1)).mean()
    # else:
    #     simi = 0
    
    # overlap = kept_ind.sum()/np.sum(source_cluster != fakeV) # only count those have the aligned points

    # p_no = 0 # no. of pairs of directions
    # di_no = 0 # no. of pairs whose direction is aligned

    # for i in range(len(kept_ind)):
    #     #print("spot", i)
    #     if kept_ind[i] and source_cluster[i] < len(target_cluster):
    #         for j in range(i + 1, len(kept_ind)):
    #             if not kept_ind[j] or source_cluster[j] >= len(target_cluster):
    #                 continue
    #             p_no += 1
    #             angle_between = angBseg(source_loc[i], source_loc[j], target_loc[source_cluster[i]], target_loc[source_cluster[j]])
    #             if -90 < angle_between < 90:
    #                 di_no += 1
    #             break

    # if p_no == 0:
    #     dir_r = 0
    # else:
    #     dir_r = di_no/p_no  

    # find indices where source_cluster is valid
    valid_idx = np.where(source_cluster != fakeV)[0]

    # collect distances
    distances = []

    for i in valid_idx:
        x = source_cluster[i]          # cluster value
        src_xy = source_loc[i]          # corresponding source location

        # x is used as an index into target_loc
        tgt_xy = target_loc[int(x)]

        # Euclidean distance
        dist = np.linalg.norm(src_xy - tgt_xy)
        distances.append(dist)

    # average distance
    avg_distance = np.mean(distances)

    k2 = 15
    knn_exclude_cutoff2 = 15
    target_tree = BallTree(target_loc, leaf_size=15, metric='minkowski')
    t_dis, _ = target_tree.query(target_loc, k=k2+knn_exclude_cutoff2)
    dis_knn_exclude_cutoff = np.median(t_dis[:,k2+knn_exclude_cutoff2-1])
    s_dis, nearest_neighbors = target_tree.query(source_loc, k=k2)
    nearest_neighbors[s_dis > dis_knn_exclude_cutoff] = -1
    kept_ind = (nearest_neighbors != -1).sum(1)>0
    if kept_ind.sum() > 0:
        nearest_neighbors = nearest_neighbors[kept_ind]
        neighbors_cluster2 = deepcopy(nearest_neighbors)
        neighbors_cluster2[nearest_neighbors!=-1] = target_cluster2[nearest_neighbors[nearest_neighbors!=-1]]
        simi2 = (((neighbors_cluster2 - source_cluster2[kept_ind].reshape(-1,1)) == 0).sum(1)/(neighbors_cluster2!=-1).sum(1)).mean()
    else:
        simi2 = 0

    overlap2 = kept_ind.sum()/len(source_cluster2)    
    neighbors_simi = a/avg_distance +simi2 - b*((1-overlap2)**p)
    print("a/ave align distance", a/avg_distance)
    print("cluster", simi2)
    print("-b*((1-overlap2)**p)", -b*((1-overlap2)**p))
    print("sum", neighbors_simi)
    return neighbors_simi

def neighbor_simi_new(source_loc,target_loc, source_cluster, target_cluster,k,knn_exclude_cutoff,p=2,a=1):
    target_tree = BallTree(target_loc, leaf_size=15, metric='minkowski')
    source_tree = BallTree(source_loc, leaf_size=15, metric='minkowski')
    t_dis, _ = target_tree.query(target_loc, k=k+knn_exclude_cutoff)
    dis_knn_exclude_cutoff = np.median(t_dis[:,k+knn_exclude_cutoff-1])
    s_dis, target_nearest_neighbors = target_tree.query(source_loc, k=k)
    _, source_nearest_neighbors = source_tree.query(source_loc, k=k)
    target_nearest_neighbors[s_dis > dis_knn_exclude_cutoff] = -1
    kept_ind = (target_nearest_neighbors != -1).sum(1)>0
    if kept_ind.sum() > 0:
        target_nearest_neighbors = target_nearest_neighbors[kept_ind]
        target_neighbors_cluster = deepcopy(target_nearest_neighbors)
        target_neighbors_cluster[target_nearest_neighbors!=-1] = target_cluster[target_nearest_neighbors[target_nearest_neighbors!=-1]]
        source_neighbors_cluster = source_cluster[source_nearest_neighbors][kept_ind]
        cluster_num = max(np.unique(np.concatenate([target_cluster,source_cluster])))+1
        cluster_onehot = np.concatenate([np.eye(cluster_num),np.zeros((1,cluster_num))])
        # simi = (((neighbors_cluster - source_cluster[kept_ind].reshape(-1,1)) == 0).sum(1)/(neighbors_cluster!=-1).sum(1)).mean()
        target_cluster_count = cluster_onehot[target_neighbors_cluster].sum(1)
        source_cluster_count = cluster_onehot[source_neighbors_cluster].sum(1)
        target_cluster_prop = target_cluster_count/target_cluster_count.sum(1,keepdims=True)
        source_cluster_prop = source_cluster_count/source_cluster_count.sum(1,keepdims=True)
        simi = ((source_cluster_prop - target_cluster_prop)**2).sum(1).mean()/2
    else:
        simi = 1
    overlap = kept_ind.sum()/len(source_cluster)
    neighbors_simi = simi + a*((1-overlap)**p)
    # print(simi,overlap)
    return -neighbors_simi

def score(warp_param, target_loc, source_loc, target_cluster, source_cluster,target_cluster2, source_cluster2, k,knn_exclude_cutoff,p,a,b):
    new_source_loc = []
    x0 = 0
    y0 = 0
    #print("ratate degree", warp_param[0])
    for x,y in source_loc:
        new_source_loc.append(rotate_loc(x,y,x0,y0,warp_param[0]))
    new_source_loc = np.array(new_source_loc)
    new_source_loc[:,0] += warp_param[1]
    new_source_loc[:,1] += warp_param[2]
    return -neighbor_simi_fast(new_source_loc, target_loc, source_cluster, target_cluster,target_cluster2, source_cluster2, k, knn_exclude_cutoff,p,a, b)

def optimize(target_loc, source_loc, target_cluster, source_cluster,target_cluster2, source_cluster2, n_neighbors, knn_exclude_cutoff ,p,a, b,bound_alpha,n_threads,*args,**kwargs): 

    source_loc_flip = deepcopy(source_loc)
    source_loc_flip[:,0] = -source_loc_flip[:,0]
    func1 = partial(score, target_loc=target_loc, source_loc=source_loc, target_cluster=target_cluster, source_cluster=source_cluster,target_cluster2=target_cluster2, source_cluster2=source_cluster2,k=n_neighbors,knn_exclude_cutoff=knn_exclude_cutoff,p=p,a=a, b=b)
    opm1 = differential_evolution(func1, 
                                  bounds=((0, 360), (target_loc.min(0)[0]*bound_alpha, target_loc.max(0)[0]*bound_alpha), (target_loc.min(0)[1]*bound_alpha, target_loc.max(0)[1]*bound_alpha)),
                                  workers=n_threads,
                                  updating='immediate' if n_threads == 1 else 'deferred',
                                  *args,
                                  **kwargs)
    score1 = -opm1.fun
    result1 = opm1.x
    print("nonflip", score1, result1)
    func2 = partial(score,target_loc=target_loc, source_loc=source_loc_flip, target_cluster=target_cluster, source_cluster=source_cluster,target_cluster2=target_cluster2, source_cluster2=source_cluster2,k=n_neighbors,knn_exclude_cutoff=knn_exclude_cutoff,p=p,a=a, b=b)
    opm2 = differential_evolution(func2,
                                  bounds=((0, 360), (target_loc.min(0)[0]*bound_alpha, target_loc.max(0)[0]*bound_alpha), (target_loc.min(0)[1]*bound_alpha, target_loc.max(0)[1]*bound_alpha)),
                                  workers=n_threads,
                                  updating='immediate' if n_threads == 1 else 'deferred',
                                  *args,
                                  **kwargs)
    score2 = -opm2.fun
    result2 = opm2.x
    print("flipX", score2, result2)
    if score1 > score2:
        return 0, result1, score1, 1, result2, score2
    else:
        return 1, result2, score2, 0, result1, score1

def align_pairwise(param, n_neighbors, knn_exclude_cutoff,p,a,b, bound_alpha,n_threads,*args,**kwargs):
    i, target_loc,source_loc,target_cluster,source_cluster,target_cluster2,source_cluster2 = param
    flip, result, score, alter_flip, alter_result,alter_score  = optimize(target_loc, source_loc, target_cluster, source_cluster, target_cluster2,source_cluster2, n_neighbors, knn_exclude_cutoff, p,a,b, bound_alpha,n_threads,*args,**kwargs)
    return [i,flip,result[0],result[1],result[2],score,alter_flip,alter_result[0],alter_result[1],alter_result[2],alter_score]

def align(
    ad_list,
    cluster_key='align_link',
    output_path=None,
    raw_loc_key='spatial',
    aligned_loc_key='spatial_aligned',
    n_neighbors=15,
    knn_exclude_cutoff=None,
    p=2,
    a=1,
    b=1,
    bound_alpha=1,
    write_loc_path=None,
    n_threads=1,
    seed=42,
    subset_prop=None,
    *args,
    **kwargs
):
    """Pairwise alignment.
    
    Pairwise align the slices in ad_list. The aligned coordinates are saved in ``.obsm[aligned_loc_key]`` in each slices of ``ad_list``.
    
    Args:
        ad_list: A list containing all slice data in AnnData object.
        cluster_key: A string representing one column of ``obs`` in AnnData object, containing the spatial domain information used for alignment.
        output_path: A string representing the path directory where the alignment parameters are saved. If ``None``, it will be 'Scube_outputs'.
        raw_loc_key: A string representing one key of ``obsm`` in AnnData object of each slice in ``ad_list``, containing the raw coordinates.
        aligned_loc_key: A string written to a key of ``obsm`` in AnnData object of each slice in ``ad_list``, containing the aligned coordinates.
        n_neighbors: A number of neighbors in target slices considered by each spot/cell in source slices.
        knn_exclude_cutoff: A number used to filter the neighbors in MNN. The neighbor will be exclude when the distance of neighbors larger than the median of neareast ``n_neighbors + knn_exclude_cutoff`` neighbors distance in all spots/cells in target slice. If ``None``, it will automatically default to ``n_neighbors``.
        p: Degree of the penalty function.
        a: Coefficient of the penalty function.
        bound_alpha: For the optimized boundary, the multiplier based on the maximum and minimum values of the slice coordinates.
        write_loc_path: A string representing the path directory where the aligned coordinates of all slices are saved. If ``None``, it won't be saved.
        n_threads: The number of parallel threads for the optimization algorithm.
        seed: Seed for the optimization algorithm.
        subset_prop: The downsampling ratio for cells in each slice.
    
    Returns:
        ``None``
    """
    if subset_prop is not None:
        for i in range(len(ad_list)):
            ad_list[i] = ad_list[i][np.random.permutation(ad_list[i].obs_names)[:int(ad_list[i].shape[0]*subset_prop)]].copy()
    if output_path is None:
        output_path = 'Scube_outputs'
    if not os.path.exists(output_path):
        os.makedirs(output_path)
    
    # old: centering X, Y coordinate
    # for i in range(len(ad_list)):
    #     raw_loc = np.asarray(ad_list[i].obsm[raw_loc_key], dtype=np.float32)
    #     raw_loc[:,:2] = raw_loc[:,:2] - np.median(raw_loc[:,:2],axis=0)
    #     ad_list[i].obsm['spatial_pair'] = raw_loc

    # centering X, Y coordinate of slice2
    ad_list[0].obsm['spatial_pair'] = ad_list[0].obsm[raw_loc_key]    
    raw_loc = np.asarray(ad_list[1].obsm[raw_loc_key], dtype=np.float32)
    raw_loc[:,:2] = raw_loc[:,:2] - np.median(raw_loc[:,:2],axis=0)
    ad_list[1].obsm['spatial_pair'] = raw_loc
        
    if knn_exclude_cutoff is None:
        knn_exclude_cutoff = n_neighbors
    
    start = time.time()
    print('Start alignment...')
    res = []
    for i in range(1,len(ad_list)):
        print(f'Alignment slice {i} to {i-1}')
        target_ind = i-1
        source_ind = i
        target_xy = ad_list[target_ind].obsm['spatial_pair'][:,:2]
        source_xy = ad_list[source_ind].obsm['spatial_pair'][:,:2]
        target_cluster = np.asarray(ad_list[target_ind].obs[cluster_key])
        source_cluster = np.asarray(ad_list[source_ind].obs[cluster_key])
        # cluster_name = np.unique(np.concatenate([target_cluster,source_cluster]))
        # cluster_index = np.arange(len(cluster_name))
        # cluster_name = dict(zip(cluster_name, cluster_index))
        # target_cluster = np.array(pd.Series(target_cluster).replace(cluster_name))
        # source_cluster = np.array(pd.Series(source_cluster).replace(cluster_name))

        target_cluster2 = np.asarray(ad_list[target_ind].obs['spatial_domain'])
        source_cluster2 = np.asarray(ad_list[source_ind].obs['spatial_domain'])
        cluster_name2 = np.unique(np.concatenate([target_cluster2,source_cluster2]))
        cluster_index2 = np.arange(len(cluster_name2))
        cluster_name2 = dict(zip(cluster_name2, cluster_index2))
        target_cluster2 = np.array(pd.Series(target_cluster2).replace(cluster_name2))
        source_cluster2 = np.array(pd.Series(source_cluster2).replace(cluster_name2))
        
        unique_values = np.unique(source_cluster2)
        if a is None:
            a = len(target_cluster2)/len(unique_values)
        print("ratio", a)

        param = [i, target_xy, source_xy, target_cluster, source_cluster, target_cluster2, source_cluster2]
        r = align_pairwise(param, n_neighbors=n_neighbors, knn_exclude_cutoff=knn_exclude_cutoff,p=p,a=a,b=b, bound_alpha=bound_alpha, n_threads=n_threads,seed=seed)
        res.append(r)
    
    warp_info=np.array(res,dtype=np.float32)
    np.save(os.path.join(output_path,'warp_info.npy'),warp_info)
    
    warp_info = warp_info[:,:6]
    score = warp_info[:,5]
    print('Runtime: ' + str(time.time() - start),'s')

    ad_list[0].obsm[aligned_loc_key] = ad_list[0].obsm['spatial_pair']
    for i in range(1,len(ad_list)):
        target_ind = i-1
        source_ind = i
        target_loc = ad_list[target_ind].obsm['spatial_pair']
        source_loc = ad_list[source_ind].obsm['spatial_pair']
        target_cluster = np.asarray(ad_list[target_ind].obs[cluster_key])
        source_cluster = np.asarray(ad_list[source_ind].obs[cluster_key])
        old_source_loc = deepcopy(source_loc)
        for r in warp_info[:source_ind][::-1]:
            if r[1] == 1:
                loc_flip = deepcopy(old_source_loc)
                loc_flip[:,0] = -loc_flip[:,0]
                old_source_loc = loc_flip
            new_source_xy = []
            for _x,_y in old_source_loc[:,:2]:
                new_source_xy.append(rotate_loc(_x,_y,0,0,r[2]))
            new_source_xy = np.array(new_source_xy)
            new_source_loc = deepcopy(source_loc)
            new_source_loc[:,:2] = new_source_xy
            # translate loc
            new_source_loc[:,0] += r[3]
            new_source_loc[:,1] += r[4]
            old_source_loc = deepcopy(new_source_loc)
        ad_list[source_ind].obsm[aligned_loc_key] = new_source_loc

    for i in range(len(ad_list)):
        if isinstance (ad_list[i].obsm[raw_loc_key],pd.DataFrame):
            columns = ad_list[i].obsm[raw_loc_key].columns
        elif ad_list[i].obsm[raw_loc_key].shape[1] == 3:
            columns = ['X','Y','Z']
        else:
            columns = ['X','Y']
        aligned_loc = pd.DataFrame(ad_list[i].obsm[aligned_loc_key], columns=columns, index=ad_list[i].obs.index)
        ad_list[i].obsm[aligned_loc_key] = aligned_loc
    
    if write_loc_path is not None:
        coo = pd.DataFrame()
        for i in range(len(ad_list)):
            loc = ad_list[i].obsm[aligned_loc_key]
            coo = pd.concat([coo,loc],axis=0)
        coo.to_csv(write_loc_path)

    return ad_list, warp_info