  

# 3D model of ComFlow
Our 3D reconstruction framework consists of three main steps: joint clustering, local mapping, and 3D alignment.

![ComFlow 3D model pipeline](../../figures/3Dpipelinefig.png)
**Inputs:** spatial transcriptomics (ST) datasets, the number of cell types/regions.

**Outputs:** updated coordinates

## Installation
Install from PyPI by ```python pip install comflow```or install from source by cd to this directory and ```python pip install ```.

## Usage
### Basic usage
*Import packages*

```python
import time
import sys
import scanpy as sc
import os 
import os.path as osp
import pandas as pd
from pathlib import Path
import anndata
import comflow as cf

# ## change inputs here 
# """BRCA_3D"""
slice_ids = ["0", "1", "2", "3"]
dataname = "BRCA_5_GT"
celltype_key = 'Celltype'
GT = "True" # if use GT cell types in alignment & 3D (no need to do integration)

slices = [] #this is the original data
section_file = "/maiziezhou_lab4/Datasets/ST_datasets/BRCA_Human_3Ddataset_5/BRCA_Human_3Ddataset_5.h5ad"
adata = anndata.read_h5ad(section_file) 
adata.obs["slice"] = adata.obs_names.str.split("-").str[-1]
adata.obsm["spatial"] = adata.obsm["spatial"][:, :2]
for slice_name in slice_ids:
    slice1=adata[adata.obs["slice"] == 'slice'+slice_name]
    slice1.obs['original_clusters']=slice1.obs[celltype_key]
    slices.append(slice1)

## parameter to run Staligner
Rad_cutoff =150
knn_neigh = 50
margin=1.0
# min_dis = 200 # this is used to find similar spots in extending slice
clusterkey = "mclust"
clu = 4 # how many slices together in integration
overlap = 0 # how many slices overlapped across concecutive integrations

spot_sizeStaligner = 35 # this is used in staligner alignment plot
spot_sizeStaligner = 200 # this is used in staligner alignment plot
alpha_value = 0
alpha_value = 0.1
aRatio = 1 # coefficient of alignment info. in 3D obj
b = 1 # coefficient of counted cluster spots rate in 3D obj
#######################

out_dir = '/maiziezhou_lab/manfeifei/0Projects/localOT'

for round in range(1):
    overalstart_time = time.time()
    coo = cf.pp.runALL(out_dir, dataname, slice_ids, slices, Rad_cutoff, knn_neigh, margin, clusterkey, spot_sizeStaligner, clu, overlap, alpha_value, aRatio, b, round, GT)
    print('overall running time: ' + str(time.time() - overalstart_time),'s')

```

## References
Xie, M. B., Zhu, Y., Hu, Y., Kim, M., Liu, Y. H., Huang, J., Li, B., Rafat, M., Meltzer,S., Hwang, T. H., Cang, Z., Zhao, Y., Zhou, X. M.. ComFlow: an optimal transport framework for deciphering intra- and intercellular signaling landscapes in 2D and 3D tissue systems. *https://www.biorxiv.org/content/10.64898/2026.12.18.775275v1*
