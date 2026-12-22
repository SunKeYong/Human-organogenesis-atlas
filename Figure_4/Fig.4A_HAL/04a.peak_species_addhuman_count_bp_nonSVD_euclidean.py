#export LD_LIBRARY_PATH=/miniconda3/lib:$LD_LIBRARY_PATH

# =======================
# Imports
# =======================
import os
import gc
import numpy as np
import pandas as pd
import scanpy as sc
import anndata as ad
import scipy.sparse as sp
from scipy.sparse import csr_matrix
from sklearn.decomposition import TruncatedSVD

# =======================
# Paths
# =======================
#matrix_path = "/home/oulin/hal_447/alignment_fraction/peak_species_alignment_count_bp_matrix.tsv"
matrix_path = "/home/oulin/hal_447/alignment_fraction/peak_species_alignment_count_bp_addhuman_matrix.tsv"
outdir = "/home/oulin/hal_447/alignment_fraction/plot"
os.makedirs(outdir, exist_ok=True)

# =======================
# Read matrix
# =======================
mat = pd.read_csv(
    matrix_path,
    sep="\t",
    index_col=0
)

species_cols = [
    c for c in mat.columns
    if "Anc" not in c
]

print("matrix shape:", mat.shape)
print("species number:", len(species_cols))

#
X = mat[species_cols].to_numpy(dtype=np.float32)
X = np.nan_to_num(X, nan=0.0)

peak_names = mat.index.astype(str).values

print("X shape:", X.shape)

# -----------------------
# 3. 构建 AnnData
# -----------------------
peaks_adata = ad.AnnData(X=X)
peaks_adata.obs_names = peak_names
peaks_adata.var_names = species_cols

# 保存每个 peak align 到多少 species
X_frac = X / 501
row_sum_keep_09 = (X_frac >= 0.9).sum(axis=1)
#row_sum_keep_09 = (X > 500 * 0.9).sum(axis=1)
peaks_adata.obs["n_species_frac_gt_0.9"] = row_sum_keep_09


# -----------------------
# 6. Neighbors + UMAP
# -----------------------
sc.pp.neighbors(
    peaks_adata,
    use_rep="X",
    n_neighbors=15,
    metric="euclidean",
    random_state=0
)

sc.tl.umap(
    peaks_adata,
    min_dist=0.05,
    random_state=0
)

# -----------------------
# 7. Save
# -----------------------
#out_h5ad = os.path.join(outdir, f"peak_adata_count_bp.h5ad")
out_h5ad = os.path.join(outdir, f"peak_adata_count_bp_addhuman_originalMatri_euclideanDistance.h5ad")
peaks_adata.write_h5ad(out_h5ad)

print("saved:", out_h5ad)