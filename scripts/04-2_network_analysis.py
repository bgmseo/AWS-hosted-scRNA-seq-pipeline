# File: scripts/05_network_analysis.py
import warnings
# Suppress all UserWarning (e.g., pkg_resources deprecation from louvain)
warnings.filterwarnings("ignore", category=UserWarning)

import os
from anndata import read_h5ad
import pandas as pd
import numpy as np
import networkx as nx
from knncmi.knncmi import cmi as conditional_mi
from scipy.sparse import lil_matrix
from joblib import Parallel, delayed

# 4) GRN backbone: Conditional MI + save
def infer_grn_backbone(
    adata,
    cmi_csv: str,
    k: int = 3,  # Reduced k
    n_windows: int = 5  # Reduced number of windows
):
    # Validate input data
    if 'velocity_pseudotime' not in adata.obs:
        raise ValueError("[ERROR] 'velocity_pseudotime' not found in adata.obs")
    if adata.X is None or adata.X.shape[0] == 0:
        raise ValueError("[ERROR] Expression matrix (adata.X) is empty or invalid")

    # Subset genes (e.g., top 500 by variance)
    top_genes = adata.var_names[np.argsort(np.var(adata.X, axis=0))[-50:]]
    adata = adata[:, top_genes]

    pt = adata.obs['velocity_pseudotime']
    windows = pd.cut(pt, bins=n_windows, labels=False)
    expr_df = pd.DataFrame(
        adata.X.toarray() if hasattr(adata.X, 'toarray') else adata.X,
        index=adata.obs_names,
        columns=adata.var_names
    )
    expr_df['pt_window'] = windows.values
    genes = list(adata.var_names)
    ng = len(genes)

    # Use a sparse matrix to reduce memory usage
    cmi_mat = lil_matrix((ng, ng))

    # Parallelize the computation of CMI
    def compute_cmi_row(i, gi, genes, expr_df, k):
        row = np.zeros(len(genes))
        for j, gj in enumerate(genes):
            row[j] = conditional_mi([gi], [gj], ['pt_window'], k, expr_df)
        return i, row

    results = Parallel(n_jobs=2)(  # Reduced parallel jobs
        delayed(compute_cmi_row)(i, gi, genes, expr_df, k) for i, gi in enumerate(genes)
    )

    for i, row in results:
        cmi_mat[i, :] = row

    # Save the CMI matrix
    cmi_df = pd.DataFrame(cmi_mat.toarray(), index=genes, columns=genes)
    cmi_df.to_csv(cmi_csv)
    print(f"[INFO] CMI saved to {cmi_csv}")
    return cmi_df

# 5) Core network: SCC extraction + save
def extract_core_network(
    cmi_df: pd.DataFrame,
    core_csv: str,
    threshold: float = 0.2  # Increased threshold
):
    # Create a directed graph based on the threshold
    G = nx.DiGraph(
        ((i, j) for i in cmi_df.index for j in cmi_df.columns if cmi_df.at[i, j] > threshold)
    )

    # Check if the graph is empty
    if len(G) == 0:
        raise ValueError("[ERROR] No edges in the graph meet the threshold condition")

    # Extract the largest strongly connected component
    core = max(nx.strongly_connected_components(G), key=len)
    pd.DataFrame(sorted(core), columns=['gene']).to_csv(core_csv, index=False)
    print(f"[INFO] Core network saved to {core_csv}")
    return core

if __name__ == '__main__':
    BASE         = os.path.join(os.path.dirname(__file__), '..', 'data')
    INTERMEDIATE = os.path.join(BASE, 'analysis_step2.h5ad')
    CMI_CSV      = os.path.join(BASE, 'cmi_backbone.csv')
    CORE_CSV     = os.path.join(BASE, 'core_network.csv')

    # Validate output directory permissions
    if not os.access(BASE, os.W_OK):
        raise PermissionError(f"[ERROR] Cannot write to directory: {BASE}")

    adata = read_h5ad(INTERMEDIATE)
    cmi_df = infer_grn_backbone(adata, CMI_CSV)
    core = extract_core_network(cmi_df, CORE_CSV)