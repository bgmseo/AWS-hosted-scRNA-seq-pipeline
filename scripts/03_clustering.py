"""
PCA, UMAP, t-SNE and Leiden clustering on QC-normalized data
"""
import os

import scanpy as sc


def cluster_data(input_h5ad: str, output_h5ad: str, n_comps: int = 10, resolution: float = 0.5):
    adata = sc.read_h5ad(input_h5ad)
    print(f'[INFO] Starting clustering for {adata.n_obs} cells, {adata.n_vars} genes')
    sc.pp.pca(adata, n_comps=n_comps, random_state=0)  # uses the highly variable genes
    sc.pp.neighbors(adata, n_pcs=n_comps, random_state=0)
    sc.tl.umap(adata, random_state=0)
    sc.tl.tsne(adata, n_pcs=n_comps, random_state=0)
    # higher resolution (1.0, 1.5) = more clusters; lower resolution (0.2) = fewer clusters
    sc.tl.leiden(adata, resolution=resolution, flavor='igraph', n_iterations=2,
                 directed=False, random_state=0)
    print(f"[INFO] Clustering done: {adata.obs['leiden'].nunique()} Leiden clusters")
    adata.write_h5ad(output_h5ad)
    print(f'[INFO] Saved clustered AnnData to {output_h5ad}')


if __name__ == '__main__':
    BASE = os.path.join(os.path.dirname(__file__), '..', 'data')
    cluster_data(os.path.join(BASE, 'qc_normalized.h5ad'), os.path.join(BASE, 'umap_clusters.h5ad'))
