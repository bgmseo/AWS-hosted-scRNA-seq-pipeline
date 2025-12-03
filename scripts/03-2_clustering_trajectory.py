# File: scripts/04_clustering_trajectory.py
import os
import scanpy as sc
import scvelo as scv
import matplotlib.pyplot as plt

# 1) Load data
def load_data(input_h5ad: str):
    adata = sc.read_h5ad(input_h5ad)
    print(f"[INFO] Loaded AnnData: {adata.n_obs} cells, {adata.n_vars} genes")
    return adata

# 2) Clustering: PCA → UMAP → Louvain + plot

def run_clustering(
     adata,
     umap_png: str,
     resolution: float = 0.5,
     n_comps: int = 10
 ):
     sc.pp.pca(adata, n_comps=n_comps)
     sc.pp.neighbors(adata, n_pcs=n_comps)
     sc.tl.louvain(adata, resolution=resolution)
     print(f"[INFO] Louvain clustering done (resolution={resolution})")
     sc.tl.umap(adata)
     sc.pl.umap(adata, color='louvain', show=False)
     plt.savefig(umap_png)
     print(f"[INFO] UMAP clusters saved to {umap_png}")
     return adata


# 3) Trajectory: velocity & pseudotime + stream plot

def infer_trajectory(
     adata,
     velocity_png: str,
     n_comps: int = 10,
     n_neighbors: int = 30
 ):
     # rebuild graph
     for key in ['distances','connectivities']:
         adata.obsp.pop(key, None)
     sc.pp.pca(adata, n_comps=n_comps)
     sc.pp.neighbors(adata, n_pcs=n_comps)
     sc.tl.umap(adata)

     scv.settings.n_jobs = 8
     sc.pp.highly_variable_genes(adata, flavor='seurat', n_top_genes=300)
     adata = adata[:, adata.var.highly_variable].copy()
     adata.layers['spliced']   = adata.X.copy()
     adata.layers['unspliced'] = adata.X.copy()

     scv.pp.filter_and_normalize(adata)
     scv.pp.moments(adata, n_pcs=n_comps, n_neighbors=n_neighbors)
     scv.tl.recover_dynamics(adata)
     scv.tl.velocity(adata, mode='dynamical')
     scv.tl.velocity_graph(adata)
     scv.tl.velocity_pseudotime(adata)

     scv.pl.velocity_embedding_stream(
         adata,
         basis='umap',
         color='velocity_pseudotime',
         show=False
     )
     plt.savefig(velocity_png)
     print(f"[INFO] Velocity stream plot saved to {velocity_png}")
     return adata


if __name__ == '__main__':
    BASE         = os.path.join(os.path.dirname(__file__), '..', 'data')
    INPUT        = os.path.join(BASE, 'qc_normalized.h5ad')
    UMAP_PNG     = os.path.join(BASE, 'umap_clusters.png')
    VELOCITY_PNG = os.path.join(BASE, 'velocity_stream.png')
    INTERMEDIATE = os.path.join(BASE, 'analysis_step2.h5ad')

    adata = load_data(INPUT)
    adata = run_clustering(adata, UMAP_PNG)
    adata = infer_trajectory(adata, VELOCITY_PNG)
    adata.write_h5ad(INTERMEDIATE)
    print(f"[INFO] Saved intermediate AnnData: {INTERMEDIATE}")