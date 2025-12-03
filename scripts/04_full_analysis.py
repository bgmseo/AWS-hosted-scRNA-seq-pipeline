# File: scripts/04_full_analysis.py
"""
1) run_clustering         – PCA → UMAP → Louvain clustering + UMAP 시각화  
2) infer_trajectory       – scVelo dynamical model로 velocity & pseudotime 계산 + 시각화  
3) infer_grn_backbone     – Conditional MI 계산 및 pySCENIC motif 분석  
4) extract_core_network   – SCC 기반 코어 네트워크 추출  

"""
import os
import scanpy as sc
import scvelo as scv
from knncmi.knncmi import cmi as conditional_mi 
import pandas as pd
import networkx as nx
import subprocess
import matplotlib.pyplot as plt
import numpy as np

def load_data(input_h5ad: str):
    """
    input_h5ad: QC-normalized AnnData
    """
    adata = sc.read_h5ad(input_h5ad)
    print(f"[INFO] Loaded AnnData: {adata.n_obs} cells, {adata.n_vars} genes")
    return adata

def run_clustering(
    adata,
    umap_png: str,
    resolution: float = 0.5,
    n_comps: int = 10
):
    """
    Perform PCA, UMAP embedding, Louvain clustering, save UMAP plot.
    - resolution: clustering resolution (higher → more clusters)
    - n_comps: number of principal components
    """
    # 1) PCA for noise reduction & dimensionality reduction
    sc.pp.pca(adata, n_comps=n_comps)
    # 2) Build kNN graph on PCs
    sc.pp.neighbors(adata, n_pcs=n_comps)
    # 3) Louvain clustering
    sc.tl.louvain(adata, resolution=resolution)
    print(f"[INFO] Louvain clustering done (resolution={resolution})")
    # 4) UMAP embedding
    sc.tl.umap(adata)
    sc.pl.umap(adata, color='louvain', show=False)

    plt.savefig(umap_png)
    print(f"[INFO] UMAP clusters saved to {umap_png}")
    return adata

def infer_trajectory(
    adata,
    velocity_png: str,
    n_comps: int = 10,
    n_neighbors: int = 30
):
    """
    scVelo dynamical model pipeline with debug outputs:
    - rebuild neighbor graph
    - filter_and_normalize, moments, recover_dynamics
    - velocity, velocity_graph, velocity_pseudotime
    - save velocity stream plot on UMAP
    """
    # ─────────── 0) Drop & rebuild neighbor graph ───────────
    for key in ['distances', 'connectivities']:
        if key in adata.obsp:
            del adata.obsp[key]
    # ensure PCA embedding
    sc.pp.pca(adata, n_comps=n_comps)
    # rebuild kNN graph
    sc.pp.neighbors(adata, n_pcs=n_comps)
    sc.tl.umap(adata)
    print("[DEBUG] Recomputed PCA + neighbors")

    scv.settings.n_jobs = 8
    sc.pp.highly_variable_genes(adata, flavor='seurat', n_top_genes=300)
    adata = adata[:, adata.var.highly_variable].copy()

    # ensure layers
    if 'spliced' not in adata.layers or 'unspliced' not in adata.layers:
        adata.layers['spliced']   = adata.X.copy()
        adata.layers['unspliced'] = adata.X.copy()
        print(f"[DEBUG] Initialized layers: {list(adata.layers.keys())}")

    # 1) Filter & normalize
    scv.pp.filter_and_normalize(adata)
    print(f"[DEBUG] After filter_and_normalize:")
    print(f"        layers keys = {list(adata.layers.keys())}")

    # 2) Compute moments
    scv.pp.moments(adata, n_pcs=n_comps, n_neighbors=n_neighbors)
    print(f"[DEBUG] After moments:")
    print(f"        Ms shape = {adata.layers['Ms'].shape}, Mu shape = {adata.layers['Mu'].shape}")
    print(f"        obsp keys = {list(adata.obsp.keys())}")

    # 3) Recover dynamics
    scv.tl.recover_dynamics(adata, n_jobs=8)
    print(f"[DEBUG] After recover_dynamics:")
    var_keys = [k for k in adata.var.keys() if k.startswith(('fit_', 'velocity_'))]
    print(f"        var keys added = {var_keys}")

    # 4) Compute RNA velocity & graph
    scv.tl.velocity(adata, mode='dynamical')
    scv.tl.velocity_graph(adata)
    print(f"[DEBUG] After velocity & velocity_graph:")
    print(f"        obsp keys now = {list(adata.obsp.keys())}")

    # 5) Assign pseudotime
    scv.tl.velocity_pseudotime(adata)
    pt = adata.obs['velocity_pseudotime']
    print(f"[DEBUG] After velocity_pseudotime: range = {pt.min():.3f} – {pt.max():.3f}")

    # 6) Plot & save
    scv.pl.velocity_embedding_stream(
        adata,
        basis='umap',
        color='velocity_pseudotime',
        show=False
    )
    plt.savefig(velocity_png)
    print(f"[INFO] Velocity stream plot saved to {velocity_png}")

    return adata

def infer_grn_backbone(
    adata,                # 이미 로드된 AnnData 객체
    cmi_csv: str,         # 결과 CSV 파일 경로
    k: int = 5,
    n_windows: int = 20
):
    pt = adata.obs['velocity_pseudotime']

    # 2) Discretize pseudotime into windows
    windows = pd.cut(pt, bins=n_windows, labels=False)

    # 3) Build cells×genes DataFrame, then add 'pt_window'
    expr_df = pd.DataFrame(
        adata.X.toarray() if hasattr(adata.X, "toarray") else adata.X,
        index=adata.obs_names,
        columns=adata.var_names
    )
    expr_df['pt_window'] = windows.values  # conditioning variable

    genes = list(adata.var_names)
    ng = len(genes)

    # 4) Compute CMI matrix (genes × genes)
    cmi_mat = np.zeros((ng, ng), dtype=float)
    for i, gi in enumerate(genes):
        for j, gj in enumerate(genes):
            # x_vars, y_vars 는 리스트 형태로 전달
            cmi_mat[i, j] = conditional_mi(
                [gi],            # x = gene_i
                [gj],            # y = gene_j
                ['pt_window'],   # z = pseudotime window
                k,               # k‐NN hyperparameter
                expr_df          # DataFrame: cells×(genes + pt_window)
            )
        if (i+1) % 50 == 0 or i == ng-1:
            print(f"[DEBUG] CMI computed for {i+1}/{ng} genes")

    # 5) Save to CSV
    cmi_path = os.path.join(output_dir, 'cmi_backbone.csv')
    os.makedirs(os.path.dirname(cmi_path), exist_ok=True)
    pd.DataFrame(cmi_mat, index=genes, columns=genes).to_csv(cmi_path)
    print(f"[INFO] Conditional MI matrix saved to {cmi_path}")

    return pd.DataFrame(cmi_mat, index=genes, columns=genes)

def extract_core_network(
    cmi_df: pd.DataFrame,
    output_dir: str,
    threshold: float = 0.1
):
    G = nx.DiGraph(((i,j) 
                    for i in cmi_df.index 
                    for j in cmi_df.columns 
                    if cmi_df.at[i,j] > threshold))
    core = max(nx.strongly_connected_components(G), key=len)
    core_path = os.path.join(output_dir, 'core_network.csv')
    ensure_dir(core_path)
    pd.DataFrame(sorted(core), columns=['gene']).to_csv(core_path, index=False)
    print(f"[INFO] Core network saved: {core_path}")
    return core

def save_final(adata, output_h5ad: str):
    ensure_dir(output_h5ad)
    adata.write_h5ad(output_h5ad)
    print(f"[INFO] Final AnnData: {output_h5ad}")

if __name__ == '__main__':
    BASE          = os.path.join(os.path.dirname(__file__), '..', 'data')
    INPUT         = os.path.join(BASE, 'qc_normalized.h5ad')
    UMAP_PNG      = os.path.join(BASE, 'umap_clusters.png')
    VELOCITY_PNG  = os.path.join(BASE, 'velocity_stream.png')
    CMI_CSV       = os.path.join(BASE, 'cmi_backbone.csv')
    CORE_CSV      = os.path.join(BASE, 'core_network.csv')
    OUTPUT_FULL   = os.path.join(BASE, 'analysis_full.h5ad')

    # 1) Load
    BASE = os.path.join(os.path.dirname(__file__), '..', 'data')
    adata = load_data(os.path.join(BASE,'qc_normalized.h5ad'))
    adata = run_clustering(adata, BASE)
    adata = infer_trajectory(adata, BASE)
    cmi_df = infer_grn_backbone(adata, BASE)
    core = extract_core_network(cmi_df, BASE)
    save_final(adata, os.path.join(BASE,'analysis_full.h5ad'))