"""
Gene network backbone from conditional mutual information (CMI), and its core

CMI measures how much two genes change together among cells at a similar pseudotime.
It has no direction, so the edges are undirected and say nothing about which gene
controls which.

knncmi stores an n x n distance matrix per column, so cells are subsampled and only
three columns (gene, gene, window) are passed for each pair.
"""
import os

import networkx as nx
import numpy as np
import pandas as pd
import scanpy as sc
from joblib import Parallel, delayed
from knncmi.knncmi import cmi as conditional_mi


def prepare_expression(adata, n_genes: int, n_cells: int, n_windows: int, seed: int = 0):
    """Dense cells x genes table of the most variable genes, plus a pseudotime window column."""
    adata = adata[np.isfinite(adata.obs['dpt_pseudotime'])]
    variance = adata.to_df().var()
    top = variance.nlargest(n_genes).index
    if adata.n_obs > n_cells:
        pick = np.random.default_rng(seed).choice(adata.n_obs, n_cells, replace=False)
        adata = adata[np.sort(pick)]
    expr = adata[:, top].to_df().astype('float64')
    # equal-sized windows, so that every window has enough cells
    window = pd.qcut(adata.obs['dpt_pseudotime'], n_windows, labels=False)
    # text, so knncmi treats the window as a category and not as a distance
    expr['pt_window'] = window.astype(int).map('w{}'.format).to_numpy()
    return expr


def infer_grn_backbone(expr: pd.DataFrame, k: int = 5, n_jobs: int = 2) -> pd.DataFrame:
    """Symmetric CMI matrix. The diagonal (a gene with itself) is left at 0."""
    genes = [c for c in expr.columns if c != 'pt_window']
    pairs = [(i, j) for i in range(len(genes)) for j in range(i + 1, len(genes))]
    values = Parallel(n_jobs=n_jobs)(
        delayed(conditional_mi)([genes[i]], [genes[j]], ['pt_window'], k, expr[[genes[i], genes[j], 'pt_window']])
        for i, j in pairs
    )
    cmi = np.zeros((len(genes), len(genes)))
    for (i, j), v in zip(pairs, values):
        cmi[i, j] = cmi[j, i] = v
    return pd.DataFrame(cmi, index=genes, columns=genes)


def extract_core_network(cmi: pd.DataFrame, threshold: float) -> nx.Graph:
    """Largest connected part of the network, keeping edges with CMI above the threshold."""
    graph = nx.Graph()
    for i, a in enumerate(cmi.index):
        for b in cmi.columns[i + 1:]:
            if cmi.at[a, b] > threshold:
                graph.add_edge(a, b, cmi=cmi.at[a, b])
    if graph.number_of_edges() == 0:
        raise ValueError(f'No edges have CMI above {threshold}')
    return graph.subgraph(max(nx.connected_components(graph), key=len)).copy()


def main(base: str, n_genes: int = 50, n_cells: int = 1000, n_windows: int = 5, threshold: float = 0.2):
    adata = sc.read_h5ad(os.path.join(base, 'pseudotime.h5ad'))
    expr = prepare_expression(adata, n_genes, n_cells, n_windows)
    print(f'[INFO] CMI on {expr.shape[0]} cells, {expr.shape[1] - 1} genes')
    cmi = infer_grn_backbone(expr)
    cmi.to_csv(os.path.join(base, 'cmi_backbone.csv'))
    core = extract_core_network(cmi, threshold)
    nx.to_pandas_edgelist(core).to_csv(os.path.join(base, 'core_network_edges.csv'), index=False)
    pd.DataFrame(sorted(core), columns=['gene']).to_csv(os.path.join(base, 'core_network.csv'), index=False)
    print(f'[INFO] Core network: {core.number_of_nodes()} genes, {core.number_of_edges()} edges (CMI > {threshold})')


if __name__ == '__main__':
    main(os.path.join(os.path.dirname(__file__), '..', 'data'))
