"""
Order cells by diffusion pseudotime, starting from a stem cell

RNA velocity needs separate spliced and unspliced counts. GSE125970 only provides total
UMI counts, so velocity cannot be computed from it. Diffusion pseudotime needs only the
expression matrix. It gives an order, and the direction comes from the chosen root cell.

Cells from different samples form separate groups, so an order across samples would mostly
show which sample a cell came from. This step uses one sample only.
"""
import os

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import scanpy as sc

SAMPLE = 'Ileum-2'  # the largest sample
ROOT_CELL_TYPE = 'Stem Cell'  # label in the GEO cell metadata
STEM_MARKERS = ['LGR5', 'OLFM4', 'ASCL2', 'SMOC2']


def choose_root(adata) -> int:
    """Index of the labeled stem cell with the highest stem marker score."""
    sc.tl.score_genes(adata, STEM_MARKERS, score_name='stem_score', random_state=0)
    is_stem = (adata.obs['CellType'] == ROOT_CELL_TYPE).to_numpy()
    if not is_stem.any():
        raise ValueError(f'No cells labeled {ROOT_CELL_TYPE!r}, so there is no root for pseudotime.')
    return int(np.argmax(np.where(is_stem, adata.obs['stem_score'], -np.inf)))


def infer_pseudotime(input_h5ad: str, output_h5ad: str, output_png: str, n_comps: int = 10):
    adata = sc.read_h5ad(input_h5ad)
    adata = adata[adata.obs['Sample_ID'] == SAMPLE].copy()
    if adata.n_obs == 0:
        raise ValueError(f'No cells from sample {SAMPLE!r}')
    print(f'[INFO] {SAMPLE}: {adata.n_obs} cells')
    # the stored PCA, graph and UMAP come from all samples, so compute them again
    sc.pp.highly_variable_genes(adata, flavor='seurat', n_top_genes=2000)
    sc.pp.pca(adata, n_comps=n_comps, random_state=0)
    sc.pp.neighbors(adata, n_pcs=n_comps, random_state=0)
    sc.tl.umap(adata, random_state=0)
    sc.tl.diffmap(adata, random_state=0)
    adata.uns['iroot'] = choose_root(adata)
    sc.tl.dpt(adata)

    pt = adata.obs['dpt_pseudotime']
    n_unreached = int((~np.isfinite(pt)).sum())
    print(f'[INFO] Root cell: {adata.obs_names[adata.uns["iroot"]]}')
    print(f'[INFO] Pseudotime set for {adata.n_obs - n_unreached} cells, {n_unreached} not reachable from the root')
    print(adata.obs.groupby('CellType', observed=True)['dpt_pseudotime'].median().sort_values().round(3))

    fig = sc.pl.umap(adata, color=['dpt_pseudotime', 'CellType'], return_fig=True)
    fig.savefig(output_png, dpi=150, bbox_inches='tight')
    plt.close(fig)
    adata.write_h5ad(output_h5ad)
    print(f'[INFO] Saved {output_h5ad} and {output_png}')


if __name__ == '__main__':
    BASE = os.path.join(os.path.dirname(__file__), '..', 'data')
    infer_pseudotime(
        os.path.join(BASE, 'umap_clusters.h5ad'),
        os.path.join(BASE, 'pseudotime.h5ad'),
        os.path.join(BASE, 'pseudotime.png'),
    )
