"""
Save UMAP and t-SNE plots colored by Leiden cluster
"""
import os

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import scanpy as sc


def visualize(input_h5ad: str, output_dir: str):
    adata = sc.read_h5ad(input_h5ad)
    print(f'[INFO] Loaded AnnData with {adata.n_obs} cells for visualization')
    for name, plot in (('umap', sc.pl.umap), ('tsne', sc.pl.tsne)):
        path = os.path.join(output_dir, f'{name}_clusters.png')
        fig = plot(adata, color='leiden', return_fig=True)
        fig.savefig(path, dpi=150, bbox_inches='tight')
        plt.close(fig)
        print(f'[INFO] Saved plot to {path}')


if __name__ == '__main__':
    BASE = os.path.join(os.path.dirname(__file__), '..', 'data')
    visualize(os.path.join(BASE, 'umap_clusters.h5ad'), BASE)
