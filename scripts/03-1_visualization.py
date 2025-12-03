"""
Generate and save UMAP visualization colored by cluster labels

This script reads clustered single-cell data from an h5ad file,
plots UMAP coordinates, and saves the figure as a PNG file.
It assumes the data has been clustered using the Louvain method.
"""
import scanpy as sc
import os

def visualize_umap(input_h5ad: str, output_png: str):
    # Load clustered data
    adata = sc.read_h5ad(input_h5ad)
    print(f"[INFO] Loaded AnnData with {adata.n_obs} cells for visualization")
    # Ensure figure directory
    figdir = os.path.dirname(output_png)
    sc.settings.figdir = figdir
    # Plot UMAP, color by louvain clusters
    sc.pl.umap(adata, color='louvain', save=os.path.basename(output_png))
    print(f"[INFO] Saved UMAP plot to {output_png}")

if __name__ == '__main__':
    BASE = os.path.join(os.path.dirname(__file__), '..', 'data')
    IN_FILE = os.path.join(BASE, 'umap_clusters.h5ad')
    OUT_PNG = os.path.join(BASE, 'umap_clusters.png')
    visualize_umap(IN_FILE, OUT_PNG)
