"""
Generate dot plot and heatmap for marker genes across clusters
- dotplot: 각 클러스터에서 선택된 마커의 평균 발현과 발현 세포 비율을 점 크기/색상으로 표현
- heatmap: 클러스터별 마커 유전자의 발현 강도를 색상 그라디언트로 표시
"""
import os
import warnings

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import scanpy as sc

# canonical intestinal markers
TOP_MARKERS = [
    'ALPI', 'SLC26A3', 'TMEM37', 'FABP2',  # enterocyte
    'ZG16', 'CLCA1', 'FFAR4', 'TFF3', 'SPINK4',  # goblet
    'LYZ', 'CA7', 'SPIB', 'CA4', 'FKBP1A',  # Paneth-like
    'CHGA', 'CHGB', 'CPE', 'NEUROD1', 'PYY',  # enteroendocrine
]


def visualize_markers(input_h5ad: str, output_dir: str):
    adata = sc.read_h5ad(input_h5ad)
    print(f'[INFO] Loaded AnnData with {adata.n_obs} cells for marker visualization')

    available = [g for g in TOP_MARKERS if g in adata.var_names]
    missing = [g for g in TOP_MARKERS if g not in adata.var_names]
    if missing:
        warnings.warn(f'Skipping missing markers: {missing}')
    if not available:
        raise ValueError('No specified markers found in dataset.')

    dotplot_path = os.path.join(output_dir, 'markers_dotplot.png')
    sc.pl.dotplot(adata, var_names=available, groupby='leiden', return_fig=True).savefig(dotplot_path)
    print(f'[INFO] Dotplot saved to {dotplot_path}')

    heatmap_path = os.path.join(output_dir, 'markers_heatmap.png')
    axes = sc.pl.heatmap(adata, var_names=available, groupby='leiden', show=False)
    axes['heatmap_ax'].figure.savefig(heatmap_path, dpi=150, bbox_inches='tight')
    plt.close('all')
    print(f'[INFO] Heatmap saved to {heatmap_path}')


if __name__ == '__main__':
    BASE = os.path.join(os.path.dirname(__file__), '..', 'data')
    visualize_markers(os.path.join(BASE, 'umap_clusters.h5ad'), BASE)
