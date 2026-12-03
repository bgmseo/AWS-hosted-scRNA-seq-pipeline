"""
Quality control and normalization
QC (Quality Control) 필터링(유전자 수, mito%)과 정규화, HVG 추출까지 한 번에 처리

Limits are set per dataset, because chemistry and sequencing depth differ between
datasets. A dataset without an entry stops the run instead of getting a default.
Look at data/qc_limits.png before accepting the limits for a new dataset.
"""
import os

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import scanpy as sc

QC_LIMITS = {
    'GSE125970': {'min_genes': 200, 'max_genes': 4500, 'max_pct_mt': 25},
}


def plot_limits(adata, limits: dict, out_png: str):
    """Distribution of each QC metric, with the limits as red lines."""
    fig, axes = plt.subplots(1, 2, figsize=(9, 3))
    axes[0].hist(adata.obs['n_genes_by_counts'], bins=60)
    axes[0].axvline(limits['min_genes'], color='red')
    axes[0].axvline(limits['max_genes'], color='red')
    axes[0].set_xlabel('genes per cell')
    axes[1].hist(adata.obs['pct_counts_mt'], bins=60)
    axes[1].axvline(limits['max_pct_mt'], color='red')
    axes[1].set_xlabel('% mitochondrial counts')
    fig.tight_layout()
    fig.savefig(out_png, dpi=150)
    plt.close(fig)


def qc_and_normalize(input_h5ad: str, limits_png: str):
    adata = sc.read_h5ad(input_h5ad)
    dataset = adata.uns.get('dataset')
    if dataset not in QC_LIMITS:
        raise KeyError(f'No QC limits for dataset {dataset!r}. Add an entry to QC_LIMITS.')
    limits = QC_LIMITS[dataset]
    print(f'[INFO] Pre-QC: {adata.n_obs} cells, {adata.n_vars} genes. Limits: {limits}')

    adata.var['mt'] = adata.var_names.str.startswith('MT-')
    if not adata.var['mt'].any():
        raise ValueError("No genes start with 'MT-', so the mitochondrial filter would pass every cell.")
    sc.pp.calculate_qc_metrics(adata, qc_vars=['mt'], percent_top=None, log1p=False, inplace=True)
    plot_limits(adata, limits, limits_png)

    n_genes, pct_mt = adata.obs['n_genes_by_counts'], adata.obs['pct_counts_mt']
    keep = (
        (n_genes >= limits['min_genes'])
        & (n_genes <= limits['max_genes'])
        & (pct_mt < limits['max_pct_mt'])
    )
    adata = adata[keep].copy()
    print(f'[INFO] Post-QC: {adata.n_obs} of {keep.size} cells kept')

    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    sc.pp.highly_variable_genes(adata, flavor='seurat', n_top_genes=2000)
    print(f"[INFO] HVGs: {adata.var['highly_variable'].sum()} genes")
    return adata


if __name__ == '__main__':
    BASE = os.path.join(os.path.dirname(__file__), '..', 'data')
    OUT_FILE = os.path.join(BASE, 'qc_normalized.h5ad')
    adata_qc = qc_and_normalize(os.path.join(BASE, 'counts.h5ad'), os.path.join(BASE, 'qc_limits.png'))
    adata_qc.write_h5ad(OUT_FILE)
    print(f'[INFO] Saved QC-normalized AnnData to {OUT_FILE}')
