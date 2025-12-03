# File: scripts/02_qc_integration.py
'''
Perform QC (Quality Control) filtering and normalization on AnnData object
QC (Quality Control) 필터링(유전자·세포 개수, mito%)과 정규화, HVG 추출까지 한 번에 처리
'''
import scanpy as sc
import os

def qc_and_normalize(input_h5ad: str, output_h5ad: str):
    """
    1) 입력된 AnnData(.h5ad) 파일을 불러와 QC 및 정규화를 수행
    2) HVG(Highly Variable Genes) 추출
    3) 정제된 결과를 새로운 .h5ad 파일로 저장
    """
    # Load raw data
    adata = sc.read_h5ad(input_h5ad)
    print(f"[INFO] Pre-QC: {adata.n_obs} cells, {adata.n_vars} genes")
    
    # Calculate mitochondrial gene percentage
    adata.var['mt'] = adata.var_names.str.startswith('MT-')
    sc.pp.calculate_qc_metrics(
        adata,
        qc_vars=['mt'],
        percent_top=None,
        log1p=False,
        inplace=True
    )
    
    # QC filters: genes per cell
    sc.pp.filter_cells(adata, min_genes=200)
    sc.pp.filter_cells(adata, max_genes=4500)
    # QC filter: mitochondrial percentage
    adata = adata[adata.obs['pct_counts_mt'] < 15, :]
    print(f"[INFO] Post-QC: {adata.n_obs} cells, {adata.n_vars} genes")
    
    # Normalize and log1p
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    
    # Identify highly variable genes
    sc.pp.highly_variable_genes(
        adata,
        flavor='seurat',
        n_top_genes=2000
    )
    print(f"[INFO] HVGs: {adata.var['highly_variable'].sum()} genes")
    
    return adata

def preview_normalized_and_hvg(adata, n: int = 5):
    """
    정규화된 발현 행렬과 HVG 리스트의 처음 n개 항목을 출력합니다.
    """
    # 1) normalized expression matrix first n rows
    df = adata.to_df()
    print(f"\n[Preview] First {n} rows of normalized expression matrix:")
    print(df.head(n), "\n")
    
    # 2) highly variable genes first n entries
    hvg = adata.var[adata.var['highly_variable']]
    print(f"[Preview] First {n} Highly Variable Genes:")
    print(hvg.index[:n].to_list(), "\n")

if __name__ == '__main__':
    BASE     = os.path.join(os.path.dirname(__file__), '..', 'data')
    IN_FILE  = os.path.join(BASE, 'counts.h5ad')
    OUT_FILE = os.path.join(BASE, 'qc_normalized.h5ad')
    
    # 1) QC & normalization & HVG selection
    adata_qc = qc_and_normalize(IN_FILE, OUT_FILE)
    
    # 2) Save the processed data
    adata_qc.write_h5ad(OUT_FILE)
    print(f"[INFO] Saved QC-normalized AnnData to {OUT_FILE}")
    
    # 3) Preview normalized data and HVGs
    # preview_normalized_and_hvg(adata_qc, n=5)
