"""
Load single-cell count matrix into an AnnData object
저장된 counts.h5ad 파일을 불러와 AnnData 객체를 생성하고 정보 출력
"""
import os

import scanpy as sc


def load_data(h5ad_path: str):
    if not os.path.exists(h5ad_path):
        raise FileNotFoundError(f'File not found: {h5ad_path}')
    adata = sc.read_h5ad(h5ad_path)
    print(f'[INFO] Loaded AnnData with {adata.n_obs} cells and {adata.n_vars} genes.')
    return adata


def inspect_adata_head(adata, n=5):
    """발현 매트릭스(X), 세포 메타데이터(obs), 유전자 목록(var)의 첫 n개 행을 보여줍니다."""
    print(f'[X] first {n} cells:')
    print(adata[:n].to_df(), '\n')  # slice first, so the full matrix is never made dense
    print(f'[obs] first {n} cells:')
    print(adata.obs.head(n), '\n')
    print(f'[var] first {n} genes:')
    print(adata.var.head(n), '\n')


if __name__ == '__main__':
    H5AD_FILE = os.path.join(os.path.dirname(__file__), '..', 'data', 'counts.h5ad')
    adata = load_data(H5AD_FILE)
    print(adata)
    inspect_adata_head(adata, n=5)
