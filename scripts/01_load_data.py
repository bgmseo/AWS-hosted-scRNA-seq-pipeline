## File: scripts/01_load_data.py
"""
Load single-cell count matrix into an AnnData object
저장된 counts.h5ad 파일을 불러와 AnnData 객체를 생성하고 정보 출력
"""
import scanpy as sc
import os

def load_data(h5ad_path: str):
    if not os.path.exists(h5ad_path):
        raise FileNotFoundError(f'File not found: {h5ad_path}')
    adata = sc.read_h5ad(h5ad_path)
    print(f'[INFO] Loaded AnnData with {adata.n_obs} cells and {adata.n_vars} genes.')
    return adata

def inspect_adata_head(adata, n=5):
    """
    AnnData 객체 정보를 출력하고,
    발현 매트릭스(X), 세포 메타데이터(obs), 유전자 목록(var)의
    첫 n개 행을 보여줍니다.
    """
    # AnnData 기본 정보
    print(f'[INFO] Loaded AnnData with {adata.n_obs} cells and {adata.n_vars} genes.\n')
    
    # 1) 발현 매트릭스 첫 n개 세포
    df = adata.to_df()  # cells × genes 형태의 DataFrame
    print(f'[X] 발현 매트릭스 첫 {n}개 세포:')
    print(df.head(n), '\n')
    
    # 2) 세포 메타데이터(obs) 첫 n개
    print(f'[obs] 세포 메타데이터 첫 {n}개:')
    print(adata.obs.head(n), '\n')
    
    # 3) 유전자 목록(var) 첫 n개
    print(f'[var] 유전자 목록 첫 {n}개:')
    print(adata.var.head(n), '\n')

if __name__ == '__main__':
    H5AD_FILE = os.path.join(os.path.dirname(__file__), '..', 'data', 'counts.h5ad')
    adata = load_data(H5AD_FILE)
    print(adata)
    
    # Inspect the AnnData object
    inspect_adata_head(adata, n=5)

    
