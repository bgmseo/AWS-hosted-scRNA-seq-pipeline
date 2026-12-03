"""
Download GEO supplementary files and convert raw counts to an AnnData object
GEO 보조 파일을 다운로드하고 raw UMI counts를 AnnData 객체로 변환합니다.
"""
import os
import subprocess

import pandas as pd
import scanpy as sc
from scipy.sparse import csr_matrix

DATASET = 'GSE125970'
SUPPL_URL = f'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE125nnn/{DATASET}/suppl'
CELL_INFO_URL = f'{SUPPL_URL}/{DATASET}_cell_info.txt.gz'
RAW_COUNTS_URL = f'{SUPPL_URL}/{DATASET}_raw_UMIcounts.txt.gz'
DATA_DIR = os.path.join(os.path.dirname(__file__), '..', 'data')


def download_file(url: str, dest: str):
    """Download url to dest. A partial or failed download never leaves a file at dest."""
    if os.path.exists(dest):
        print(f'[INFO] File {dest} already exists. Skipping download.')
        return
    part = dest + '.part'
    # -f: fail on HTTP errors instead of saving the error page as data
    subprocess.run(['curl', '-fL', url, '-o', part], check=True)
    os.replace(part, dest)
    print(f'[INFO] Downloaded {url} to {dest}')


def main():
    os.makedirs(DATA_DIR, exist_ok=True)
    cell_info_path = os.path.join(DATA_DIR, f'{DATASET}_cell_info.txt.gz')
    raw_counts_path = os.path.join(DATA_DIR, f'{DATASET}_raw_UMIcounts.txt.gz')
    download_file(CELL_INFO_URL, cell_info_path)
    download_file(RAW_COUNTS_URL, raw_counts_path)

    # genes x cells -> cells x genes (scanpy expects cells as rows)
    counts = pd.read_csv(raw_counts_path, sep='\t', index_col=0).T
    cell_info = pd.read_csv(cell_info_path, sep='\t', index_col=0)

    missing = counts.index.difference(cell_info.index)
    if len(missing) > 0:
        raise ValueError(f'{len(missing)} cells have counts but no metadata, e.g. {missing[0]}')

    adata = sc.AnnData(
        X=csr_matrix(counts.to_numpy(dtype='float32')),
        obs=cell_info.loc[counts.index],
        var=pd.DataFrame(index=counts.columns),
    )
    adata.uns['dataset'] = DATASET  # used to look up the QC limits
    print(f'[INFO] Created AnnData with {adata.n_obs} cells and {adata.n_vars} genes')

    h5ad_out = os.path.join(DATA_DIR, 'counts.h5ad')
    adata.write_h5ad(h5ad_out)
    print(f'[INFO] Saved AnnData to {h5ad_out}')


if __name__ == '__main__':
    main()
