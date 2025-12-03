## File: scripts/00_download_convert.py
'''
Download GEO supplementary files and convert raw counts to an AnnData object
GEO 보조 파일을 다운로드하고 raw UMI counts를 AnnData 객체로 변환합니다.
'''

import os  # Operating system interfaces, file path handling
import subprocess  # Run external commands (e.g., curl)
import pandas as pd  # Data manipulation and analysis (tables)
import scanpy as sc  # Single-cell data analysis toolkit

# URLs for GEO supplementary data (cell metadata and raw UMI counts)

CELL_INFO_URL = 'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE125nnn/GSE125970/suppl/GSE125970_cell_info.txt.gz'
RAW_COUNTS_URL = 'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE125nnn/GSE125970/suppl/GSE125970_raw_UMIcounts.txt.gz'
DATA_DIR = os.path.join(os.path.dirname(__file__), '..', 'data')

def download_file(url: str, dest: str):
    """
    Download helper function:
    - url: source address to download
    - dest: local file path to save the downloaded content
    """
    if not os.path.exists(dest):  # If the file does not already exist
        subprocess.run(
            ["curl", "-L", url, "-o", dest],  # Use curl to download (follow redirects)
            check=True  # Throw CalledProcessError if download fails
        )
        print(f'[INFO] Downloaded {url} to {dest}')
    else:
        print(f'[INFO] File {dest} already exists. Skipping download.')  # Skip if present

        
def main():
    # Ensure data directory exists (create if missing)
    os.makedirs(DATA_DIR, exist_ok=True)

    # Define local file paths for downloads
    cell_info_path = os.path.join(DATA_DIR, 'GSE125970_cell_info.txt.gz')
    raw_counts_path = os.path.join(DATA_DIR, 'GSE125970_raw_UMIcounts.txt.gz')

    # Download GEO supplementary files
    download_file(CELL_INFO_URL, cell_info_path)
    download_file(RAW_COUNTS_URL, raw_counts_path)

    # Read raw UMI counts into a pandas DataFrame (genes × cells)
    counts = pd.read_csv(raw_counts_path, sep='\t', index_col=0)
    # Read cell metadata into a DataFrame ; 다운로드 파일 경로 정의: cell metadata와 raw counts
    cell_info = pd.read_csv(cell_info_path, sep='\t', index_col=0)

    # Transpose counts to cells × genes shape (scanpy expects observations as rows)
  
    counts = counts.T

    # Create AnnData object:
    # - X: expression matrix (numpy array)
    # - obs: cell metadata (DataFrame indexed by cell barcodes)
    # - var: gene information (empty DataFrame with gene names as index)
    adata = sc.AnnData(
        X=counts.values,
        obs=cell_info.loc[counts.index],
        var=pd.DataFrame(index=counts.columns)
    )
    print(f'[INFO] Created AnnData with {adata.n_obs} cells and {adata.n_vars} genes')

    # Save AnnData object to .h5ad format for downstream analysis
    h5ad_out = os.path.join(DATA_DIR, 'counts.h5ad')
    adata.write_h5ad(h5ad_out)  # AnnData method to write file
    print(f'[INFO] Saved AnnData to {h5ad_out}')


    adata_loaded = sc.read_h5ad(h5ad_out)
    print(f'[INFO] Loaded AnnData with {adata_loaded.n_obs} cells and {adata_loaded.n_vars} genes')

if __name__ == '__main__':
    main()

