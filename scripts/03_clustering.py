## File: scripts/03_clustering.py
'''
Perform PCA, UMAP, and Louvain clustering on QC-normalized data
'''
import community as louvain
import scanpy as sc
import os

def cluster_data(input_h5ad: str, output_h5ad: str):
    adata = sc.read_h5ad(input_h5ad)
    print(f"[INFO] Starting clustering for {adata.n_obs} cells, {adata.n_vars} genes")
    # PCA (sparse data 미리 차원 축소)
    sc.pp.pca(adata, n_comps=10)
    # Build neighborhood graph
    sc.pp.neighbors(adata, n_pcs=10)
    # UMAP embedding
    sc.tl.umap(adata)
    # 4) t-SNE (만약 t-SNE를 사용하고 싶다면)
    sc.tl.tsne(adata, n_pcs=10)              # t-SNE embedding 계산
    sc.pl.tsne(adata, color='louvain',        # Louvain 클러스터별 색상 표시
               save='_tsne_clusters.png')    # 파일명 suffix로 저장
    
    # Louvain clustering
    # higher resolution(1.0,1.5) = more clusters; lower resolution (0.2)= fewer clusters
    sc.tl.louvain(adata, resolution=0.5)
    print("[INFO] Clustering done (UMAP + Louvain)")
    # Save UMAP + clusters
    sc.pl.umap(adata, color='louvain', show=False)
    plt.savefig(umap_png)
    print(f"[INFO] UMAP clusters saved to {umap_png}")
    # Save the result
    adata.write_h5ad(output_h5ad)
    print(f"[INFO] Saved clustered AnnData to {output_h5ad}")






if __name__ == '__main__':
    BASE = os.path.join(os.path.dirname(__file__), '..', 'data')
    IN_FILE = os.path.join(BASE, 'qc_normalized.h5ad')
    OUT_FILE = os.path.join(BASE, 'umap_clusters.h5ad')
    cluster_data(IN_FILE, OUT_FILE)

