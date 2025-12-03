# File: scripts/05_marker_visualization.py
"""
Generate dot plot and heatmap for top marker genes across clusters
- dotplot: 각 클러스터에서 선택된 마커의 평균 발현과 발현 세포 비율을 점 크기/색상으로 표현
- heatmap: 클러스터별 마커 유전자의 발현 강도를 색상 그라디언트로 표시
"""
import scanpy as sc  
import os  
import matplotlib.pyplot as plt  


# 예시 마커 목록(Top markers from rank_genes_groups + canonical markers)
top_markers = [
    'ALPI','SLC26A3','TMEM37','FABP2',  # enterocyte markers
    'ZG16','CLCA1','FFAR4','TFF3','SPINK4',  # goblet
    'LYZ','CA7','SPIB','CA4','FKBP1A',  # Paneth
    'CHGA','CHGB','CPE','NEUROD1','PYY',  # enteroendocrine
]


def visualize_markers(input_h5ad: str, output_dir: str):
    # 1) clustered AnnData 불러오기
    adata = sc.read_h5ad(input_h5ad)
    print(f"[INFO] Loaded AnnData with {adata.n_obs} cells for marker visualization")

    available = [g for g in top_markers if g in adata.var_names]
    missing = [g for g in top_markers if g not in adata.var_names]
    if missing:
        warnings.warn(f"Skipping missing markers: {missing}")
    if not available:
        raise ValueError("No specified markers found in dataset.")
    
    # 2) dot plot 생성: 클러스터별 마커 평균 발현 및 발현 비율
    dotplot_path = os.path.join(output_dir, 'markers_dotplot.png')
    dp = sc.pl.dotplot(
        adata,
        var_names=available,
        groupby='louvain',
        return_fig=True
    )
    # DotPlot.fig은 matplotlib Figure
    dotplot_fig = sc.pl.dotplot(
        adata,
        var_names=available,
        groupby='louvain',
        return_fig=True,   # <- 반드시 True로 설정
        show=True         # False : 화면 출력 없이 내부적으로 그리기
    )
    dotplot_path = os.path.join(output_dir, 'markers_dotplot.png')
    dotplot_fig.savefig(dotplot_path)  # Figure를 PNG로 저장
    print(f"[INFO] Dotplot saved to {dotplot_path}")

    # 4) Heatmap 생성 및 저장
    #    마찬가지로 return_fig=True 로 Figure를 반환받아 저장합니다.
    heatmap_fig = sc.pl.heatmap(
        adata,
        var_names=available,
        groupby='louvain',
        # return_fig=True,   # <- 반드시 True로 설정
        show=True         
    )
    heatmap_fig = plt.gcf()  # 현재 활성화된 Figure 객체 가져오기
    heatmap_path = os.path.join(output_dir, 'markers_heatmap.png')
    heatmap_fig.savefig(heatmap_path)  # Figure를 PNG로 저장
    print(f"[INFO] Heatmap saved to {heatmap_path}")

if __name__ == '__main__':
    # 스크립트 실행 시 기본 경로 설정
    BASE = os.path.join(os.path.dirname(__file__), '..', 'data')
    INPUT_H5AD = os.path.join(BASE, 'umap_clusters.h5ad')
    OUTPUT_DIR = BASE  # data/ 폴더에 결과 저장

    visualize_markers(INPUT_H5AD, OUTPUT_DIR)