# AWS-Hosted Single-Cell RNA-Seq Analysis Toolkit

Pipeline scripts for end-to-end single-cell RNA-seq (scRNA-seq) analysis of GSE125970, run on an AWS EC2 analysis server.

---

## Project Motivation

I built this toolkit to move away from scattered local notebooks and have a reproducible, cloud-friendly pipeline for scRNA-seq. The idea is to treat the analysis like a real software project: versioned scripts, consistent environments, and a setup that can be spun up on any AWS EC2 instance. This is the kind of workflow I’d expect to maintain in data/ML or computational biology roles where results need to be repeatable, auditable, and easy for others to reuse.

---

## Skills & Libraries

This project uses:

-  Cloud & Linux : provisioning and connecting to an AWS EC2 analysis server, managing storage, SSH keys, and long-running jobs.
-  Python data stack : `numpy`, `pandas`, `scipy` for matrix/table handling; `matplotlib` for UMAPs, heatmaps, and dot plots.
-  Single-cell ecosystem : `scanpy`, `anndata` for QC, normalization, clustering, and embeddings; diffusion pseudotime for ordering cells.
-  Network analysis : conditional mutual information between genes and extraction of the core network with standard graph tools.
-  Pipeline design : small, composable scripts (`00_*` → `05_*`), handing off state via `.h5ad` files and organizing all outputs under `data/`.

---

## Connect to the Analysis Server

Use the provided SSH key to log into the analysis machine:

```bash
chmod 600 sc-key.pem
ssh -i sc-key.pem <username>@<server-host>
```

Replace `<username>` and `<server-host>` with the credentials for your server.

---

## What Data Is Processed?

These scripts work with single-cell RNA sequencing (scRNA-seq) data from GEO accession  GSE125970 .  
They:

- Download cell metadata and raw UMI count matrices.
- Convert them into an AnnData (`.h5ad`) object.
- Carry that object through:
  - quality control
  - normalization and clustering
  - pseudotime
  - gene network backbone

---

## Run It

```bash
pip install -r requirements.txt
python scripts/04_full_analysis.py   # runs every step in order, stops at the first failure
```

---

## Purpose of the Scripts

- `scripts/00_download_convert.py`  
  Download cell metadata and raw UMI counts, convert to `data/counts.h5ad`.

- `scripts/01_load_data.py`  
  Load `counts.h5ad` and print basic AnnData summaries for quick inspection.

- `scripts/02_qc_integration.py`  
  Apply QC limits (genes per cell, mitochondrial percentage), normalize, select highly variable genes, and save `data/qc_normalized.h5ad`. Limits are set per dataset in `QC_LIMITS`; a dataset without an entry stops the run. `data/qc_limits.png` shows where the limits fall.

- `scripts/03_clustering.py`  
  Run PCA / UMAP / t-SNE and Leiden clustering, then write `data/umap_clusters.h5ad`.

- `scripts/03-1_visualization.py`  
  Save UMAP and t-SNE plots colored by cluster.

- `scripts/03-2_pseudotime.py`  
  Order cells by diffusion pseudotime, starting from a labeled stem cell. Uses one sample (`Ileum-2`). Writes `data/pseudotime.h5ad` and a plot.

- `scripts/04-2_network_analysis.py`  
  Conditional mutual information between the most variable genes, then the largest connected part of the thresholded network.

- `scripts/05_marker_visualization.py`  
  Dot plot and heatmap for canonical marker genes across clusters.

- `scripts/04_full_analysis.py`  
  Runs all of the steps above except `01`.

---

## Warnings & Practical Notes

- No RNA velocity   
  Velocity needs separate spliced and unspliced counts. GSE125970 only provides total UMI counts, so this pipeline uses diffusion pseudotime. The direction comes from the chosen root cell, not from the data.

- The network has no direction   
  Conditional mutual information is symmetric. An edge means that two genes change together, not that one controls the other.

- Samples are not integrated   
  Ileum, colon, and rectum samples are clustered together without batch correction, so cells also group by sample. Pseudotime and the network use one sample only.

- Resource usage   
  The network step needs a full distance matrix between cells, so it uses at most 1,000 random cells and the 50 most variable genes by default. Raising either makes it much slower.

- Environment   
  `requirements.txt` lists the versions this was last run with.

---

## Challenges & Lessons Learned

- Handling large sparse count matrices on a remote server forced more careful control of in-memory copies, intermediate files, and logging.
- Making the network step stable on AWS (timeouts, occasional OOM errors) led to tighter script boundaries and more defensive checks.
- Turning a one-off analysis into a reproducible, EC2-hosted pipeline was good practice for production-adjacent analysis work in data/ML and computational biology settings.
