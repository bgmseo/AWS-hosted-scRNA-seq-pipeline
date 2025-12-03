# AWS-Hosted Single-Cell RNA-Seq Analysis Toolkit

Pipeline scripts for end-to-end single-cell RNA-seq (scRNA-seq) analysis of GSE125970, run on an AWS EC2 analysis server.

---

## Project Motivation

I built this toolkit to move away from scattered local notebooks and have a reproducible, cloud-friendly pipeline for scRNA-seq. The idea is to treat the analysis like a real software project: versioned scripts, consistent environments, and a setup that can be spun up on any AWS EC2 instance. This is the kind of workflow I’d expect to maintain in data/ML or computational biology roles where results need to be repeatable, auditable, and easy for others to reuse.

---

## Skills & Libraries

This project uses:

-  Cloud & Linux : provisioning and connecting to an AWS EC2 analysis server, managing storage, SSH keys, and long-running jobs.
-  Python data stack : `numpy`, `pandas`, `scipy` for matrix/table handling; `matplotlib`, `seaborn` for UMAPs, heatmaps, and dot plots.
-  Single-cell ecosystem : `scanpy`, `anndata` for QC, normalization, clustering, and embeddings; `scvelo` (or similar) for RNA velocity and trajectory inference.
-  Network analysis : conditional mutual information–based backbone extraction and core gene-regulatory network construction with standard graph tools.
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
  - trajectory / velocity analysis
  - gene-regulatory network (GRN) backbone inference

---

## Purpose of the Scripts

- `scripts/00_download_convert.py`  
  Download cell metadata and raw UMI counts, convert to `data/counts.h5ad`.

- `scripts/01_load_data.py`  
  Load `counts.h5ad` and print basic AnnData summaries for quick inspection.

- `scripts/02_qc_integration.py`  
  Apply QC filters (genes per cell, mitochondrial percentage), normalize data, select highly variable genes, and save `data/qc_normalized.h5ad`.

- `scripts/03_clustering.py`  
  Run PCA / UMAP / t-SNE and Louvain clustering, then write `data/umap_clusters.h5ad` with embeddings and cluster labels.

- `scripts/03-1_visualization.py`  
  Generate a UMAP PNG colored by Louvain clusters from `umap_clusters.h5ad`.

- `scripts/03-2_clustering_trajectory.py`  
  Recluster data and infer RNA velocity / pseudotime; export UMAP and velocity stream plots plus `data/analysis_step2.h5ad`.

- `scripts/04_full_analysis.py`  
  End-to-end pipeline combining clustering, velocity, conditional mutual-information–based GRN backbone inference, and core network extraction; saves plots, CSVs, and `data/analysis_full.h5ad`.

- `scripts/04-2_network_analysis.py`  
  Focused GRN backbone calculation on a reduced gene set and thresholded core network extraction.

- `scripts/05_marker_visualization.py`  
  Create dot plot and heatmap PNGs for canonical marker genes across Louvain clusters.

---

## Warnings & Practical Notes

-  Resource usage   
  Full GSE125970 runs are memory-intensive. Use an EC2 instance with enough RAM and disk, and avoid running multiple heavy scripts in parallel.

-  Runtime   
  Velocity and GRN backbone steps are CPU-bound and can take hours on modest instances.

-  Environment drift   
  The pipeline depends on specific versions of `scanpy`, `anndata`, and related libraries. Pin versions in a `conda` or `pip` environment file for consistent results.

---

## Challenges & Lessons Learned

- Handling large sparse count matrices on a remote server forced more careful control of in-memory copies, intermediate files, and logging.
- Making RNA velocity and GRN steps stable on AWS (timeouts, occasional OOM errors) led to tighter script boundaries and more defensive checks.
- Turning a one-off analysis into a reproducible, EC2-hosted pipeline was good practice for production-adjacent analysis work in data/ML and computational biology settings.
