# Dataset preprocessing

One script per dataset turns the files downloaded from GEO into the processed files
the dataset YAMLs (`crc/config/datasets/`) name. Run them once, before `compass study run`:

    cd crc/config
    pixi run compass study preprocess preprocess.yml            # one Slurm job per dataset
    pixi run compass study preprocess preprocess.yml --dry-run  # print the job scripts

Settings (QC thresholds, clustering resolutions, seed) are in `crc/config/preprocess.yml`;
the Slurm account, cluster, partition and job size are in `crc/config/execution.yml`
(`slurm.defaults`, `slurm.steps.preprocess`). Logs: `<data_dir>/.preprocess/<dataset>-<job>.out`.

| Script | Downloads (in the dataset's folder) | Writes |
|---|---|---|
| `imgl.R` | `GSE226077_RAW.tar` (single cell), `GSE226076_RAW.tar` (bulk TPM) | `imgl_seurat.rds`, `imgl_bulk_tpm.tsv` |
| `brca14.R` | `GSE176078_Wu_etal_2021_BRCA_scRNASeq.tar.gz`, `GSE176078_Wu_etal_2021_bulkRNAseq_raw_counts.txt.gz` | `brca_seurat.rds`, `brca_bulk_counts.tsv` |
| `hgsoc.R` | `GSE217517_RAW.tar` | `raw/` (unpacked), `hgsoc_sc_clustered.rds` |

What each does:

- **iMGL**: 25 single-cell samples merged; cells kept with ≥ 500 detected genes and < 15 %
  mitochondrial counts; log-normalised, 2,000 variable genes, PCA (30 PCs), neighbour graph on
  20 PCs, Louvain clustering at resolutions 0.2 / 0.4 / 0.8 = `depth1` / `depth2` / `depth3`.
  Bulk: the 35 per-sample TPM tables joined by gene (a gene missing from a sample = 0).
- **Breast (Wu 2021)**: the authors' count matrix and cell annotation as published, with no
  further filtering or clustering; `patient` = `orig.ident`. Bulk: the authors' table.
- **Ovarian**: per tumour, genes seen in ≥ 3 cells; cells with ≥ 200 genes and < 20 %
  mitochondrial counts; 30 PCs, graph on 25, Louvain at 0.3. `datasets/hgsoc.yml` maps the
  clusters to cell types. The two pooled single-cell runs in the archive are not used.
- **Cortex** needs no preprocessing: `sce_DLPFC_annotated/`, `rse_gene.rds` and
  `RNAScope_prop.csv` are read as downloaded.

The scripts were checked against the objects first made interactively: see the commit
message that added this folder for what reproduced exactly.
