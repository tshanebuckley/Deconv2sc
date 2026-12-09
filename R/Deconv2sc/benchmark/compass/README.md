# Thesis project — COMPASS on TCellMap contexts

The configs `compass` runs for the thesis benchmark. Each context pairs a
TCellMap filter with a CuratedAtlasQueryR query. Query T cells are labelled by
ProjecTILs against the context-filtered TCellMap, and those labels are the
truth. COMPASS then deconvolves a pseudo-bulk of the same cells (or a real
bulk, when a context names one).

This folder only holds configuration; the tool is the repository's `compass`
CLI (see [docs/compass.md](../../../../docs/compass.md)). It is meant to be
lifted into its own repository later; nothing here points into the tool's
code.

| file | what to set |
|---|---|
| `main.yml` | run name, which contexts are enabled, resolutions |
| `atlas/tcm.yml` | the two TCellMap RDS paths |
| `contexts/skcm.yml` | `atlas:` values from `atlas_build/tcm/metadata_summary.tsv`; `query:` values from `compass explore`; `exclude.dataset_id` for studies also in TCellMap |
| `steps/label_transfer.yml` | `gate` (on for T cells), `gate.scgate_db` if nodes have no internet |
| `methods/compass.yml` | `markers` / `marker_pipeline` overrides; the pseudo-bulk vs bulk settings |
| `execution.yml` | `r.lib` (or a container), Slurm account/partition, resources |

## Contexts

| context | bulk + truth | COMPASS |
|---|---|---|
| `skcm` | CuratedAtlasQueryR melanoma cells labelled by ProjecTILs; cellGeometry pseudo-bulk | raw signature, pseudo-bulk settings |
| `signature_sim` | the collaborator's sigNATURE simulation record (no label transfer) | raw signature, pseudo-bulk settings |
| `ding_pbmc` | Ding et al. 2020 PBMC: 10x cells labelled by ProjecTILs; the REAL bulk of the same aliquots | raw and `marker_pipeline` signatures, real-bulk settings |
| `healthy_pbmc` | CuratedAtlasQueryR healthy blood; pseudo-bulk | raw signature, pseudo-bulk settings |

`signature_sim` is the COMPASS half of the simulation benchmark
(`../config.yml`); `run_benchmark.R` keeps the omnideconv methods until they
are ported.

## Fetch scripts (once, on a login node)

```bash
bash    R/Deconv2sc/benchmark/compass/scripts/fetch_scgate_models.sh   # -> data/scgate_db (gate.scgate_db)
Rscript R/Deconv2sc/benchmark/compass/scripts/fetch_ding_pbmc.R        # -> data/ding_pbmc (contexts/ding_pbmc.yml)
```

`fetch_scgate_models.sh` uses git, not R, and puts the models where
`steps/label_transfer.yml` already points. `fetch_ding_pbmc.R` downloads
GSE132044 from GEO and writes the 10x query object (gene symbols, `experiment`
= PBMC1/PBMC2) and the bulk table. `container/install_packages.R` is separate:
it installs the R packages (and can also fetch the scGate models with
`--scgate-db`).

## Run (from the repository root)

```bash
pixi run compass merge-atlas R/Deconv2sc/benchmark/compass/atlas/tcm.yml
pixi run compass explore     R/Deconv2sc/benchmark/compass/contexts/skcm.yml --ignore-filters -c disease
pixi run compass validate    R/Deconv2sc/benchmark/compass/main.yml
pixi run compass run         R/Deconv2sc/benchmark/compass/main.yml
```

Outputs go to `results/<run_name>/`, the merged atlas to `atlas_build/tcm/`,
fetched data to `data/`, and Nextflow's task directories to `work/` (all
gitignored).

## What differs from the simulation benchmark (methods notes)

- **The truth is a label-transfer output, not a simulation record.** It is
  the fraction of each state among query cells that passed the scGate T-cell
  gate and the confidence threshold. Label errors therefore enter the truth.
  `run_label_summary.tsv` shows how many cells each step removed, per sample.
- **Labels and signature share the atlas.** Both come from the same filtered
  TCellMap, so both inherit its biases. This is far less circular than the
  simulation (where the bulk was made from the reference cells), but it
  belongs in the methods section.
- **Pseudo-bulk uses the pseudo-bulk settings and no signal amplification.**
  The signature is the raw `build_cell_markers()` output, and `deconvolve()`
  runs with `use_filter: false, arith_mean: true`. A context with a real bulk
  instead runs `use_filter: true, arith_mean: false`, twice: once with the raw
  signature and once with the `marker_pipeline()` signature (`COMPASS_sm`).
- **One signature over all 26 states.** `build_cell_markers()` runs once on
  the merged atlas rather than per lineage + `mergeMarkers()`, so markers
  separate CD4 states from CD8 states too.
