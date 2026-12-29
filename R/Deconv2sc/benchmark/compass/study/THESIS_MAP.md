# Thesis map: section → test → command → output

Every command runs from `crc/config/` (the config folder, unzipped from config.zip on CRC) after
`compass study validate study.yml` reports `config OK`. A test also runs what it is built
on (its `from:`), and cached tasks are reused, so the commands can be run in any order.
Outputs land in `crc/results/thesis/tests/<test id>/` (`out_dir` and `name` in study.yml).

Each command submits Nextflow itself as a small Slurm job (`slurm.head` in execution.yml) and
returns at once with its job id, log file and `squeue`/`scancel` commands; nothing has to stay
open on the login node. Progress is in `results/thesis/.compass/trace.tsv` and the head job's log.

Each scored test writes `scores.csv` (one row per unit and setting), `medians.csv`,
`tests.csv` (paired Wilcoxon, BH-adjusted), `summary.md`, `test.json` and that benchmark's figures (see *Figures* below);
per-unit outputs are under `units/<unit>/`.

| Thesis section | Test id | Command | Main outputs |
| --- | --- | --- | --- |
| Benchmark 1: bulk deconvolution (iMGL) | `B1_deconv_imgl` | `compass study run study.yml --only B1_deconv_imgl` | `scores.csv`, `scores_by_draw.csv` (cellGeometry over 5 reference draws), `runtime.csv`, `tests.csv` (each method vs cellGeometry), `figure_benchmark1.svg` |
| Benchmark 1: bulk deconvolution (cortex) | `B1_deconv_cortex` (disabled) | `compass study run study.yml --only B1_deconv_cortex` | as above, per bulk library type |
| Benchmark 1: scoring against RNAScope (cortex) | `B1_known_truth_cortex` (disabled) | `compass study run study.yml --only B1_known_truth_cortex` | `scores.csv`, `single_cell_vs_external.csv`, `figure_benchmark2.svg` |
| Benchmark 2: calibration (iMGL, depth 1) | `B2_calibration_imgl` | `compass study run study.yml --only B2_calibration_imgl` | `factors.csv`, `estimates.csv` (uncorrected, in-sample, rotated), `scores.csv`, `tests.csv`, `figure_benchmark2.svg` |
| Benchmark 2: calibration (iMGL, depth 2) | `B2_calibration_imgl_depth2` | `compass study run study.yml --only B2_calibration_imgl_depth2` | as above |
| Benchmark 2: calibration against RNAScope (cortex) | `B2_calibration_cortex_rnascope` (disabled) | `compass study run study.yml --only B2_calibration_cortex_rnascope` | as above |
| Benchmark 2: calibration against snRNA-seq (cortex) | `B2_calibration_cortex_sn` (disabled) | `compass study run study.yml --only B2_calibration_cortex_sn` | as above |
| Benchmark 3: atlas sampling (iMGL) | `B3_sampling_imgl` | `compass study run study.yml --only B3_sampling_imgl` | `units/<unit>/metrics.csv`, `realism.csv`, `weights.csv`, `samples/`; `scores.csv`, `tests.csv` (each arm vs deconv), `realism_pathways.csv`, `realism_nn.csv.gz`, `figure_benchmark3.svg`, `figure_benchmark4.svg`, `figure_benchmark4_pathways.svg`, `figure_benchmark5.svg` |
| Benchmark 3: atlas sampling (cortex) | `B3_sampling_cortex` (disabled) | `compass study run study.yml --only B3_sampling_cortex` | as for iMGL; pathway covariance within each cell type |
| Benchmark 3: generative tools (cortex) | `B3_generative_cortex` (disabled) | `compass study run study.yml --only B3_generative_cortex` | as for iMGL |
| Benchmark 3: generative tools (iMGL) | `B3_generative_imgl` | `compass study run study.yml --only B3_generative_imgl` | `units/<unit>/<tool>/` generated cells; `scores.csv` with the sampling arms rescored on each tool's genes, realism metrics included; `realism_pathways.csv`, `realism_nn.csv.gz`, `figure_benchmark3.svg`, `figure_benchmark4.svg`, `figure_benchmark4_pathways.svg`, `figure_benchmark5.svg` |
| Benchmark 4: single-cell realism (iMGL) | `B3_sampling_imgl`, `B3_generative_imgl` | same runs as Benchmark 3 | `realism.csv` per unit (knn_k10/15/30, sparsity_mae, zero fractions, pathway_cov_rel); `scores.csv` and `tests.csv` columns of those names; `realism_pathways.csv` (rel_cov per gene set and arm); `figure_benchmark4.svg`, `figure_benchmark4_pathways.svg`; arm `real_split` = ceiling |
| Benchmark 4: single-cell realism (cortex) | `B3_sampling_cortex`, `B3_generative_cortex` (disabled) | same runs as Benchmark 3 (cortex) | as for iMGL; pathway covariance within each cell type |
| Benchmark 5: biological realizability (iMGL) | `B3_sampling_imgl`, `B3_generative_imgl` | same runs as Benchmark 3 | `realizability`, `nn_dist_ratio` columns in `realism.csv`, `scores.csv`, `tests.csv`; `realism_nn.csv.gz` (each cell's distance / tau); `figure_benchmark5.svg` |
| Benchmark 5: biological realizability (cortex) | `B3_sampling_cortex`, `B3_generative_cortex` (disabled) | same runs as Benchmark 3 (cortex) | as for iMGL |
| Supporting: breast real-bulk deconvolution | `S_deconv_brca14` | `compass study run study.yml --only S_deconv_brca14` | as Benchmark 1 |
| Supporting: breast calibration | `S_calibration_brca14` | `compass study run study.yml --only S_calibration_brca14` | as Benchmark 2 |
| Supporting: ovarian bulk types | `S_deconv_hgsoc` | `compass study run study.yml --only S_deconv_hgsoc` | as Benchmark 1, per bulk type |
| Supporting: ovarian calibration | `S_calibration_hgsoc` | `compass study run study.yml --only S_calibration_hgsoc` | as Benchmark 2 |

## Figures

Each benchmark's figures come from their own script in `src/compass/pipeline/scripts/figures/`,
which reads only the tables a test has published (`scores.csv`, `state_estimates.csv.gz`, `factors.csv`,
`realism_pathways.csv`, `realism_nn.csv.gz`, `test.json`), never the data bundle. Figures are SVG at the thesis page width (7.2 in), so they resize without loss;
`--format png` on a script gives a quick PNG instead:

| Benchmark | Script | Drawn for test types | Files |
|---|---|---|---|
| 1 deconvolution | `benchmark1_deconvolution.R` | heldout_deconv | `figure_benchmark1.svg`, `figure_benchmark1_states.svg`, `figure_benchmark1_scatter.svg` |
| 2 calibration | `benchmark2_calibration.R` | calibration, known_truth | `figure_benchmark2.svg` |
| 3 sampling and generation | `benchmark3_sampling.R` | sampling, generative | `figure_benchmark3.svg` |
| 4 single-cell realism | `benchmark4_realism.R` | sampling, generative | `figure_benchmark4.svg`, `figure_benchmark4_pathways.svg` |
| 5 biological realizability | `benchmark5_realizability.R` | sampling, generative | `figure_benchmark5.svg` |

In a study run they are a separate step (FIGURES) with its own code hash: editing a figure
script reruns only that figure under `-resume`, never the scoring. To redraw from results
already on disk, without Nextflow (seconds, on the login node):

```
compass study figures study.yml                                # every test with results
compass study figures study.yml --only B3_sampling_imgl -b 4   # one test, one benchmark
compass study figures study.yml -b 4 -b 5 --out ../drafts      # write copies elsewhere
```

It runs in execution.yml's `r` container when the profile uses Apptainer (`module load
apptainer` first), or with `host.r` when you pass `--host`. Shared styling (strip panels,
labels, caption, theme) is in `src/compass/pipeline/lib/50_figures.R`.

## First run on CRC: the smoke test

Before the full study, run `pixi run compass study run smoke.yml` (after `validate`). It runs every
test type on 3 iMGL conditions, and both generative tools on one condition on a GPU node, through the
same images, Slurm settings and Nextflow pipeline as `study.yml`. Its numbers mean nothing; if every
task finishes and `results/smoke/tests/*/summary.md` exist, start the thesis tests below.

## Before the first run

1. Set every path in `datasets/*.yml` and `execution.yml` (absolute paths are simplest on CRC).
2. Pull the images named in `execution.yml` (`apptainer pull docker://ghcr.io/tshanebuckley/compass-r:<version>`, same for `compass-gen`).
3. `compass study preprocess preprocess.yml`: one Slurm job per dataset builds the processed files from the GEO downloads in `crc/data/` (see `R/Deconv2sc/benchmark/compass/preprocess/README.md`). Wait for the jobs to finish.
4. `compass study validate study.yml`: it lists every missing path with the file and key, and each test's Slurm options.

## Cortex

The cortex tests are disabled until the snRNA-seq data is downloaded by hand (see `datasets/cortex.yml`);
then set `enabled: true` on the cortex tests.

## Realism and realizability (Benchmark 3 sampling and generative tests)

Both B3 tests also score each sample, sampled or generated, for realism and
realizability (`src/compass/pipeline/lib/44_realism.R`). The held-out unit's real
cells are split in half: samples are scored against one half, and the other half
is scored the same way as arm `real_split`, the real-versus-real ceiling. Every
sample is first cut at random to that half's size.

| Column | Meaning |
|---|---|
| `knn_k10`, `knn_k15`, `knn_k30` | neighbourhood overlap in 50 PCs fitted on the real half (each sample neighbour mapped to its nearest real cell); higher is better |
| `realizability` | share of sample cells within the 95th percentile of real cells' nearest-real-neighbour distance |
| `nn_dist_ratio` | median sample-to-real distance over the real cells' own median; 1 = as close as real cells are to each other |
| `sparsity_mae` | mean per-gene difference in zero fraction; also `zero_frac_sample`, `zero_frac_real` |
| `pathway_cov_rel` | median over gene sets of the relative Frobenius error of the gene-gene covariance; per set in `realism_pathways.csv` |

Before the thesis run, download the MSigDB Hallmark GMT into
`gene_sets/` (see `crc/data/gene_sets/README.md`); `compass study validate` reports it
until it is there.

## Cortex (DLPFC) run

The cortex tests are disabled until the single-nucleus data are in place. The bulk
(`rse_gene.rds`) and RNAScope (`RNAScope_prop.csv`) files are already prepared.

1. Download `sce_DLPFC_annotated.zip` by hand (link in `datasets/cortex.yml`), unzip it, and copy the
   folder next to the other cortex files; set `single_cell.file` in `datasets/cortex.yml` to it.
2. Download Supplementary Table 2 of Green et al. 2024 (doi:10.1038/s41586-024-07871-6) into
   `crc/data/gene_sets/`; it is converted to `gene_sets/green2024_dlpfc_states.gmt` (see `crc/data/gene_sets/README.md`).
3. In `study.yml`, set `enabled: true` (or delete the `enabled: false` line) for `B1_deconv_cortex`,
   `B1_known_truth_cortex`, `B2_calibration_cortex_rnascope`, `B2_calibration_cortex_sn`,
   `B3_sampling_cortex` and `B3_generative_cortex`.
4. `compass study validate study.yml`, then run them in that order with `--only`.
