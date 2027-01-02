# Thesis map: section → test → command → output

Every command runs from `crc/config/` (the config folder, unzipped from config.zip on CRC) after
`compass study validate study.yml` reports `config OK`. A test also runs what it is built
on (its `from:`), and cached tasks are reused, so the commands can be run in any order.
Outputs land in `/ix/hpark/bulk2SC/thesis/results/thesis/tests/<test id>/` (`out_dir` and `name` in study.yml).

Each command submits Nextflow itself as a small Slurm job (`slurm.head` in execution.yml) and
returns at once with its job id, log file and `squeue`/`scancel` commands; nothing has to stay
open on the login node. Progress is in `results/thesis/.compass/trace.tsv` and the head job's log.

Each scored test writes `scores.csv` (one row per unit and setting), `medians.csv`,
`tests.csv` (paired Wilcoxon, BH-adjusted), `summary.md`, `test.json` and that benchmark's figures (see *Figures* below);
per-unit outputs are under `units/<unit>/`.

| Thesis section | Test id | Command | Main outputs |
| --- | --- | --- | --- |
| Benchmark 1: bulk deconvolution (iMGL) | `B1_deconv_imgl` | `compass study run study.yml --only B1_deconv_imgl` | `scores.csv`, `scores_by_draw.csv` (cellGeometry over 5 reference draws), `runtime.csv`, `tests.csv` (each method vs cellGeometry), `figure_benchmark1.svg` |
| Benchmark 1: bulk deconvolution (cortex) | `B1_deconv_cortex` | `compass study run study.yml --only B1_deconv_cortex` | as above, per bulk library type |
| Benchmark 1: descriptive check against RNAScope (cortex) | `B1_known_truth_cortex` | `compass study run study.yml --only B1_known_truth_cortex` | `scores.csv`, `single_cell_vs_external.csv`, `figure_benchmark2.svg` |
| Benchmark 2: calibration (iMGL, depth 1) | `B2_calibration_imgl` | `compass study run study.yml --only B2_calibration_imgl` | `factors.csv`, `estimates.csv` (uncorrected, in-sample, rotated), `scores.csv`, `tests.csv`, `figure_benchmark2.svg` |
| Benchmark 2: calibration (iMGL, depth 2) | `B2_calibration_imgl_depth2` | `compass study run study.yml --only B2_calibration_imgl_depth2` | as above |
| Benchmark 2: calibration (cortex) | `B2_calibration_cortex_sn` | `compass study run study.yml --only B2_calibration_cortex_sn` | as above |
| Benchmark 3: atlas sampling (iMGL) | `B3_sampling_imgl` | `compass study run study.yml --only B3_sampling_imgl` | `units/<unit>/metrics.csv`, `realism.csv`, `weights.csv`, `samples/`; `scores.csv`, `tests.csv` (each arm vs deconv), `realism_pathways.csv`, `realism_nn.csv.gz`, `figure_benchmark3.svg`, `figure_benchmark4.svg`, `figure_benchmark4_pathways.svg`, `figure_benchmark5.svg` |
| Benchmark 3: atlas sampling (cortex) | `B3_sampling_cortex` | `compass study run study.yml --only B3_sampling_cortex` | as for iMGL; pathway covariance within each cell type |
| Benchmark 3: generative tools (cortex) | `B3_generative_cortex` | `compass study run study.yml --only B3_generative_cortex` | as for iMGL |
| Benchmark 3: generative tools (iMGL) | `B3_generative_imgl` | `compass study run study.yml --only B3_generative_imgl` | `units/<unit>/<tool>/` generated cells; `scores.csv` with the sampling arms rescored on each tool's genes, realism metrics included; `realism_pathways.csv`, `realism_nn.csv.gz`, `figure_benchmark3.svg`, `figure_benchmark4.svg`, `figure_benchmark4_pathways.svg`, `figure_benchmark5.svg` |
| Benchmark 4: single-cell realism (iMGL) | `B3_sampling_imgl`, `B3_generative_imgl` | same runs as Benchmark 3 | `realism.csv` per unit (knn_k10/15/30, sparsity_mae, zero fractions, pathway_cov_rel); `scores.csv` and `tests.csv` columns of those names; `realism_pathways.csv` (rel_cov per gene set and arm); `figure_benchmark4.svg`, `figure_benchmark4_pathways.svg`; arm `real_split` = ceiling |
| Benchmark 4: single-cell realism (cortex) | `B3_sampling_cortex`, `B3_generative_cortex` | same runs as Benchmark 3 (cortex) | as for iMGL; pathway covariance within each cell type |
| Benchmark 5: biological realizability (iMGL) | `B3_sampling_imgl`, `B3_generative_imgl` | same runs as Benchmark 3 | `realizability`, `nn_dist_ratio` columns in `realism.csv`, `scores.csv`, `tests.csv`; `realism_nn.csv.gz` (each cell's distance / tau); `figure_benchmark5.svg` |
| Benchmark 5: biological realizability (cortex) | `B3_sampling_cortex`, `B3_generative_cortex` | same runs as Benchmark 3 (cortex) | as for iMGL |
| Supporting: breast real-bulk deconvolution | `S_deconv_brca14` | `compass study run study.yml --only S_deconv_brca14` | as Benchmark 1 |
| Supporting: breast calibration | `S_calibration_brca14` | `compass study run study.yml --only S_calibration_brca14` | as Benchmark 2 |

The ovarian tests (`S_deconv_hgsoc`, `S_calibration_hgsoc`) are switched off in study.yml (`enabled: false`):
the thesis cites Hippen 2023 (doi:10.1186/s13059-023-03077-7) for that result instead.

## Figures

Each benchmark's figures come from their own script in `src/compass/pipeline/scripts/figures/`,
which reads only the tables a test has published (`scores.csv`, `state_estimates.csv.gz`, `factors.csv`,
`realism_pathways.csv`, `realism_nn.csv.gz`, `test.json`), never the data bundle. Figures are SVG, at least the thesis page width (7.2 in) and up to about 14 in (18 in for long gene-set lists) when a test has many panels or bars, so they resize without loss;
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

The cortex tests are enabled in `crc/config/study.yml`; the files they need are listed in
`datasets/cortex.yml` and `crc/data/gene_sets/README.md`.

- **Held out by donor.** The 18 tissue blocks come from 10 donors. `single_cell.holdout_group` in
  `datasets/cortex.yml` leaves a donor's other block out of the reference, the sampling atlas, the
  calibration factors and the generative tools' inputs, and paired tests average a donor's blocks
  first (`n` in `tests.csv` counts donors).
- **RNAScope is a descriptive check.** `complete_units_only` keeps the 9 blocks with all six RNAScope
  types. Calibration and sampling use the single-nucleus proportions.
