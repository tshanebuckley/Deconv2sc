# Thesis map: section → test → command → output

Every command runs from this folder (`R/Deconv2sc/benchmark/compass/study/`) after
`compass study validate study.yml` reports `config OK`. A test also runs what it is built
on (its `from:`), and cached tasks are reused, so the commands can be run in any order.
Outputs land in `results/thesis/tests/<test id>/` (`out_dir` and `name` in study.yml).

Each command submits Nextflow itself as a small Slurm job (`slurm.head` in execution.yml) and
returns at once with its job id, log file and `squeue`/`scancel` commands; nothing has to stay
open on the login node. Progress is in `results/thesis/.compass/trace.tsv` and the head job's log.

Each scored test writes `scores.csv` (one row per unit and setting), `medians.csv`,
`tests.csv` (paired Wilcoxon, BH-adjusted), `figure.png` and `summary.md`;
per-unit outputs are under `units/<unit>/`.

| Thesis section | Test id | Command | Main outputs |
| --- | --- | --- | --- |
| Benchmark 1: bulk deconvolution (iMGL) | `B1_deconv_imgl` | `compass study run study.yml --only B1_deconv_imgl` | `scores.csv`, `scores_by_draw.csv` (cellGeometry over 5 reference draws), `runtime.csv`, `tests.csv` (each method vs cellGeometry) |
| Benchmark 1: bulk deconvolution (cortex) | `B1_deconv_cortex` (disabled) | `compass study run study.yml --only B1_deconv_cortex` | as above, per bulk library type |
| Benchmark 1: scoring against RNAScope (cortex) | `B1_known_truth_cortex` (disabled) | `compass study run study.yml --only B1_known_truth_cortex` | `scores.csv`, `single_cell_vs_external.csv` |
| Benchmark 2: calibration (iMGL, depth 1) | `B2_calibration_imgl` | `compass study run study.yml --only B2_calibration_imgl` | `factors.csv`, `estimates.csv` (uncorrected, in-sample, rotated), `scores.csv`, `tests.csv` |
| Benchmark 2: calibration (iMGL, depth 2) | `B2_calibration_imgl_depth2` | `compass study run study.yml --only B2_calibration_imgl_depth2` | as above |
| Benchmark 2: calibration against RNAScope (cortex) | `B2_calibration_cortex_rnascope` (disabled) | `compass study run study.yml --only B2_calibration_cortex_rnascope` | as above |
| Benchmark 2: calibration against snRNA-seq (cortex) | `B2_calibration_cortex_sn` (disabled) | `compass study run study.yml --only B2_calibration_cortex_sn` | as above |
| Benchmark 3: atlas sampling (iMGL) | `B3_sampling_imgl` | `compass study run study.yml --only B3_sampling_imgl` | `units/<unit>/metrics.csv`, `realism.csv`, `weights.csv`, `samples/`; `scores.csv`, `tests.csv` (each arm vs deconv), `realism_pathways.csv`, `figure_realism.png` |
| Benchmark 3: generative tools (iMGL) | `B3_generative_imgl` | `compass study run study.yml --only B3_generative_imgl` | `units/<unit>/<tool>/` generated cells; `scores.csv` with the sampling arms rescored on each tool's genes, realism metrics included; `realism_pathways.csv`, `figure_realism.png` |
| Supporting: breast real-bulk deconvolution | `S_deconv_brca14` | `compass study run study.yml --only S_deconv_brca14` | as Benchmark 1 |
| Supporting: breast calibration | `S_calibration_brca14` | `compass study run study.yml --only S_calibration_brca14` | as Benchmark 2 |
| Supporting: ovarian bulk types | `S_deconv_hgsoc` | `compass study run study.yml --only S_deconv_hgsoc` | as Benchmark 1, per bulk type |
| Supporting: ovarian calibration | `S_calibration_hgsoc` | `compass study run study.yml --only S_calibration_hgsoc` | as Benchmark 2 |

## First run on CRC: the smoke test

Before the full study, run `pixi run compass study run smoke.yml` (after `validate`). It runs every
test type on 3 iMGL conditions, and both generative tools on one condition on a GPU node, through the
same images, Slurm settings and Nextflow pipeline as `study.yml`. Its numbers mean nothing; if every
task finishes and `results/smoke/tests/*/summary.md` exist, start the thesis tests below.

## Before the first run

1. Set every path in `datasets/*.yml` and `execution.yml` (absolute paths are simplest on CRC).
2. Pull the images named in `execution.yml` (`apptainer pull docker://ghcr.io/tshanebuckley/compass-r:<version>`, same for `compass-gen`).
3. `compass study validate study.yml`: it lists every missing path with the file and key, and each test's Slurm options.

## CIBERSORTx (Benchmark 1, optional)

CIBERSORTx needs a personal token, so it runs outside the study:

1. `compass study cibersortx-inputs study.yml --test B1_deconv_imgl --out <folder>` writes reference and mixture
   files, drawn with the same reference cells as every other method (draw 1).
2. Follow `<folder>/README.md` to run CIBERSORTx (`run_cibersortx.sh <username> <token-file> apptainer`).
3. Set `external.cibersortx: <folder>` in `datasets/imgl.yml`, add `cibersortx` to the test's `methods`, rerun.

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
`gene_sets/` (see `gene_sets/README.md`); `compass study validate` reports it
until it is there.
