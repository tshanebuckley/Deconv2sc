# compass — the pipeline

`compass` deconvolves (pseudo-)bulk RNA-seq with COMPASS (cellGeometry,
through the Deconv2sc functions in `R/Deconv2sc/R`) and scores it against a
truth taken from labelled single cells. It is a CLI over a Nextflow workflow
whose steps are R scripts. It runs on a laptop, on Slurm, with host R or a
container, and it caches every step.

```
 per-lineage atlases ──merge-atlas──▶ merged.rds ─┬─ context filter ──▶ ProjecTILs reference ─┐
   (once, standalone)                              └─ context filter ──▶ COMPASS signature ─┐ │
                                                                                             │ │
 query cells (CuratedAtlasQueryR or a file) ──▶ [gate] + projection ◀───────────────────────┼─┘
                                                        │ labels = truth                     │
                                                        ▼                                    │
                        pseudo-bulk (cellGeometry) or real bulk + truth ──▶ deconvolve ◀────┘
                                                                              │
                                                                collect: R², RMSE, coverage, figures
```

A **project** is a folder of small YAML files. `R/Deconv2sc/benchmark/compass/`
is the thesis project; `tests/stub` and `tests/e2e` are test projects.

---

## Install

From a checkout, with pixi (the repository's `pixi.toml` adds `compass` as an
editable local dependency, plus Python and Nextflow):

```bash
pixi install
pixi run compass --help
pixi run test-stub          # wiring check: no R, no data, no Slurm
```

### R packages for the steps

Either **host R** — install once, where there is internet, with the R the
steps will use (e.g. after `module load r/4.6.0`):

```bash
Rscript container/install_packages.R          # into that R's own (user) library
Rscript container/install_packages.R --lib /path/to/r_lib   # or a separate one: set r.lib
```

and list the lines that load that R under `r.setup` in execution.yml. Each
step runs them after taking the launching pixi/conda environment off `PATH`
and unsetting `R_HOME` / `R_LIBS*`, so an R inside the pixi environment never
mixes its packages with the module's — or **a container**:

```bash
compass build-container --tag ghcr.io/<you>/compass:0.1.0 --push   # machine with Docker
singularity pull compass.sif docker://ghcr.io/<you>/compass:0.1.0  # on the cluster
```

and set `profile: ["slurm", "singularity"]` and `container.image`. The
container carries only dependencies; the pipeline code and the Deconv2sc
sources are bound in from the checkout, so editing R never needs a rebuild.

---

## Run

```bash
compass merge-atlas <project>/atlas/<name>.yml     # once per atlas
compass explore     <project>/contexts/<name>.yml  # values to write a query against
compass validate    <project>/main.yml             # resolve everything, print the plan
compass run         <project>/main.yml             # cached; rerun after any edit
```

`--dry-run` writes the params and the generated Nextflow config and prints
the command; `--stub` runs every step's stub block; `--profile` overrides the
profile for one launch; `--no-resume` ignores the cache once.

Nextflow's head process must stay alive for the whole run: use `tmux`/`screen`
on a login node, or submit it as a small long-running Slurm job.

---

## Project files

**Path rule:** absolute paths are used as written; relative paths are
relative to the file they are written in. No environment variables are read.

| file | holds |
|---|---|
| `main.yml` | run name, output dir, `atlas: {deconvolution, label_transfer}`, resolutions, contexts (file + `enabled`), methods (file + `enabled`), step files, execution file |
| `atlas/<name>.yml` | per-lineage inputs, label column per resolution, merge options, output dir |
| `contexts/<name>.yml` | `atlas:` filter, optional `label_atlas:` filter, `query:`, optional `bulk:` (a real bulk, or `source: simulation`), `pseudobulk:` overrides |
| `steps/label_transfer.yml` | `gate:` (on/off, scGate model, model dir), reference build, projection, keep threshold |
| `steps/pseudobulk.yml` | scope, minimum cells per sample, cellGeometry simulation settings |
| `steps/scoring.yml` | metrics, missing-state policy, figures |
| `methods/compass.yml` | Deconv2sc location, `markers:` / `marker_pipeline:` overrides, `deconvolve` + `settings: {pseudobulk, bulk}` |
| `execution.yml` | profile, host R (`r: {setup, rscript, lib}`) or container, Slurm, work dir, per-step resources |

### Atlases

`main.yml` names two roles. Usually they are the same file:

```yaml
atlas:
  deconvolution:  "atlas/tcm.yml"   # COMPASS signature + gene universe
  label_transfer: "atlas/tcm.yml"   # ProjecTILs reference -> the truth
```

With different atlases the state names must match. A context can give the
label atlas its own filter with a `label_atlas:` block. The COMPASS signature
is built on exactly the states the label reference kept; states only one side
has are scored per `scoring.missing_states`.

### The gate

```yaml
gate:
  enabled: true                               # false: every query cell can be labelled
  scgate_model: ["human", "generic", "Tcell"] # any model in the scGate database
  scgate_db: null                             # pre-downloaded models (no internet on nodes)
```

With the gate on, cells the model rejects are removed rather than forced into
the nearest reference state. Turn it off for a reference that is not T cells,
or for a query that was gated upstream.

### Bulk kinds

| context | bulk | COMPASS runs | settings |
|---|---|---|---|
| `bulk: {source: simulation, files: ...}` | **a simulation record** (e.g. sigNATURE): bulk summed over compartment files, truth from their cell counts; no query, no label transfer | `COMPASS` (raw signature) | `settings.pseudobulk` |
| no `bulk:` | **pseudo-bulk**, `cellGeometry::simulate_bulk()` on the kept query cells | `COMPASS` (raw signature) | `settings.pseudobulk` (`use_filter: false`, `arith_mean: true`) |
| `bulk: {counts: ...}` | **real bulk**, truth from the paired single-cell samples | `COMPASS` (raw) and `COMPASS_sm` (`marker_pipeline()` signature) | `settings.bulk` (`use_filter: true`, `arith_mean: false`) |

Signal amplification is never applied to pseudo-bulk, simulated or not.
A simulation context's signature is built on the record's truth states;
`bulk.by_resolution.<res>.files` gives a resolution its own record (each
resolution needs truth at that resolution). Pseudo-bulk
compositions are either each real sample's own (`simulate.samples: observed`)
or `cellGeometry::generate_samples()` draws (`generated`, the sigNATURE
design: a much wider spread per state).

---

## Caching

Each task receives only its own settings, as a JSON value, plus a hash of the
code it runs. `-resume` therefore re-runs exactly the tasks whose settings,
inputs or code changed:

| you change | re-runs |
|---|---|
| nothing | nothing |
| `steps/pseudobulk.yml` | bulk → deconvolve → collect |
| `steps/label_transfer.yml` | reference / label transfer onward |
| a context's `query:` | that context's query onward |
| a context's `atlas:` | that context's reference + signature onward |
| `methods/compass.yml` `markers:` | signature → deconvolve → collect |
| `steps/scoring.yml` | collect |
| an R file in `src/compass/pipeline/lib` | every step |
| `R/Deconv2sc/R/*.R` | the signature and deconvolution steps |
| enabling a context | only that context's tasks |

Input files are hashed by path and size (`cache = 'lenient'`), because shared
filesystems report unstable timestamps. The cache lives in the work dir and in
`<out_dir>/<run_name>/.compass` (the launch dir); delete either to start over.

---

## Outputs

```
<out_dir>/<run_name>/
  run_metrics_pooled.csv  run_label_summary.tsv  run_bulk_summary.tsv
  run_truth_spread.tsv    run_reference_summary.tsv
  <context>/
    query_summary.tsv  metrics_*.csv  coverage_*.csv  fig_*.png
    <resolution>/
      labels.tsv.gz  label_summary.tsv  states.txt  reference_summary.tsv
      bulk.rds  <resolution>.truth.rds  bulk_summary.tsv  truth_spread.tsv
      compass_markers/markers_raw.rds  [markers_sm.rds]
      fits/<context>__<resolution>__COMPASS[_sm].fit.rds
  .compass/  params.json  run.config  report.html  trace.tsv
```

`run_label_summary.tsv` counts cells per sample through each step: total,
passed the gate, labelled, kept. Read per-state R² next to
`run_truth_spread.tsv`: a state whose truth barely varies across samples
cannot have an informative R².

---

## Layout

```
pyproject.toml           the compass package (pixi installs it editable)
src/compass/             CLI: cli.py, config.py, nextflow.py, paths.py
src/compass/pipeline/    main.nf, nextflow.config, scripts/ (one per step), lib/ (R)
container/               Dockerfile + install_packages.R (also used for host R)
tests/                   test_steps.R, test_gate.R, stub/ (wiring), e2e/ (public data)
R/Deconv2sc/R            the COMPASS / Deconv2sc functions the pipeline calls
R/Deconv2sc/benchmark/   the thesis project (compass/) and the simulation benchmark
```

The scoring code in `src/compass/pipeline/lib` (`21_metrics.R`,
`22_coverage.R`, `30_figures.R`) is the benchmark's, so the pipeline and the
simulation benchmark score identically. Keep them in step when either
changes.

## Adding a method

1. Add a branch to the `switch()` in `scripts/deconvolve.R` that returns the
   fit contract (`props` states × samples summing to 1, `method`,
   `resolution`, `runtime`).
2. Add the name to `SUPPORTED_METHODS` in `src/compass/config.py`.
3. If it needs its own reference, add a process (as `COMPASS_MARKERS` does)
   and join it into `dec_in` in `main.nf`.

## Tests

```bash
pixi run test-stub                    # wiring + caching, seconds
Rscript tests/test_steps.R            # R logic on synthetic data (needs Seurat, cellGeometry)
Rscript tests/test_gate.R <merged.rds> <query.rds> <sample_col> [scgate_db]   # ProjecTILs, gate on/off
# end to end on public data: see tests/e2e/config/main.yml
```

## compass study — benchmark tests

`compass study` runs the thesis benchmarks: paired bulk and single-cell datasets, each test a
fixed type, every setting in YAML. The thesis project is `R/Deconv2sc/benchmark/compass/study/`;
`THESIS_MAP.md` there maps each thesis section to its command.

```
compass study types                          # test types and their default params
compass study list     <study.yml>           # tests, sections, the command for each
compass study validate <study.yml> [--only <test>]
compass study preprocess <preprocess.yml> [--only <dataset>] [--here] [--dry-run]   # GEO downloads -> processed inputs
compass study run      <study.yml> [--only <test>] [--stub] [--dry-run]
compass study figures  <study.yml> [--only <test>] [-b <benchmark>] [--out <folder>] [--host]
compass study cibersortx-inputs <study.yml> --test <heldout_deconv test> --out <folder> [--host]
```

**Files.** `study.yml` (datasets, tests), `datasets/<name>.yml` (single-cell file and its label
columns, bulk kinds, external truth tables, CIBERSORTx results folder), `execution.yml` (profile,
container images, Apptainer, host commands, caches, Nextflow work folder, every Slurm setting with
defaults overridden per label, test type and step). Paths are absolute or relative to the file they are
written in. Nothing is read from environment variables (`pixi run lint-env` checks): where a tool only
reads one (an Apptainer or ExperimentHub cache), the task sets it for itself from the config.

**Units that are not independent.** `single_cell.holdout_group: {regex, replace}` in a dataset file turns a unit into
its group (cortex: tissue block to donor). Units of one group are held out together everywhere, and paired tests
average them first. Without it every unit is its own group.

**Container files.** `compass study containers <execution.yml>` downloads each `container_sources` address to
the `.sif` file `containers` names, as one Slurm job, before anything else runs.

**Test types.** `heldout_deconv` (each unit's bulk deconvolved with a reference built without it;
cellGeometry over `reference_draws` independent reference draws, other methods on draw 1),
`calibration` (per-cell-type factors, in-sample and rotated), `known_truth` (scores against an
external truth table), `sampling` (real atlas cells per unit in naive, deconvolved, bulk-weighted and
true proportions), `generative` (scSemiProfiler, Bulk2Space through OmicVerse, on the `gen` image with a GPU). Both sampling and generative tests also score realism and realizability (neighbourhood overlap, distance to the nearest real cell, sparsity, pathway covariance) against half of the held-out unit's real cells, with the other half as a real-versus-real ceiling; settings under `params.realism`, gene sets from a GMT file whose path is relative to the study file (`lib/44_realism.R`).

**Figures.** Each benchmark has its own figure script, `pipeline/scripts/figures/benchmark<N>_*.R`, drawn from a test's published tables (`scores.csv`, `realism_pathways.csv`, `realism_nn.csv.gz`, `test.json`) as a separate FIGURES step with its own code hash. `compass study figures` reruns them on results already on disk, without Nextflow. The registry's `figures` key says which scripts a test type gets.

**Where Nextflow runs.** With a `slurm` profile, `compass study run` writes `head.sbatch` from
execution.yml's `slurm.head` block and submits it; that job runs Nextflow, which submits every task.
`--here` runs Nextflow in the current shell instead (local runs, debugging); `--dry-run` prints the script.

**A quick test run.** Any test takes `params.units: [<unit>, ...]` to run on those units only
(a test built on another uses whatever units that one ran). Useful to check every method on two or
three units before the full run; leave it out for all units.

**Pipeline.** `src/compass/pipeline/study.nf`: PREPARE (one plain-file bundle per dataset) → UNIT
(per test and held-out unit) → DERIVE (tests built on another test) → UNIT2 (per unit, after DERIVE)
→ SCORE. Each task gets its settings as JSON plus a hash of its code, so `-resume` reruns only what changed.

**Environments and images.** `pixi.toml` defines `default` (CLI, Nextflow, linters), `r` and `gen`.
`.github/workflows/containers.yml` builds `compass-r` and `compass-gen` from `pixi.lock` on a version
tag and pushes them to GHCR; its manual run also makes a fresh `pixi.lock` to download and commit.
R packages conda lacks (CRAN, GitHub) are pinned in `container/r_extra.tsv`; their dependencies come from conda (pixi.toml).

**Tests.** `pixi run test-stub-study` runs every test type's stub through Nextflow with no data.
