# tcm-deconv-benchmark

Benchmarks **MuSiC, Bisque, BayesPrism, CIBERSORTx and COMPASS** against the
cell-type proportions of the single-cell data that generated each pseudo-bulk
sample, on the TCellMap CD4 + CD8 atlases and the sigNATURE simulation.

Output: R² and RMSE per method (a bar graph plus the table behind it), plus
cellGeometry's own standard errors for COMPASS and their 95% coverage.

MuSiC, Bisque and BayesPrism run through
[omnideconv](https://github.com/omnideconv/omnideconv)'s `deconvolute()`
(`R/10_omnideconv.R`), so their calls and defaults are omnideconv's. COMPASS
runs through the Deconv2sc functions in `../R`. CIBERSORTx goes through its
web app (`R/13_cibersortx.R`).

> **COMPASS runs through the `compass` CLI now.** [`compass/`](compass/README.md)
> holds its configs, including this simulation as the `signature_sim`
> context (raw signature, pseudo-bulk settings, no `marker_pipeline`).
> `run_benchmark.R` below still runs the omnideconv comparators (MuSiC,
> Bisque, BayesPrism) and the CIBERSORTx export on the same simulation until
> they are ported to `compass`; its COMPASS entry is switched off.

**Paths.** Every path in `config.yml` may be absolute or relative. Relative
paths are relative to the directory that holds the config file — not to the
directory you run from — so `Rscript /anywhere/run_benchmark.R --config
/ix/.../config.yml` works from any working directory. Nothing reads
environment variables; the config file and the command line are the only
inputs.

---

## 1. What goes where in `config.yml`

Four input blocks, deliberately separate.

| block | what it is | now |
|---|---|---|
| `simulation` | the two sigNATURE RDS files | pseudo-bulk **and** ground truth |
| `single_cell` | where the TRUTH proportions come from | `mode: simulation` |
| `atlas` | the deconvolution **reference** | the two raw TCellMap objects |
| `resolutions` | annotation levels to run | `depth1` only |

`single_cell` is split from `atlas` because right now they are the same data —
the pseudo-bulk was built by sampling TCellMap cells — but they will not always
be. Switch `single_cell$mode` to `"seurat"` and fill in that block when the
truth starts coming from an independent dataset; nothing else changes.

Lines marked `<-- SET ME`: the four file paths, `atlas$label_cols` (both
`depth1_label`), and `atlas$sample_col`.

MuSiC and Bisque use `atlas$sample_col` to model cross-subject variance *in
the reference* (nothing to do with the 25 pseudo-bulk samples).

TCellMap's metadata is `cell.type`, `TissueType`, `CancerType`, `batch`,
`depth1_label`, `depth2_label` — **there is no donor column**, so `sample_col`
is set to `batch`. Read that as study of origin, not donor: it captures
between-study technical variance rather than biological variation between
people, so MuSiC ends up down-weighting batch-unstable genes rather than
biologically variable ones. Worth a sentence in the write-up. `null` is also
valid and gives one pseudo-donor per lineage.

`TissueType` and `CancerType` are the columns to put in COMPASS's
`context_yaml`.

### Keeping the reference tractable

The merged atlas is ~282,000 cells (171,761 CD4 + 110,218 CD8) across 26 depth1
states and 70,777 genes — about 160 GB dense, and MuSiC, Bisque and BayesPrism
all densify somewhere. Two knobs cut it to ~52,000 cells × ~2,000 genes:

```yaml
atlas:
  max_cells_per_state: 2000        # stratified, seeded
  gene_subset: {mode: "hvg", n_hvg: 3000}
```

Both are applied in
`atlas_slice()`, *after* the merge, so the cache stays full-size and you can
change either without rebuilding it. COMPASS is unaffected either way.

---

## 2. Running it

### Install (once, on a node with internet)

```bash
Rscript /path/to/benchmark/install.R --config /path/to/config.yml
```

Installs into `project$r_lib` if set (that library is then put first on the
search path of every run, so no `R_LIBS` is needed), and clones omnideconv to
`omnideconv$src` at commit `omnideconv$ref`. Two pins matter and are handled
there: **MuSiC must be omnideconv's fork (0.3.0)** — upstream MuSiC ≥ 1.0
has a different API and breaks omnideconv's wrapper — and **BayesPrism needs
NMF ≥ 0.30.4.900 from `renozao/NMF@devel`**; CRAN's NMF 0.21 makes
BayesPrism's install fail.

`omnideconv$load: "source"` (default) runs omnideconv's own R files from that
clone without loading the package. Loading the package runs its `.onLoad`,
which installs Miniconda and creates a Python env the first time, for methods
this benchmark does not use. `"package"` is there if you prefer it.

### Interactively

```bash
Rscript run_benchmark.R --config config.yml                     # prepare -> methods -> collect
Rscript run_benchmark.R --config config.yml --stage method --methods COMPASS
Rscript run_benchmark.R --config config.yml --stage collect      # re-score / re-plot only
```

### On Slurm

```bash
Rscript run_benchmark.R --config /abs/config.yml --stage submit --dry-run   # write scripts, inspect
Rscript run_benchmark.R --config /abs/config.yml --stage submit             # write and submit
Rscript run_benchmark.R --config /abs/config.yml --stage submit --methods MuSiC
```

R writes one plain sbatch script per job to `<out_dir>/slurm/` and submits
them chained: `prepare` → one job per enabled method (`afterok`) → `collect`
(`afterany`, so one failure still yields a report). Each script contains the
absolute path to `run_benchmark.R`, the absolute config path and the method
name, so it can be read, edited and resubmitted by hand with plain `sbatch`.
Account, partition, the setup lines (`module load ...` or a pixi shell hook),
the `Rscript` command and per-job time/memory/CPUs all come from the `slurm:`
block of `config.yml`. Logs go to `slurm$log_dir`.

Each method writes `<out_dir>/fits/<METHOD>__<resolution>.rds`, and **a method
whose file exists is skipped** — both by `--stage method` and by `submit`,
which does not resubmit it. Changing the scoring or figures costs only
`collect`. `--force` overrides; deleting one `fits/*.rds` is the surgical redo.

### CIBERSORTx goes through the web app, on its own

CIBERSORTx is closed source (free for non-commercial use under a Stanford
licence; patented) and has no validated open reimplementation, so it runs on
the web app and is kept apart from the other methods (no `enabled`, no job in
`--stage submit`):

1. `Rscript run_benchmark.R --config ... --stage cibersortx` (add `--slurm` to
   run it as its own job) writes, per resolution, the reference and mixture
   files and a `WEB_APP_STEPS.txt` saying what to click, under `export_dir`.
2. Run the two web-app modules and download the results table anywhere.
3. Name it in `methods$CIBERSORTx$results_files: {depth1: /path/..._Results.txt}`
   and run `--stage collect`, which imports and scores it with the rest
   (cell-type names are matched even if the web app changed punctuation).

### Several resolutions

Every entry under `resolutions:` is run (`--resolutions` narrows it). Each needs
an atlas label column (`atlas$label_cols$cd4/cd8$<res>`) and pseudo-bulk with
ground truth **at that resolution**: by default the shared `simulation:` block,
overridable per resolution with its own `simulation:` (files, `truth_slot`,
`markers_slot`, ...). The current sigNATURE files carry depth1 truth only, so
depth2 waits on a depth2 simulation. Inputs, fits, tables and figure panels are
all per resolution. Add a resolution after the atlas merge was cached and
`prepare --force` rebuilds it (it says so if needed).

### COMPASS

Always rebuilds its signature from the raw atlases, exactly as
`parameters/build_TCM.R` does: `build_cell_markers()` per lineage (with
`context_yaml` as the filter) → `cellGeometry::mergeMarkers()` →
`marker_pipeline()` → `deconvolve()`. `methods$COMPASS$markers` and
`$marker_pipeline` hold overrides only; everything else takes your function
defaults in `../R`. Markers are cached per resolution and rebuilt when an input
file or setting changes. The job is sized like `build_TCM.sh` (512 GB, 12 CPUs,
`smp`).

`marker_pipeline()` can drop cell types it cannot separate. A truth state a
method does not report is scored as an estimate of 0 by default
(`scoring$missing_states: zero`), so every method is scored on the same states;
`drop` scores only the reported states instead. Either way it is logged.

### Reference gene subset

MuSiC, Bisque and BayesPrism see the top `atlas$gene_subset$n_hvg` (3,000)
highly variable genes of log-normalised expression, chosen independently of
every method's own marker selection.

---

## 3. What gets measured

**R² and RMSE between the single-cell proportions and each method's estimate.**
No reconstruction, no common-vs-native split. RMSE is in **percentage points**,
matching the collaborator's `ct_stats`; the per-state table reproduces their
numbers exactly.

Three granularities, because they answer different questions:
`metrics_pooled.csv` (the headline and the bar graph),
`metrics_per_sample.csv` (stability across mixtures, and the error bars), and
`metrics_per_state.csv` (which cell types fail).

**R² is `1 − SS_res/SS_tot`, not squared correlation.** On this data the gap is
large and real — CD4_c0_Tcm scores `pearson_r2` 0.582 against `r2` 0.338 — so
the two are not interchangeable. Both are reported; the difference is the
bias-and-scale error. See [docs/METHODS_NOTES.md](docs/METHODS_NOTES.md).

### Uncertainty: cellGeometry's standard errors

No bootstrapping. `se(fit, type = "var.e")` is cellGeometry's default and the
type its docs call most accurate; `confint()` builds 95% intervals from it.
These are the error bars in `fig_compass_se.png` (`scoring$se_bars: "ci"` plots
the `confint()` interval, so the figure and `coverage_overall.csv` describe the
same object), plus `compass_se.csv` and the coverage tables. Set
`scoring$se_type` to `"OLS"`/`"HC0"`/`"HC2"`/`"HC3"` for a per-sample matrix
instead (noisier, per the docs).

**COMPASS is the only method with method-supplied uncertainty**, and that
uncertainty is shown on `fig_compass_se.png` only. `fig_metrics_bars.png` carries
**no whisker** (`scoring$ci_style: "none"`): a 95% *score* interval can be
propagated from `se()` through the metric without re-deconvoluting, and it is
written to `metrics_pooled.csv`, but it is **one-sided** relative to the point
estimate — perturbing abundances within their SEs almost always worsens agreement,
so the point estimate is not inside its own interval and no honest error bar can
be drawn from it. Set `ci_style` to `"downside"` or `"interval"` to show it
anyway; see §5 of the methods notes first.

`fig_metrics_bars.png` renders from a partial run, skipping any method whose fit
is not on disk yet, so it is safe to regenerate while jobs are still queued.

### Pseudo-bulk settings

`deconvolve()` now takes `use_filter`, `arith_mean`, `count_space`,
`weight_method`, `lambda` and `nfolds` as passthrough arguments (defaults in
`R/deconv.R` unchanged). `config.yml` sets `use_filter: false` and
`arith_mean: true`, matching the collaborator's fit — the pseudo-bulk case.
Flip them back for real bulk; see section 7 of the methods notes for why.

Report coverage **with mean interval width** — `[0,1]` has perfect coverage and
zero content.

---

## 4. Outputs

| file | what |
|---|---|
| `fig_metrics_bars.png` | **R² and RMSE per method**, pooled over all 26 states |
| `fig_metrics_bars_by_lineage.png` | the same, with CD4 and CD8 panels beside the pooled one |
| `metrics_pooled.csv` | the table behind it |
| `fig_compass_se.png` | COMPASS estimates ± cellGeometry SE, truth overlaid |
| `compass_se.csv` | per-state SEs |
| `coverage_overall.csv`, `coverage_by_state.csv`, `coverage_cells.csv` | calibration |
| `fig_scatter.png` | estimate vs truth per method |
| `proportions_long.csv` | tidy, mirrors the collaborator's `tidy_df` |
| `fits/*.rds` | one per method — the caching unit |

---

## 5. Layout

```
config.yml                 <- the only file you edit
run_benchmark.R            <- staged driver (prepare | method | collect | all | submit)
install.R
R/00_config.R              config loading and the one path-resolution rule
R/00_utils.R               IO, CPM, row_vars, the states x samples contract
R/01_prepare_tcm.R         CD4 + CD8 Seurat merge, subsampling, gene subset
R/03_simulation.R          load + merge sim_bulk and sim_counts
R/10_omnideconv.R          MuSiC, Bisque, BayesPrism via omnideconv::deconvolute()
R/13_cibersortx.R  14_compass.R
R/21_metrics.R             R^2, RMSE, mRNA -> cell-fraction conversion
R/22_coverage.R            coverage from cellGeometry SEs
R/30_figures.R             the bar graph and the SE panel
R/40_slurm.R               --stage submit: writes and chains the sbatch jobs
docs/METHODS_NOTES.md      the statistics
```
