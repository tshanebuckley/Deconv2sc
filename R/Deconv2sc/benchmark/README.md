# tcm-deconv-benchmark

Benchmarks **MuSiC, Bisque, BayesPrism, CIBERSORTx and COMPASS** against the
cell-type proportions of the single-cell data that generated each pseudo-bulk
sample, on the TCellMap CD4 + CD8 atlases and the sigNATURE simulation.

Output: R² and RMSE per method (a bar graph plus the table behind it), plus
cellGeometry's own standard errors for COMPASS and their 95% coverage.

Deconvolution calls for MuSiC / Bisque / BayesPrism / CIBERSORTx are ported
from [yushannn/BALbenchmark](https://github.com/yushannn/BALbenchmark); each
runner's header cites the upstream line range. COMPASS runs through the
Deconv2sc functions in `../R`.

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

**`atlas$sample_col` is the one I could not verify** — the atlas RDS files are
1.25 GB and 831 MB and would not load in the sandbox. MuSiC and Bisque use it
to model cross-subject variance *in the reference* (nothing to do with the 25
pseudo-bulk samples). Check it with:

```r
names(readRDS("data/CD8_with_depth2.rds")@meta.data)
```

TCellMap's metadata is `cell.type`, `TissueType`, `CancerType`, `batch`,
`depth1_label`, `depth2_label` — **there is no donor column**, so `sample_col`
is set to `batch`. Read that as study of origin, not donor: it captures
between-study technical variance rather than biological variation between
people, so MuSiC ends up down-weighting batch-unstable genes rather than
biologically variable ones. Worth a sentence in the write-up. `null` is also
valid and gives one pseudo-donor per lineage.

`TissueType` and `CancerType` are the columns to put in `context_yaml` if you
switch COMPASS to `markers_source: "seurat"`.

### Keeping the reference tractable

The merged atlas is ~282,000 cells (171,761 CD4 + 110,218 CD8) across 26 depth1
states and 70,777 genes — about 160 GB dense, and MuSiC, Bisque and BayesPrism
all densify somewhere. Two knobs cut it to ~52,000 cells × ~2,000 genes:

```yaml
atlas:
  max_cells_per_state: 2000        # stratified, seeded
  gene_subset: {mode: "markers", pad_hvg: 1500}
```

`mode: "markers"` uses the union of the simulation's own marker genes — the
space the pseudo-bulk signal actually lives in. Both are applied in
`atlas_slice()`, *after* the merge, so the cache stays full-size and you can
change either without rebuilding it. COMPASS is unaffected either way.

---

## 2. Running it

### Locally

```bash
Rscript install.R
Rscript run_benchmark.R --stage prepare
Rscript run_benchmark.R --stage method --methods COMPASS
Rscript run_benchmark.R --stage collect
Rscript run_benchmark.R                      # all three, in order
```

### On Slurm

```bash
bash slurm/submit_all.sh            # prepare -> 4 methods in parallel -> collect
bash slurm/submit_all.sh BayesPrism # one method, then collect
```

Each method writes `results/fits/<METHOD>__<resolution>.rds` and **the driver
skips any method whose file already exists**, so resubmitting one method never
re-runs the others, and changing the scoring or figures costs only `collect`.
`--force` overrides; deleting one `fits/*.rds` is the surgical redo.
Per-method resource requests and their basis are in
[slurm/README.md](slurm/README.md).

### CIBERSORTx needs a manual lap

Not an R package. The run writes `results/cibersortx_input/<resolution>/` with
the two txt files and a ready-made `docker run` line. Put the downloaded
`CIBERSORTx_Results.txt` in `data/cibersortx/<resolution>/` and rerun
`collect`. Until then it is skipped with a message and the other four still score.

### COMPASS

Runs through the Deconv2sc functions, and by default takes the cheap route to
the signature:

```yaml
markers_source: "simulation"   # merge the $mk_d1 objects the sim files carry
# markers_source: "seurat"     # rebuild: build_cell_markers -> mergeMarkers -> marker_pipeline
```

`"simulation"` is free and guarantees the signature is the one the pseudo-bulk
was generated against. Use `"seurat"` when the context filter or label column
differs from what the collaborator ran — that costs hours and ~96 GB.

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
run_benchmark.R            <- staged driver (prepare | method | collect)
install.R
R/00_utils.R               config, IO, CPM, row_vars, the states x samples contract
R/01_prepare_tcm.R         CD4 + CD8 Seurat merge, subsampling, gene subset
R/03_simulation.R          load + merge sim_bulk and sim_counts
R/10_music.R  11_bisque.R  12_bayesprism.R  13_cibersortx.R  14_compass.R
R/21_metrics.R             R^2, RMSE, mRNA -> cell-fraction conversion
R/22_coverage.R            coverage from cellGeometry SEs
R/30_figures.R             the bar graph and the SE panel
slurm/                     submit_all.sh + three sbatch stages
docs/METHODS_NOTES.md      the statistics
```
