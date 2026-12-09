# Methods notes — the statistics behind the benchmark

---

## 1. What is being compared

For each of the 25 pseudo-bulk samples we have two vectors over 26 cell states:

- **truth** — the proportion of single cells of each state that went into that
  pseudo-bulk sample, from the simulation's `sim_counts`
- **estimate** — what each deconvolution method recovered from the bulk alone

R² and RMSE are computed between them. That is the whole metric. There is no
bulk-reconstruction step: pushing proportions back through a signature matrix
measures the signature as much as the proportions, and with the truth in hand
the direct comparison is both simpler and more interpretable.

---

## 2. Merging the two compartments: use counts, not percentages

The CD4 and CD8 files were generated over the same 70,777 genes in the same
order and the same 25 sample ids, so the bulk merges by addition.

The truth does not. Each compartment's `sim_percent` sums to 100 **within that
compartment**, and the two contributed different numbers of cells to the same
sample — S1 drew 96,402 CD4 and 64,191 CD8. Column-binding the percentages
would silently assert a 50/50 CD4:CD8 split in every sample. Using
`sim_counts` and renormalising preserves the real ratio: the merged truth puts
60.03% of S1 in CD4 states, and 96,402/160,593 = 0.6003.

This is why `simulation$truth_slot` is `sim_counts`, and `merge_sim_truth()`
warns if it is handed percentages instead.

---

## 3. Units: the truth is a cell fraction, and not every method returns one

`sim_counts` counts **cells**, so the truth is a cell fraction. The methods
disagree about what they return:

| method | returns | `abundance_kind` |
|---|---|---|
| COMPASS | `$subclass$output` is cell counts | `cell` |
| MuSiC | cell proportions (its cell-size factor converts internally) | `cell` |
| Bisque | cell proportions | `cell` |
| BayesPrism | θ, an **mRNA** fraction | `mrna` |
| CIBERSORTx | relative fractions in signature space, ≈ mRNA | `mrna` |

Writing lbar_k for the mean library size of state k,

    p_mrna[k] = p_cell[k] * lbar_k / sum_k'( p_cell[k'] * lbar_k' )

so recovering a cell fraction means dividing by lbar_k and renormalising.
Across these T-cell states lbar_k spans roughly 2–3×. Scoring an mRNA fraction
against a cell-fraction truth therefore charges BayesPrism and CIBERSORTx for a
**units mismatch that reads exactly like bias** — they look like they
over-estimate the large states, because in mRNA terms they do.

`scoring$convert_mrna_to_cell: true` applies the correction using per-state
library sizes measured on the full gene set (before the gene subset, or it
would just report marker depth). The correction assumes capture efficiency is
the same in the atlas and the bulk. For pseudo-bulk built by summing atlas
cells that holds by construction — our case exactly. For real bulk it is an
assumption worth stating.

Set `convert_mrna_to_cell: false` to see how much it is worth; the gap is the
size of the artefact.

---

## 4. R² is the coefficient of determination, not squared correlation

    R2 = 1 - SS_res / SS_tot = 1 - sum((t - e)^2) / sum((t - mean(t))^2)

Not `cor(t, e)^2`. `cor^2` is invariant to any affine map e → a·e + b, so a
method that gets every proportion wrong by a constant factor still scores 1.0.
The coefficient of determination charges for bias and scale error and can go
negative when the estimate is worse than predicting the mean composition.
**A negative value is informative, not a bug — report it, do not clip it.**

This is not hypothetical here. From the collaborator's own CD4 fit:

| state | `pearson_r2` | `r2` |
|---|---|---|
| CD4_c0_Tcm | 0.582 | 0.338 |
| CD4_c2_Tn | 0.773 | 0.598 |
| CD4_c5_Tctl | 0.814 | 0.663 |
| CD4_c1_Treg | 0.995 | 0.990 |

The well-estimated states barely move; the poorly-estimated ones lose 0.15–0.25
of R² once bias and scale are charged for. Both columns are in the output and
`pearson_r2 - r2` is a direct readout of that component. The collaborator's
`ct_stats` reports Pearson r; quoting it as "R²" would flatter the weak states.

**Pooled is not the mean of per-state.** Pooled uses the grand mean over all
state × sample cells, so between-state variation inflates SS_tot and R² looks
generous (CD4-only pooled: 0.667, while per-state values run 0.34–0.99).
Per-state uses that state's own mean across samples, which is the harder and
more informative test. Quote the pooled value but say which it is.

---

## 5. Uncertainty: cellGeometry's standard errors, not resampling

`cellGeometry::deconvolute()` is deterministic, but it is not silent about
uncertainty. Shapes below are from the cellGeometry 0.6.4 source
(`R/rstudent.R`) and confirmed by running them on the `fit_d1` objects in the
simulation files:

- `se(fit, "var.e")` — the package default, and the type its documentation
  calls most accurate. A **named numeric vector**, one SE per cell subclass,
  pooled over samples, on the cell-count scale. Computed as
  `diag(iXTX %*% crossprod(X, var.e * X) %*% t(iXTX))`, i.e. a sandwich using
  the per-gene error variance.
- `se(fit, "OLS" | "OLS2" | "HC0" | "HC2" | "HC3")` — a **matrix**, samples ×
  subclasses; more granular, and per the docs considerably noisier.
- `confint(fit, level, type)` — a **list of two matrices**, samples ×
  subclasses, named `"0.025 %"` / `"0.975 %"` (not `lower`/`upper`), with
  half-width `qt(a, rdf) * se` where `rdf = nrow(X) - ncol(X)`.

Two consequences the code has to respect:

1. The interval uses a **t quantile, not normal** — at `rdf = 223` that is
   1.9707 against 1.9600, so a `qnorm` fallback is about 0.5% too narrow.
   `coverage_from_se()` therefore takes `rdf` and uses `qt`.
2. Lower bounds can go **negative** — 36 of 300 cells on the CD4 fit — and are
   clamped at zero, because an abundance cannot be negative. Clamped cells have
   a width below `2 * qt * se`, which is correct and expected.

`scoring$se_type` selects. This is a genuine advantage over MuSiC, Bisque and
CIBERSORTx, which return a point estimate and nothing else, and it is what makes
COMPASS output usable as a prior downstream: a prior needs a spread, and an
estimate without one cannot supply it.

### A score interval, and why it is one-sided

`metric_ci_from_se()` pushes those SEs through the metric: draw abundances from
`t(rdf)` centred on the estimate and scaled by `se()`, clamp at zero,
renormalise, recompute R² and RMSE, take quantiles. **Nothing is
re-deconvoluted** — the fit runs once and only a downstream function is
re-evaluated — so this is propagation, not a bootstrap.

It is **not centred on the point estimate and must not be symmetrised**. The
point estimate is the fitted solution; perturbing the abundances away from it
almost always worsens agreement with the truth. On the CD4 fit only 1.8% of
1,500 draws beat the point R² (point +0.667, draw mean +0.610), so the interval
runs downward for R² and upward for RMSE. Read it as "how far could this score
fall given the uncertainty the model reports", not "where is the true score".
On the merged 26-state fit the point R² is +0.6184 while the propagated interval
is [+0.4973, +0.5931], and point RMSE is 1.612 pp against [1.665, 1.850] — the
point sits outside both, and always will.

**It is therefore not drawn** (`scoring$ci_style: "none"`). A whisker on a
benchmark bar is read as the precision of the estimate, and this is not that. An
earlier version stretched the whisker to touch the bar, which put the bar at one
end of the range every time and read like a plotting bug. `"downside"` draws a
one-sided range from the bar to the degraded bound, capped only at the far end;
`"interval"` draws the raw quantiles floating clear of the bar. The bounds are in
`metrics_pooled.csv` (`r2_lo`/`r2_hi`/`rmse_lo`/`rmse_hi`) under every setting,
and `ci_style` is read in `collect`, so changing it re-renders without
re-deconvoluting.

It also ignores the correlation between states within a sample, because `se()`
exposes only the diagonal of the covariance. Abundances are negatively
correlated through the sum-to-one constraint, so independent draws followed by
renormalisation overstate the jitter slightly and the interval is mildly
conservative.

### Which figure's error bars are which

Worth stating plainly, because the two are unrelated quantities that both look
like error bars:

| figure | whisker | exists for |
|---|---|---|
| `fig_metrics_bars.png` | none by default; see `ci_style` above | — |
| `fig_compass_se.png` | the `confint()` interval on each **abundance** | COMPASS only |

The cellGeometry uncertainty is shown only on the second, where it is a genuine
interval on a genuine parameter, plotted per cell state against the truth, and
where the 95% coverage number comes from. That is also where the "usable as a
prior for a downstream method" claim is best read off.

Methods that report no uncertainty get a bare bar on `fig_compass_se.png`'s
companion views, which is the honest rendering — MuSiC, Bisque, BayesPrism's
point θ and CIBERSORTx return an estimate and nothing else. **That asymmetry is
a result, not a gap in the plotting.**

`scoring$se_bars` controls the second: `"ci"` (default) draws the `confint()`
interval, so the figure and `coverage_overall.csv` describe the same object;
`"se"` draws ±1 `se()`, which is narrower and not tied to the coverage number.
Showing ±1 SE next to a 95% coverage figure invites conflating them, which is
why `"ci"` is the default.

`fig_metrics_bars.png` also renders correctly from a partial run: methods absent
from `metrics_pooled.csv` are simply not drawn, so it is safe to regenerate
while other Slurm jobs are still queued.

**Unit conversion.** The SEs are on the cell-count scale; the benchmark scores
proportions. A count interval for sample j is divided by that sample's total
estimated count. That treats the denominator as fixed and so slightly
understates the width. The error is second-order whenever no single state
dominates a sample, which holds here — the largest mean truth is about 17%.
Noted rather than corrected, because a delta-method correction needs the full
covariance and `se()` does not expose it.

---

## 6. Coverage — a frequentist audit of those standard errors

    coverage = (1 / (K*J)) * sum_{k,j} 1{ truth[k,j] lies inside CI[k,j] }

Only a simulation makes this computable, because only there is `truth[k,j]`
known.

- **≈ 0.95** — the standard errors are honest.
- **< 0.95** — too tight. Anything downstream that treats them as a prior will
  be overconfident. Expect this for the rare states, where the normal
  approximation is worst because the abundance is pressed against zero.
- **> 0.95** — conservative.

**Always report coverage with mean interval width.** The interval [0,1] has
100% coverage and zero content. The claim worth making is "94% coverage at a
mean width of 3.1 percentage points", and both sit in `coverage_overall.csv`
for that reason.

`coverage_cells.csv` also carries `miss_by`, the signed distance outside the
interval, zero when covered. A state with 60% coverage but a tiny `mean_miss`
is near-missing; one with a large `mean_miss` is structurally wrong. Coverage
alone cannot tell those apart, and they call for different fixes.

The Wald `coverage_se` assumes independent cells. Abundances within a sample
sum to 1, so they are negatively correlated and the true SE is somewhat larger.
Treat it as indicative; bootstrap over samples if you need a real interval.

---

## 7. Pseudo-bulk settings

`cellGeometry::deconvolute()` behaves differently for pseudo-bulk than for real
bulk, and the collaborator's own fit used the pseudo-bulk settings:

```r
deconvolute(mk, test = sim_bulk, count_space = TRUE, weight_method = "equal",
            use_filter = FALSE, arith_mean = TRUE, check_comp = TRUE)
```

- `arith_mean = TRUE` — arithmetic rather than log-space averaging of the
  signature. `build_cell_markers()` already flags this as the pseudo-bulk case.
  Pseudo-bulk is built by *summing* single cells, so the quantity the signature
  must predict is an arithmetic mean of per-cell profiles; a log-mean signature
  is systematically low for the states with the most skewed expression.
- `use_filter = FALSE` — solve against the full marker set rather than the
  denoised signature. Denoising buys robustness against reference–bulk
  mismatch, and pseudo-bulk drawn from the same atlas has none to protect
  against, so the filtering only discards usable signal.

`deconvolve()` previously hardcoded the real-bulk values. They are now
passthrough arguments in `R/deconv.R` — **defaults unchanged**, so other callers
behave identically — and this pipeline sets the pseudo-bulk values in
`config.yml`. Flip `use_filter` back to `true` and `arith_mean` to `false` when
the bulk stops being simulated, or the robustness you then need is switched off.

The same edit wires up `lambda` and `nfolds`, which `deconvolve()` accepted but
did not forward. No behaviour change at the defaults (`NULL` and `10` were the
hardcoded values), but passing a non-default `lambda` now does something.

---

## 8. Pooled vs per-lineage panels

`metrics_pooled.csv` carries a `lineage` column: `All` (the 26-state benchmark)
plus a `CD4` and a `CD8` row, the latter two renormalised within lineage so a
CD4 score is not charged for error in the CD4:CD8 split itself.
`fig_metrics_bars_by_lineage.png` shows all three side by side.

**The three panels are not on a comparable footing, and "All" is flattered by
both differences.** On the real fit in the simulation files:

| panel | states | R² | RMSE (pp) |
|---|---|---|---|
| All | 26 | 0.742 | 1.33 |
| CD4 | 12 | 0.667 | 2.82 |
| CD8 | 14 | 0.696 | 2.32 |

- **RMSE scale.** Pooled, the 26 proportions sum to 100 and average ~3.8% each;
  within CD4 the 12 sum to 100 and average ~8.3%. Errors in percentage points
  are mechanically smaller in the pooled version. Most of 1.33 vs 2.82 is the
  denominator, not accuracy.
- **SS_tot.** Pooling adds between-lineage variation to the total sum of
  squares, and the CD4:CD8 split is the easiest structure in the problem to
  recover, so R² rises.

Compare methods **within** a panel, never across panels. Quote `All` as the
headline and use the lineage panels to say which lineage is harder — here CD8
scores slightly better than CD4 despite having two more states, which is worth a
sentence given CD8 states are the more collinear of the two.

---

## 9. One confound you cannot fix by configuration

COMPASS and the other four do not consume the same reference.

- **COMPASS** builds its signature from the raw atlases per lineage with
  `build_cell_markers()` (its own expression and noise filtering, plus the
  context filter), merges with `mergeMarkers()`, and refines it with
  `marker_pipeline()`, which can drop cell types it cannot separate.
- **The others** consume the Seurat merge from `01_prepare_tcm.R`, which
  intersects features across CD4 and CD8 first, then subsamples cells and keeps
  the top highly variable genes, then builds whatever internal signature each
  method wants.

Different gene sets, different cell sets, different signatures. A
COMPASS-vs-rest gap is therefore partly a reference effect, not purely a method
effect. **This belongs in the figure legend.**

It is also not fully removable: cellGeometry's marker selection and
`marker_pipeline()`'s optimisation *are* part of the method. The honest framing
is "COMPASS with its native signature vs four methods on a shared reference".
To bound the reference effect, rerun the others with
`max_cells_per_state: null` and `gene_subset: {mode: none}` — expensive, and
worth it only if COMPASS wins and you expect to be asked why.

When `marker_pipeline()` drops a cell type, COMPASS cannot place those cells.
With `scoring$missing_states: zero` (default) that is scored as an estimate of
0 for the dropped state, so COMPASS is compared on the same states as every
other method; `drop` instead scores only the states it reports. Report which
was used and how many cells the dropped states held (both are in the log).

---

## 10. Known limitations

1. The pseudo-bulk was generated by sampling the same atlas that every method
   deconvolves against, so there is no reference–bulk mismatch at all. Real
   bulk has platform effects, dropout differences and cell types absent from
   the reference. These numbers are an upper bound.
2. TCellMap has no donor column, so `atlas$sample_col` is `batch` — study of
   origin. MuSiC's gene weighting assumes reference cross-subject variance
   reflects biological variability in the target; with `batch` it is
   down-weighting batch-unstable genes instead. Useful, but not the quantity
   the method was designed around.
3. `max_cells_per_state` and `gene_subset` change what the four
   Seurat-consuming methods see. They are a compute concession, not a modelling
   choice; record the values alongside the results.
3. The mRNA → cell-fraction correction uses atlas library sizes (section 3).
4. COMPASS's reference differs from the others' (section 9).
5. CIBERSORTx runs outside R, so its results are not reproducible from this
   repo alone. Record the job id and module version.
6. Only `depth1` is enabled. The collinearity that makes fine-resolution
   deconvolution hard is not being tested yet; expect per-state R² to fall
   substantially at `depth2`.
