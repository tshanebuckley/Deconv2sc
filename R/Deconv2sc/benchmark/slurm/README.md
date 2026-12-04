# Running the benchmark on Slurm

Three stages. The point of the split is that the expensive shared setup (merging
the two simulation files and the two Seurat atlases) happens once, and each
method then runs as its own job with its own resource request. Re-running a
single method never re-runs the others.

```bash
cd R/Deconv2sc/benchmark
bash slurm/submit_all.sh                 # prepare -> methods -> collect, chained
bash slurm/submit_all.sh BayesPrism      # just one method, then collect
```

## Caching, i.e. why nothing re-runs

Each method writes `results/fits/<METHOD>__<resolution>.rds` and the driver
skips any method whose file already exists. So:

- a failed BayesPrism job can be resubmitted alone and the other four are untouched
- adding a method later costs only that method plus `collect`
- changing the scoring or the figures costs only `collect`

Pass `--force` to override. Deleting one `fits/*.rds` is the surgical way to
redo exactly one method.

## Resource requests and where they come from

The merged reference is ~282,000 cells (171,761 CD4 + 110,218 CD8) across
26 depth1 states and 70,777 genes. Dense that is ~160 GB, and MuSiC, Bisque and
BayesPrism all densify at some point, so `atlas$max_cells_per_state: 2000` and
`atlas$gene_subset` cut it to roughly 52,000 cells x ~2,000 genes before any
method sees it. The requests below assume those defaults; raise them
proportionally if you lift the caps.

| job | mem | time | cpus | why |
|---|---|---|---|---|
| prepare | 96G | 4:00 | 4 | holds both Seurat objects plus the merged copy in memory at once; the 1.25 GB + 0.83 GB RDS files expand to roughly 8-12 GB each sparse |
| MuSiC | 64G | 3:00 | 4 | SingleCellExperiment over the subsampled reference; cheap with one pseudo-donor, heavier if `atlas$sample_col` is set |
| Bisque | 48G | 2:00 | 2 | `ExpressionSet` requires a dense genes x cells matrix |
| BayesPrism | 96G | 12:00 | 8 | the Gibbs sampler is the long pole; scales with states x samples and honours `methods$BayesPrism$n_cores` |
| COMPASS | 16G | 0:30 | 2 | with `markers_source: simulation` the signature is already built, and cellGeometry solves 25 samples in seconds. Use 96G / 6:00 if you switch to `markers_source: seurat`, which re-runs `cellMarkers()` on both raw atlases |
| collect | 8G | 0:20 | 1 | reads the fits, scores, plots |

Times are wall-clock ceilings with headroom, not estimates of actual runtime;
check `slurm/logs/` and tighten them once you have one clean pass. COMPASS in
particular should finish in well under a minute.

CIBERSORTx gets no job: it runs on the Stanford web app or the licensed Docker
image. `collect` picks up its results from `data/cibersortx/<resolution>/`
whenever you drop them there.

## Before the first submission

Set `slurm$account`, `slurm$partition` and `slurm$r_module` in `config.yml`, or
edit the `#SBATCH` headers directly. Check `atlas$sample_col` against the real
metadata first:

```r
names(readRDS("data/CD8_with_depth2.rds")@meta.data)
```
