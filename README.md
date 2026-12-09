# Deconv2sc / compass

COMPASS cell-state deconvolution (cellGeometry, through the Deconv2sc
functions in `R/Deconv2sc/R`) and **`compass`**, the command-line pipeline
that runs it on your own atlases and data: atlas merge, context-filtered
references, ProjecTILs label transfer, pseudo-bulk or real bulk, COMPASS, and
scoring. It runs on Nextflow, with Slurm and containers optional, and every
step is cached.

```bash
pixi install                                   # R, Python, Nextflow, and compass (editable)
pixi run compass --help
pixi run test-stub                             # wiring check, no data needed

pixi run compass merge-atlas <project>/atlas/<name>.yml
pixi run compass validate    <project>/main.yml
pixi run compass run         <project>/main.yml
```

- **Pipeline guide:** [docs/compass.md](docs/compass.md)
- **Thesis project (TCellMap, CuratedAtlasQueryR contexts):**
  [R/Deconv2sc/benchmark/compass](R/Deconv2sc/benchmark/compass/README.md)
- **Simulation benchmark (sigNATURE pseudo-bulk, omnideconv comparators):**
  [R/Deconv2sc/benchmark](R/Deconv2sc/benchmark/README.md)
