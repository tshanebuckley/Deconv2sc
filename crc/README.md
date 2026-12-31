# CRC bundle

Two folders, each zipped on its own and unzipped side by side in this `crc/` folder of the
cloned repo on CRC:

- `data/` → `data.zip`: every input file as downloaded (not in git). One folder per dataset plus `gene_sets/`.
  The processed files the dataset YAMLs name (`imgl_seurat.rds`, `brca_seurat.rds`, `hgsoc_sc_clustered.rds`, the
  two bulk tables, `hgsoc/raw/`) are **not** in the zip: `compass study preprocess` builds them on CRC (below).
- `config/` → `config.zip`: study.yml, smoke.yml, execution.yml, preprocess.yml and `datasets/*.yml` (in git).
  Every path in them is relative to the file that names it, pointing into `../data/` (or
  `../../data/` from `datasets/`) and into this repo's code, so the bundle works wherever the
  repo is cloned.

Outputs go to `results/`, Nextflow's task folders to `work/` and caches to `cache/`, all in `/ix/hpark/bulk2SC/thesis/` on CRC (paths in the configs).

Make the zips (on the desktop):

    python tools/make_crc_zips.py      # writes crc/data.zip (downloads only) and crc/config.zip

Unpack (on CRC, inside the cloned repo):

    cd crc && unzip data.zip && unzip -o config.zip

Then, from `crc/config/` (see R/Deconv2sc/benchmark/compass/study/THESIS_MAP.md):

    cd crc/config
    pixi run compass study containers execution.yml    # once: one Slurm job downloads the container files; wait for it
    pixi run compass study preprocess preprocess.yml   # once: one Slurm job per dataset builds the processed files
    pixi run compass study validate study.yml          # after those jobs finish: every path should resolve
    pixi run compass study run smoke.yml               # small test run, then study.yml

## Where the data live on CRC

The configs name the data by absolute path, `/ix/hpark/bulk2SC/thesis/data/`. Put `data.zip` in
`/ix/hpark/bulk2SC/thesis/` and unzip it there (it makes the `data/` folder); the repo can be
cloned anywhere. If the data move, replace that path in `config/study.yml`,
`config/preprocess.yml` and `config/datasets/*.yml`.
