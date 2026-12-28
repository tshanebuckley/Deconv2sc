# CRC bundle

Two folders, each zipped on its own and unzipped side by side in this `crc/` folder of the
cloned repo on CRC:

- `data/` → `data.zip`: every input file (not in git). One folder per dataset plus `gene_sets/`.
- `config/` → `config.zip`: study.yml, smoke.yml, execution.yml and `datasets/*.yml` (in git).
  Every path in them is relative to the file that names it, pointing into `../data/` (or
  `../../data/` from `datasets/`) and into this repo's code, so the bundle works wherever the
  repo is cloned.

Outputs go to `results/`, Nextflow's task folders to `work/` and images and caches to `cache/`,
all inside `crc/` and all ignored by git.

Make the zips (on the desktop):

    cd crc && zip -r data.zip data && zip -r config.zip config

Unpack (on CRC, inside the cloned repo):

    cd crc && unzip data.zip && unzip -o config.zip

Run from `crc/config/` (see R/Deconv2sc/benchmark/compass/study/THESIS_MAP.md):

    cd crc/config && pixi run compass study validate study.yml
