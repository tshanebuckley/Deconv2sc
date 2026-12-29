"""Write crc/data.zip and crc/config.zip for the CRC.

    python tools/make_crc_zips.py

data.zip holds crc/data/ as downloaded: the GEO archives, the cortex files and the gene
sets. It leaves out what `compass study preprocess` rebuilds on CRC (the processed
objects and bulk tables, and the folders unpacked from the archives) and job folders.
config.zip holds crc/config/. Unzip both inside crc/ (see crc/README.md).
"""

import zipfile
from pathlib import Path

CRC = Path(__file__).resolve().parents[1] / "crc"
# rebuilt by `compass study preprocess`; paths relative to crc/data
REBUILT = [
    "imgl/imgl_seurat.rds", "imgl/imgl_bulk_tpm.tsv", "imgl/sc-raw", "imgl/bulk-raw",
    "brca14/brca_seurat.rds", "brca14/brca_bulk_counts.tsv", "brca14/sc-raw", "brca14/bulk-raw",
    "hgsoc/hgsoc_sc_clustered.rds", "hgsoc/raw",
]
STORED = {".gz", ".tar", ".h5", ".rds", ".xlsx", ".zip"}  # already compressed


def skip(rel: Path) -> bool:
    s = rel.as_posix()
    return ".preprocess" in rel.parts or any(s == r or s.startswith(r + "/") for r in REBUILT)


def make(folder: str, out: Path, filt=lambda rel: False) -> None:
    n = size = 0
    with zipfile.ZipFile(out, "w", allowZip64=True) as z:
        for p in sorted((CRC / folder).rglob("*")):
            rel = p.relative_to(CRC / folder)
            if not p.is_file() or filt(rel):
                continue
            how = zipfile.ZIP_STORED if p.suffix in STORED else zipfile.ZIP_DEFLATED
            z.write(p, (Path(folder) / rel).as_posix(), compress_type=how)
            n += 1
            size += p.stat().st_size
    print(f"{out}: {n} files, {size / 1e9:.2f} GB of input, {out.stat().st_size / 1e9:.2f} GB zipped")


if __name__ == "__main__":
    make("data", CRC / "data.zip", skip)
    make("config", CRC / "config.zip")
