"""generative test, one held-out unit: generate its cells from its bulk.

  python run_gen.py --params params.json --bundle bundle --unit U --upstream dir --out dir

Reference = real cells of every other unit (states at params.level), at most
`reference_max_per_state` per state. Each tool writes, under <out>/<tool>/:
  matrix.mtx.gz  generated cells x genes (non-negative expression, library-size scale)
  genes.txt, obs.tsv (cell, state), log.json
The score step (study_score.R) compares them with the unit's real cells.

scsemiprofiler  one representative: the other unit nearest the target in
                scSemiProfiler's processed-bulk PCA (its own selection rule with
                the other units as the cohort); tutorial preprocessing; tgtinfer.
bulk2space      OmicVerse's Bulk2Single (the published Bulk2Space method).

Nothing is read from environment variables; the device is "cuda" when a GPU is
visible to the task, else "cpu".
"""

from __future__ import annotations

import argparse
import gzip
import json
import os
import shutil
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp


def use_task_caches():
    """Point the tools' caches at the task folder. The image is read-only and the home folder may
    not be writable in it: numba (scanpy) then stops with "no locator available"."""
    d = Path.cwd() / ".tool_cache"
    for var, sub in (("HOME", "home"), ("XDG_CACHE_HOME", "xdg"), ("NUMBA_CACHE_DIR", "numba"), ("MPLCONFIGDIR", "matplotlib")):
        (d / sub).mkdir(parents=True, exist_ok=True)
        os.environ[var] = str(d / sub)  # env-ok: sets, for this process only


def read_bundle(d: Path):
    X = scipy.io.mmread(gzip.open(d / "counts.mtx.gz")).tocsc().T.tocsr()  # cells x genes
    genes = np.array((d / "genes.txt").read_text().split())
    cells = np.array((d / "cells.txt").read_text().split())
    meta = pd.read_csv(d / "meta.tsv", sep="\t", dtype=str).set_index("cell").loc[cells]
    bs = pd.read_csv(d / "bulk_samples.tsv", sep="\t", dtype=str)
    return X, genes, cells, meta, bs


def bulk_means(d: Path, bs: pd.DataFrame, kind: str) -> pd.DataFrame:
    b = pd.read_csv(d / "bulk" / f"{kind}.tsv", sep="\t", index_col=0)
    k = bs[bs["kind"] == kind]
    return pd.DataFrame({u: b[k["sample"][k["unit"] == u].tolist()].mean(axis=1) for u in sorted(k["unit"].unique())})


def outside_group(meta: pd.DataFrame, bs: pd.DataFrame, unit: str) -> tuple[pd.DataFrame, pd.DataFrame]:
    """The held-out unit plus every unit outside its holdout group (cells, bulk samples)."""
    if "holdout" not in meta:
        return meta, bs
    g = meta.drop_duplicates("unit").set_index("unit")["holdout"]
    ok = [u for u in g.index if u == unit or g[u] != g[unit]]
    return meta[meta.unit.isin(ok)], bs[bs.unit.isin(ok)]


def bulk_samples(d: Path, bs: pd.DataFrame, kind: str, unit: str) -> tuple[pd.DataFrame, list[str]]:
    """Every bulk sample of one kind (genes x samples), and the names of the unit's own samples."""
    b = pd.read_csv(d / "bulk" / f"{kind}.tsv", sep="\t", index_col=0)
    k = bs[bs["kind"] == kind]
    return b[k["sample"].tolist()], k["sample"][k["unit"] == unit].tolist()


def write_out(dirp: Path, M, genes, states, log: dict):
    dirp.mkdir(parents=True, exist_ok=True)
    with gzip.open(dirp / "matrix.mtx.gz", "wb") as fh:
        scipy.io.mmwrite(fh, sp.csr_matrix(np.clip(np.asarray(M, dtype=np.float32), 0, None)))
    (dirp / "genes.txt").write_text("\n".join(map(str, genes)) + "\n")
    pd.DataFrame({"cell": [f"g{i}" for i in range(len(states))], "state": states}).to_csv(dirp / "obs.tsv", sep="\t", index=False)
    (dirp / "log.json").write_text(json.dumps(log, indent=1))


def device() -> str:
    import torch

    return "cuda" if torch.cuda.is_available() else "cpu"


def stub_torch_geometric():
    """`import omicverse` loads its spatial tools, which need torch_geometric; Bulk2Single does not
    use it and the gen image lacks it. Stand in empty modules when the package is absent."""
    import importlib.machinery
    import importlib.util
    import types

    if importlib.util.find_spec("torch_geometric"):
        return

    class Stub(types.ModuleType):
        __path__: list = []

        def __getattr__(self, name):
            if name.startswith("__"):
                raise AttributeError(name)
            return type(name, (), {})

    class Finder:
        def find_spec(self, name, path=None, target=None):
            if name.split(".")[0] == "torch_geometric":
                return importlib.machinery.ModuleSpec(name, self, is_package=True)

        def create_module(self, spec):
            return Stub(spec.name)

        def exec_module(self, module):
            pass

    sys.meta_path.append(Finder())


def run_bulk2space(X, genes, cells, meta, unit, level, bulk_all, group, tp, out: Path):
    stub_torch_geometric()
    import random

    import anndata
    import torch
    import omicverse as ov
    import scanpy as sc

    s = tp["tool_settings"]["bulk2space"]
    # OmicVerse draws its training mixtures and cells from the global generators
    random.seed(tp["seed"])
    np.random.seed(tp["seed"])
    torch.manual_seed(tp["seed"])
    rng = np.random.default_rng(tp["seed"])
    atl = np.where((meta.unit.values != unit) & meta[level].notna().values)[0]
    keep = np.concatenate([rng.choice(ix, min(tp["reference_max_per_state"], len(ix)), replace=False)
                           for _, ix in pd.Series(atl).groupby(meta[level].values[atl])])
    gb = np.intersect1d(genes, bulk_all.index)
    gi = pd.Index(genes).get_indexer(gb)
    ad = anndata.AnnData(X[keep][:, gi].astype(np.float32))
    ad.var_names = gb
    ad.obs_names = cells[keep]
    ad.obs["state"] = meta[level].values[keep]
    hv = ad.copy()
    sc.pp.normalize_total(hv, target_sum=1e4)
    sc.pp.log1p(hv)
    sc.pp.highly_variable_genes(hv, n_top_genes=tp["hvgs"])
    ad = ad[:, hv.var.highly_variable].copy()
    # all samples, with the unit's own replicates named as the group (the tool's documented use):
    # its fraction step keeps genes by their variance across samples, so one sample leaves none
    bulk = bulk_all.loc[ad.var_names]
    gpu = 0 if device() == "cuda" else -1
    # OmicVerse 1.6.x (checked against the v1.6.9 source):
    #   max_single_cells subsamples the reference (default 5000): set to its size, so
    #     reference_max_per_state decides; ratio_num is unused in this version
    #   predicted_fraction() estimates the target's fractions with Scaden (or "tape"), and
    #     generates fraction x total x scale_size cells, where total = reference cells x
    #     (bulk total / reference total): scale_size below makes that n_cells
    m = ov.bulk2single.Bulk2Single(bulk_data=bulk, single_data=ad, celltype_key="state", bulk_group=group,
                                   max_single_cells=ad.n_obs,
                                   top_marker_num=s.get("top_marker_num", 500), gpu=gpu)
    # OmicVerse's own total: reference cells x (bulk total / reference total) -> scale to n_cells
    sc_total = float(ad.X.sum())
    cell_total = ad.n_obs * float(bulk[group].mean(axis=1).sum()) / sc_total if sc_total > 0 else ad.n_obs
    m.predicted_fraction(method=s.get("fraction_method", "scaden"), scale_size=tp["n_cells"] / max(cell_total, 1e-9),
                         epochs=s.get("fraction_epochs", 128), seed=tp["seed"])
    m.bulk_preprocess_lazy()
    m.single_preprocess_lazy()
    m.prepare_input()
    work = out / "_b2s"
    m.train(vae_save_dir=str(work), vae_save_name="vae", generate_save_dir=str(work), generate_save_name="gen",
            batch_size=s.get("batch_size", 512), learning_rate=s.get("learning_rate", 1e-4),
            hidden_size=s.get("hidden_size", 256), epoch_num=s.get("epochs", 5000),
            patience=s.get("patience", 50), save=True)
    g = m.generate()
    M = g.X.toarray() if sp.issparse(g.X) else np.asarray(g.X)
    shutil.rmtree(work, ignore_errors=True)
    return M, list(g.var_names), g.obs["state"].astype(str).tolist() if "state" in g.obs else g.obs.iloc[:, 0].astype(str).tolist()


def run_scsemiprofiler(X, genes, cells, meta, unit, level, bm, tp, out: Path):
    import anndata

    s = tp["tool_settings"]["scsemiprofiler"]
    # the gen image holds scSemiProfiler's source at a pinned commit (its setup.py pins
    # exact versions that clash with OmicVerse, so it is imported from source, not installed)
    sys.path.insert(0, s["source_dir"])
    import scSemiProfiler as semi
    work = out / "_semi"
    shutil.rmtree(work, ignore_errors=True)
    gb = np.intersect1d(genes, bm.index)
    bd = anndata.AnnData(bm.loc[gb].T.values.astype(np.float32))
    bd.var_names = gb
    bd.obs_names = list(bm.columns)
    bd.obs["sample_ids"] = list(bm.columns)
    bulk_h5 = out / "_semi_bulk.h5ad"
    bd.write(bulk_h5)
    semi.initsetup(str(work), str(bulk_h5), logged=False, normed=True, geneselection=True, batch=2)
    pb = anndata.read_h5ad(work / "processed_bulkdata.h5ad")
    sids = [x.strip() for x in open(work / "sids.txt")]
    P = pb.obsm["X_pca"]
    ti = sids.index(unit)
    dist = np.linalg.norm(P - P[ti], axis=1)
    dist[ti] = np.inf
    rep = sids[int(np.argmin(dist))]
    ri = np.where(meta.unit.values == rep)[0]
    gi = pd.Index(genes).get_indexer(gb)
    rs = anndata.AnnData(X[ri][:, gi].astype(np.float32).tocsr())
    rs.var_names = gb
    rs.obs_names = cells[ri]
    rs.obs["sample_ids"] = rep
    rs.write(work / "representative_sc.h5ad")
    # scprocess reads its gene sets from "genesets/" under the working folder:
    # run it from the scSemiProfiler source folder (tool_settings.source_dir)
    here = os.getcwd()
    os.chdir(s["source_dir"])
    try:
        semi.scprocess(name=str(work), singlecell=str(work / "representative_sc.h5ad"), normed=False, logged=False,
                       cellfilter=False, threshold=1e-3, geneset=True, weight=0.5, k=15)
    finally:
        os.chdir(here)
    if device() == "cpu":  # scvi-tools 1.0.4 cannot parse the device string "cpu"
        import scvi.model._utils as su

        orig = su.parse_use_gpu_arg
        su.parse_use_gpu_arg = lambda use_gpu=None, *a, **k: orig(False if use_gpu == "cpu" else use_gpu, *a, **k)
    semi.tgtinfer(name=str(work), representative=rep, target=unit, bulktype="real",
                  pretrain1vae=s["pretrain1vae"], pretrain1gan=s["pretrain1gan"],
                  pretrain2vae=s["pretrain2vae"], pretrain2gan=s["pretrain2gan"],
                  inferepochs=s["inferepochs"],
                  device="cuda:0" if device() == "cuda" else "cpu")  # scvi-tools 1.0.4 needs the GPU's number
    xs = np.load(work / "inferreddata" / f"{rep}_to_{unit}.npy")
    hvmask = np.load(work / "hvmask.npy")
    gk = np.array(gb)[hvmask][: xs.shape[1]]
    states = meta[level].values[ri][: xs.shape[0]].astype(str)
    rng = np.random.default_rng(tp["seed"])
    take = rng.choice(xs.shape[0], min(tp["n_cells"], xs.shape[0]), replace=False)
    shutil.rmtree(work, ignore_errors=True)
    bulk_h5.unlink(missing_ok=True)
    return xs[take], list(gk), list(states[take]), {"representative": rep}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--params")
    ap.add_argument("--bundle")
    ap.add_argument("--unit")
    ap.add_argument("--upstream")
    ap.add_argument("--out")
    a = ap.parse_args()
    use_task_caches()  # before anything imports numba or matplotlib
    p = json.loads(Path(a.params).read_text())
    tp = p["test"]["params"]
    out = Path(a.out).resolve()  # scSemiProfiler's preprocessing runs from another folder
    bundle = Path(a.bundle)
    X, genes, cells, meta, bs = read_bundle(bundle)
    keep, bs = outside_group(meta, bs, a.unit)   # drop the donor's other units everywhere
    ix = meta.index.isin(keep.index)
    X, cells, meta = X[ix], cells[ix], keep
    kind = tp.get("bulk_kind") or sorted(bs["kind"].unique())[0]
    bm = bulk_means(bundle, bs, kind)
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    for tool in tp["tools"]:
        t0 = time.time()
        extra = {}
        if tool == "bulk2space":
            M, g, st = run_bulk2space(X, genes, cells, meta, a.unit, tp["level"], *bulk_samples(bundle, bs, kind, a.unit), tp, out)
        elif tool == "scsemiprofiler":
            M, g, st, extra = run_scsemiprofiler(X, genes, cells, meta, a.unit, tp["level"], bm, tp, out)
        else:
            raise SystemExit(f"unknown tool {tool}")
        log = {"tool": tool, "unit": a.unit, "bulk_kind": kind, "device": device(),
               "minutes": round((time.time() - t0) / 60, 1), "n_cells": int(len(st)), "n_genes": int(len(g)), **extra}
        write_out(out / tool, M, g, st, log)
        print(json.dumps(log), flush=True)


if __name__ == "__main__":
    main()
