"""Load a study: study.yml + one YAML per dataset + execution.yml.

Rules (the same as the rest of compass):
- every setting is in these files; nothing is read from environment variables;
- a path is absolute as written, or relative to the file it is written in;
- validation reports every problem it can find before anything is submitted.
"""

from __future__ import annotations

import re

import hashlib
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

from ..config import ConfigError, deep_merge, is_uri, load_yaml, rel
from ..paths import PIPELINE_DIR, default_deconv2sc_src
from .registry import GEN_TOOLS, METHODS, SAMPLING_ARMS, TEST_TYPES

SC_FORMATS = {"seurat", "sce", "h5ad", "hdf5_se"}
BULK_FORMATS = {"tsv", "csv", "rds_matrix", "rse", "star_dir"}


# ---------------------------------------------------------------------------
# execution.yml
@dataclass
class StudyExecution:
    path: Path
    profile: list[str]
    container_sources: dict[str, str]  # label -> registry address `study containers` downloads from
    containers: dict[str, str | None]  # label -> image (docker://..., oras://..., or a .sif path)
    apptainer: dict
    host: dict  # label -> {"command": ..., "setup": [...], "lib": ...} when no container
    caches: dict[str, Path]
    nextflow: dict
    slurm: dict
    problems: list[str] = field(default_factory=list)

    def resources(self, label: str, test_type: str, step: str) -> dict:
        """Resolved Slurm/resources for one process: defaults < label < test type < step."""
        s = self.slurm
        r = deep_merge(s.get("defaults") or {}, (s.get("labels") or {}).get(label) or {})
        r = deep_merge(r, (s.get("tests") or {}).get(test_type) or {})
        r = deep_merge(r, (s.get("steps") or {}).get(step) or {})
        opts = []
        for key, flag in (("account", "--account"), ("clusters", "--clusters"), ("qos", "--qos"),
                          ("constraint", "--constraint"), ("gres", "--gres")):
            if r.get(key):
                opts.append(f"{flag}={r[key]}")
        if r.get("extra"):
            opts.append(str(r["extra"]))
        return {
            "cpus": int(r.get("cpus", 1)),
            "memory": str(r.get("memory", "8 GB")),
            "time": str(r.get("time", "1h")),
            "queue": r.get("partition"),
            "cluster_options": " ".join(opts),
            "gpu": bool(r.get("gres")),
        }


    def head(self) -> dict:
        """Nextflow's controlling job: slurm.head over the account/cluster/partition/qos
        keys of slurm.defaults. -> {"submit": bool, "sbatch": [flags]}"""
        s = self.slurm
        d = s.get("defaults") or {}
        h = {k: d[k] for k in ("account", "clusters", "partition", "qos", "constraint") if d.get(k)}
        h = deep_merge(h, s.get("head") or {})
        flags = []
        for key, flag in (("account", "--account"), ("clusters", "--clusters"), ("partition", "--partition"),
                          ("qos", "--qos"), ("constraint", "--constraint")):
            if h.get(key):
                flags.append(f"{flag}={h[key]}")
        flags.append(f"--cpus-per-task={int(h.get('cpus', 1))}")
        flags.append(f"--mem={_slurm_mem(h.get('memory', '4 GB'))}")
        flags.append(f"--time={_slurm_time(h.get('time', '3d'))}")
        if h.get("extra"):
            flags.append(str(h["extra"]))
        return {"submit": bool(h.get("submit", True)), "sbatch": flags}


def _slurm_mem(v) -> str:
    """'4 GB' / '500 MB' / '4G' -> sbatch --mem value."""
    m = re.fullmatch(r"\s*(\d+)\s*([KMGT])?B?\s*", str(v), re.I)
    return f"{m.group(1)}{(m.group(2) or 'M').upper()}" if m else str(v)


def _slurm_time(v) -> str:
    """'72h' / '3d' / '90m' (as the other time keys) or sbatch's D-HH:MM:SS -> sbatch --time value."""
    m = re.fullmatch(r"\s*(\d+)\s*([dhm])\s*", str(v), re.I)
    if not m:
        return str(v)
    n, u = int(m.group(1)), m.group(2).lower()
    mins = n * {"d": 1440, "h": 60, "m": 1}[u]
    return f"{mins // 1440}-{mins % 1440 // 60:02d}:{mins % 60:02d}:00"


def load_study_execution(path: Path) -> StudyExecution:
    e = load_yaml(path)
    probs: list[str] = []
    prof = e.get("profile", ["local", "none"])
    if isinstance(prof, str):
        prof = [x.strip() for x in prof.split(",")]
    cont = {}
    for label, img in (e.get("containers") or {}).items():
        if img and not is_uri(str(img)):
            p = rel(path, img)
            if not p.exists():
                probs.append(f"{path}: containers.{label}: image file not found: {p}")
            img = str(p)
        cont[label] = img
    if any(p in prof for p in ("singularity", "apptainer")):
        for label in ("r", "gen"):
            if not cont.get(label):
                probs.append(f"{path}: profile uses containers but containers.{label} is empty")
    app = e.get("apptainer") or {}
    caches = {k: rel(path, v) for k, v in (e.get("caches") or {}).items() if v}
    nf = e.get("nextflow") or {}
    host = {}
    for label, h in (e.get("host") or {}).items():
        h = h or {}
        host[label] = {
            "command": h.get("command", "Rscript" if label == "r" else "python"),
            "setup": [str(x) for x in (h.get("setup") or [])],
            "lib": str(rel(path, h["lib"])) if h.get("lib") else None,
        }
    for label, default in (("r", "Rscript"), ("gen", "python")):
        host.setdefault(label, {"command": default, "setup": [], "lib": None})
    slurm = e.get("slurm") or {}
    if "slurm" in prof and not (slurm.get("defaults") or {}).get("account"):
        probs.append(f"{path}: profile includes slurm but slurm.defaults.account is empty")
    return StudyExecution(
        path=path,
        profile=prof,
        container_sources={k: str(v) for k, v in (e.get("container_sources") or {}).items() if v},
        containers=cont,
        apptainer={
            "cache_dir": str(rel(path, app["cache_dir"])) if app.get("cache_dir") else None,
            "binds": [str(rel(path, b)) for b in (app.get("binds") or [])],
            "run_options": str(app.get("run_options") or ""),
            "gpu_options": str(app.get("gpu_options", "--nv")),
            "setup": [str(x) for x in (app.get("setup") or [])],
        },
        host=host,
        caches=caches,
        nextflow={
            "work_dir": str(rel(path, nf.get("work_dir", "work"))),
            "publish_mode": nf.get("publish_mode", "copy"),
            "queue_size": int(nf.get("queue_size", 50)),
            "poll_interval": str(nf.get("poll_interval", "1 min")),
        },
        slurm=slurm,
        problems=probs,
    )


# ---------------------------------------------------------------------------
# dataset YAML
def load_dataset(name: str, path: Path) -> tuple[dict, list[str]]:
    d = load_yaml(path)
    probs: list[str] = []

    def need(obj, key, where):
        if not isinstance(obj, dict) or obj.get(key) in (None, "", []):
            probs.append(f"{path}: {where}{key} is required")
            return None
        return obj[key]

    def file_(obj, key, where, required=True):
        v = obj.get(key) if isinstance(obj, dict) else None
        if not v:
            if required:
                probs.append(f"{path}: {where}{key} is required")
            return None
        p = rel(path, v)
        if not p.exists():
            probs.append(f"{path}: {where}{key}: not found: {p}")
        return str(p)

    sc = d.get("single_cell") or {}
    fmt = sc.get("format")
    if fmt not in SC_FORMATS:
        probs.append(f"{path}: single_cell.format must be one of {sorted(SC_FORMATS)} (got {fmt!r})")
    labels = sc.get("labels") or {}
    if not labels:
        probs.append(f"{path}: single_cell.labels needs at least one level, e.g. {{depth1: <column>}}")
    sc_out = {
        "file": file_(sc, "file", "single_cell."),
        "format": fmt,
        "assay": sc.get("assay", "RNA"),
        "counts": sc.get("counts", "counts"),
        "unit_column": need(sc, "unit_column", "single_cell."),
        "holdout_group": sc.get("holdout_group"),  # {regex, replace}: units held out together
        "labels": labels,
        "gene_id_column": sc.get("gene_id_column"),
        "drop_units": [str(x) for x in (sc.get("drop_units") or [])],
        "keep_units": [str(x) for x in (sc.get("keep_units") or [])],
        "drop_labels": sc.get("drop_labels") or {},
        "label_map": sc.get("label_map") or {},
        "keep_cells_where": sc.get("keep_cells_where") or {},
    }

    hg = sc_out["holdout_group"]
    if hg is not None and (not isinstance(hg, dict) or not hg.get("regex")):
        probs.append(f"{path}: single_cell.holdout_group must be {{regex: ..., replace: ...}}")

    bk = d.get("bulk") or {}
    kinds_out = {}
    for kname, k in (bk.get("kinds") or {}).items():
        k = k or {}
        bfmt = k.get("format", "tsv")
        if bfmt not in BULK_FORMATS:
            probs.append(f"{path}: bulk.kinds.{kname}.format must be one of {sorted(BULK_FORMATS)}")
        stu = k.get("sample_to_unit") or {}
        if not stu:
            probs.append(f"{path}: bulk.kinds.{kname}.sample_to_unit is required "
                         f"(regex/replace, a column of the bulk metadata, or a two-column file)")
        if stu.get("file"):
            stu = dict(stu, file=file_(stu, "file", f"bulk.kinds.{kname}.sample_to_unit."))
        if bfmt == "star_dir" and not k.get("pattern"):
            probs.append(f"{path}: bulk.kinds.{kname}.pattern is required for format star_dir "
                         f"(a file name with {{unit}}, e.g. bulk_chunk_ribo_{{unit}}_STAR.tsv)")
        kinds_out[kname] = {
            "file": file_(k, "file", f"bulk.kinds.{kname}."),
            "format": bfmt,
            "assay": k.get("assay", "counts"),
            "scale": k.get("scale", "counts"),
            "select": k.get("select") or {},
            "sample_to_unit": stu,
            "gene_ids": k.get("gene_ids", "symbol"),
            "gene_map": {kk: (str(rel(path, vv)) if kk == "file" and vv else vv)
                         for kk, vv in (k.get("gene_map") or {}).items()},
            "column": k.get("column"),  # STAR ReadsPerGene column etc.
            "pattern": k.get("pattern"),  # star_dir: file name with {unit}
        }
    if not kinds_out:
        probs.append(f"{path}: bulk.kinds needs at least one bulk kind")

    tr = d.get("truth") or {}
    ext_out = {}
    for tname, t in (tr.get("external") or {}).items():
        t = t or {}
        ext_out[tname] = {
            "file": file_(t, "file", f"truth.external.{tname}."),
            "unit_column": t.get("unit_column", "unit"),
            "state_column": t.get("state_column", "state"),
            "prop_column": t.get("prop_column", "prop"),
            "group_column": t.get("group_column"),  # e.g. RNAScope probe combination
            "complete_units_only": bool(t.get("complete_units_only", False)),  # drop units lacking any state
            "drop_states": t.get("drop_states") or [],
            "unit_map": t.get("unit_map") or {},
            "state_map": t.get("state_map") or {},  # single-cell label -> truth state, per level
            "renormalise": bool(t.get("renormalise", True)),
        }

    ext = d.get("external") or {}
    cx = ext.get("cibersortx")
    out = {
        "name": name,
        "file": str(path),
        "description": d.get("description", ""),
        "single_cell": sc_out,
        "bulk": {"kinds": kinds_out},
        "truth": {"external": ext_out},
        "external": {"cibersortx": str(rel(path, cx)) if cx else None},
    }
    return out, probs


# ---------------------------------------------------------------------------
# study.yml
@dataclass
class Study:
    path: Path
    name: str
    out_dir: Path
    execution: StudyExecution
    datasets: dict[str, dict]
    tests: dict[str, dict]
    deconv2sc_src: Path | None
    compass_method: dict
    problems: list[str] = field(default_factory=list)
    warnings: list[str] = field(default_factory=list)

    @property
    def run_dir(self) -> Path:
        return self.out_dir / self.name


def _resolve_realism(tid: str, study_path: Path, rz: Any, probs: list[str], warns: list[str]) -> dict:
    """Check params.realism and resolve its gene-set file against the study file."""
    if not isinstance(rz, dict):
        probs.append(f"test {tid}: params.realism must be a mapping")
        return {}
    rz = dict(rz)
    gs = dict(rz.get("gene_sets") or {})
    f = gs.get("file")
    files = [f] if isinstance(f, str) else (f or [])
    if not isinstance(files, list) or not all(isinstance(x, str) for x in files):
        probs.append(f"test {tid}: params.realism.gene_sets.file must be a path or a list of paths")
        files = []
    out = []
    for x in files:
        fp = rel(study_path, x)
        if not fp.exists():
            probs.append(f"test {tid}: params.realism.gene_sets.file not found: {fp} "
                         "(download the GMT, or set it to null to skip it)")
        out.append(str(fp))
    gs["file"] = out
    bi = gs.get("builtin") or []
    if not isinstance(bi, list) or set(bi) - {"seurat_cc_2019"}:
        probs.append(f"test {tid}: params.realism.gene_sets.builtin takes only: seurat_cc_2019")
    if not out and not bi:
        warns.append(f"test {tid}: no gene sets (realism.gene_sets.file / builtin); pathway covariance is not scored")
    if not isinstance(rz.get("pathway_within", False), bool):
        probs.append(f"test {tid}: params.realism.pathway_within must be true or false")
    if not isinstance(gs.get("sets", []), list):
        probs.append(f"test {tid}: params.realism.gene_sets.sets must be a list")
    rz["gene_sets"] = gs
    ks = rz.get("ks")
    if not (isinstance(ks, list) and ks and all(isinstance(k, int) and k >= 2 for k in ks)):
        probs.append(f"test {tid}: params.realism.ks must be a list of integers >= 2")
    q = rz.get("quantile")
    if not (isinstance(q, (int, float)) and 0 < q < 1):
        probs.append(f"test {tid}: params.realism.quantile must be between 0 and 1")
    for k in ("npc", "hvgs"):
        if not (isinstance(rz.get(k), int) and rz[k] >= 2):
            probs.append(f"test {tid}: params.realism.{k} must be an integer >= 2")
    if not isinstance(rz.get("highlight", []), list):
        probs.append(f"test {tid}: params.realism.highlight must be a list")
    return rz


def _check_test_params(tid: str, t: dict, ds: dict, probs: list[str]) -> None:
    p = t["params"]
    lv = set(ds["single_cell"]["labels"]) if ds else set()
    for key in ("levels",):
        for x in p.get(key) or []:
            if lv and x not in lv:
                probs.append(f"test {tid}: level {x!r} is not in the dataset's single_cell.labels {sorted(lv)}")
    if p.get("level") and lv and p["level"] not in lv:
        probs.append(f"test {tid}: level {p['level']!r} is not in the dataset's single_cell.labels")
    kinds = set(ds["bulk"]["kinds"]) if ds else set()
    for x in p.get("targets") or []:
        if x != "pseudobulk" and kinds and x not in kinds:
            probs.append(f"test {tid}: target {x!r} is not a bulk kind of the dataset {sorted(kinds)}")
    for m in p.get("methods") or []:
        if m not in METHODS:
            probs.append(f"test {tid}: unknown method {m!r}; known: {METHODS}")
    if "cibersortx" in (p.get("methods") or []) and ds and not ds["external"]["cibersortx"]:
        probs.append(f"test {tid}: method cibersortx needs the dataset's external.cibersortx results folder")
    for x in p.get("tools") or []:
        if x not in GEN_TOOLS:
            probs.append(f"test {tid}: unknown tool {x!r}; known: {GEN_TOOLS}")
    for x in p.get("arms") or []:
        if x not in SAMPLING_ARMS:
            probs.append(f"test {tid}: unknown arm {x!r}; known: {SAMPLING_ARMS}")
    tr = p.get("truth")
    if tr and tr != "single_cell" and ds and tr not in ds["truth"]["external"]:
        probs.append(f"test {tid}: truth {tr!r} is not in the dataset's truth.external")
    if t["type"] == "known_truth" and not tr:
        probs.append(f"test {tid}: known_truth needs params.truth (a key of the dataset's truth.external)")


def load_study(path: Path) -> Study:
    path = path.resolve()
    s = load_yaml(path)
    probs: list[str] = []
    warns: list[str] = []
    for k in ("name", "datasets", "tests", "execution"):
        if k not in s:
            raise ConfigError(f"{path}: missing '{k}'")
    ex = load_study_execution(rel(path, s["execution"]))
    probs += ex.problems
    if s.get("slurm"):  # this study's own Slurm settings, over execution.yml's
        ex.slurm = deep_merge(ex.slurm, s["slurm"])

    used = {(t or {}).get("dataset") for t in (s["tests"] or {}).values() if (t or {}).get("enabled", True) is not False}
    datasets = {}
    for dname, dfile in (s["datasets"] or {}).items():
        if dname not in used:
            warns.append(f"dataset {dname}: no enabled test uses it; not checked")
            continue
        dpath = rel(path, dfile)
        if not dpath.exists():
            probs.append(f"{path}: datasets.{dname}: file not found: {dpath}")
            continue
        ds, dp = load_dataset(dname, dpath)
        datasets[dname] = ds
        probs += dp

    tests = {}
    for tid, t in (s["tests"] or {}).items():
        t = t or {}
        if t.get("enabled", True) is False:
            continue
        ttype = t.get("type")
        if ttype not in TEST_TYPES:
            probs.append(f"test {tid}: unknown type {ttype!r}; known: {sorted(TEST_TYPES)}")
            continue
        spec = TEST_TYPES[ttype]
        params = deep_merge(spec["defaults"], t.get("params") or {})
        if "realism" in spec["defaults"]:
            params["realism"] = _resolve_realism(tid, path, params.get("realism"), probs, warns)
        dname = t.get("dataset")
        if dname not in datasets:
            probs.append(f"test {tid}: dataset {dname!r} is not in study.yml datasets")
        tests[tid] = {
            "id": tid,
            "type": ttype,
            "stage": spec["stage"],
            "label": spec["label"],
            "script": spec["script"],
            "dataset": dname,
            "section": t.get("section", ""),
            "from": t.get("from"),
            "params": params,
        }

    for tid, t in tests.items():
        need = TEST_TYPES[t["type"]]["needs"]
        if need:
            up = tests.get(t["from"] or "")
            if not up:
                probs.append(f"test {tid}: type {t['type']} needs `from:` naming an enabled {need} test")
            elif up["type"] != need:
                probs.append(f"test {tid}: `from: {t['from']}` is a {up['type']} test; {t['type']} needs {need}")
            elif up["dataset"] != t["dataset"]:
                probs.append(f"test {tid}: `from: {t['from']}` uses dataset {up['dataset']}, not {t['dataset']}")
        elif t["from"]:
            warns.append(f"test {tid}: `from:` is ignored for type {t['type']}")
        cw = t["params"].get("compare_with")
        if cw:
            ct = tests.get(cw)
            if not ct or ct["type"] != "sampling" or ct["dataset"] != t["dataset"]:
                probs.append(f"test {tid}: params.compare_with must name an enabled sampling test on dataset {t['dataset']}")
        us = t["params"].get("units")
        if us is not None and (not isinstance(us, list) or not all(isinstance(u, str) for u in us) or not us):
            probs.append(f"test {tid}: params.units must be a non-empty list of unit names (or left out for all units)")
        cs = t["params"].get("compass_settings")
        if cs is not None:
            if not isinstance(cs, dict) or set(cs) - {"real", "pseudo"}:
                probs.append(f"test {tid}: params.compass_settings takes only `real:` and `pseudo:` blocks")
            else:
                for bt, v in cs.items():
                    v = v or {}
                    if not isinstance(v, dict):
                        probs.append(f"test {tid}: params.compass_settings.{bt} must be a mapping")
                    elif v.get("convert_bulk", "none") not in ("none", "qqmap", "ref"):
                        probs.append(f"test {tid}: params.compass_settings.{bt}.convert_bulk must be none, qqmap or ref")
        _check_test_params(tid, t, datasets.get(t["dataset"]), probs)

    comp_cfg = rel(path, s["compass_method"]) if s.get("compass_method") else None
    comp = load_yaml(comp_cfg) if comp_cfg else {}
    if comp_cfg:
        st = comp.get("settings") or {}
        miss = [k for k, old in (("real", "bulk"), ("pseudo", "pseudobulk")) if k not in st and old not in st]
        if miss:
            probs.append(f"{comp_cfg}: settings needs a real and a pseudo block (missing: {', '.join(miss)})")
    src = comp.get("deconv2sc_src")
    d2 = rel(comp_cfg, src) if (src and comp_cfg) else default_deconv2sc_src()
    if any("cellGeometry" in (t["params"].get("methods") or []) for t in tests.values()):
        if not comp_cfg:
            probs.append(f"{path}: compass_method (methods/compass.yml) is required for cellGeometry")
        if not d2 or not (Path(d2) / "deconv.R").exists():
            probs.append(f"Deconv2sc sources not found at {d2}; set deconv2sc_src in {comp_cfg}")

    return Study(
        path=path,
        name=s["name"],
        out_dir=rel(path, s.get("out_dir", "results")),
        execution=ex,
        datasets=datasets,
        tests=tests,
        deconv2sc_src=Path(d2) if d2 else None,
        compass_method=dict(comp, _path=str(comp_cfg) if comp_cfg else None),
        problems=probs,
        warnings=warns,
    )


def code_hash(script: str) -> str:
    """sha256 over the study library and one script, so editing code reruns it under -resume."""
    h = hashlib.sha256()
    files = sorted((PIPELINE_DIR / "lib").glob("4*.R")) + [PIPELINE_DIR / "lib" / f for f in ("14_compass.R", "22_coverage.R")] + [PIPELINE_DIR / "scripts" / "_bootstrap.R"]
    files += [PIPELINE_DIR / "scripts" / script] if not script.startswith("gen/") else sorted(
        (PIPELINE_DIR / "gen").glob("*.py"))
    for f in files:
        if f.exists():
            h.update(f.name.encode())
            h.update(f.read_bytes())
    return h.hexdigest()[:16]


def figure_hash(script: str) -> str:
    """sha256 over the figure helpers and one figure script: editing a figure reruns
    only that figure under -resume (the scoring hash covers lib/4*.R, not 50_figures.R)."""
    h = hashlib.sha256()
    files = [PIPELINE_DIR / "lib" / "00_utils.R", PIPELINE_DIR / "lib" / "50_figures.R",
             PIPELINE_DIR / "scripts" / "figures" / "_figures.R", PIPELINE_DIR / "scripts" / "figures" / script]
    for f in files:
        if f.exists():
            h.update(f.name.encode())
            h.update(f.read_bytes())
    return h.hexdigest()[:16]


def figure_tasks(study: Study) -> dict[str, list[dict]]:
    """Per test id: the figure scripts its type draws, each with its own code hash and resources."""
    from .registry import TEST_TYPES, figure_benchmark

    ex = study.execution
    return {
        tid: [{"id": tid, "type": t["type"], "script": s, "benchmark": figure_benchmark(s), "code": figure_hash(s),
               "resources": ex.resources("r", t["type"], "figures")}
              for s in TEST_TYPES[t["type"]].get("figures", [])]
        for tid, t in study.tests.items()
    }


def task_values(study: Study) -> dict[str, Any]:
    """Everything study.nf needs, resolved (written to study.json by the CLI)."""
    ex = study.execution

    def runner(label: str) -> dict:
        r = {"container": ex.containers.get(label), **ex.host[label]}
        if any(p in ("singularity", "apptainer") for p in ex.profile):
            r["setup"] = ex.apptainer["setup"]  # run outside the container, before it starts
        return r

    out_tests = []
    for tid, t in study.tests.items():
        ds = study.datasets.get(t["dataset"])
        steps = {
            "unit": ex.resources(t["label"], t["type"], "unit"),
            "derive": ex.resources("r", t["type"], "derive"),
            "score": ex.resources("r", t["type"], "score"),
        }
        out_tests.append({
            **t,
            "dataset_file": ds["file"] if ds else None,
            "resources": steps,
            "code": code_hash(t["script"]),
            "cibersortx": ds["external"]["cibersortx"] if ds else None,
            "truth_external": ds["truth"]["external"] if ds else {},
        })
    return {
        "study": study.name,
        "pipeline_dir": str(PIPELINE_DIR),
        "outdir": str(study.run_dir),
        "publish_mode": ex.nextflow["publish_mode"],
        "runners": {"r": runner("r"), "gen": runner("gen")},
        "caches": {k: str(v) for k, v in ex.caches.items()},
        "apptainer": ex.apptainer,
        "deconv2sc_src": str(study.deconv2sc_src) if study.deconv2sc_src else None,
        "compass_method": {k: v for k, v in study.compass_method.items() if not k.startswith("_")},
        "datasets": [
            {**ds, "resources": ex.resources("r", "prepare", "prepare"), "code": code_hash("study_prepare.R")}
            for ds in study.datasets.values()
        ],
        "tests": out_tests,
        "figures": figure_tasks(study),
    }
