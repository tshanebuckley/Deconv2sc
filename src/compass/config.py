"""Load a project's small YAML configs and resolve them into Nextflow params.

Path rule (the same as the benchmark's config.yml): an absolute path is used
as written; a relative path is relative to the config file it is written in.
Nothing is read from environment variables.

Resolution turns every path absolute, checks what can be checked before
anything is submitted, and adds a content hash of the code each step runs
(so editing a step's R code re-runs that step under -resume).
"""

from __future__ import annotations

import copy
import hashlib
import json
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import yaml

from .paths import PIPELINE_DIR, default_deconv2sc_src

# Methods the pipeline can run today. Others are accepted in main.yml only to
# fail with a clear message.
SUPPORTED_METHODS = {"COMPASS"}
PLANNED_METHODS = {"MuSiC", "Bisque", "BayesPrism", "CIBERSORTx"}

# Pipeline steps -> (Nextflow process, R script, needs Deconv2sc sources)
STEPS = {
    "merge_atlas": ("MERGE_ATLAS", "merge_atlas", False),
    "context_reference": ("CONTEXT_REFERENCE", "context_reference", False),
    "query": ("QUERY", "query", False),
    "label_transfer": ("LABEL_TRANSFER", "label_transfer", False),
    "bulk": ("BULK", "bulk", False),
    "simulation": ("SIMULATION", "simulation", False),
    "compass_markers": ("COMPASS_MARKERS", "compass_markers", True),
    "deconvolve": ("DECONVOLVE", "deconvolve", True),
    "collect": ("COLLECT", "collect", False),
    "summarise_run": ("SUMMARISE_RUN", "summarise_run", False),
}


class ConfigError(Exception):
    """A config problem worth stopping for, with a message the user can act on."""


# ---------------------------------------------------------------------------
def load_yaml(path: Path) -> dict:
    if not path.exists():
        raise ConfigError(f"config file not found: {path}")
    with open(path) as fh:
        data = yaml.safe_load(fh) or {}
    if not isinstance(data, dict):
        raise ConfigError(f"{path}: expected a mapping at the top level")
    return data


def rel(base: Path, p: str | None) -> Path | None:
    """Resolve p relative to the directory of the config file `base`."""
    if p is None:
        return None
    q = Path(p).expanduser()
    return q if q.is_absolute() else (base.parent / q).resolve()


def is_uri(s: str) -> bool:
    return "://" in s


def code_hashes(deconv2sc_src: Path | None) -> dict[str, str]:
    """sha256 per step over the R library, the bootstrap and the step's script
    (+ the Deconv2sc sources for the COMPASS steps)."""
    lib = sorted((PIPELINE_DIR / "lib").glob("*.R")) + [PIPELINE_DIR / "scripts" / "_bootstrap.R"]
    d2 = sorted(deconv2sc_src.glob("*.R")) if deconv2sc_src and deconv2sc_src.is_dir() else []
    out = {}
    for step, (_, script, needs_d2) in STEPS.items():
        h = hashlib.sha256()
        for f in lib + [PIPELINE_DIR / "scripts" / f"{script}.R"] + (d2 if needs_d2 else []):
            if f.exists():
                h.update(f.name.encode())
                h.update(f.read_bytes())
        out[step] = h.hexdigest()[:16]
    return out


def deep_merge(base: dict, over: dict) -> dict:
    out = copy.deepcopy(base)
    for k, v in (over or {}).items():
        out[k] = deep_merge(out[k], v) if isinstance(v, dict) and isinstance(out.get(k), dict) else v
    return out


# ---------------------------------------------------------------------------
@dataclass
class Execution:
    path: Path
    profile: list[str]
    image: str | None
    singularity_cache: Path | None
    binds: list[Path]
    slurm: dict
    work_dir: Path
    publish_mode: str
    network_executor: str
    curated_atlas_cache: Path
    resources: dict
    rscript: str
    r_lib: Path | None
    setup: list[str]


def load_execution(path: Path) -> Execution:
    e = load_yaml(path)
    c = e.get("container", {}) or {}
    nf = e.get("nextflow", {}) or {}
    r = e.get("r", {}) or {}
    img = c.get("image")
    if img and not is_uri(img):
        img = str(rel(path, img))
    prof = e.get("profile", ["local", "none"])
    if isinstance(prof, str):
        prof = [x.strip() for x in prof.split(",")]
    work = rel(path, nf.get("work_dir", "work"))
    return Execution(
        path=path,
        profile=prof,
        image=img,
        singularity_cache=rel(path, c["singularity_cache"])
        if c.get("singularity_cache")
        else work / "singularity",
        binds=[rel(path, b) for b in (c.get("binds") or [])],
        slurm=e.get("slurm", {}) or {},
        work_dir=work,
        publish_mode=nf.get("publish_mode", "copy"),
        network_executor=nf.get("network_executor", "slurm"),
        curated_atlas_cache=rel(path, nf.get("curated_atlas_cache", "cache/curated_atlas")),
        resources=e.get("resources", {}) or {},
        rscript=r.get("rscript", "Rscript"),
        r_lib=rel(path, r["lib"]) if r.get("lib") else None,
        setup=[str(x) for x in (r.get("setup") or [])],
    )


@dataclass
class Atlas:
    path: Path
    name: str
    inputs: dict[str, Path]
    out_dir: Path
    params: dict  # what merge_atlas.R receives (minus staged inputs)
    labels: dict

    @property
    def merged_rds(self) -> Path:
        return self.out_dir / "merged.rds"

    @property
    def genes_txt(self) -> Path:
        return self.out_dir / "genes.txt"

    @property
    def lineages(self) -> list[str]:
        return list(self.inputs)

    def as_param(self) -> dict:
        return {
            "merged_rds": str(self.merged_rds),
            "genes_txt": str(self.genes_txt),
            "assay": self.params["assay"],
            "lineages": self.lineages,
            "config": str(self.path),
        }


def load_atlas(path: Path) -> Atlas:
    a = load_yaml(path)
    for k in ("inputs", "output", "labels"):
        if k not in a:
            raise ConfigError(f"{path}: missing '{k}'")
    inputs = {L: rel(path, p) for L, p in a["inputs"].items()}
    labels = a["labels"]
    for res, m in labels.items():
        miss = set(inputs) - set(m or {})
        if miss:
            raise ConfigError(f"{path}: labels.{res} has no column for lineage(s) {sorted(miss)}")
    params = {
        "name": a.get("name", "atlas"),
        "assay": a.get("assay", "RNA"),
        "feature_join": a.get("feature_join", "intersect"),
        "sample_col": a.get("sample_col"),
        "labels": labels,
        "min_cells_per_state": a.get("min_cells_per_state", 0),
        "summary_columns": a.get("summary_columns", []),
    }
    return Atlas(
        path=path,
        name=params["name"],
        inputs=inputs,
        out_dir=rel(path, a["output"]["dir"]),
        params=params,
        labels=labels,
    )


# ---------------------------------------------------------------------------
@dataclass
class Run:
    main: Path
    run_name: str
    out_dir: Path
    atlas: Atlas  # deconvolution reference
    label_atlas: Atlas  # label-transfer reference (may be the same file)
    execution: Execution
    resolutions: list[dict]
    contexts: list[dict]
    disabled_contexts: list[str]
    methods: list[dict]
    steps: dict[str, dict]
    deconv2sc_src: Path | None
    code: dict[str, str] = field(default_factory=dict)
    warnings: list[str] = field(default_factory=list)

    @property
    def run_dir(self) -> Path:
        return self.out_dir / self.run_name

    def params(self) -> dict[str, Any]:
        """The Nextflow params file content."""
        ex = self.execution
        return {
            "pipeline_dir": str(PIPELINE_DIR),
            "outdir": str(self.run_dir),
            "publish_mode": ex.publish_mode,
            "rscript": ex.rscript,
            "r_lib": str(ex.r_lib) if ex.r_lib else None,
            "atlas": {"deconvolution": self.atlas.as_param(), "label_transfer": self.label_atlas.as_param()},
            "resolutions": self.resolutions,
            "contexts": self.contexts,
            "methods": [{k: v for k, v in m.items() if not k.startswith("_")} for m in self.methods],
            "label_transfer": self.steps["label_transfer"],
            "scoring": self.steps["scoring"],
            "deconv2sc_src": str(self.deconv2sc_src) if self.deconv2sc_src else None,
            "curated_atlas_cache": str(ex.curated_atlas_cache),
            "code": self.code,
        }

    def binds(self) -> list[Path]:
        """Host paths the container must see (only used with a container profile)."""
        ex = self.execution
        b = [
            PIPELINE_DIR,
            self.run_dir,
            ex.work_dir,
            self.atlas.out_dir,
            self.label_atlas.out_dir,
            ex.curated_atlas_cache,
            *ex.binds,
        ]
        if self.deconv2sc_src:
            b.append(self.deconv2sc_src)
        if ex.r_lib:
            b.append(ex.r_lib)
        db = (self.steps["label_transfer"].get("gate") or {}).get("scgate_db")
        if db:
            b.append(Path(db))
        b += [Path(c[k]).parent for c in self.contexts for k in ("query_file", "bulk_file") if c[k]]
        for c in self.contexts:
            sim = c.get("simulation") or {}
            fs = list((sim.get("files") or {}).values()) + [
                f for r in (sim.get("by_resolution") or {}).values() for f in (r.get("files") or {}).values()
            ]
            b += [Path(f).parent for f in fs]
        return b


def _atlas_refs(main_path: Path, spec) -> tuple[Path, Path]:
    """main.yml `atlas:` is either one file (used for both roles) or
    {deconvolution: ..., label_transfer: ...}."""
    if isinstance(spec, str):
        p = rel(main_path, spec)
        return p, p
    if isinstance(spec, dict) and spec.get("deconvolution"):
        d = rel(main_path, spec["deconvolution"])
        lt = rel(main_path, spec["label_transfer"]) if spec.get("label_transfer") else d
        return d, lt
    raise ConfigError(f"{main_path}: `atlas:` must be a file or {{deconvolution: ..., label_transfer: ...}}")


def load_run(main_path: Path) -> Run:
    main_path = main_path.resolve()
    m = load_yaml(main_path)
    warnings: list[str] = []

    for k in ("run_name", "atlas", "resolutions", "contexts", "methods", "steps", "execution"):
        if k not in m:
            raise ConfigError(f"{main_path}: missing '{k}'")

    d_path, lt_path = _atlas_refs(main_path, m["atlas"])
    atlas = load_atlas(d_path)
    label_atlas = atlas if lt_path == d_path else load_atlas(lt_path)
    execution = load_execution(rel(main_path, m["execution"]))

    # resolutions -> label keys, which BOTH atlases must define
    res = []
    for r in m["resolutions"]:
        for a in {atlas.path: atlas, label_atlas.path: label_atlas}.values():
            if r not in a.labels:
                raise ConfigError(
                    f"resolution '{r}' is not a key of labels in {a.path} (have: {', '.join(a.labels)})"
                )
        res.append({"name": r, "res_col": f"resolution_{r}"})
    if label_atlas is not atlas:
        warnings.append(
            "label transfer and deconvolution use different atlases: the labels "
            "(truth) and the COMPASS signature must use the same state names; "
            "states only one atlas has are scored per scoring.missing_states"
        )

    # steps
    steps = {}
    for s in ("label_transfer", "pseudobulk", "scoring"):
        if s not in m["steps"]:
            raise ConfigError(f"{main_path}: steps.{s} missing")
        steps[s] = load_yaml(rel(main_path, m["steps"][s]))
    lt = steps["label_transfer"]
    lt_path = rel(main_path, m["steps"]["label_transfer"])
    gate = lt.get("gate")
    if gate is None:
        raise ConfigError(f"{lt_path}: missing `gate:` (enabled: true|false, scgate_model: [...])")
    if gate.get("scgate_db"):
        gate["scgate_db"] = str(rel(lt_path, gate["scgate_db"]))
        if gate.get("enabled", True) and not Path(gate["scgate_db"]).is_dir():
            warnings.append(
                f"gate.scgate_db not found yet: {gate['scgate_db']} -- fetch the models "
                f"(e.g. the project's fetch_scgate_models.sh) or set it to null"
            )
    if not gate.get("enabled", True):
        warnings.append(
            "label transfer gate is OFF: every query cell is eligible for a label (no scGate filter)"
        )

    # contexts
    ctxs, off = [], []
    for name, spec in (m["contexts"] or {}).items():
        if not isinstance(spec, dict) or "file" not in spec:
            raise ConfigError(f"contexts.{name}: needs `file:` and `enabled:`")
        if not spec.get("enabled", False):
            off.append(name)
            continue
        cpath = rel(main_path, spec["file"])
        ctxs.append(_load_context(name, cpath, steps, warnings))
    if not ctxs:
        raise ConfigError("no context is enabled in main.yml")

    # methods
    meths = []
    for name, spec in (m["methods"] or {}).items():
        if not (spec or {}).get("enabled", False):
            continue
        if name not in SUPPORTED_METHODS:
            why = "planned through omnideconv" if name in PLANNED_METHODS else "unknown method"
            raise ConfigError(
                f"method '{name}' is enabled but not wired into the pipeline yet ({why}). "
                f"Supported now: {', '.join(sorted(SUPPORTED_METHODS))}"
            )
        mpath = rel(main_path, spec["config"]) if spec.get("config") else None
        mc = load_yaml(mpath) if mpath else {}
        if name == "COMPASS":
            st = mc.get("settings") or {}
            miss = [k for k, old in (("real", "bulk"), ("pseudo", "pseudobulk")) if k not in st and old not in st]
            if miss:
                raise ConfigError(
                    f"{mpath}: settings.{'/'.join(miss)} missing -- COMPASS needs a "
                    f"settings.real and a settings.pseudo block"
                )
        meths.append(
            {
                "name": name,
                "abundance_kind": mc.get("abundance_kind", "cell"),
                "config": mc,
                "_path": str(mpath) if mpath else None,
            }
        )
    if not meths:
        raise ConfigError("no method is enabled in main.yml")

    d2 = None
    comp = next((x for x in meths if x["name"] == "COMPASS"), None)
    if comp:
        src = comp["config"].get("deconv2sc_src")
        d2 = rel(Path(comp["_path"]), src) if src else default_deconv2sc_src()
        if not comp["config"].get("use_library") and (d2 is None or not (d2 / "deconv.R").exists()):
            raise ConfigError(
                "COMPASS needs the Deconv2sc sources (utils.R, markers.R, "
                f"deconv.R): not found at {d2}. Set deconv2sc_src in "
                f"{comp['_path']}"
            )
        comp["config"] = dict(comp["config"], deconv2sc_src=str(d2) if d2 else None)

    run = Run(
        main=main_path,
        run_name=m["run_name"],
        out_dir=rel(main_path, m.get("out_dir", "results")),
        atlas=atlas,
        label_atlas=label_atlas,
        execution=execution,
        resolutions=res,
        contexts=ctxs,
        disabled_contexts=off,
        methods=meths,
        steps=steps,
        deconv2sc_src=d2,
        warnings=warnings,
    )
    run.code = code_hashes(d2)
    return run


def _load_simulation_context(name: str, cpath: Path, c: dict, steps: dict, warnings: list[str]) -> dict:
    """bulk: {source: simulation, files: {compartment: rds}, ...} -- the bulk and
    the truth are a simulation record; no query, no label transfer."""
    b = c["bulk"]
    if not b.get("files"):
        raise ConfigError(f"{cpath}: bulk.source is 'simulation' but bulk.files is empty")
    if c.get("query"):
        warnings.append(f"context '{name}': simulation context -- its `query:` block is ignored")

    def files(block, where):
        out = {k: str(rel(cpath, v)) for k, v in (block or {}).items()}
        for k, v in out.items():
            if not Path(v).exists():
                warnings.append(f"context '{name}': simulation file {where}{k} not found yet: {v}")
        return out

    by_res = {
        r: {"files": files((spec or {}).get("files"), f"by_resolution.{r}.")}
        for r, spec in (b.get("by_resolution") or {}).items()
    }
    atlas_filter = c.get("atlas") or {}
    return {
        "name": name,
        "file": str(cpath),
        "atlas_filter": atlas_filter,
        "label_atlas_filter": atlas_filter,
        "query": None,
        "query_file": None,
        "bulk_kind": "simulation",
        "bulk_file": None,
        "bulk": None,
        "simulation": {
            "files": files(b["files"], "files."),
            "by_resolution": by_res,
            "bulk_slot": b.get("bulk_slot", "sim_bulk"),
            "truth_slot": b.get("truth_slot", "sim_counts"),
            "merge": b.get("merge", "sum"),
        },
        "pseudobulk": deep_merge(steps["pseudobulk"], c.get("pseudobulk") or {}),
    }


def _load_context(name: str, cpath: Path, steps: dict, warnings: list[str]) -> dict:
    c = load_yaml(cpath)
    if c.get("name", name) != name:
        warnings.append(f"context file {cpath.name} names itself '{c.get('name')}'; using key '{name}'")
    if (c.get("bulk") or {}).get("source") == "simulation":
        return _load_simulation_context(name, cpath, c, steps, warnings)
    q = c.get("query") or {}
    source = q.get("source", "curated_atlas")
    qfile = None
    if source == "file":
        if not q.get("file"):
            raise ConfigError(f"{cpath}: query.source is 'file' but query.file is not set")
        qfile = rel(cpath, q["file"])
        if not qfile.exists():
            warnings.append(f"context '{name}': query file not found yet: {qfile}")
        if q.get("like"):
            raise ConfigError(f"{cpath}: query.like needs source 'curated_atlas'")
    elif source == "curated_atlas":
        if not (q.get("include") or q.get("like")):
            raise ConfigError(
                f"{cpath}: query has no include/like filters -- that would download the whole CuratedAtlas"
            )
        if not ((q.get("exclude") or {}).get("dataset_id")):
            warnings.append(
                f"context '{name}': query.exclude.dataset_id is empty -- check for "
                f"studies that are also in the reference atlas (leakage)"
            )
    else:
        raise ConfigError(f"{cpath}: query.source must be 'curated_atlas' or 'file'")
    if not (c.get("atlas") or {}):
        warnings.append(f"context '{name}': empty atlas filter -- the whole merged atlas is the reference")

    # bulk: none -> pseudo-bulk from the query cells; set -> real bulk
    b = c.get("bulk") or None
    bulk_file, bulk_spec = None, None
    if b:
        if not b.get("counts"):
            raise ConfigError(f"{cpath}: bulk is set but bulk.counts is missing")
        bulk_file = rel(cpath, b["counts"])
        if not bulk_file.exists():
            warnings.append(f"context '{name}': bulk counts not found yet: {bulk_file}")
        sm = b.get("sample_map")
        if isinstance(sm, str):  # a two-column tsv: bulk_sample, sc_sample
            smp = rel(cpath, sm)
            if not smp.exists():
                raise ConfigError(f"{cpath}: bulk.sample_map file not found: {smp}")
            rows = [ln.rstrip("\n").split("\t") for ln in smp.read_text().splitlines() if ln.strip()]
            if rows and rows[0][0].lower() in ("bulk", "bulk_sample"):
                rows = rows[1:]
            sm = {r[0]: r[1] for r in rows}
        bulk_spec = {"sample_map": sm or None, "strip_prefix": b.get("strip_prefix")}

    atlas_filter = c.get("atlas") or {}
    return {
        "name": name,
        "file": str(cpath),
        "atlas_filter": atlas_filter,
        # the label-transfer atlas may need its own filter (other metadata columns)
        "label_atlas_filter": c.get("label_atlas", atlas_filter),
        "query": {
            "source": source,
            "include": q.get("include") or {},
            "like": {k: v for k, v in (q.get("like") or {}).items() if v},
            "exclude": q.get("exclude") or {},
            "prefilter_cell_types": q.get("prefilter_cell_types"),
            "sample_col": q.get("sample_col", "sample_"),
        },
        "query_file": str(qfile) if qfile else None,
        "bulk_kind": "bulk" if bulk_file else "pseudobulk",
        "bulk_file": str(bulk_file) if bulk_file else None,
        "bulk": bulk_spec,
        "simulation": None,
        "pseudobulk": deep_merge(steps["pseudobulk"], c.get("pseudobulk") or {}),
    }


def write_json(obj: Any, path: Path) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    # sorted keys: the same config always produces byte-identical task values,
    # which is what the Nextflow cache keys on
    path.write_text(json.dumps(obj, indent=2, sort_keys=True, default=str))
    return path
