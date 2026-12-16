"""compass -- run the COMPASS deconvolution pipeline on a project's configs.

compass validate        <project>/main.yml
compass merge-atlas     <project>/atlas/<name>.yml
compass run             <project>/main.yml
compass explore         <project>/contexts/<name>.yml
compass build-container
"""

from __future__ import annotations

import shlex
import shutil
import subprocess
from pathlib import Path

import typer

from . import __version__
from .config import (
    ConfigError,
    code_hashes,
    is_uri,
    load_atlas,
    load_execution,
    load_run,
    load_yaml,
    write_json,
)
from .nextflow import command, launch, run_config, task_setup
from .paths import CONTAINER_DIR, PIPELINE_DIR

app = typer.Typer(
    add_completion=False,
    no_args_is_help=True,
    help="Run the COMPASS deconvolution pipeline (Nextflow; Slurm and containers optional).",
)


def _fail(msg: str) -> None:
    typer.secho(f"error: {msg}", fg=typer.colors.RED, err=True)
    raise typer.Exit(2)


def _warn(msgs: list[str]) -> None:
    for w in msgs:
        typer.secho(f"warning: {w}", fg=typer.colors.YELLOW, err=True)


def _profile(default: list[str], override: str | None) -> list[str]:
    return [p.strip() for p in override.split(",")] if override else default


def _check_image(image: str | None, profile: list[str]) -> None:
    if "singularity" in profile and image and not is_uri(image) and not Path(image).exists():
        _fail(
            f"container image not found: {image}\n"
            f"  build it with `compass build-container`, or set container.image in execution.yml"
        )
    if ("singularity" in profile or "docker" in profile) and not image:
        _fail("a container profile is selected but execution.yml has no container.image")


def _default_execution(cfg: Path) -> Path:
    """execution.yml of the project a config file belongs to: the nearest one
    in the config's directory or a parent of it."""
    for d in [cfg.parent, *cfg.parent.parents]:
        if (d / "execution.yml").exists():
            return d / "execution.yml"
    _fail(f"no execution.yml found above {cfg}; pass --execution")


@app.command()
def version() -> None:
    """Print the version."""
    typer.echo(__version__)


@app.command()
def validate(main: Path = typer.Argument(..., exists=True, help="the project's main.yml")) -> None:
    """Resolve every config file and print what a run would do. Submits nothing."""
    try:
        run = load_run(main)
    except ConfigError as e:
        _fail(str(e))
    _warn(run.warnings)

    def built(a):
        return "" if a.merged_rds.exists() else "   (NOT BUILT -- compass merge-atlas " + str(a.path) + ")"

    typer.secho(f"run '{run.run_name}'  ->  {run.run_dir}", bold=True)
    typer.echo(f"  deconvolution atlas   {run.atlas.merged_rds}{built(run.atlas)}")
    typer.echo(
        "  label-transfer atlas  "
        + (
            "(same)"
            if run.label_atlas is run.atlas
            else f"{run.label_atlas.merged_rds}{built(run.label_atlas)}"
        )
    )
    gate = run.steps["label_transfer"].get("gate") or {}
    typer.echo(
        "  label-transfer gate   "
        + (
            "scGate " + "/".join(gate.get("scgate_model") or [])
            if gate.get("enabled", True)
            else "OFF (every cell eligible)"
        )
    )
    typer.echo(f"  resolutions           {', '.join(r['name'] for r in run.resolutions)}")
    typer.echo(f"  methods               {', '.join(m['name'] for m in run.methods)}")
    typer.echo(f"  Deconv2sc sources     {run.deconv2sc_src}")
    typer.echo(
        "  contexts" + (f"   (disabled: {', '.join(run.disabled_contexts)})" if run.disabled_contexts else "")
    )
    for c in run.contexts:
        if c["bulk_kind"] == "simulation":
            what = (
                f"simulation ({', '.join(c['simulation']['files'])}) -> COMPASS, pseudo-bulk "
                f"settings, no amplification"
            )
            typer.echo(f"    {c['name']:<14} no query (bulk + truth from the record);  {what}")
            continue
        if c["bulk_kind"] == "bulk":
            what = f"real bulk {Path(c['bulk_file']).name} -> COMPASS + COMPASS_sm, bulk settings"
        else:
            sim = (c["pseudobulk"].get("simulate") or {}).get("samples", "observed")
            what = f"pseudo-bulk ({sim}) -> COMPASS, pseudo-bulk settings, no amplification"
        typer.echo(f"    {c['name']:<14} query: {c['query']['source']};  {what}")
    ex = run.execution
    typer.echo(
        f"  profile               {','.join(ex.profile)}"
        + (
            f"   image {ex.image}"
            if ex.image
            else "   (host R: " + ex.rscript + (f", lib {ex.r_lib}" if ex.r_lib else "") + ")"
        )
    )
    if ex.setup:
        typer.echo(f"  task setup            {' ; '.join(ex.setup)}")
    typer.echo(f"  work dir              {ex.work_dir}")
    nres = len(run.resolutions)
    n_obs = sum(c["bulk_kind"] != "simulation" for c in run.contexts)
    n_sim = len(run.contexts) - n_obs
    n_dec = sum((2 if c["bulk_kind"] == "bulk" else 1) for c in run.contexts) * nres
    typer.echo(
        f"  tasks                 {n_obs} query, {n_obs * nres} reference, {n_obs * nres} label "
        f"transfer, {n_obs * nres} bulk, {n_sim * nres} simulation, "
        f"{len(run.contexts) * nres} signature, {n_dec} COMPASS fit(s), {len(run.contexts)} collect"
    )


@app.command("merge-atlas")
def merge_atlas(
    atlas_cfg: Path = typer.Argument(..., exists=True, help="the atlas config, e.g. atlas/tcm.yml"),
    execution: Path | None = typer.Option(
        None, help="execution.yml (default: the nearest one above the atlas config)"
    ),
    profile: str | None = typer.Option(None, help="override the Nextflow profile, e.g. local,none"),
    resume: bool = typer.Option(True, help="reuse cached results (-resume)"),
    stub: bool = typer.Option(False, help="wiring test: run the stub blocks only"),
    dry_run: bool = typer.Option(False, help="write params/config and print the command only"),
) -> None:
    """Merge per-lineage atlases into one reference (standalone; run once per atlas)."""
    atlas_cfg = atlas_cfg.resolve()
    try:
        atlas = load_atlas(atlas_cfg)
        ex = load_execution((execution or _default_execution(atlas_cfg)).resolve())
    except ConfigError as e:
        _fail(str(e))
    miss = [str(p) for p in atlas.inputs.values() if not p.exists()]
    if miss and not stub:
        _fail("atlas input(s) not found:\n  " + "\n  ".join(miss))
    prof = ["stub"] if stub else _profile(ex.profile, profile)
    if not stub:
        _check_image(ex.image, prof)

    launch_dir = atlas.out_dir / ".compass"
    params = {
        "mode": "atlas",
        "pipeline_dir": str(PIPELINE_DIR),
        "outdir": str(atlas.out_dir),
        "publish_mode": ex.publish_mode,
        "rscript": ex.rscript,
        "r_lib": str(ex.r_lib) if ex.r_lib else None,
        "merge": {
            "name": atlas.name,
            "out_dir": str(atlas.out_dir),
            "inputs": {k: str(v) for k, v in atlas.inputs.items()},
            "params": atlas.params,
        },
        "code": code_hashes(None),
    }
    pf = write_json(params, launch_dir / "params.json")
    binds = [
        PIPELINE_DIR,
        atlas.out_dir,
        ex.work_dir,
        *[p.parent for p in atlas.inputs.values()],
        *ex.binds,
        *([ex.r_lib] if ex.r_lib else []),
    ]
    cf = launch_dir / "run.config"
    cf.write_text(run_config(ex, binds))
    cmd = command(pf, cf, ex.work_dir, prof, resume=resume, stub=stub)
    raise typer.Exit(launch(cmd, launch_dir, dry_run))


@app.command()
def run(
    main: Path = typer.Argument(..., exists=True, help="the project's main.yml"),
    profile: str | None = typer.Option(None, help="override the Nextflow profile"),
    resume: bool = typer.Option(True, help="reuse cached results (-resume)"),
    stub: bool = typer.Option(False, help="wiring test: run the stub blocks only"),
    dry_run: bool = typer.Option(False, help="write params/config and print the command only"),
) -> None:
    """Run contexts x resolutions x methods, cached task by task."""
    try:
        r = load_run(main)
    except ConfigError as e:
        _fail(str(e))
    _warn(r.warnings)
    if not stub:
        for a in {r.atlas.path: r.atlas, r.label_atlas.path: r.label_atlas}.values():
            if not a.merged_rds.exists():
                _fail(
                    f"merged atlas not found: {a.merged_rds}\n  build it first: compass merge-atlas {a.path}"
                )
    prof = ["stub"] if stub else _profile(r.execution.profile, profile)
    if not stub:
        _check_image(r.execution.image, prof)

    launch_dir = r.run_dir / ".compass"
    pf = write_json(r.params(), launch_dir / "params.json")
    r.execution.curated_atlas_cache.mkdir(parents=True, exist_ok=True)
    cf = launch_dir / "run.config"
    cf.write_text(run_config(r.execution, r.binds()))
    cmd = command(pf, cf, r.execution.work_dir, prof, resume=resume, stub=stub)
    raise typer.Exit(launch(cmd, launch_dir, dry_run))


@app.command()
def explore(
    context: Path = typer.Argument(..., exists=True, help="a context file, e.g. contexts/skcm.yml"),
    columns: list[str] = typer.Option(
        ["disease", "tissue", "tissue_harmonised", "assay", "dataset_id", "cell_type_harmonised"],
        "--column",
        "-c",
        help="metadata column to tabulate (repeatable)",
    ),
    ignore_filters: bool = typer.Option(
        False, help="tabulate the whole CuratedAtlas, not the context's subset"
    ),
    execution: Path | None = typer.Option(
        None, help="execution.yml (default: the nearest one above the context)"
    ),
    out: Path | None = typer.Option(None, help="output tsv (default: <context>.explore.tsv)"),
    container: bool = typer.Option(True, help="run inside the container when execution.yml names one"),
) -> None:
    """Value tables from CuratedAtlasQueryR, for writing a context's query block."""
    context = context.resolve()
    try:
        c = load_yaml(context)
        ex = load_execution((execution or _default_execution(context)).resolve())
    except ConfigError as e:
        _fail(str(e))
    q = {} if ignore_filters else (c.get("query") or {})
    out = (out or context.with_suffix(".explore.tsv")).resolve()
    ex.curated_atlas_cache.mkdir(parents=True, exist_ok=True)
    pf = write_json(
        {
            "query": {
                "include": q.get("include") or {},
                "like": q.get("like") or {},
                "exclude": q.get("exclude") or {},
                "prefilter_cell_types": q.get("prefilter_cell_types"),
            },
            "cache_dir": str(ex.curated_atlas_cache),
            "columns": columns,
            "out": str(out),
        },
        out.with_suffix(".params.json"),
    )
    rcmd = shlex.split(ex.rscript) + [str(PIPELINE_DIR / "scripts" / "explore.R"), "--params", str(pf)]
    if ex.r_lib:
        rcmd += ["--lib", str(ex.r_lib)]
    if container and ex.image:
        exe = shutil.which("singularity") or shutil.which("apptainer")
        if not exe:
            _fail("singularity/apptainer not found; pass --no-container to use the host R")
        binds = ",".join(sorted({str(PIPELINE_DIR), str(ex.curated_atlas_cache), str(out.parent)}))
        rcmd = [exe, "exec", "--bind", binds, ex.image] + rcmd
    elif ex.setup:
        # host R: run the same setup lines the tasks use, then R
        rcmd = [
            "bash",
            "-lc",
            "\n".join(["set -e"] + task_setup(ex) + [" ".join(shlex.quote(x) for x in rcmd)]),
        ]
    typer.echo("[compass] " + " ".join(shlex.quote(x) for x in rcmd))
    raise typer.Exit(subprocess.call(rcmd))


@app.command("build-container")
def build_container(
    tag: str = typer.Option(f"compass:{__version__}", help="docker image tag"),
    sif: Path | None = typer.Option(None, help="also build a Singularity image here"),
    push: bool = typer.Option(False, help="docker push the tag (tag must name a registry)"),
) -> None:
    """Build the Docker image, then optionally convert it to a .sif."""
    df = CONTAINER_DIR / "Dockerfile"
    if not df.exists():
        _fail(f"no Dockerfile at {df} -- build-container runs from a source checkout")
    steps = [["docker", "build", "-t", tag, "-f", str(df), str(CONTAINER_DIR)]]
    if push:
        steps.append(["docker", "push", tag])
    if sif:
        exe = shutil.which("singularity") or shutil.which("apptainer")
        if not exe:
            _fail(
                "no singularity/apptainer on this machine. Push the image (--push) and on the "
                f"cluster run:  singularity pull {sif.name} docker://{tag}"
            )
        steps.append([exe, "build", "--force", str(sif.resolve()), f"docker-daemon://{tag}"])
    for s in steps:
        typer.echo("[compass] " + " ".join(shlex.quote(x) for x in s))
        rc = subprocess.call(s)
        if rc:
            raise typer.Exit(rc)


if __name__ == "__main__":
    app()
