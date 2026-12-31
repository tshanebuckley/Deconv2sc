"""compass -- run the COMPASS deconvolution pipeline on a project's configs.

compass validate        <project>/main.yml
compass merge-atlas     <project>/atlas/<name>.yml
compass run             <project>/main.yml
compass explore         <project>/contexts/<name>.yml
compass build-container
compass study types | list | validate | run   <project>/study.yml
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
    if ("singularity" in profile or "apptainer" in profile) and image and not is_uri(image) and not Path(image).exists():
        _fail(
            f"container image not found: {image}\n"
            f"  build it with `compass build-container`, or set container.image in execution.yml"
        )
    if any(p in profile for p in ("singularity", "apptainer", "docker")) and not image:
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


# ---------------------------------------------------------------------------
# compass study -- benchmark tests on paired bulk + single-cell datasets
study_app = typer.Typer(
    no_args_is_help=True,
    help="Benchmark tests (deconvolution, calibration, sampling, generation) from a study.yml.",
)
app.add_typer(study_app, name="study")


def _load_study(path: Path, only: list[str] | None = None):
    from .study.config import load_study

    try:
        st = load_study(path)
    except ConfigError as e:
        _fail(str(e))
    if only:
        missing = [t for t in only if t not in st.tests]
        if missing:
            _fail(f"--only names tests not in {path}: {missing}; known: {sorted(st.tests)}")
        keep, todo = set(), list(only)
        while todo:  # a test needs the test its `from:` names
            t = todo.pop()
            if t not in keep:
                keep.add(t)
                if st.tests[t].get("from"):
                    todo.append(st.tests[t]["from"])
                if st.tests[t]["params"].get("compare_with"):
                    todo.append(st.tests[t]["params"]["compare_with"])
        st.tests = {k: v for k, v in st.tests.items() if k in keep}
        st.datasets = {k: v for k, v in st.datasets.items() if any(t["dataset"] == k for t in st.tests.values())}
    return st


@study_app.command("list")
def study_list(
    study: Path = typer.Argument(..., exists=True, help="the study.yml"),
) -> None:
    """Each test: id, type, dataset, thesis section and the command that runs it alone."""
    from .study.registry import TEST_TYPES

    st = _load_study(study)
    for tid, t in st.tests.items():
        typer.echo(f"{tid}\n  type:    {t['type']} -- {TEST_TYPES[t['type']]['doc']}")
        typer.echo(f"  dataset: {t['dataset']}" + (f"   from: {t['from']}" if t.get("from") else ""))
        if t.get("section"):
            typer.echo(f"  section: {t['section']}")
        typer.echo(f"  run:     compass study run {study} --only {tid}\n")


@study_app.command("types")
def study_types() -> None:
    """The test types a study can use, with their default parameters."""
    import yaml as _yaml

    from .study.registry import TEST_TYPES

    for name, spec in TEST_TYPES.items():
        typer.echo(f"{name}  ({spec['stage']}, {spec['label']})  {spec['doc']}")
        if spec["needs"]:
            typer.echo(f"  from: a {spec['needs']} test")
        typer.echo("  params (defaults):")
        for line in _yaml.safe_dump(spec["defaults"], sort_keys=False).splitlines():
            typer.echo("    " + line)
        typer.echo("")


@study_app.command("validate")
def study_validate(
    study: Path = typer.Argument(..., exists=True, help="the study.yml"),
    only: list[str] = typer.Option(None, "--only", help="validate only these tests (and what they need)"),
) -> None:
    """Resolve every config, report every missing path and print each test's Slurm options."""
    st = _load_study(study, only)
    _warn(st.warnings)
    typer.echo(f"study {st.name}: {len(st.datasets)} dataset(s), {len(st.tests)} test(s)")
    typer.echo(f"  results: {st.run_dir}")
    typer.echo(f"  profile: {','.join(st.execution.profile)}")
    for label, img in st.execution.containers.items():
        typer.echo(f"  container[{label}]: {img}")
    typer.echo(f"  container setup: {' ; '.join(st.execution.apptainer['setup']) or '(none)'}")
    for tid, t in st.tests.items():
        ex = st.execution
        stage_step = "derive" if t["stage"] == "derive" else "unit"
        res = ex.resources(t["label"] if stage_step == "unit" else "r", t["type"], stage_step)
        typer.echo(f"\n  {tid} ({t['type']}, dataset {t['dataset']})")
        typer.echo(f"    {stage_step}: cpus={res['cpus']} memory={res['memory']} time={res['time']} "
                   f"partition={res['queue']} {res['cluster_options']}")
    if st.problems:
        typer.secho(f"\n{len(st.problems)} problem(s):", fg=typer.colors.RED, err=True)
        for p in st.problems:
            typer.secho(f"  - {p}", fg=typer.colors.RED, err=True)
        raise typer.Exit(2)
    typer.secho("\nconfig OK", fg=typer.colors.GREEN)


@study_app.command("run")
def study_run(
    study: Path = typer.Argument(..., exists=True, help="the study.yml"),
    only: list[str] = typer.Option(None, "--only", help="run only these tests (and what they need)"),
    profile: str | None = typer.Option(None, help="override the Nextflow profile from execution.yml"),
    resume: bool = typer.Option(True, help="reuse cached results (-resume)"),
    stub: bool = typer.Option(False, help="wiring test: run the stub blocks only"),
    dry_run: bool = typer.Option(False, help="write study.json/config and print the command only"),
    here: bool = typer.Option(False, help="run Nextflow in this shell instead of a Slurm head job"),
) -> None:
    """Run a study's tests, cached task by task; outputs under <out_dir>/<name>/tests/<test id>/.

    With a slurm profile and slurm.head.submit (the default), Nextflow itself runs as a
    Slurm job (execution.yml slurm.head), so nothing has to stay open on the login node."""
    from .study.run import command as study_command
    from .study.run import prepare as study_prepare

    st = _load_study(study, only)
    _warn(st.warnings)
    if st.problems and not stub:
        for p in st.problems:
            typer.secho(f"  - {p}", fg=typer.colors.RED, err=True)
        _fail(f"{len(st.problems)} config problem(s); see `compass study validate {study}`")
    prof = ["stub"] if stub else _profile(st.execution.profile, profile)
    st.execution.profile = prof  # the setup lines below follow the profile really used
    launch_dir = st.run_dir / ".compass"
    for c in st.execution.caches.values():
        Path(c).mkdir(parents=True, exist_ok=True)
    if "slurm" in prof and not stub and not here and st.execution.head()["submit"]:
        from .study.run import head_script

        launch_dir.mkdir(parents=True, exist_ok=True)
        sb = head_script(st, launch_dir, study, only, profile, resume)
        typer.echo(f"[compass] head job script: {sb}")
        if dry_run:
            typer.echo(sb.read_text())
            raise typer.Exit(0)
        if not shutil.which("sbatch"):
            _fail("sbatch not found: run on a Slurm login node, or pass --here to run Nextflow in this shell")
        r = subprocess.run(["sbatch", "--parsable", str(sb)], cwd=launch_dir, capture_output=True, text=True)
        if r.returncode:
            _fail(f"sbatch failed: {r.stderr.strip()}")
        jid, _, cl = r.stdout.strip().partition(";")
        m = f"-M {cl} " if cl else ""
        typer.echo(f"[compass] submitted Nextflow head job {jid}\n"
                   f"  log:      {launch_dir / ('head-' + jid + '.out')}\n"
                   f"  progress: {launch_dir / 'trace.tsv'} (one line per finished task)\n"
                   f"  check:    squeue {m}-j {jid}      stop: scancel {m}{jid}")
        raise typer.Exit(0)
    if not dry_run:
        for p in ("apptainer", "singularity"):
            if p in prof and not shutil.which(p):
                _fail(f"`{p}` not found: load its module first, or set apptainer.setup and profile in {st.execution.path}")
    pj, cfg = study_prepare(st, launch_dir)
    cmd = study_command(st, pj, cfg, prof, resume=resume, stub=stub)
    if "slurm" in prof and not dry_run:
        from .study.run import with_clusters

        cmd = with_clusters(cmd, st, launch_dir)
    raise typer.Exit(launch(cmd, launch_dir, dry_run))


@study_app.command("figures")
def study_figures(
    study: Path = typer.Argument(..., exists=True, help="the study.yml"),
    only: list[str] = typer.Option(None, "--only", help="redraw only these tests (default: every test with results)"),
    benchmark: list[int] = typer.Option(None, "--benchmark", "-b", help="redraw only these benchmarks' figures (1-5)"),
    out: Path | None = typer.Option(None, "--out", help="write the PNGs here, in <out>/<test id>/, instead of the test folders"),
    host: bool = typer.Option(False, help="use execution.yml's host R command instead of the r container"),
    dry_run: bool = typer.Option(False, help="print the commands only"),
) -> None:
    """Redraw benchmark figures from a study's published results, without rerunning the pipeline.

    Each figure script (pipeline/scripts/figures/benchmark<N>_*.R) reads only the tables
    a test published (scores.csv, realism_pathways.csv, realism_nn.csv.gz, test.json),
    so editing a figure and running this takes seconds. Runs in execution.yml's r
    container when the profile uses Apptainer, else with its host R command."""
    import os

    from .study.config import figure_tasks
    from .study.run import binds

    st = _load_study(study)
    if only:
        missing = [t for t in only if t not in st.tests]
        if missing:
            _fail(f"--only names tests not in {study}: {missing}; known: {sorted(st.tests)}")
    tasks = figure_tasks(st)
    r = st.execution.host["r"]
    lib = ["--lib", r["lib"]] if r.get("lib") else []
    use_ctr = not host and any(p in ("singularity", "apptainer") for p in st.execution.profile)
    env = os.environ.copy()
    if use_ctr:
        exe = shutil.which("apptainer") or shutil.which("singularity")
        if not exe and not dry_run and not st.execution.apptainer["setup"]:
            _fail("apptainer not found: load it (e.g. `module load apptainer`) or pass --host to use execution.yml's host R")
        b = set(binds(st)) | ({str(out.resolve())} if out else set())
        pre = [exe or next(p for p in ("apptainer", "singularity") if p in st.execution.profile), "exec", "--bind", ",".join(sorted(b)), *st.execution.apptainer["run_options"].split(),
               st.execution.containers["r"], "Rscript"]
        if st.execution.apptainer["cache_dir"]:   # Apptainer reads its cache folder only from the environment
            env["APPTAINER_CACHEDIR"] = env["SINGULARITY_CACHEDIR"] = str(st.execution.apptainer["cache_dir"])
    else:
        pre = r["command"].split()
    setup = list(st.execution.apptainer["setup"] if use_ctr and not exe else [] if use_ctr else r.get("setup") or [])
    n_run = n_skip = 0
    for tid, figs in tasks.items():
        if only and tid not in only:
            continue
        figs = [f for f in figs if not benchmark or f["benchmark"] in benchmark]
        if not figs:
            continue
        td = st.run_dir / "tests" / tid
        td = td / "out" if (td / "out" / "test.json").exists() else td
        if not (td / "test.json").exists():
            n_skip += 1
            typer.echo(f"[compass] {tid}: no results with test.json under {st.run_dir / 'tests' / tid} -- "
                       f"run `compass study run {study} --only {tid}` first")
            continue
        od = (out.resolve() / tid) if out else td
        for f in figs:
            cmd = pre + [str(PIPELINE_DIR / "scripts" / "figures" / f["script"]), "--test-dir", str(td), "--out", str(od)] + lib
            typer.echo(" ".join(cmd))
            if dry_run:
                continue
            od.mkdir(parents=True, exist_ok=True)
            if setup:
                rc = subprocess.call(["bash", "-c", "\n".join(setup + [" ".join(shlex.quote(c) for c in cmd)])], env=env)
            else:
                rc = subprocess.call(cmd, env=env)
            if rc:
                _fail(f"{tid}: {f['script']} failed (exit {rc})")
            n_run += 1
    typer.echo(f"[compass] {n_run} figure script(s) run" + (f", {n_skip} test(s) without results" if n_skip else ""))


@study_app.command("containers")
def study_containers(
    config: Path = typer.Argument(..., exists=True, help="execution.yml"),
    only: list[str] = typer.Option(None, "--only", help="only these labels (r, gen)"),
    force: bool = typer.Option(False, help="download again even if the file exists (not while jobs are using it)"),
    here: bool = typer.Option(False, help="run in this shell instead of a Slurm job"),
    dry_run: bool = typer.Option(False, help="write and print the job script only"),
) -> None:
    """Download the container files named in execution.yml (once, before any other job).

    Fetches each `container_sources` address to the .sif file `containers` names, starts it once
    to check it, and only then puts it in place. Runs as one Slurm job (slurm.steps.containers);
    the job script and log go to <container folder>/.download/."""
    from .study.config import _slurm_mem, _slurm_time, load_study_execution

    ex = load_study_execution(config.resolve())
    missing = [x for x in (only or []) if x not in ex.container_sources]
    if missing:
        _fail(f"--only names labels without container_sources in {config}: {missing}")
    if not ex.container_sources:
        _fail(f"{config} has no container_sources")
    todo = []
    for label, src in ex.container_sources.items():
        if only and label not in only:
            continue
        img = ex.containers.get(label)
        if not img or is_uri(img):
            _fail(f"containers.{label} must be the .sif file to download to, not {img!r}")
        if Path(img).exists() and not force:
            typer.echo(f"[compass] {label}: {img} is already there (--force downloads it again)")
            continue
        todo.append((label, src, Path(img)))
    if not todo:
        return
    res = ex.resources("r", "containers", "containers")
    jd = todo[0][2].parent / ".download"
    jd.mkdir(parents=True, exist_ok=True)
    lines = ["#!/bin/bash", "# generated by `compass study containers` from execution.yml -- do not edit",
             "#SBATCH --job-name=compass-containers", f"#SBATCH --output={jd}/containers-%j.out",
             *[f"#SBATCH {o}" for o in res["cluster_options"].split()],
             *([f"#SBATCH --partition={res['queue']}"] if res["queue"] else []),
             f"#SBATCH --cpus-per-task={res['cpus']}", f"#SBATCH --mem={_slurm_mem(res['memory'])}",
             f"#SBATCH --time={_slurm_time(res['time'])}", *ex.apptainer["setup"], "set -euo pipefail",
             "CTR=$(command -v apptainer || command -v singularity) || "
             "{ echo 'error: apptainer/singularity not found: check apptainer.setup in execution.yml'; exit 1; }"]
    for label, src, img in todo:
        img.parent.mkdir(parents=True, exist_ok=True)
        part = shlex.quote(str(img.with_name("part-" + img.name)))
        test = "Rscript -e 'library(Seurat)'" if label == "r" else "python -c 'print(1)'"
        lines += [f"echo 'downloading {label}: {src}'",
                  f"$CTR pull --force --disable-cache {part} {shlex.quote(src)}",
                  f"$CTR exec {part} {test} > /dev/null",
                  f"mv -f {part} {shlex.quote(str(img))}", f"echo 'ready: {img}'"]
    lines.append("echo 'all containers ready'")
    sb = jd / "containers.sbatch"
    sb.write_text("\n".join(lines) + "\n")
    typer.echo(f"[compass] job script {sb}")
    if dry_run:
        typer.echo(sb.read_text())
    elif here:
        rc = subprocess.call(["bash", str(sb)])
        if rc:
            _fail(f"container download failed (exit {rc})")
    else:
        if not shutil.which("sbatch"):
            _fail("sbatch not found: run on a Slurm login node, or pass --here to run in this shell")
        out = subprocess.run(["sbatch", "--parsable", str(sb)], capture_output=True, text=True)
        if out.returncode:
            _fail(f"sbatch failed: {out.stderr.strip()}")
        jid = out.stdout.strip().split(";")[0]
        typer.echo(f"[compass] submitted job {jid}; log {jd}/containers-{jid}.out")


@study_app.command("preprocess")
def study_preprocess(
    config: Path = typer.Argument(..., exists=True, help="the preprocess.yml"),
    only: list[str] = typer.Option(None, "--only", help="preprocess only these datasets"),
    here: bool = typer.Option(False, help="run in this shell, one dataset after another, instead of Slurm jobs"),
    host: bool = typer.Option(False, help="use execution.yml's host R command instead of the r container"),
    dry_run: bool = typer.Option(False, help="write and print the job scripts only"),
) -> None:
    """Build each dataset's processed files from its GEO downloads (once, before `study run`).

    One Slurm job per dataset, sized by execution.yml (slurm.defaults, slurm.steps.preprocess),
    running a script of the benchmark's preprocess/ folder in the r container. Job scripts and
    logs go to <data_dir>/.preprocess/."""
    import yaml

    from .study.config import _slurm_mem, _slurm_time, load_study_execution

    cfg = yaml.safe_load(config.read_text()) or {}
    base = config.resolve().parent

    def rel(p: str) -> Path:
        return (base / p).resolve() if not Path(p).is_absolute() else Path(p)

    ex = load_study_execution(rel(cfg.get("execution", "execution.yml")))
    scripts = rel(cfg.get("scripts_dir", "."))
    dss = cfg.get("datasets") or {}
    missing = [d for d in (only or []) if d not in dss]
    if missing:
        _fail(f"--only names datasets not in {config}: {missing}; known: {sorted(dss)}")
    res = ex.resources("r", "preprocess", "preprocess")
    r = ex.host["r"]
    use_ctr = not host and any(p in ("singularity", "apptainer") for p in ex.profile)
    probs, jobs = [], []
    for name, d in dss.items():
        if only and name not in only:
            continue
        script, data = scripts / d["script"], rel(d["data_dir"])
        if not script.exists():
            probs.append(f"{name}: script {script} not found")
        if not data.is_dir():
            probs.append(f"{name}: data_dir {data} not found")
        flags = []
        for k, v in (d.get("params") or {}).items():
            flags += ["--" + k.replace("_", "-"), str(v)]
        lib = ["--lib", r["lib"]] if (r.get("lib") and not use_ctr) else []
        if use_ctr:
            binds = sorted({str(scripts), str(data), *ex.apptainer["binds"]})
            pre = ["$CTR", "exec", "--bind", ",".join(binds), *ex.apptainer["run_options"].split(), ex.containers["r"], "Rscript"]
        else:
            pre = r["command"].split()
        cmd = " ".join(pre[:1] + [shlex.quote(c) for c in pre[1:]] + [shlex.quote(c) for c in [str(script), "--data-dir", str(data), *flags, *lib]])
        jobs.append((name, data, cmd))
    img = ex.containers["r"]
    if use_ctr and img and not is_uri(img) and not Path(img).exists():
        probs.append(f"container image {img} not found: download it first: compass study containers execution.yml")
    if use_ctr and img and is_uri(img) and len(jobs) > 1 and not here:
        probs.append(f"containers.r is a registry address ({img}): jobs started together would overwrite each other's "
                     "cached image. Name a .sif file there and run `compass study containers`, or use --only")
    if probs:
        for p in probs:
            typer.secho(f"  - {p}", fg=typer.colors.RED, err=True)
        _fail(f"{len(probs)} problem(s) in {config}")
    for name, data, cmd in jobs:
        jd = data / ".preprocess"
        jd.mkdir(exist_ok=True)
        lines = ["#!/bin/bash", "# generated by `compass study preprocess` from preprocess.yml and execution.yml -- do not edit",
                 f"#SBATCH --job-name=compass-prep-{name}", f"#SBATCH --output={jd}/{name}-%j.out",
                 *[f"#SBATCH {o}" for o in res["cluster_options"].split()],
                 *([f"#SBATCH --partition={res['queue']}"] if res["queue"] else []),
                 f"#SBATCH --cpus-per-task={res['cpus']}", f"#SBATCH --mem={_slurm_mem(res['memory'])}",
                 f"#SBATCH --time={_slurm_time(res['time'])}", *(ex.apptainer["setup"] if use_ctr else r.get("setup") or []), *(cfg.get("setup") or []), "set -euo pipefail"]
        if use_ctr:
            if ex.apptainer["cache_dir"]:  # Apptainer takes its cache folder only from the environment
                lines += [f"export {v}={shlex.quote(str(ex.apptainer['cache_dir']))}" for v in ("APPTAINER_CACHEDIR", "SINGULARITY_CACHEDIR")]
            lines.append("CTR=$(command -v apptainer || command -v singularity) || "
                         "{ echo 'error: apptainer/singularity not found: check apptainer.setup in execution.yml'; exit 1; }")
        lines.append(cmd)
        sb = jd / f"{name}.sbatch"
        sb.write_text("\n".join(lines) + "\n")
        typer.echo(f"[compass] {name}: job script {sb}")
        if dry_run:
            typer.echo(sb.read_text())
        elif here:
            rc = subprocess.call(["bash", str(sb)])
            if rc:
                _fail(f"{name}: preprocessing failed (exit {rc})")
        else:
            if not shutil.which("sbatch"):
                _fail("sbatch not found: run on a Slurm login node, or pass --here to run in this shell")
            out = subprocess.run(["sbatch", "--parsable", str(sb)], capture_output=True, text=True)
            if out.returncode:
                _fail(f"sbatch failed: {out.stderr.strip()}")
            jid = out.stdout.strip().split(";")[0]
            typer.echo(f"[compass] {name}: submitted job {jid}; log {jd}/{name}-{jid}.out; check: squeue -j {jid}")


@study_app.command("cibersortx-inputs")
def study_cibersortx_inputs(
    study: Path = typer.Argument(..., exists=True, help="the study.yml"),
    test: str = typer.Option(..., "--test", help="a heldout_deconv test id; its dataset, levels, references and targets are used"),
    out: Path = typer.Option(..., "--out", help="folder for the inputs (then point external.cibersortx at it)"),
    host: bool = typer.Option(False, help="use execution.yml's host R command instead of the r container"),
    dry_run: bool = typer.Option(False, help="print the commands only"),
) -> None:
    """Write CIBERSORTx reference and mixture files for one test, outside the study run."""
    import subprocess

    from .config import write_json
    from .study.config import task_values
    from .study.run import binds

    st = _load_study(study, [test])
    t = st.tests[test]
    if t["type"] != "heldout_deconv":
        _fail(f"{test} is a {t['type']} test; cibersortx-inputs needs a heldout_deconv test")
    vals = task_values(st)
    tv = next(x for x in vals["tests"] if x["id"] == test)
    dss = vals["datasets"]
    ds = dss[t["dataset"]] if isinstance(dss, dict) else next(x for x in dss if x["name"] == t["dataset"])
    out = out.resolve()
    work = out / ".work"
    work.mkdir(parents=True, exist_ok=True)
    pp = write_json({"dataset": ds, "caches": vals["caches"]}, work / "prepare.json")
    tp = write_json({"test": tv, "caches": vals["caches"]}, work / "params.json")
    r = vals["runners"]["r"]
    lib = ["--lib", r["lib"]] if r.get("lib") else []
    use_ctr = not host and any(p in ("singularity", "apptainer") for p in st.execution.profile)
    if use_ctr:
        b = sorted(set(binds(st)) | {str(out)})
        pre = ["apptainer", "exec", "--bind", ",".join(b), r["container"], "Rscript"]
    else:
        pre = r["command"].split()
    bundle = work / "bundle"
    cmds = []
    if not (bundle / "summary.tsv").exists():
        cmds.append(pre + [str(PIPELINE_DIR / "scripts" / "study_prepare.R"), "--params", str(pp), "--out", str(bundle)] + lib)
    cmds.append(pre + [str(PIPELINE_DIR / "scripts" / "cibersortx_inputs.R"), "--params", str(tp),
                       "--bundle", str(bundle), "--out", str(out)] + lib)
    for c in cmds:
        typer.echo(" ".join(c))
        if not dry_run:
            rc = subprocess.call(c, cwd=work)
            if rc:
                raise typer.Exit(rc)
    if not dry_run:
        typer.echo(f"\nnext: see {out / 'README.md'}")


if __name__ == "__main__":
    app()
