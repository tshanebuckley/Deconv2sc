"""The test types a study can run.

stage   when the test runs in pipeline/study.nf:
          unit    one task per held-out unit, then a score task
          derive  one task over another test's collected estimates
          unit2   one task per unit that also reads a `derive` test's output
label   which container / Slurm block the per-unit tasks use ("r" or "gen")
needs   the type a test's `from:` must name (None: no `from:`)
figures the benchmark figure scripts (pipeline/scripts/figures/) drawn from the
        test's published tables; `compass study figures` redraws them alone
"""

from __future__ import annotations

# Deconvolution methods `heldout_deconv` knows. cibersortx is not run by the
# pipeline: its fractions are read from the dataset's external.cibersortx folder
# (made with scripts/cibersortx_inputs.R and your own CIBERSORTx run).
METHODS = ["cellGeometry", "music_weighted", "music_unweighted", "bisque", "bayesprism", "hspe", "cibersortx"]
GEN_TOOLS = ["scsemiprofiler", "bulk2space"]
SAMPLING_ARMS = ["naive", "deconv", "deconv_weighted", "oracle"]

REALISM_DEFAULTS = {
    # Realism and realizability of sampled or generated cells (lib/44_realism.R),
    # scored against half of the held-out unit's real cells; the other half is
    # scored the same way as the real-versus-real ceiling (arm real_split).
    "gene_sets": {
        # GMT file of gene sets for pathway covariance: absolute, or relative to the
        # study file. MSigDB Hallmark, human symbols (free login):
        # https://www.gsea-msigdb.org/gsea/msigdb/human/collections.jsp#H
        # null skips pathway covariance.
        "file": None,  # a path or a list of paths
        "sets": [],  # set names to score from the GMT files; empty = every set in them
        # built-in sets: seurat_cc_2019 = Tirosh 2016 S-phase and G2/M lists (Seurat)
        "builtin": [],
    },
    # Score pathway covariance within each state (the test's level) instead of across
    # all cells. Use for multi-cell-type tissue (cortex), where composition, scored
    # elsewhere, would otherwise dominate; leave false for a monoculture (iMGL).
    "pathway_within": False,
    "highlight": [],  # gene sets shown in summary.md (all are in realism_pathways.csv)
    "ks": [10, 15, 30],  # neighbourhood sizes for the kNN overlap
    "npc": 50,  # PCs of the shared space, fitted on the real reference half
    "hvgs": 2000,  # genes for that PCA: top variable genes of the real reference half
    "quantile": 0.95,  # realizability threshold: this quantile of real cells' nearest-real-neighbour distances
}

TEST_TYPES: dict[str, dict] = {
    "heldout_deconv": {
        "stage": "unit",
        "label": "r",
        "script": "study_deconv.R",
        "figures": ["benchmark1_deconvolution.R"],
        "needs": None,
        "doc": "Deconvolve each unit's bulk (and its pseudo-bulk) with a reference built without it.",
        "defaults": {
            "levels": ["depth1"],  # keys of the dataset's single_cell.labels
            "references": ["heldout"],  # heldout | full | own
            "targets": None,  # bulk kinds (dataset bulk.kinds keys) + "pseudobulk"; null = all
            "methods": ["cellGeometry", "music_weighted", "music_unweighted"],
            "min_cells": 20,  # states with fewer cells are left out of a reference
            "max_per_state": 1000,  # reference cells per state, sampled
            "seed": 1,
            # independent reference draws (max_per_state cells per state each); draw 1 is the one
            # every method and the CIBERSORTx inputs use, later draws run only draw_methods
            "reference_draws": 5,
            "draw_methods": ["cellGeometry"],
            # methods given the whole bulk cohort (all units' samples), not one unit's: Bisque
            # standardises genes across samples. Flagged as bulk_input = "cohort" in the outputs.
            "cohort_methods": ["bisque"],
            # cellGeometry deconvolve() settings for this test, over methods/compass.yml's
            # settings.real (sequenced bulk targets) and settings.pseudo (the pseudobulk target),
            # e.g. {real: {convert_bulk: "qqmap", count_space: false}}
            "compass_settings": {"real": {}, "pseudo": {}},
            "method_settings": {},  # per-method overrides, e.g. {bayesprism: {n_cores: 4}}
        },
    },
    "calibration": {
        "stage": "derive",
        "label": "r",
        "script": "study_calibration.R",
        "figures": ["benchmark2_calibration.R"],
        "needs": "heldout_deconv",
        "doc": "Per-cell-type correction factors (mean truth / mean estimate), in-sample and rotated.",
        "defaults": {
            "level": "depth1",
            "method": "cellGeometry",
            "reference": "heldout",
            "target": None,  # a bulk kind; null = the dataset's first bulk kind
            "truth": "single_cell",  # single_cell or a key of the dataset's truth.external
            "leave_out": 1,  # units left out per rotation
        },
    },
    "known_truth": {
        "stage": "derive",
        "label": "r",
        "script": "study_known_truth.R",
        "figures": ["benchmark2_calibration.R"],
        "needs": "heldout_deconv",
        "doc": "Score a deconvolution test against an orthogonal truth table and against single-cell truth.",
        "defaults": {"truth": None, "level": "depth1", "reference": "heldout"},
    },
    "sampling": {
        "stage": "unit2",
        "label": "r",
        "script": "study_sampling.R",
        "figures": ["benchmark3_sampling.R", "benchmark4_realism.R", "benchmark5_realizability.R"],
        "needs": "calibration",
        "doc": "Sample real atlas cells per unit in naive / deconvolved / bulk-weighted / true proportions.",
        "defaults": {
            "level": "depth1",
            "arms": list(SAMPLING_ARMS),
            "n_cells": 2000,
            "seeds": 5,
            "contrast_genes": 300,
            "gammas": [100, 10, 1],
            "min_ess": 0.2,
            "max_real_cells": 3000,  # real cells of the held-out unit used for scoring
            "hvgs": 500,
            "realism": REALISM_DEFAULTS,
        },
    },
    "generative": {
        "stage": "unit",
        "label": "gen",
        "script": "gen/run_gen.py",
        "figures": ["benchmark3_sampling.R", "benchmark4_realism.R", "benchmark5_realizability.R"],
        "needs": None,
        "doc": "Generate a held-out unit's cells from its bulk with deep generative tools.",
        "defaults": {
            "tools": list(GEN_TOOLS),
            "level": "depth1",
            "bulk_kind": None,
            "n_cells": 2000,
            "reference_max_per_state": 1000,
            "hvgs": 5000,
            "seed": 1,
            "compare_with": None,  # a sampling test id: its arms are rescored on each tool's genes
            "realism": REALISM_DEFAULTS,
            "tool_settings": {
                "scsemiprofiler": {"pretrain1vae": 100, "pretrain1gan": 100, "pretrain2vae": 50,
                                   "pretrain2gan": 50, "inferepochs": 150,
                                   # its source folder (holds genesets/); in the gen container
                                   "source_dir": "/opt/scSemiProfiler"},
                "bulk2space": {"fraction_method": "scaden", "fraction_epochs": 128, "epochs": 5000, "batch_size": 512, "top_marker_num": 500},
            },
        },
    },
}


def type_spec(name: str) -> dict:
    if name not in TEST_TYPES:
        raise KeyError(name)
    return TEST_TYPES[name]


def figure_benchmark(script: str) -> int:
    """benchmark4_realism.R -> 4"""
    import re

    m = re.match(r"benchmark(\d+)_", script)
    if not m:
        raise ValueError(f"figure script {script} is not named benchmark<N>_<name>.R")
    return int(m.group(1))
