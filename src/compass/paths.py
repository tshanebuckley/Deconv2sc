"""Where the tool's own files are. Nothing here reads the environment.

The pipeline (main.nf, scripts/, lib/) ships inside the package, so an
installed `compass` always runs the pipeline that matches its own version.
"""

from __future__ import annotations

from pathlib import Path

PACKAGE_DIR = Path(__file__).resolve().parent
PIPELINE_DIR = PACKAGE_DIR / "pipeline"

# In a source checkout (pixi editable install) the repository root is two
# levels above the package: <repo>/src/compass. It holds container/ and the
# Deconv2sc R sources that COMPASS runs on.
REPO_ROOT = PACKAGE_DIR.parent.parent
CONTAINER_DIR = REPO_ROOT / "container"
DEFAULT_DECONV2SC_SRC = REPO_ROOT / "R" / "Deconv2sc" / "R"


def default_deconv2sc_src() -> Path | None:
    """The Deconv2sc sources beside this checkout, if they are there."""
    return DEFAULT_DECONV2SC_SRC if (DEFAULT_DECONV2SC_SRC / "deconv.R").exists() else None
