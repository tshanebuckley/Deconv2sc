"""Fail on any read of an environment variable in the CLI, the pipeline or the study scripts.

    python tools/lint_env.py            (pixi run lint-env)

Every setting comes from the YAML configs. Setting a variable for one child process from a
config value (Sys.setenv, env= in subprocess, `export` in a generated task script) is allowed;
reading one is not. Comment lines are skipped. Mark a deliberate exception with `# env-ok`.
"""

from __future__ import annotations

import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
WHERE = [ROOT / "src" / "compass", ROOT / "R" / "Deconv2sc" / "benchmark" / "compass" / "study"]
RULES = {
    ".py": [r"\bos\.environ\b(?!\s*\.copy\(\))", r"\bos\.getenv\b", r"\bgetenv\("],
    ".R": [r"\bSys\.getenv\b", r"\$ENV\b"],
    ".nf": [r"\bSystem\.getenv\b", r"\benv\(\s*['\"]", r"\$\{?[A-Z_][A-Z0-9_]{2,}\b"],
    ".config": [r"\bSystem\.getenv\b", r"\benv\(\s*['\"]", r"\$\{?[A-Z_][A-Z0-9_]{2,}\b"],
    ".sh": [r"\$\{?[A-Z_][A-Z0-9_]{2,}\b"],
    ".yml": [r"\$\{?[A-Z_][A-Z0-9_]{2,}\b"],
}
# names that are not environment reads in those files: Nextflow task variables and bash locals
ALLOW = {"$PWD"}


def main() -> int:
    bad = []
    for base in WHERE:
        for f in sorted(base.rglob("*")):
            pats = RULES.get(f.suffix)
            if not pats or not f.is_file() or f.name == "lint_env.py":
                continue
            for n, line in enumerate(f.read_text(errors="replace").splitlines(), 1):
                s = line.strip()
                if not s or s.startswith(("#", "//", "*")) or "env-ok" in line:
                    continue
                for p in pats:
                    for m in re.finditer(p, line):
                        if m.group(0) not in ALLOW:
                            bad.append(f"{f.relative_to(ROOT)}:{n}: {m.group(0)!r}: {s[:100]}")
    for b in bad:
        print(b)
    print(f"lint-env: {len(bad)} environment-variable read(s)" if bad else "lint-env: OK")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
