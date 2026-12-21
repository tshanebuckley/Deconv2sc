"""`compass study`: benchmark tests on paired bulk + single-cell datasets.

A study (study.yml) names datasets (one YAML each) and tests. Every test has a
`type` from the registry (registry.py) and runs as part of one Nextflow
workflow (pipeline/study.nf), fanned out per held-out unit, cached and
resumable. Every setting comes from the YAML files; nothing is read from
environment variables. Paths are absolute, or relative to the file they are
written in.
"""
