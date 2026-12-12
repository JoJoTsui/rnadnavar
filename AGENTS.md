# AGENTS.md

This is the EnsembleVar Nextflow pipeline for RNA+DNA somatic variant calling.

Run Python tests with `.venv/bin/python -m pytest tests/ -q`; Nextflow tests use nf-test (`nf-test.config`).

Never run bare `uv sync`: the shared `.venv` holds packages beyond the lockfile. Use `uv sync --inexact`.
