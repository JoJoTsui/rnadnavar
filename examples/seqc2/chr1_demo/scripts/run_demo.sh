#!/usr/bin/env bash
# Run the SEQC2 chr1 demo end to end: FASTQ -> somatic final VCF.
#
# Usage:
#   bash scripts/run_demo.sh              # run (resumes if interrupted)
#   bash scripts/run_demo.sh --dry-run    # only print the Nextflow command
#
# Extra arguments are forwarded to Nextflow.

set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
REPO_ROOT="$(cd "$HERE/../../.." && pwd)"
cd "$HERE"

export NXF_CONDA_CACHEDIR="${NXF_CONDA_CACHEDIR:-/t9k/mnt/joey/nf_conda_envs}"
export NXF_CONDA_USEMAMBA="${NXF_CONDA_USEMAMBA:-true}"
# Nextflow's conda launcher calls `conda info --json` and sources
# `<prefix>/bin/activate`; the shared conda installation is not on PATH by
# default in a bare container shell.
export PATH="/opt/conda/bin:$PATH"

CMD=(micromamba run -n nextflow nextflow run "$REPO_ROOT/main.nf"
    -c config/demo.config
    --input csv/demo_samplesheet.csv
    --outdir results/run
    -work-dir work
    -offline -resume -with-conda)

if [[ "${1:-}" == "--dry-run" ]]; then
    printf '%q ' "${CMD[@]}"
    printf '\n'
    exit 0
fi

"${CMD[@]}" "$@"
