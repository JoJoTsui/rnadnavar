#!/usr/bin/env bash
# Submit one job per cohort. The launcher's quota and server admission checks run first.
set -euo pipefail
umask 077

if [[ $1 != worker ]]; then
    name=$1
    work=$2
    cpu=$3
    gib=$4
    gpu=$5
    shift 5
    [[ $work == /* && -d $work && ! -e $work/jobs/$name ]]
    [[ $cpu =~ ^[1-9][0-9]*$ && $gib =~ ^[0-9]+$ && $gib -ge 2 && $gpu =~ ^[01]$ ]]
    [[ -x $ENV_PY && -d $W/scripts && -r $X/resource_budget.py ]]
    launcher=("$HOME/.local/bin/t9k-run-job" -n "$name" -w "$work" -s "$(realpath "$0")"
    -g "$gpu" -q a40 --cpu-request 1 --mem-request 2Gi --cpu-limit "$cpu"
    --mem-limit "${gib}Gi" --no-wait)
    args=(worker "$name" "$cpu" "$gib" "$gpu" "$ENV_PY" "$W" "$X/resource_budget.py" "$@")
    "${launcher[@]}" --dry-run -- "${args[@]}"
    "${launcher[@]}" -- "${args[@]}"
    exit
fi

shift
export JOB_CPUS=$2 JOB_GIB=$3 PYTHONPATH=$6 PY=$5
gpu=$4
budget=$7
export OUT="$PWD/jobs/$1"
shift 7
export PYTHONDONTWRITEBYTECODE=1 PYTHONNOUSERSITE=1 CUBLAS_WORKSPACE_CONFIG=:4096:8
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 POLARS_MAX_THREADS=1
export PATH="/t9k/mnt/joey/SHELL/.pixi/envs/samtools/bin:$PATH"
mkdir -p "$PWD/jobs"
mkdir "$OUT"
exec > >(tee "$OUT/log") 2>&1
[[ -x $PY && -r $budget && -r $PYTHONPATH/scripts/contrast_data.py && -w $OUT ]]
command -v samtools sha256sum
df -h . /tmp
"$PY" "$budget" | tee "$OUT/resources.json"
"$PY" - "$OUT/resources.json" <<'PY'
import json, os, sys, numpy, pysam
with open(sys.argv[1]) as f:
    limits = json.load(f)
if (int(os.environ["JOB_CPUS"]) > limits["usable_cpus"]
        or int(os.environ["JOB_GIB"]) * 1024**3 > limits["usable_memory_bytes"]):
    raise SystemExit("insufficient worker allocation")
print(sys.version, numpy.__version__, pysam.__version__)
PY
if ((gpu)); then
    nvidia-smi --query-gpu=name,memory.total --format=csv
    "$PY" -c 'import torch; assert torch.cuda.device_count()==1; print(torch.__version__,torch.cuda.get_device_name(0))'
    nvidia-smi --query-gpu=timestamp,name,utilization.gpu,memory.used --format=csv -lms 500 >"$OUT/gpu.csv" &
    monitor=$!
    trap 'kill "$monitor" 2>/dev/null || true' EXIT
fi
"$@"
sha256sum "$OUT/resources.json" >"$OUT/done"
