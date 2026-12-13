#!/usr/bin/env bash
# One two-patient run. All task inputs come from the frozen private launch bundle.
set -euo pipefail
umask 077
snapshot=$1
export GC_ISOLATE
GC_ISOLATE="$(realpath "$(dirname "$0")/gc_quarantine.py")"
[[ -r $GC_ISOLATE && -x $PY ]]
work=$2
pin=$3
mode=${4:-run}
[[ $mode == run || $mode == preprocess || $mode == preview ]]
pipeline=d58bd52d67a9f4189d2ed9bc9399a30a9cdfd3bea9f003fc1e648b12f8447570
printf '%s  %s\n' "$pipeline" "$snapshot/pipeline.sha256" | sha256sum --strict -c -
if [[ $mode != preview ]]; then
    ((JOB_GIB >= 108 && JOB_CPUS >= 38))
    if [[ $mode == run ]]; then
        # The asynchronous monitor can still be opening the CSV when we start.
        deadline=$((SECONDS + 45))
        until [[ -s "$OUT/gpu.csv" ]] && grep -q "^20" "$OUT/gpu.csv"; do
            if ((SECONDS >= deadline)); then
                echo "No GPU utilization sample after 45 seconds" >&2
                exit 1
            fi
            sleep 1
        done
    fi
    "$PY" -B "$(dirname "$0")/gc_prepare.py" "$work" "$snapshot/roster.json" "$pin" --verify
fi
prefix=/t9k/mnt/joey/micromamba
export MAMBA_ROOT_PREFIX="$prefix"
export PATH="$prefix/envs/nextflow/bin:/t9k/mnt/joey/SHELL/.pixi/envs/micromamba/bin:/usr/bin:/bin:$PATH"
export HOME="$work/home" NXF_HOME="$work/nxf"
export NXF_PLUGINS_DIR="$NXF_HOME/plugins" NXF_CONDA_CACHEDIR="$work/envs"
export NXF_CONDA_USEMAMBA=true NXF_OFFLINE=true CONDA_OFFLINE=true
export NXF_OPTS="-Xmx5g -XX:ActiveProcessorCount=$JOB_CPUS"
export PYTHONNOUSERSITE=1
unset PYTHONPATH
mkdir -p "$HOME" "$NXF_PLUGINS_DIR" "$NXF_CONDA_CACHEDIR" "$work/driver"
# All links are private. Never modify the shared environment caches.
for f in /t9k/mnt/joey/nf_conda_envs/env-*; do
    [[ -d $f && -f $f/conda-meta/history ]] || continue
    link="$NXF_CONDA_CACHEDIR/${f##*/}"
    [[ -e $link ]] || ln -s "$f" "$link"
done
plugin=nf-schema-2.4.2
[[ -d $NXF_PLUGINS_DIR/$plugin ]] || ln -s "/t9k/mnt/joey/SHELL/.nextflow/plugins/$plugin" "$NXF_PLUGINS_DIR/$plugin"
[[ -d $NXF_PLUGINS_DIR/$plugin/lib ]]
cd "$work/driver"
df -h . /tmp
command -v java nextflow micromamba conda mamba parallel
java -version
nextflow -version
micromamba --version
caller="$work/launch/deepvariant/bin/deepsomatic/run_deepsomatic"
[[ -x $caller && -r $snapshot/pilot/main.nf ]]
printf '%s  %s\n' "$pin" "$work/launch/SHA256SUMS" | sha256sum --strict -c -
(cd "$work/launch" && sha256sum --quiet --strict -c SHA256SUMS)
sed 's/^6e60e1ad2e2318d6a70f1c90c75ec66d11540e671dc109cf2455e2698abab09a /c0a78282015f2812eb2d2dfa42aa6d61770048dda89c77690239bf91ec1ec364 /' "$snapshot/pipeline.sha256" >"$OUT/pilot.sha256"
(cd "$snapshot/pilot" && sha256sum --quiet --strict -c "$OUT/pilot.sha256")
"$caller" --version
capacity=$JOB_GIB
if ((JOB_GIB >= 108)); then capacity=$((JOB_GIB - 12)); fi
# Preserve 18 shards and bound GNU parallel independently of shard count.
parallelism=6
if ((JOB_GIB >= 240)); then parallelism=12; fi
cat >"$OUT/resources.config" <<EOF
executor {
    name = 'local'
    cpus = $((JOB_CPUS > 32 ? JOB_CPUS - 2 : JOB_CPUS))
    memory = $capacity.GB
}
process {
    withName: 'DEEPSOMATIC' {
        memory = $capacity.GB
        maxForks = 1
        beforeScript = 'export PARALLEL="--jobs $parallelism"; exec 2> >(sed -u "/env = /d" >&2)'
    }
    withName: 'MUTECT2_PAIRED' {
        cpus = 8
        memory = 24.GB
    }
}
EOF
opts=()
if [[ $mode == preview ]]; then
    opts=(-preview)
else
    if [[ -e .production ]]; then
        [[ $(<.production) == "$pin" ]]
        if [[ -s .nextflow/history ]]; then opts=(-resume); fi
    else
        printf '%s\n' "$pin" >.production
    fi
    if [[ $mode == preprocess ]]; then
        opts+=(--tools preprocessing --skip_tools multiqc)
    fi
fi
exec nextflow -log "$OUT/nextflow.log" run "$snapshot/pilot/main.nf" \
    -c "$snapshot/pilot/examples/seq2neo/seq2neo.shared.config" -c "$OUT/resources.config" \
    --input "$work/launch/samples.csv" --outdir "$work/isolate/output" \
    --deepsomatic_bin_path "$caller" -offline -with-conda -work-dir "$work/work" \
    -ansi-log false "${opts[@]}" >"$OUT/console.log" 2>&1
