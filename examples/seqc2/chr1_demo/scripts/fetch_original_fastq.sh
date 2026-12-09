#!/usr/bin/env bash
# Restore (or download) the original SEQC2 WES FASTQs for the demo's DNA pair.
#
# The full FASTQs are archived at the GIAB SEQC2 data root:
#   /t9k/mnt/WorkSpace/data/ngs/xuzhenyu/data/giab/data/seqc2/DNA_FASTQ
# If that archive is reachable the files are copied from it; otherwise they
# are downloaded from the ENA mirror of SRA (study SRP162370).  Either way
# every file is verified against the portal-published MD5s.
#
#   WES_LL_T_1 -> SRR7890850 (HCC1395 tumor)
#   WES_LL_N_1 -> SRR7890851 (HCC1395BL normal)
#
# Usage:
#   bash scripts/fetch_original_fastq.sh            # restore/download + verify
#   bash scripts/fetch_original_fastq.sh --dry-run  # print source and URLs

set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$HERE"

OUT=data/original_fastq
ARCHIVE="${SEQC2_DNA_FASTQ_ARCHIVE:-/t9k/mnt/WorkSpace/data/ngs/xuzhenyu/data/giab/data/seqc2/DNA_FASTQ}"

# run:md5_r1:md5_r2  (ENA filereport for SRP162370)
declare -A MD5_R1=(
    [SRR7890850]=40ad1990b670a07ac855236c63782585
    [SRR7890851]=872a47b05e8ebdc7cb7d2a6de4adedcd
)
declare -A MD5_R2=(
    [SRR7890850]=d849aae1df29aa8d78038ebd5ee07792
    [SRR7890851]=1240d5e5d402fbd192437cec09388c83
)
RUNS=(SRR7890850 SRR7890851)

url_for() {
    local run=$1 mate=$2
    local dir=${run:0:6}
    local sub="00${run: -1}"   # ENA layout: /fastq/<SRRxxx>/00<last digit>/<run>/
    printf 'https://ftp.sra.ebi.ac.uk/vol1/fastq/%s/%s/%s/%s_%s.fastq.gz\n' \
        "$dir" "$sub" "$run" "$run" "$mate"
}

if [[ "${1:-}" == "--dry-run" ]]; then
    if [[ -d "$ARCHIVE" ]]; then
        echo "# restore from GIAB archive: $ARCHIVE"
    else
        echo "# archive absent; download from ENA:"
    fi
    for run in "${RUNS[@]}"; do
        url_for "$run" 1
        url_for "$run" 2
    done
    exit 0
fi

if [[ -d "$ARCHIVE" ]]; then
    echo "Restoring original FASTQs from GIAB archive: $ARCHIVE"
    mkdir -p "$OUT"
    for run in "${RUNS[@]}"; do
        for mate in 1 2; do
            rsync -a --info=progress2 "$ARCHIVE/${run}/${run}_${mate}.fastq.gz" "$OUT/${run}_${mate}.fastq.gz"
        done
    done
else
    mkdir -p "$OUT"
    urls=()
    for run in "${RUNS[@]}"; do
        for mate in 1 2; do
            urls+=("$(url_for "$run" "$mate")")
        done
    done

    printf '%s\n' "${urls[@]}" > "$OUT/urls.txt"
    aria2c -c -x 8 -s 8 -j 4 --file-allocation=none --summary-interval=60 \
        -d "$OUT" -i "$OUT/urls.txt"
fi

for run in "${RUNS[@]}"; do
    for mate in 1 2; do
        file="$OUT/${run}_${mate}.fastq.gz"
        if [[ $mate -eq 1 ]]; then expected=${MD5_R1[$run]}; else expected=${MD5_R2[$run]}; fi
        actual=$(md5sum "$file" | cut -d' ' -f1)
        if [[ "$actual" != "$expected" ]]; then
            echo "ERROR: md5 mismatch for $file: $actual != $expected" >&2
            exit 1
        fi
        echo "OK $file $actual"
    done
done
