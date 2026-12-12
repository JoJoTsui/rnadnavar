#!/usr/bin/env bash
# Optional RNA prefix screen for the two nominated donors while WES compute is busy.
set -euo pipefail
umask 077
scripts=$(dirname "$0")
roster=$1
work=$2
pin=$3
index=$4
index_dir=$(dirname "$index")
shift 4
((JOB_CPUS >= 4 && JOB_GIB >= 12))
align=/t9k/mnt/joey/nf_conda_envs/env-05c881fa6281f648d6f8ddeb7449faee/bin/hisat2
"$PY" -B "$scripts/gc_prepare.py" "$work" "$roster" "$pin" --verify
"$align" --version
samtools --version
cd "$OUT"
sha256sum "$align" "$align-align-s" "$index".{1..8}.ht2 "$index_dir/genes.splice_sites.txt" "$work/launch/samples.csv" >sources.sha256
for sample in GC01RT GC02RT; do
    IFS=, read -r patient status name lane r1 r2 < <(awk -F, -v s="$sample" '$3==s' "$work/launch/samples.csv")
    [[ ${patient}RT == "$sample" && $status == 2 && $lane == LX && $name == "$sample" ]]
    "$align" -p "$((JOB_CPUS - 2))" -u 12000000 --new-summary --seed 0 \
        --known-splicesite-infile "$index_dir/genes.splice_sites.txt" \
        --rg-id "$sample" --rg "SM:$sample" -x "$index" -1 "$r1" -2 "$r2" \
        --summary-file "$sample.summary" |
        samtools view -u -e 'rname == "chr2"' - |
        samtools sort -m 1G -o "$sample.chr2.bam" -
    samtools index "$sample.chr2.bam"
    samtools quickcheck "$sample.chr2.bam"
done
"$PY" -B "$scripts/gc_panel.py" --roster "$roster" --rna-screen "$work" --out "$OUT/panel" "$@"
