#!/usr/bin/env bash
# Collect the demo's final artifacts and score them against the SEQC2 truth.
#
# Usage:
#   bash scripts/finalize_demo.sh [RUN_DIR] [OUT_DIR]
# Defaults: RUN_DIR=results/run, OUT_DIR=results/final

set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$HERE"

RUN_DIR="${1:-results/run}"
OUT_DIR="${2:-results/final}"
mkdir -p "$OUT_DIR"

TRUTH=reference/truth/SEQC2_truth_somatic.chr1_1M_1.5M.vcf.gz
HC_BED=reference/truth/High-Confidence_Regions.chr1_1M_1.5M.bed
FASTA=reference/chr1.fa

final_vcf=$(find "$RUN_DIR/rescue" -type f -name '*.final.vcf.gz' 2>/dev/null | sort | tail -n 1)
if [[ -z "$final_vcf" ]]; then
    echo "ERROR: no rescue *.final.vcf.gz under $RUN_DIR" >&2
    exit 1
fi
name=$(basename "$final_vcf" .vcf.gz)
cp -f "$final_vcf" "$OUT_DIR/${name}.vcf.gz"
cp -f "$final_vcf.tbi" "$OUT_DIR/${name}.vcf.gz.tbi"

bcftools view -i 'FILTER~"Somatic"' -Oz -o "$OUT_DIR/${name}.somatic_only.vcf.gz" "$final_vcf"
tabix -f -p vcf "$OUT_DIR/${name}.somatic_only.vcf.gz"

echo "== final rescue VCF: $final_vcf"
python3 scripts/compare_to_truth.py \
    --calls "$final_vcf" --truth "$TRUTH" --hc-bed "$HC_BED" --fasta "$FASTA" \
    --out "$OUT_DIR/comparison_final"

dna_vcf=$(find "$RUN_DIR/filtered" -type f -name 'SEQC2_DNA_T_vs_SEQC2_DNA_N.filtered.vcf.gz' 2>/dev/null | sort | tail -n 1)
if [[ -n "$dna_vcf" ]]; then
    echo "== DNA consensus VCF: $dna_vcf"
    python3 scripts/compare_to_truth.py \
        --calls "$dna_vcf" --truth "$TRUTH" --hc-bed "$HC_BED" --fasta "$FASTA" \
        --out "$OUT_DIR/comparison_dna"
fi

echo "== artifacts in $OUT_DIR"
ls -la "$OUT_DIR"
