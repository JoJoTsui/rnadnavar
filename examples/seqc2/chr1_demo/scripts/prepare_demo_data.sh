#!/usr/bin/env bash
# Regenerate every asset used by the SEQC2 chr1 demo.
#
# The demo keeps only chr1:1,000,000-1,500,000 from the SEQC2 reference
# material, so all inputs are small and the pipeline run finishes in minutes
# rather than the days the full WES benchmark takes.
#
# Sources (all read-only):
#   DNA FASTQ (SRA)   SRP162370 via ENA: SRR7890850 (tumor), SRR7890851 (normal)
#   DNA WES BAMs      /t9k/mnt/WorkSpace/data/ngs/xuzhenyu/data/giab/data/seqc2/WES
#   RNA FASTQ         /t9k/mnt/WorkSpace/data/ngs/xuzhenyu/data/giab/data/seqc2/RNA
#   Truth VCF + BED   /t9k/mnt/WorkSpace/data/ngs/xuzhenyu/data/giab/data/seqc2/truth
#   GRCh38 FASTA      /t9k/mnt/WorkSpace/data/ngs/xuzhenyu/bio_db/references/Homo_sapiens/GATK/GRCh38
#   GATK bundle       /t9k/mnt/WorkSpace/data/ngs/xuzhenyu/bio_db/references/Homo_sapiens/GATK/GRCh38/Annotation/GATKBundle
#   gnomAD / COSMIC / REDIportal under /t9k/mnt/WorkSpace/data/ngs/xuzhenyu/bio_db
#
# Usage:
#   bash scripts/prepare_demo_data.sh            # skip steps whose outputs exist
#   bash scripts/prepare_demo_data.sh --force    # rebuild everything
#
# Rebuilds are deterministic given the same source files; the FASTQ extraction
# keeps the original read names and qualities from the SEQC2 data.

set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$HERE"

FORCE=0
[[ "${1:-}" == "--force" ]] && FORCE=1

mkdir -p reference/bwa reference/star reference/truth reference/intervals \
         reference/annotation/gnomad data/fastq

REGION="chr1:1000000-1500000"
REG_START=1000000
REG_END=1500000
RNA_RUN="${RNA_RUN:-SRR9134727}"

REF_ROOT=/t9k/mnt/WorkSpace/data/ngs/xuzhenyu/bio_db/references/Homo_sapiens/GATK/GRCh38
FASTA_SRC="$REF_ROOT/Sequence/WholeGenomeFasta/Homo_sapiens_assembly38.fasta"
GATK_BUNDLE="$REF_ROOT/Annotation/GATKBundle"
GTF_SRC=/t9k/mnt/WorkSpace/data/ngs/xuzhenyu/bio_db/references/Homo_sapiens/NCBI/GRCh38/Annotation/Genes.gencode/genes.gtf

SEQC2=/t9k/mnt/WorkSpace/data/ngs/xuzhenyu/data/giab/data/seqc2
# Same DNA pair as the original FASTQ runs (SRR7890850 tumor / SRR7890851 normal).
DNA_T="$SEQC2/WES/WES_LL_T_1.bwa.dedup.bam"
DNA_N="$SEQC2/WES/WES_LL_N_1.bwa.dedup.bam"
RNA_1="$SEQC2/RNA/$RNA_RUN/${RNA_RUN}_1.fastq.gz"
RNA_2="$SEQC2/RNA/$RNA_RUN/${RNA_RUN}_2.fastq.gz"
TRUTH="$SEQC2/truth"

# bwa/STAR live in the same micromamba env the pipeline uses for its conda jobs.
TOOL_BIN=/t9k/mnt/joey/micromamba/envs/nextflow/bin
export PATH="$TOOL_BIN:$PATH"

need() { [[ $FORCE -eq 1 || ! -e "$1" ]]; }
log()  { printf '[prepare] %s\n' "$*"; }

# ── 1. chr1 reference ────────────────────────────────────────────────────────
if need reference/chr1.fa; then
    log "extracting chr1 FASTA"
    samtools faidx "$FASTA_SRC" chr1 > reference/chr1.fa
    samtools faidx reference/chr1.fa
    samtools dict reference/chr1.fa -o reference/chr1.dict
fi
[[ -e reference/chr1.fa.fai ]] || samtools faidx reference/chr1.fa
[[ -e reference/chr1.dict ]] || samtools dict reference/chr1.fa -o reference/chr1.dict

if need reference/genes.chr1.gtf; then
    log "subsetting GTF to chr1"
    awk -F'\t' '$1=="chr1"' "$GTF_SRC" > reference/genes.chr1.gtf
fi

if need reference/bwa/chr1.sa; then
    log "building BWA index"
    bwa index -p reference/bwa/chr1 reference/chr1.fa
fi

if need reference/star/SA; then
    log "building STAR index (chr1, 76 bp reads)"
    STAR --runMode genomeGenerate --runThreadN 12 \
        --genomeDir reference/star \
        --genomeFastaFiles reference/chr1.fa \
        --sjdbGTFfile reference/genes.chr1.gtf \
        --sjdbOverhang 75 \
        --genomeSAindexNbases 12
fi

# ── 2. Annotation resources, subset to the demo interval ────────────────────
subset_vcf() {
    local src=$1 out=$2
    if need "$out"; then
        log "subsetting $(basename "$src")"
        bcftools view -r "$REGION" -Oz -o "$out" "$src"
        tabix -f -p vcf "$out"
    fi
}
ANN=reference/annotation
mkdir -p "$ANN/gnomad"
subset_vcf "$GATK_BUNDLE/dbsnp_146.hg38.vcf.gz"                 "$ANN/dbsnp_146.chr1_1M_1.5M.vcf.gz"
subset_vcf "$GATK_BUNDLE/1000g_pon.hg38.vcf.gz"                 "$ANN/1000g_pon.chr1_1M_1.5M.vcf.gz"
subset_vcf "$GATK_BUNDLE/af-only-gnomad.hg38.vcf.gz"            "$ANN/af-only-gnomad.chr1_1M_1.5M.vcf.gz"
subset_vcf /t9k/mnt/WorkSpace/data/ngs/xuzhenyu/bio_db/COSMIC/ucsc_chr_cosmic_GenomeScreensMutant_Normal_v103_GRCh38.vcf.gz \
           "$ANN/cosmic.chr1_1M_1.5M.vcf.gz"
subset_vcf /t9k/mnt/WorkSpace/data/ngs/xuzhenyu/bio_db/rna_editing/REDIportal/REDIportal_hg38_v3.vcf.gz \
           "$ANN/rediportal.chr1_1M_1.5M.vcf.gz"
subset_vcf /t9k/mnt/WorkSpace/data/ngs/xuzhenyu/bio_db/gnomAD/exomes/gnomad.exomes.v4.1.sites.chr1.vcf.bgz \
           "$ANN/gnomad/gnomad.exomes.v4.1.sites.chr1.region.vcf.gz"

# ── 3. Truth set and intervals ───────────────────────────────────────────────
mkdir -p reference/truth reference/intervals
printf 'chr1\t%s\t%s\n' "$REG_START" "$REG_END" > reference/intervals/chr1_1M_1.5M.bed

if need reference/truth/SEQC2_truth_sSNV.chr1_1M_1.5M.vcf.gz; then
    log "subsetting truth SNVs"
    bcftools view -r "$REGION" -Oz -o reference/truth/SEQC2_truth_sSNV.chr1_1M_1.5M.vcf.gz \
        "$TRUTH/high-confidence_sSNV_in_HC_regions_v1.2.1.vcf.gz"
    tabix -f -p vcf reference/truth/SEQC2_truth_sSNV.chr1_1M_1.5M.vcf.gz
fi
if need reference/truth/SEQC2_truth_sINDEL.chr1_1M_1.5M.vcf.gz; then
    log "subsetting truth indels"
    bcftools view -r "$REGION" -Oz -o reference/truth/SEQC2_truth_sINDEL.chr1_1M_1.5M.vcf.gz \
        "$TRUTH/high-confidence_sINDEL_in_HC_regions_v1.2.1.vcf.gz"
    tabix -f -p vcf reference/truth/SEQC2_truth_sINDEL.chr1_1M_1.5M.vcf.gz
fi
if need reference/truth/SEQC2_truth_somatic.chr1_1M_1.5M.vcf.gz; then
    log "concatenating truth VCF"
    bcftools concat -a -Oz -o reference/truth/SEQC2_truth_somatic.chr1_1M_1.5M.vcf.gz \
        reference/truth/SEQC2_truth_sSNV.chr1_1M_1.5M.vcf.gz \
        reference/truth/SEQC2_truth_sINDEL.chr1_1M_1.5M.vcf.gz
    tabix -f -p vcf reference/truth/SEQC2_truth_somatic.chr1_1M_1.5M.vcf.gz
fi
if need reference/truth/High-Confidence_Regions.chr1_1M_1.5M.bed; then
    bedtools intersect -a "$TRUTH/High-Confidence_Regions_v1.2.bed" \
        -b reference/intervals/chr1_1M_1.5M.bed \
        > reference/truth/High-Confidence_Regions.chr1_1M_1.5M.bed
fi

# ── 4. DNA FASTQ: original SRA reads for the demo interval ─────────────────
# Default (DNA_SOURCE=fastq): align the original SEQC2 FASTQs (SRP162370) to
# chr1 and keep the pairs that overlap the interval.  Headers, sequences and
# qualities stay exactly as submitted; only the interval subset is taken.
# DNA_SOURCE=bam falls back to extracting the same interval reads from the
# consortium BAM when the original FASTQs are not staged.
DNA_SOURCE="${DNA_SOURCE:-fastq}"
mkdir -p data/fastq

extract_dna_bam() {
    local bam=$1 tag=$2
    if need "data/fastq/SEQC2_DNA_${tag}_R1.fastq.gz" || need "data/fastq/SEQC2_DNA_${tag}_R2.fastq.gz"; then
        log "extracting DNA $tag reads from $(basename "$bam")"
        samtools view -@ 6 -bh -F 0x904 "$bam" "$REGION" \
            | samtools sort -n -@ 4 -m 1G -T "/tmp/opencode/dna_${tag}.namesort" - \
            | samtools fastq -@ 4 -n \
                -1 "data/fastq/SEQC2_DNA_${tag}_R1.fastq.gz" \
                -2 "data/fastq/SEQC2_DNA_${tag}_R2.fastq.gz" \
                -0 /dev/null -s /dev/null
    fi
}

filter_dna_fastq() {
    local tag=$1 r1=$2 r2=$3
    local out1="data/fastq/SEQC2_DNA_${tag}_R1.fastq.gz"
    local out2="data/fastq/SEQC2_DNA_${tag}_R2.fastq.gz"
    if need "$out1" || need "$out2"; then
        local tmp
        for src in "$r1" "$r2"; do
            [[ -s "$src" ]] || { echo "ERROR: missing $src; run scripts/fetch_original_fastq.sh first (or set DNA_SOURCE=bam)" >&2; exit 1; }
        done
        tmp=$(mktemp -d "/tmp/opencode/dna_${tag}.XXXXXX")
        log "aligning original DNA $tag FASTQ to chr1 and selecting $REGION"
        bwa mem -t "${DNA_ALIGN_THREADS:-16}" reference/bwa/chr1 "$r1" "$r2" 2> "$tmp/bwa.log" \
            | samtools view -h -q 20 -F 0x904 - \
            | awk -v s="$REG_START" -v e="$REG_END" '
                /^@/ { next }
                $3 == "chr1" && $4 + 0 <= e && $4 + length($10) >= s { print $1 }' \
            | sort -u > "$tmp/names.txt"
        local want
        want=$(wc -l < "$tmp/names.txt")
        log "  $want read names selected; filtering original FASTQs"
        for mate in 1 2; do
            local src out
            if [[ $mate -eq 1 ]]; then src=$r1; out=$out1; else src=$r2; out=$out2; fi
            zcat "$src" | awk -v keepfile="$tmp/names.txt" '
                BEGIN { while ((getline l < keepfile) > 0) keep[l] = 1 }
                NR % 4 == 1 { name = substr($1, 2); ok = (name in keep) }
                ok { print }
            ' | gzip -1 > "$out"
            local got
            got=$(( $(zcat "$out" | wc -l) / 4 ))
            if [[ $got -ne $want ]]; then
                echo "ERROR: $out has $got reads, expected $want selected names" >&2
                exit 1
            fi
        done
        rm -rf "$tmp"
    fi
}

if [[ "$DNA_SOURCE" == "bam" ]]; then
    extract_dna_bam "$DNA_N" N
    extract_dna_bam "$DNA_T" T
else
    filter_dna_fastq N data/original_fastq/SRR7890851_1.fastq.gz data/original_fastq/SRR7890851_2.fastq.gz
    filter_dna_fastq T data/original_fastq/SRR7890850_1.fastq.gz data/original_fastq/SRR7890850_2.fastq.gz
fi

# ── 5. RNA FASTQ: align a subset once, keep the demo interval reads ─────────
# hisat2 is used only for this selection step (splice-aware and fast to
# start).  RNA_MAX_PAIRS bounds the preparation time; the kept reads are
# original reads from the SEQC2 FASTQ, not realigned or trimmed.
RNA_MAX_PAIRS="${RNA_MAX_PAIRS:-4000000}"
if need data/fastq/SEQC2_RNA_T_R1.fastq.gz || need data/fastq/SEQC2_RNA_T_R2.fastq.gz; then
    log "selecting RNA reads in $REGION from $RNA_RUN (first $RNA_MAX_PAIRS pairs)"
    TMP=$(mktemp -d /tmp/opencode/rna_sel.XXXXXX)
    # head closes the pipe early; zcat then exits with SIGPIPE (141), which
    # pipefail would turn into a script failure.  Keep the bounded files and
    # verify their length explicitly instead.
    zcat "$RNA_1" | head -n $((RNA_MAX_PAIRS * 4)) > "$TMP/r1.fq" || true
    zcat "$RNA_2" | head -n $((RNA_MAX_PAIRS * 4)) > "$TMP/r2.fq" || true
    if [[ $(wc -l < "$TMP/r1.fq") -ne $((RNA_MAX_PAIRS * 4)) || $(wc -l < "$TMP/r2.fq") -ne $((RNA_MAX_PAIRS * 4)) ]]; then
        echo "ERROR: RNA subset is shorter than $RNA_MAX_PAIRS pairs" >&2
        exit 1
    fi
    hisat2 -p 24 -x /t9k/mnt/WorkSpace/data/ngs/xuzhenyu/bio_db/hisat2/Homo_sapiens_assembly38 \
        -1 "$TMP/r1.fq" -2 "$TMP/r2.fq" 2> "$TMP/hisat2.log" \
        | samtools view -@ 4 -b - | samtools sort -@ 8 -m 2G -o "$TMP/rna.bam" -
    samtools index "$TMP/rna.bam"
    samtools view -@ 6 -bh -F 0x904 "$TMP/rna.bam" "$REGION" \
        | samtools sort -n -@ 4 -m 1G -T "$TMP/namesort" - \
        | samtools fastq -@ 4 -n \
            -1 data/fastq/SEQC2_RNA_T_R1.fastq.gz \
            -2 data/fastq/SEQC2_RNA_T_R2.fastq.gz \
            -0 /dev/null -s /dev/null
    rm -rf "$TMP"
fi

log "done"
for f in data/fastq/*.fastq.gz; do
    printf '  %-40s %10s reads\n' "$f" "$(( $(zcat "$f" | wc -l) / 4 ))"
done
