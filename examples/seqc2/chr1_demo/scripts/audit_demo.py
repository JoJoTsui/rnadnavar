#!/usr/bin/env python3
"""Audit the SEQC2 chr1 demo assets and report missing information.

Checks that every file the demo config/samplesheet/scripts refer to is
present and usable (indexed, non-empty, coordinates consistent), and lists
known gaps that are external to the checkout (model checkpoint, truth
content, RNA depth).  Stdlib only; external tools are optional.

Usage:
    python3 scripts/audit_demo.py [--out results/final/demo_audit.txt]

Exit status is 1 when a required demo asset is missing or inconsistent, 0
otherwise (warnings do not fail the audit).
"""

import argparse
import gzip
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
REGION_START, REGION_END = 1000000, 1500000
CHECKPOINT = Path(
    "/t9k/mnt/WorkSpace/data/ngs/zhanlingmin/EvoSomatic_Pileup/results/"
    "formal_3sample_alignment_genome_evo_candidate_stats_pileup_a100/"
    "phase3_v3/phase3_v3_best.pt"
)

results = []


def check(status, name, detail=""):
    results.append((status, name, detail))


def exists(path):
    return Path(path).exists() and Path(path).stat().st_size > 0


def gz_lines(path):
    with gzip.open(path, "rt") as handle:
        return sum(1 for _ in handle)


def gz_ok(path):
    try:
        with gzip.open(path, "rt") as handle:
            while handle.read(1 << 20):
                pass
        return True
    except OSError:
        return False


def first_record_id(path):
    with gzip.open(path, "rt") as handle:
        header = handle.readline()
    return re.sub(r"/[12]$", "", header.split()[0].lstrip("@")) if header else None


def vcf_count(path):
    out = subprocess.run(["bcftools", "view", "-H", str(path)],
                         check=False, capture_output=True, text=True)
    if out.returncode != 0:
        return None
    return len(out.stdout.splitlines())


def audit_samplesheet():
    sheet = ROOT / "csv/demo_samplesheet.csv"
    if not sheet.exists():
        check("MISSING", "samplesheet", str(sheet))
        return
    rows = [line.strip().split(",") for line in sheet.read_text().splitlines() if line.strip()]
    header, rows = rows[0], rows[1:]
    idx = {name: i for i, name in enumerate(header)}
    statuses = set()
    for row in rows:
        sample = row[idx["sample"]]
        statuses.add(int(row[idx["status"]]))
        r1, r2 = row[idx["fastq_1"]], row[idx["fastq_2"]]
        p1, p2 = ROOT / r1, ROOT / r2
        for mate, path in (("R1", p1), ("R2", p2)):
            if not exists(path):
                check("MISSING", f"{sample} {mate}", str(path))
                continue
            if not gz_ok(path):
                check("MISSING", f"{sample} {mate}", f"not a valid gzip: {path}")
                continue
            n = gz_lines(path) // 4
            check("OK", f"{sample} {mate}", f"{n} reads, {path.stat().st_size} bytes")
        if exists(p1) and exists(p2):
            n1, n2 = gz_lines(p1) // 4, gz_lines(p2) // 4
            if n1 != n2:
                check("MISSING", f"{sample} pairing", f"R1 {n1} reads != R2 {n2}")
            elif first_record_id(p1) != first_record_id(p2):
                check("MISSING", f"{sample} pairing", "first read names differ")
            else:
                check("OK", f"{sample} pairing", f"{n1} pairs, first={first_record_id(p1)}")
    for status in (0, 1, 2):
        check("OK" if status in statuses else "MISSING", f"status {status} present",
              "normal/tumor/RNA" if status in statuses else "samplesheet lacks this role")


def audit_reference():
    fa = ROOT / "reference/chr1.fa"
    fai = ROOT / "reference/chr1.fa.fai"
    dic = ROOT / "reference/chr1.dict"
    for path in (fa, fai, dic):
        check("OK" if exists(path) else "MISSING", f"reference {path.name}", str(path))
    if exists(fai):
        fields = fai.read_text().split("\t")
        length = int(fields[1])
        check("OK" if length >= REGION_END else "MISSING", "chr1 length", str(length))
        if exists(dic):
            dict_len = re.search(r"LN:(\d+)", dic.read_text())
            if dict_len and int(dict_len.group(1)) != length:
                check("MISSING", "dict/fai length", f"{dict_len.group(1)} != {length}")
            else:
                check("OK", "dict/fai length", "consistent")
    bwa = ROOT / "reference/bwa/chr1.sa"
    check("OK" if exists(bwa) else "MISSING", "BWA index", str(bwa))
    star = ROOT / "reference/star/SA"
    check("OK" if exists(star) else "MISSING", "STAR index", str(star))
    gtf = ROOT / "reference/genes.chr1.gtf"
    check("OK" if exists(gtf) else "MISSING", "chr1 GTF", str(gtf))
    interval = ROOT / "reference/intervals/chr1_1M_1.5M.bed"
    if exists(interval):
        c, s, e = interval.read_text().split()
        ok = c == "chr1" and int(s) == REGION_START and int(e) == REGION_END
        check("OK" if ok else "MISSING", "interval BED", interval.read_text().strip())
    else:
        check("MISSING", "interval BED", str(interval))


def audit_annotation():
    vcfs = [
        "reference/annotation/dbsnp_146.chr1_1M_1.5M.vcf.gz",
        "reference/annotation/1000g_pon.chr1_1M_1.5M.vcf.gz",
        "reference/annotation/af-only-gnomad.chr1_1M_1.5M.vcf.gz",
        "reference/annotation/cosmic.chr1_1M_1.5M.vcf.gz",
        "reference/annotation/rediportal.chr1_1M_1.5M.vcf.gz",
        "reference/annotation/gnomad/gnomad.exomes.v4.1.sites.chr1.region.vcf.gz",
    ]
    for rel in vcfs:
        path = ROOT / rel
        tbi = Path(str(path) + ".tbi")
        if not exists(path):
            check("MISSING", f"annotation {path.name}", str(path))
            continue
        n = vcf_count(path)
        if n is None or n == 0:
            check("MISSING", f"annotation {path.name}", "not readable or empty")
        else:
            check("OK", f"annotation {path.name}", f"{n} records")
        if not exists(tbi):
            check("MISSING", f"annotation index {tbi.name}", str(tbi))


def audit_truth():
    fa = ROOT / "reference/chr1.fa"
    truth = ROOT / "reference/truth/SEQC2_truth_somatic.chr1_1M_1.5M.vcf.gz"
    if not exists(truth):
        check("MISSING", "truth VCF", str(truth))
        return
    n = vcf_count(truth) or 0
    check("OK" if n else "MISSING", "truth VCF", f"{n} records in {REGION_START}-{REGION_END}")
    if not exists(Path(str(truth) + ".tbi")):
        check("MISSING", "truth VCF index", f"{truth}.tbi")
    # confirm every truth REF allele matches the demo FASTA
    out = subprocess.run(["bcftools", "query", "-f", "%CHROM\t%POS\t%REF\t%ALT\n", str(truth)],
                         check=False, capture_output=True, text=True).stdout
    mismatches = []
    for line in out.splitlines():
        chrom, pos, ref, _alt = line.split("\t")
        seq = subprocess.run(["samtools", "faidx", str(fa), f"{chrom}:{pos}-{int(pos)+len(ref)-1}"],
                             check=False, capture_output=True, text=True).stdout.splitlines()[-1].upper()
        if seq != ref:
            mismatches.append(f"{chrom}:{pos} truth={ref} fasta={seq}")
    check("OK" if not mismatches else "MISSING", "truth REF vs FASTA",
          "all match" if not mismatches else "; ".join(mismatches))
    types = {"snv": 0, "indel": 0}
    for line in out.splitlines():
        _, _, ref, alt = line.split("\t")
        types["snv" if len(ref) == 1 and len(alt) == 1 else "indel"] += 1
    if types["indel"] == 0:
        check("WARN", "truth indel content", "0 indels in this window; indel metrics undefined")
    hc = ROOT / "reference/truth/High-Confidence_Regions.chr1_1M_1.5M.bed"
    check("OK" if exists(hc) else "MISSING", "HC regions BED", str(hc))


def audit_config():
    config = (ROOT / "config/demo.config").read_text()
    refs = sorted(set(re.findall(r"\$\{demoDir\}/([^\"\s]+)", config)))
    for rel in refs:
        path = ROOT / rel
        check("OK" if path.exists() else "MISSING", f"config path {rel}", str(path))
    shim = ROOT / "tools/deepsomatic/run_deepsomatic"
    check("OK" if exists(shim) else "MISSING", "DeepSomatic shim", str(shim))


def audit_results():
    finals = sorted((ROOT / "results/final").glob("*.final.vcf.gz"))
    if not finals:
        check("MISSING", "final VCF", "results/final/*.final.vcf.gz")
    else:
        final = finals[-1]
        n = vcf_count(final)
        check("OK" if n else "MISSING", "final VCF", f"{n} records, {final.name}")
        somatic = subprocess.run(["bcftools", "view", "-H", "-i", 'FILTER~"Somatic"', str(final)],
                                 check=False, capture_output=True, text=True).stdout.splitlines()
        check("OK" if somatic else "WARN", "final Somatic records", str(len(somatic)))
    for rel in ("results/final/comparison_final/comparison.json",
                "results/run/pipeline_info"):
        path = ROOT / rel
        check("OK" if path.exists() else "MISSING", f"result {rel}", str(path))


def audit_known_gaps():
    if CHECKPOINT.exists():
        check("OK", "EvoSomatic checkpoint", str(CHECKPOINT))
    else:
        check("WARN", "EvoSomatic checkpoint",
              f"absent: {CHECKPOINT} (model inference cannot run)")
    rna = ROOT / "data/fastq/SEQC2_RNA_T_R1.fastq.gz"
    if exists(rna):
        n = gz_lines(rna) // 4
        check("WARN" if n < 100000 else "OK", "RNA demo depth",
              f"{n} pairs selected from a bounded read subset")
    originals = list((ROOT / "data/original_fastq").glob("SRR*.fastq.gz"))
    if originals:
        check("OK", "DNA FASTQs staged in demo", f"{len(originals)}/4 in data/original_fastq")
    archive = Path("/t9k/mnt/WorkSpace/data/ngs/xuzhenyu/data/giab/data/seqc2/DNA_FASTQ")
    archived = list(archive.glob("SRR*/*.fastq.gz"))
    check("OK" if len(archived) == 4 else "MISSING", "archived DNA FASTQs",
          f"{len(archived)}/4 in {archive}")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", default=None, help="also write the report to this file")
    args = ap.parse_args()

    audit_samplesheet()
    audit_reference()
    audit_annotation()
    audit_truth()
    audit_config()
    audit_results()
    audit_known_gaps()

    lines = []
    for status, name, detail in results:
        lines.append(f"[{status:7s}] {name}" + (f"  --  {detail}" if detail else ""))
    counts = {s: sum(1 for r in results if r[0] == s) for s in ("OK", "WARN", "MISSING")}
    lines.append("")
    lines.append("summary: " + ", ".join(f"{k}={v}" for k, v in counts.items()))
    report = "\n".join(lines)
    print(report)
    if args.out:
        out = Path(args.out)
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_text(report + "\n")
        print(f"\nwritten to {out}", file=sys.stderr)
    return 1 if counts["MISSING"] else 0


if __name__ == "__main__":
    sys.exit(main())
