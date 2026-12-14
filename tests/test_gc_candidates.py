"""Exercise the pilot handoff and, with the pinned archive, the original v4 commands."""

import gzip
import importlib
import json
import os
import shutil
from pathlib import Path
from types import SimpleNamespace

import pysam
import pytest


@pytest.fixture
def stage(monkeypatch):
    monkeypatch.syspath_prepend(
        str(Path(__file__).parents[1] / "scripts/evosomatic_v41")
    )
    return importlib.import_module("gc_handoff")


def test_quarantine_all_copies_and_keep_distinct_alleles(stage, tmp_path):
    isolate = importlib.import_module("gc_quarantine")
    original = tmp_path / "source"
    original.mkdir()
    header = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
    a = "chr2\t2\t.\tA\tAT\t20\tPASS\t.\n"
    b = a.replace("AT", "AC")
    c = a.replace("20", "9")
    d = a.replace("chr2", "chr10")
    source = vcf(original / "sample.vcf", header + a + b + c + a + d)
    pin = stage.digest(source)
    dest = tmp_path / source.name
    result = isolate.split(source, dest)
    assert result["counts"] == {
        "records": 5,
        "retained": 2,
        "repeated": 1,
        "excluded": 3,
        "discordant": 1,
    }
    assert result["source"] == pin == stage.digest(source)
    assert dest.with_suffix(".quarantine.tsv").read_text() == a + c + a
    with gzip.open(dest, "rt") as f:
        assert f.read().endswith(header + b + d)
    pysam.tabix_index(str(dest), preset="vcf")
    with pysam.VariantFile(dest) as f:
        assert [r.alts for r in f.fetch("chr2")] == [("AC",)]
    with pytest.raises(ValueError, match="unsafe destination"):
        isolate.split(source, dest)


def test_quarantine_binds_both_rounds_and_reports_review_overlap(stage, tmp_path):
    isolate = importlib.import_module("gc_quarantine")
    labels = importlib.import_module("gc_labels")
    base = tmp_path / "isolate/output"
    trace = base / "pipeline_info/trace.txt"
    trace.parent.mkdir(parents=True)
    lines = ["hash\tname\tstatus\n"]
    header = (
        '##FILTER=<ID=Reference,Description="R">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
    )
    a = "chr2\t2\t.\tA\tAT\t20\tReference\t.\n"
    b = a.replace("AT", "AC")
    union = tmp_path / "review_union"
    union.mkdir()
    for s in labels.SAMPLES:
        vcf(union / f"{s}.unified.vcf", header + (a if s == "GC01" else b))
        for suffix, root in (("", base), ("_realign", base / "vcf_realignment")):
            token = f"99/{len(lines):06x}"
            task = tmp_path / "work" / (token + "ab")
            (task / "source").mkdir(parents=True)
            pair = f"{s}RT{suffix}_vs_{s}DN"
            lines.append(f"{token}\tN:BCFTOOLS_NORM ({pair})\tCACHED\n")
            target = root / "normalized/deepsomatic" / pair
            target.mkdir(parents=True)
            name = pair + ".deepsomatic.variants.dec.norm.vcf"
            src = vcf(task / "source" / name, header + a + a + b)
            dest = task / src.name
            isolate.split(src, dest)
            published = target / src.name
            shutil.copyfile(dest, published)
    trace.write_text("".join(lines))
    reports = stage.collect(tmp_path, trace, tmp_path / "quarantine")
    assert len(reports) == 4
    summary = labels.duplicate_overlap(tmp_path, reports, tmp_path)
    assert summary["GC01"] == {"unique_alleles": 1, "review_overlap": {"Reference": 1}}
    assert summary["GC02"]["review_overlap"] == {}
    published.write_bytes(b"\x00" * published.stat().st_size)
    with pytest.raises(ValueError, match="changed published"):
        stage.collect(tmp_path, trace, tmp_path / "tampered")


def test_recount_is_limited_to_training_snvs(stage):
    measure = importlib.import_module("gc_review").measure
    for chrom in ("chr1", "chr21", "chr22", "chrX"):
        assert measure((chrom, 1, "G", "A"), {}, None) == {
            "reason": "outside_training_chromosomes"
        }
    assert measure(("chr2", 3, "AA", "A"), {}, None) == {
        "reason": "requires_haplotype_review"
    }


def test_reject_dna_only_and_changed_mapped_sources(stage, tmp_path):
    people = ["GC01", "GC02"]
    checks = {
        k: {"matched": True, "comparisons": 37}
        for k in ("rna", "tumor", "original_normal")
    }
    screen = {
        "scope": "dna_only",
        "passed": True,
        "roster": stage.ROSTER,
        "reference": stage.REFERENCE,
        "panel": stage.PANEL,
        "base": stage.DATASET,
        "controls": 36,
        "control_identity": True,
        "files": {},
        "checks": dict.fromkeys(people, checks),
    }
    with pytest.raises(ValueError, match="unverified"):
        stage.checked_rows(tmp_path, people, screen)
    screen["scope"] = "matched_triplet"
    for sample in people:
        row = stage.sources(tmp_path, sample)
        for field, value in row.items():
            if field in ("sample_id", "base_output_dir"):
                continue
            path = Path(value)
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(value)
        screen["files"][sample] = {
            "sources": {
                a: stage.digest(stage.mapped(tmp_path, sample, a)) for a in stage.SUFFIX
            }
        }
    result = stage.checked_rows(tmp_path, people, screen)
    assert len(result) == 2
    assert "GC02RT_realign_vs_GC02DN" in result[1]["caller_rna_mutect2"]
    assert "GC01DT_vs_GC01DN" in result[0]["caller_dna_strelka"]
    stage.mapped(tmp_path, "GC01", "rna").write_text("tampered")
    with pytest.raises(ValueError, match="alignment changed"):
        stage.checked_rows(tmp_path, people, screen)


def test_g7_recount_limits_changes_to_block_starts(stage):
    recount = importlib.import_module("gc_recount")
    keys = [
        ((chrom, pos, "A", "T"), "Reference")
        for chrom, pos in [("chr1", 1), ("chr2", 8), ("chr2", 100007), ("chr2", 100008)]
    ]
    old = dict.fromkeys(keys, (0, 0, 0, 0))
    new = dict.fromkeys(keys, (2, 0, 2, 0))
    new[keys[2]] = old[keys[2]]
    result = recount.compare(old, new, set(old))
    assert result["all"]["newly_excluded_snv"] == 3
    assert result["train"]["newly_excluded_snv"] == 2
    new[keys[2]] = (1, 0, 1, 0)
    with pytest.raises(ValueError, match="away from block start"):
        recount.compare(old, new, set(old))


def vcf(path, content):
    path.write_text(
        "##fileformat=VCFv4.2\n##contig=<ID=chr2,length=100>\n"
        "##contig=<ID=chr10,length=100>\n" + content
    )
    target = Path(pysam.tabix_index(str(path), preset="vcf", keep_original=True))
    return target


@pytest.mark.skipif(not shutil.which("bcftools"), reason="needs bcftools query")
def test_primary_keeps_labels_and_excludes_unresolved_and_vetoed(stage, tmp_path):
    pytest.importorskip("pyarrow")
    labels = importlib.import_module("gc_labels")
    info = "THREE_CLASS_POLICY=separated_three_class_v2"
    source = vcf(
        tmp_path / "primary.vcf",
        '##INFO=<ID=THREE_CLASS_POLICY,Number=1,Type=String,Description="policy">\n'
        '##INFO=<ID=DNA_VERIFICATION,Number=1,Type=String,Description="verification">\n'
        '##FILTER=<ID=Germline,Description="G">\n'
        '##FILTER=<ID=Somatic,Description="S">\n##FILTER=<ID=Reference,Description="R">\n'
        '##FILTER=<ID=NoConsensus,Description="unresolved">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        f"chr2\t1\t.\tA\tT\t.\tSomatic\t{info}\n"
        f"chr2\t3\t.\tA\tC\t.\tReference\t{info}\n"
        f"chr2\t5\t.\tA\tC\t.\tNoConsensus\t{info}\n"
        f"chr2\t6\t.\tA\tC\t.\tSomatic\t{info};DNA_VERIFICATION=rejected\n",
    )
    check = {
        "final": source,
        "sha256": stage.digest(source),
        "records": 4,
        "counts": {"Somatic": 2, "Reference": 1, "NoConsensus": 1},
    }
    stats = labels.primary("GC01", check, tmp_path)
    assert stats["kept"] == {"Somatic": 1, "Reference": 1}
    assert stats["unresolved"] == 1 and stats["excluded"] == {
        "dna_verification_conflict": 1
    }
    with pysam.VariantFile(tmp_path / "GC01.review.vcf.gz") as f:
        assert [(r.pos, list(r.filter), r.info["TRAINING_ELIGIBLE"]) for r in f] == [
            (1, ["Somatic"], "NO"),
            (3, ["Reference"], "NO"),
        ]


def alignment(path, reads):
    header = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": "chr2", "LN": 100}, {"SN": "chr10", "LN": 100}],
    }
    with pysam.AlignmentFile(path, "wb", header=header) as f:
        for name in reads:
            r = pysam.AlignedSegment()
            r.query_name = name
            r.query_sequence = "AAAAATAAAA"
            r.flag = 0
            r.reference_id = 0
            r.reference_start = 0
            r.mapping_quality = 60
            r.cigarstring = "10M"
            r.query_qualities = pysam.qualitystring_to_array("I" * 10)
            f.write(r)
    pysam.index(str(path))
    return str(path)


@pytest.mark.skipif(
    "GC_ARCHIVE" not in os.environ, reason="requires six pinned v4 components"
)
def test_archived_supplement_through_indexed_union(stage, tmp_path, monkeypatch):
    monkeypatch.setenv("JOB_CPUS", "1")
    labels = importlib.import_module("gc_labels")
    fasta = tmp_path / "ref.fa"
    fasta.write_text(">chr2\n" + "A" * 100 + "\n>chr10\n" + "A" * 100 + "\n")
    pysam.faidx(str(fasta))
    out = tmp_path / "review"
    (out / "main").mkdir(parents=True)
    rows = []
    for sample in labels.SAMPLES:
        vcf(
            out / "main" / (sample + ".review.vcf"),
            '##FILTER=<ID=Somatic,Description="S">\n'
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr2\t3\t.\tA\tC\t.\tSomatic\t.\n",
        )
        row = {
            "sample_id": sample,
            "bam_dn": alignment(tmp_path / (sample + "DN.bam"), ["N"]),
            "bam_dt": alignment(tmp_path / (sample + "DT.bam"), ["A", "B"]),
        }
        for caller in stage.CALLERS:
            records = (
                "chr2\t3\t.\tA\tC\t.\tRefCall\t.\tAD:DP\t18,2:20\n"
                "chr2\t4\t.\tA\tT\t.\tRefCall\t.\tAD:DP\t17,2:19\n"
                "chr2\t5\t.\tA\tT\t.\tPASS\t.\tAD:DP\t16,3:19\n"
                "chr2\t6\t.\tA\tT\t.\tRefCall\t.\tAD:DP\t18,2:20\n"
                "chr2\t7\t.\tA\tT\t.\tPASS\t.\tAD:DP\t18,2:20\n"
                "chr2\t8\t.\tA\tT\t.\tGERMLINE\t.\tAD:DP\t9,10:19\n"
                "chr2\t30\t.\tA\tT\t.\tGERMLINE\t.\tAD:DP\t9,10:19\n"
            )
            samples = {
                "deepsomatic": sample + "DT",
                "mutect2": sample + "DN\t" + sample + "DT",
                "strelka": "NORMAL\tTUMOR",
            }[caller]
            if caller != "deepsomatic":
                records = records.replace("AD:DP\t", "AD:DP\t20,0:20\t")
            row["caller_dna_" + caller] = str(
                vcf(
                    tmp_path / (sample + caller + ".vcf"),
                    '##FILTER=<ID=RefCall,Description="R">\n##FILTER=<ID=GERMLINE,Description="G">\n'
                    '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="allele depth">\n'
                    '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="depth">\n'
                    f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{samples}\n"
                    + records,
                )
            )
        rows.append(row)
    result = labels.supplement(Path(os.environ["GC_ARCHIVE"]), rows, out, fasta)
    for sample in labels.SAMPLES:
        assert result[sample] == {
            "full": 4,
            "sampled": 4,
            "zero_normal": 1,
            "before_g7": 3,
            "excluded_multi_fragment": 1,
            "final": 2,
            "reference_non_snv_unresolved": 0,
            "independent_negatives": 0,
        }
        with pysam.VariantFile(
            out / "review_union" / (sample + ".unified.vcf.gz")
        ) as f:
            assert [(r.pos, list(r.filter)) for r in f.fetch("chr2")] == [
                (3, ["Somatic"]),
                (7, ["Reference"]),
                (8, ["Germline"]),
            ]

    # The archived replay mapped an unresolved allele at position 7 to Reference.
    # Its only representation in the release is an unlabeled audit record.
    monkeypatch.syspath_prepend(os.environ["GC_ARCHIVE"])
    review = importlib.import_module("gc_review")
    gate = importlib.import_module("build_v4_hard_negatives")
    selector = importlib.import_module("select_supplement_uniform")
    args = SimpleNamespace(replay=out, out=tmp_path / "release")
    args.out.mkdir()
    raw = vcf(
        tmp_path / "raw.vcf",
        '##FILTER=<ID=NoConsensus,Description="U">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "chr2\t7\t.\tA\tT\t.\tNoConsensus\t.\n",
    )
    (out / "GC01.unresolved.tsv").write_text("chrom\tpos\tref\talt\nchr2\t6\tA\tT\n")
    rescue = {"final": str(raw), "sha256": stage.digest(raw)}
    sources = {
        role: stage.digest(Path(rows[0][key]))
        for role, key in (("normal", "bam_dn"), ("tumor", "bam_dt"))
    }
    summary = review.export(
        "GC01",
        args,
        selector,
        gate,
        {"supplement": result},
        {"samples": {"GC01": {"stages": {"rescue": rescue}}}},
        {"files": {"GC01": {"sources": sources}}},
        rows[0],
    )
    assert summary["stage"] == {"g7_retained": 2, "g7_excluded": 1, "zero_normal_g3": 1}
    with gzip.open(args.out / "GC01.audit.jsonl.gz", "rt") as f:
        audit = [json.loads(line) for line in f]
    assert len(audit) == 4 and all("label" not in r for r in audit)
    assert audit[1]["primary"] == "no_consensus" and audit[1]["caller"] == "unresolved"
    assert audit[0]["rna_dispute"] and audit[0]["recount"]["normal"]["depth"] == 0
    assert audit[0]["recount"]["reason"] == "insufficient_tumor_templates"
    with pysam.VariantFile(args.out / "GC01.review.vcf.gz") as f:
        assert [r.pos for r in f.fetch("chr2")] == [3]
