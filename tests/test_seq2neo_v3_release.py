"""The same original allele must round-trip through each VCF, both masks and the ledger."""

import gzip
from pathlib import Path

import polars as pl
import pysam
import pytest

from scripts.seq2neo_v3_release import write_donor


@pytest.fixture
def donor(tmp_path):
    genome = tmp_path / "reference.fa"
    genome.write_text(">chr2\nGATATATCCGTC\n")
    pysam.faidx(str(genome))
    sample = {
        "tag": "t4",
        "selection_fold": 4,
        "truth_vcf": "seq2neo/train/subject.vcf.gz",
        "withheld_bed": "seq2neo/withheld/t4.bed.gz",
        "reference_exclusion_bed": "seq2neo/reference_exclusion/t4.bed.gz",
        "source_class_counts": {"Germline": 1, "Somatic": 3},
    }
    raw = tmp_path / "original.vcf.gz"
    ledger = tmp_path / "baseline.tsv.gz"
    keys = [
        (0, "G", "GAT", "S", 7),
        (7, "C", "A", "G", 8),
        (8, "C", "T", "S", 9),
        (9, "G", "C", "S", 10),
    ]
    header = "##fileformat=VCFv4.2\n##reference=GRCh38\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
    records = []
    evidence = []
    with gzip.open(ledger, "wt") as f:
        f.write("chrom\tpos0\tref\talt\tlabel\tdecision\treasons\tend0\n")
        for i, (pos, ref, alt, label, end) in enumerate(keys):
            prior = "KEEP" if i in (1, 2) else "HOLD"
            why = "." if prior == "KEEP" else ("RNA_RESCUE" if i == 3 else "TUMOR_ALT")
            name = "somatic" if label == "S" else "germline"
            f.write(f"chr2\t{pos}\t{ref}\t{alt}\t{label}\t{prior}\t{why}\t{end}\n")
            records.append(
                f"chr2\t{pos + 1}\t.\t{ref}\t{alt}\t.\tPASS\tDS_LABEL={name};TRAINING_ELIGIBLE=NO;THREE_CLASS_POLICY=separated_three_class_v2\n"
            )
            evidence.append(
                {
                    "tag": "t4",
                    "fold": 4,
                    "row": i,
                    "chrom": "chr2",
                    "pos0": pos,
                    "ref": ref,
                    "alt": alt,
                    "label": label,
                    "kind": "INDEL" if i == 0 else "SNV",
                    "v2": prior,
                    "v2_reasons": why,
                    "end0": end,
                    "guard": ".",
                    "old_multi": False,
                    "dna_primary": i != 3,
                    "caller": "PASS",
                    "pass_count": 2,
                    "dp": 21,
                    "ad_sum": 21,
                    "ad_alt": 3,
                    "t_hq": 21,
                    "t_hq_alt": 1 if not i else 3,
                    "t_templates": 21,
                    "t_unique_fragments": 3,
                    "t_focal": 3,
                    "t_competing": 0,
                    "t_mixed_alt": 0,
                    "t_exact3": 3,
                    "t_exact8": 3,
                    "s8_spans": 2,
                    "t_clean_alt_templates": 2,
                    "t_paired_orientation_min": 1,
                    "n_hq": 20,
                    "n_hq_alt": 0,
                    "n_mixed_alt": 0,
                    "n_templates": 20,
                    "n_competing": 0,
                    "n_focal": 0,
                    "n_exact3": 0,
                    "n_exact8": 0,
                    "rna_templates": 8,
                    "rna_mixed_alt": 0,
                    "rna_focal": 2,
                    "rna_hq_alt": 2,
                    "r_exact8": 2,
                }
            )
    with pysam.BGZFile(str(raw), "w", index=None) as f:
        f.write((header + "".join(records)).encode())
    pysam.tabix_index(str(raw), preset="vcf")
    with pysam.FastaFile(str(genome)) as fa:
        yield (
            {
                "source": raw,
                "prior": ledger,
                "sample": sample,
                "frame": pl.DataFrame(evidence),
                "genome": fa,
                "capture": {"chr2": [(0, 12)]},
                "root": tmp_path / "data",
                "audit": tmp_path / "checks",
            },
            records,
        )


def indexed(path: Path):
    with pysam.TabixFile(str(path)) as tabix:
        return [line + "\n" for line in tabix.fetch("chr2")]


def test_assisted_is_a_superset_and_omissions_stay_masked(donor):
    arguments, lines = donor
    result = write_donor(**arguments)
    root = arguments["root"]
    for arm, limit in (("shared", 3), ("rna_assisted", 4)):
        s = result[arm]["sample"]
        assert indexed(root / s["truth_vcf"]) == lines[1:limit]
        blocked = ["chr2\t0\t7\n"] + (["chr2\t9\t10\n"] if arm == "shared" else [])
        assert indexed(root / s["withheld_bed"]) == blocked
        assert indexed(root / s["reference_exclusion_bed"]) == ["chr2\t0\t10\n"]
        assert s["class_counts"] == {"Germline": 1, "Somatic": limit - 2}
        assert result[arm]["protected_bases"] == 10
    with pytest.raises(FileExistsError):
        write_donor(**arguments)


@pytest.mark.parametrize(
    "column",
    ["tag", "row", "fold", "end0", "guard", "v2", "v2_reasons", "pos0", "label"],
)
def test_donor_mismatch_fails_before_output(donor, column):
    args, _ = donor
    frame = args["frame"]
    value = 11 if frame.schema[column].is_numeric() else "wrong"
    args["frame"] = frame.with_columns(pl.lit(value).alias(column))
    with pytest.raises(ValueError):
        write_donor(**args)
    assert not list(args["root"].rglob("*.vcf.gz"))


def test_refuse_incomplete_or_unpinned_evidence_before_build(tmp_path):
    from scripts.evosomatic_inputs import FASTA_SHA, save, sha256
    from scripts.seq2neo_refine_inputs import AUDIT_SHA
    from scripts.seq2neo_v3_release import evidence_index

    pins = tmp_path / "EVIDENCE.json"
    save(
        pins,
        {
            "assembly": "GRCh38",
            "audit": AUDIT_SHA,
            "reference_sha256": FASTA_SHA,
            "sha256": {"t0.parquet": "missing"},
        },
    )
    with pytest.raises(ValueError, match="Checksum"):
        evidence_index(tmp_path, "0" * 64)
    with pytest.raises(ValueError, match="evidence"):
        evidence_index(tmp_path, sha256(pins))


def test_training_manifest_keeps_both_masks_and_never_pools_arms(donor):
    from scripts.seq2neo_v3_release import manifest

    arguments, _ = donor
    result = write_donor(**arguments)
    source = {
        "samples": [arguments["sample"]],
        "formal_fit_authorized": False,
        "calibration": "HOLD",
        "split": "train",
        "use": "retrospective_development",
        "policy": {"unknown": "Excluded observations stay unknown."},
    }
    for arm, count in (("shared", 2), ("rna_assisted", 3)):
        doc = manifest(source, arm, [result[arm]["sample"]])
        assert doc["arm"] == arm and not doc["formal_fit_authorized"]
        assert doc["requires_rna_selection"] == (arm == "rna_assisted")
        assert doc["class_counts"]["Somatic"] == count - 1
        assert doc["withheld_counts"]["Somatic"] == 4 - count
        assert doc["policy"]["unknown"] == source["policy"]["unknown"]
        assert len(doc["samples"]) == 1
        assert (
            doc["samples"][0]["reference_exclusion_bed"]
            == arguments["sample"]["reference_exclusion_bed"]
        )
    with pytest.raises(ValueError, match="arm"):
        manifest(source, "pooled", [])
    with pytest.raises(ValueError, match="donor"):
        manifest(source, "shared", [result["shared"]["sample"]] * 2)


def test_cross_arm_readback_catches_the_wrong_experiment(donor):
    from scripts.verify_seq2neo_v3 import transitions

    args, _ = donor
    result = write_donor(**args)
    audit = args["audit"]
    paths = [
        args["prior"],
        audit / "ledgers/shared/t4.tsv.gz",
        audit / "ledgers/rna_assisted/t4.tsv.gz",
        audit / "decisions/t4.tsv.gz",
    ]
    assert transitions(*paths) == result["tiers"]
    with pytest.raises(ValueError, match="arm"):
        transitions(paths[0], paths[2], paths[1], paths[3])
    with pytest.raises(ValueError, match="arm"):
        transitions(paths[0], paths[1], paths[1], paths[3])
    with gzip.open(paths[3], "rt") as f:
        altered = f.read().replace("RNA_SOMATIC", "RNA_GERMLINE")
    with gzip.open(paths[3], "wt") as f:
        f.write(altered)
    with pytest.raises(ValueError, match="class"):
        transitions(*paths)
