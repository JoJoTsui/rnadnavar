"""List source VCFs by eligible role without generating candidates."""

import argparse
from pathlib import Path

from scripts.evosomatic_formal import LINES, VERSION, read
from scripts.evosomatic_inputs import TRAIN, save, sha256


def panels(root, index):
    path = index["castle"]
    sha256(root / path, index["sha256"][path])
    lines = read(root / path)["lines"]
    if set(lines) != set(LINES):
        raise ValueError("CASTLE source changed")
    for line, record in lines.items():
        if [p["chrom"] for p in record["panels"]] != TRAIN:
            raise ValueError("Incomplete chromosome scope")
        for panel in record["panels"]:
            folder = Path("castle") / line / panel["chrom"]
            yield (
                folder,
                {
                    "origin": "castle",
                    "sample_id": line,
                    "validation_fold": record["validation_fold"],
                    "alignments": record["alignments"],
                    "truth_vcf_sha256": panel["truth_vcf_sha256"],
                    "class_counts": panel["class_counts"],
                    **{
                        k: str(folder / panel[k])
                        for k in ("truth_vcf", "bed", "reference_bed")
                    },
                },
                ("dna_only",),
            )
    for role, path in index["seq2neo"].items():
        sha256(root / path, index["sha256"][path])
        doc = read(root / path)
        if doc["split"] != role or any(row["split"] != role for row in doc["samples"]):
            raise ValueError("Manifest and sample split disagree")
        for row in doc["samples"]:
            yield (
                Path("seq2neo") / role / row["sample_id"],
                {**row, "origin": "seq2neo", "bed": doc["capture_bed"]},
                ("dna_only", "dna_rna"),
            )


def run_lists(records):
    """Choose one primary view per panel. Seq2Neo's DNA view is a paired control."""
    groups = {"castle_dna": [], "seq2neo_train": [], "seq2neo_report_only": []}
    donors = set()
    for panel, row, modes in records:
        if row["origin"] == "castle":
            group, fold, mode = "castle_dna", row["validation_fold"], "dna_only"
        else:
            if row["sample_id"] in donors:
                raise ValueError("Duplicate Seq2Neo donor across run lists")
            donors.add(row["sample_id"])
            fold, mode = row["selection_fold"], "dna_rna"
            if row["split"] == "train" and fold in range(5):
                group = "seq2neo_train"
            elif row["split"] == "valid" and fold is None:
                group = "seq2neo_report_only"
            else:
                raise ValueError("Unexpected Seq2Neo split or fold")
        if mode not in modes:
            raise ValueError("Missing primary modality")
        groups[group].append({"panel": str(panel), "fold": fold, "modality": mode})
    return groups


def manifest(root):
    idx = root / "INDEX.json"
    index = read(idx)
    if index["version"] != VERSION or index["assembly"] != "GRCh38":
        raise ValueError("Expected full GRCh38 inputs")
    records = list(panels(root, index))
    groups = run_lists(records)
    by_panel = {str(panel): row for panel, row, _ in records}
    files = set()
    for batch in groups.values():
        for entry in batch:
            row = by_panel[entry["panel"]]
            vcf = row["truth_vcf"]
            tbi = vcf + ".tbi"
            for name in (vcf, tbi, row["bed"]):
                sha256(root / name, index["sha256"][name])
            if vcf in files or index["sha256"][vcf] != row["truth_vcf_sha256"]:
                raise ValueError("Duplicate source or truth digest mismatch")
            files.add(vcf)
            entry.update(
                vcf=vcf,
                tbi=tbi,
                vcf_sha256=index["sha256"][vcf],
                tbi_sha256=index["sha256"][tbi],
                bed=row["bed"],
                class_counts=row["class_counts"],
            )
    if {name: len(rows) for name, rows in groups.items()} != {
        "castle_dna": 76,
        "seq2neo_train": 29,
        "seq2neo_report_only": 7,
    }:
        raise ValueError("Incomplete input set")
    return {
        "version": VERSION,
        "assembly": "GRCh38",
        "dataset_sha256": sha256(idx),
        "paths_relative_to": VERSION,
        "dna_policy": index["dna_policy"],
        "mixed_policy": index["mixed_policy"],
        "groups": groups,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    save(args.output, manifest(args.root))
