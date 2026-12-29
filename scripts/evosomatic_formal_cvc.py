"""Full-cohort CVC configurations and post-discovery supervision for model-inputs-v5."""

import argparse
import json
import subprocess
import tempfile
from pathlib import Path

import pysam

from scripts.evosomatic_formal import LINES, VERSION, castle_rules, read
from scripts.evosomatic_inputs import FASTA_SHA, LABELS, TRAIN, covered, save, sha256
from scripts.seq2neo_cvc import CVC_COMMIT, CVC_SHA
from scripts.seq2neo_cvc import configuration as replay_config


def configuration(root, sample, reference, bed, operation, modality):
    cfg = replay_config(root, sample, reference, bed, operation, modality)
    # CVC aborts the entire interval when any sample exceeds this guard.
    # Use the same ceiling for both views of a donor, including the DNA control.
    if sample["origin"] == "seq2neo":
        cfg["limits"]["max_depth_per_sample"] = 1_000_000
    return cfg


def projected_label(key, label, mask, variants, reference_allowed):
    """Project a single unmodified TRAIN example, including variants absent from CALL."""
    if not mask:
        return None
    if label == 0:
        return 0 if key not in variants and reference_allowed else None
    if label not in (1, 2) or variants.get(key) != label:
        raise ValueError("TRAIN and the admitted variant truth disagree")
    return label


class Supervision:
    """Load one chromosome at a time. Keys use one-based VCF POS and canonical alleles."""

    def __init__(self, root, info, chrom):
        self.chrom = chrom
        self.variants = {}
        self.alleles = set()
        self.spans = {}
        self.rules = None
        self.sequence = ""
        index = read(root / "INDEX.json")
        if info["origin"] not in ("castle", "seq2neo") or index["version"] != VERSION:
            raise ValueError("Unknown label source")
        for key in ("truth_vcf", "reference_bed"):
            for name in (info[key], info[key] + ".tbi"):
                sha256(root / name, index["sha256"][name])
        truth = root / info["truth_vcf"]
        with pysam.VariantFile(str(truth)) as vcf:
            for row in vcf.fetch(chrom):
                if not row.ref or not row.alts or len(row.alts) != 1:
                    raise ValueError("Expected one ALT per positive record")
                key = chrom, row.pos, row.ref, row.alts[0]
                if key in self.variants:
                    raise ValueError("Duplicate truth allele")
                self.variants[key] = LABELS.index(row.info["DS_LABEL"].capitalize())
        if info["origin"] == "castle":
            self.rules = castle_rules(Path(index["datasets"]))
            with pysam.FastaFile(index["reference"]) as fasta:
                self.sequence = fasta.fetch(chrom).upper()
        with pysam.TabixFile(str(root / info["reference_bed"])) as f:
            for row_text in f.fetch(chrom) if chrom in f.contigs else ():
                c, start, end, *alt = row_text.split("\t")
                if self.rules is not None:
                    self.spans.setdefault(c, []).append((int(start), int(end)))
                else:
                    ref, allele = alt
                    self.alleles.add((c, int(start) + 1, ref, allele))

    def label(self, key, label_id, label_mask):
        c, pos, ref, alt = key
        if (
            c != self.chrom
            or pos < 1
            or not ref
            or not alt
            or ref == alt
            or set(ref + alt) - set("ACGT")
        ):
            raise ValueError("Expected a concrete allele on the loaded chromosome")
        if self.rules is None:
            allowed = key in self.alleles
        else:
            allele = self.rules.Allele(pos - 1, ref, alt).normalized(self.sequence)
            key = c, allele.pos + 1, allele.ref, allele.alt
            end = allele.span_end(self.sequence)
            # Equivalent indel placements can extend beyond the literal REF.
            allowed = covered(
                self.spans, c, allele.pos + 1, self.sequence[allele.pos : end]
            )
        return projected_label(key, label_id, label_mask, self.variants, allowed)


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


def configs(root, cli, out):
    if out.exists():
        raise FileExistsError(out)
    sha256(cli, CVC_SHA)
    index = read(root / "INDEX.json")
    if index["version"] != VERSION or index["reference_sha256"] != FASTA_SHA:
        raise ValueError("Expected the formal GRCh38 input version")
    reference = {"fasta": index["reference"], "sha256": FASTA_SHA}
    with tempfile.TemporaryDirectory(dir=out.parent) as tmp:
        stage = Path(tmp) / "configs"
        digests = {}
        records = list(panels(root, index))
        groups = run_lists(records)
        if {name: len(rows) for name, rows in groups.items()} != {
            "castle_dna": 76,
            "seq2neo_train": 29,
            "seq2neo_report_only": 7,
        }:
            raise ValueError("Incomplete full-cohort run lists")
        for relative, row, modes in records:
            for name in ("bed", "truth_vcf", "reference_bed"):
                sha256(root / row[name], index["sha256"][row[name]])
            if row["truth_vcf_sha256"] != index["sha256"][row["truth_vcf"]]:
                raise ValueError("Truth digest mismatch")
            folder = stage / relative
            folder.mkdir(parents=True)
            for mode in modes:
                for op in ("call", "train"):
                    cfg = configuration(
                        root, row, reference, root / row["bed"], op, mode
                    )
                    path = folder / f"{mode}.{op}.json"
                    save(path, cfg)
                    h = json.loads(
                        subprocess.check_output([cli, "config-digest", path])
                    )
                    sha256(path, h["source_config_sha256"])
                    digests[str(path.relative_to(stage))] = h
        if len(digests) != 296:
            raise ValueError("Expected 152 CASTLE and 144 Seq2Neo configs")
        save(
            stage / "INDEX.json",
            {
                "dataset": str(root),
                "dataset_sha256": sha256(root / "INDEX.json"),
                "candidate_vcf_commit": CVC_COMMIT,
                "cvc_sha256": CVC_SHA,
                "run_lists": groups,
                "configs": digests,
                "generator_sha256": sha256(Path(__file__)),
                "settings_sha256": sha256(Path(__file__).with_name("seq2neo_cvc.py")),
                "status": "Input configurations only. Apply Supervision.label to TRAIN. CALL is independent. Respect the split and use restrictions in the dataset.",
            },
        )
        stage.rename(out)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("cli", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    configs(args.root.resolve(), args.cli.resolve(), args.output.resolve())
