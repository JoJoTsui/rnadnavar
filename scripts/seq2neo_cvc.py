"""Build paired CVC configs outside model-inputs-v4 and mask unreviewed candidates."""

import argparse
import json
import subprocess
import tempfile
from pathlib import Path

import pysam

from scripts.evosomatic_inputs import LABELS, covered, save, sha256

CVC_COMMIT = "82c5f31e42734be4e9ab7ec4a834f252de0d296d"
CVC_SHA = "d6a9eb452000ee60dabaab37cd7d7eba2b6189fb61f04354bdabeba7a0425f00"


def configuration(root, sample, reference, bed, operation, modality):
    roles = ["normal_dna", "tumor_dna"]
    if modality == "dna_rna":
        roles.append("tumor_rna")
    inputs = sample["alignments"]
    limits = {
        "min_tumor_alt_reads": 2,
        "min_tumor_depth": 1,
        "min_tumor_vaf": 0.029,
        "min_tumor_vaf_snp": 0.029,
        "min_tumor_vaf_indel": 0.05,
        "max_normal_vaf": 0.5,
        "max_depth_per_sample": 10000,
        "max_indel_length": 64,
        "min_tumor_mapping_quality": 5,
        "min_normal_mapping_quality": 5,
        "min_tumor_base_quality": 10,
        "min_normal_base_quality": 10,
        "deletion_discovery": "allele_informative_v1",
        "collect_template_evidence": True,
    }
    cfg = {
        "schema_version": 1,
        "mode": "train" if operation == "train" else modality,
        "operation": operation,
        "modality": modality,
        "reference": reference,
        "samples": [
            {
                "role": role,
                "sample_id": inputs[role].get("sample_id")
                or f"{sample['sample_id']}-{role}",
                "bam": inputs[role]["bam"],
                "bai": inputs[role]["bai"],
            }
            for role in roles
        ],
        "regions": {"sources": [{"kind": "bed", "path": str(bed)}]},
        "execution": {
            "threads": 1,
            "window_size": 32000,
            "window_padding": 128 if operation == "train" else 256,
            "max_candidates": 10000000,
        },
        "limits": limits,
        "model_contract": {
            "class_order": list(LABELS),
            "somatic_class": "Somatic",
            "tensor_layout": "candidate_modality_channel_height_width",
            "input_spec": f"modalities={len(roles)};channels=5",
        },
    }
    if operation == "call":
        cfg["calling_policy"] = "tumor_supported"
        limits["normal_evidence_filter"] = "wes_half_v1"
    else:
        limits["training_candidate"] = {
            "min_count_snp": 2,
            "min_count_indel": 2,
            "min_fraction_snp": 0.029,
            "min_fraction_indel": 0.05,
            "max_non_target_fraction_snp": 0.5,
            "max_non_target_fraction_indel": 0.5,
        }
        cfg["training"] = {
            "truth_vcf": str(root / sample["truth_vcf"]),
            "truth_vcf_sha256": sample["truth_vcf_sha256"],
            "label_order": [k.lower() for k in LABELS],
            "candidate_source": "vcf_plus_discovery",
            "reference_policy": "discovery_absence",
            "training_random_emit_ref_sites": 0,
        }
    return cfg


def project(primary, call_keys, unmasked_training, intervals):
    """Return CALL keys mapped to label IDs or None. Input keys use one-based POS."""
    calls = {}
    for key in call_keys:
        if key in calls:
            raise ValueError(f"Duplicate CALL allele {key}")
        calls[key] = None
    reviewed = {}
    occupied = set()
    with pysam.TabixFile(str(primary)) as rows:
        for row in rows.fetch():
            chrom, pos, _, ref, alt, _, label, _ = row.split("\t")
            pos = int(pos)
            if label != "Reference":
                occupied.update((chrom, i) for i in range(pos, pos + len(ref)))
            key = chrom, pos, ref, alt
            if key in calls:
                reviewed[key] = LABELS.index(label)
    seen = set()
    for key, label in unmasked_training:
        if key in seen:
            raise ValueError(f"Duplicate training allele {key}")
        seen.add(key)
        if key not in calls:
            continue
        chrom, pos, ref, _ = key
        if not covered(intervals, chrom, pos, ref):
            continue
        if label == 0:
            # Capture describes where to call. It does not establish negative truth.
            if reviewed.get(key) != 0 or any(
                (chrom, i) in occupied for i in range(pos, pos + len(ref))
            ):
                continue
        elif label not in (1, 2) or reviewed.get(key) != label:
            raise ValueError(f"CVC and primary label disagree for {key}")
        calls[key] = label
    return calls


def panels(root, index):
    path = index["dna_only"]
    sha256(root / path, index["sha256"][path])
    for part in json.loads((root / path).read_text())["parts"].values():
        for row in part["discovery"]:
            yield (
                Path("dna_only") / part["split"] / row["panel"],
                row,
                row["bed"],
                ("dna_only",),
            )
    for split, path in index["seq2neo"].items():
        sha256(root / path, index["sha256"][path])
        manifest = json.loads((root / path).read_text())
        for row in manifest["samples"]:
            if not row["alignments"]["tumor_rna"].get("normalized"):
                raise ValueError("CVC requires the split-specific STAR RNA input")
            yield (
                Path("seq2neo") / split / row["sample_id"],
                row,
                manifest["capture_bed"],
                ("dna_only", "dna_rna"),
            )


def configs(root, cli, out):
    if out.exists():
        raise FileExistsError(out)
    sha256(cli, CVC_SHA)
    index = json.loads((root / "INDEX.json").read_text())
    reference = {"fasta": index["reference"], "sha256": index["reference_sha256"]}
    with tempfile.TemporaryDirectory(dir=out.parent) as work:
        stage = Path(work) / "configs"
        digests = {}
        for relative, row, bed, modes in panels(root, index):
            sha256(root / bed, index["sha256"][bed])
            sha256(root / row["truth_vcf"], row["truth_vcf_sha256"])
            folder = stage / relative
            folder.mkdir(parents=True)
            for modality in modes:
                for op in ("train", "call"):
                    cfg = configuration(root, row, reference, root / bed, op, modality)
                    target = folder / f"{modality}.{op}.json"
                    save(target, cfg)
                    digest = json.loads(
                        subprocess.check_output([cli, "config-digest", target])
                    )
                    sha256(target, digest["source_config_sha256"])
                    digests[str(target.relative_to(stage))] = digest
        save(
            stage / "INDEX.json",
            {
                "dataset": str(root),
                "dataset_sha256": sha256(root / "INDEX.json"),
                "candidate_vcf_commit": CVC_COMMIT,
                "cvc_sha256": CVC_SHA,
                "generator_sha256": sha256(Path(__file__)),
                "configs": digests,
                "status": "Projection only. Use independent CALL keys and apply Seq2Neo project() or the original DNA confidence masks. Valid is report-only.",
            },
        )
        stage.rename(out)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("cli", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    configs(args.root.resolve(), args.cli.resolve(), args.output)
