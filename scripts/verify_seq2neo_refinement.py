"""Verify the frozen Seq2Neo development VCFs, ledger decisions and exclusion masks."""

import argparse
import json
from collections import Counter
from pathlib import Path

from scripts.evosomatic_inputs import sha256
from scripts.seq2neo_refine_inputs import (
    AUDIT,
    AUDIT_SHA,
    V5,
    checked_json,
    labeled_rows,
    v5_inputs,
)
from scripts.seq2neo_refine_readback import verify_exclusions, verify_partition
from scripts.seq2neo_repeat_guard import CHECKS, DATA, verify_masks

INDEX_SHA = "17520453d81bb5379845993cad5b7acdc0487d41c5a1f148e4a30ba71b0030f2"
PARTITION_SHA = "2c0c60d3f3bd2fa9569b4085405884dd1d3ea3d6300757f854d86a6f811469c3"
GUARDED_SHA = "1f3a5bae43e96dad94eb49374d7f7333a0269a0374d1f37daa4784df8158854c"
GUARDED_PARTITION_SHA = (
    "17f6ebe55ff2da0c18a36ca9e21cc61b5b9fd2b191e1fbb627283b9ae56c6ae6"
)


def verify_release(
    catalog: Path, root: Path, checks: Path, *, guarded: bool = False
) -> dict:
    """Verify v1 before guarding it, or verify the delivered v2 and both exclusion masks."""
    sha256(catalog / AUDIT / "INDEX.json", AUDIT_SHA)
    parent, source = v5_inputs(catalog)
    pin = GUARDED_SHA if guarded else INDEX_SHA
    version = checked_json(root / "INDEX.json", pin)
    partition = checked_json(
        checks / "partition.json", GUARDED_PARTITION_SHA if guarded else PARTITION_SHA
    )
    expected = set(version["sha256"]) | {"INDEX.json"}
    if expected != {str(f.relative_to(root)) for f in root.rglob("*") if f.is_file()}:
        raise ValueError("Unexpected release file inventory")
    for rel, digest in version["sha256"].items():
        sha256(root / rel, digest)
    train = json.loads((root / version["seq2neo"]["train"]).read_text())
    totals = {part: Counter() for part in ("source", "retained", "withheld")}
    bases = protected = 0
    for old, new in zip(source["samples"], train["samples"], strict=True):
        sample = partition["samples"][new["tag"]]
        ledger = checks / "ledgers" / (new["tag"] + ".tsv.gz")
        sha256(ledger, sample["ledger_sha256"])
        name = old["truth_vcf"]
        original = catalog / V5 / name
        sha256(original, parent["sha256"][name])
        sha256(Path(str(original) + ".tbi"), parent["sha256"][name + ".tbi"])
        counts = verify_partition(original, root / new["truth_vcf"], ledger)
        if counts != sample["counts"] or sum(1 for _ in labeled_rows(original)) != sum(
            counts["source"].values()
        ):
            raise ValueError("Unexpected source or label count")
        if guarded:
            held, blocked = verify_masks(
                ledger,
                root / new["withheld_bed"],
                root / new["reference_exclusion_bed"],
            )
            if (held, blocked) != (sample["held_bases"], sample["protected_bases"]):
                raise ValueError("Repeat mask bases differ")
            bases += held
            protected += blocked
        else:
            bases += verify_exclusions(ledger, root / new["withheld_bed"])
        for part, classes in counts.items():
            totals[part].update(classes)
    if totals != version["statistics"] or totals != partition["totals"]:
        raise ValueError("Release totals differ")
    result = dict(
        donors=len(train["samples"]), held_bases=bases, counts=totals, digest=pin
    )
    if guarded:
        result["protected_bases"] = protected
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("catalog", type=Path)
    args = parser.parse_args()
    print(
        json.dumps(
            verify_release(
                args.catalog, args.catalog / DATA, args.catalog / CHECKS, guarded=True
            ),
            sort_keys=True,
        )
    )
