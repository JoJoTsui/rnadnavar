#!/usr/bin/env python3
"""Freeze a masked, stratified WES label review packet without assigning labels."""

import argparse
import hashlib
import heapq
import json
import os
import re
import shutil
import tempfile
from collections import Counter, defaultdict
from pathlib import Path

ROLES = {"tumor_dna", "normal_dna", "tumor_rna", "alternate_normal"}
COUNTS = {"ref", "alt", "other", "ambiguous"}
FIELDS = {"group", "allele", "kind", "lane", "stratum", "evidence", "metadata"}
CHROM = re.compile(r"chr(?:[1-9]|1[0-9]|2[0-2]|X|Y|M)")
BASES = re.compile(r"[ACGT]+")


def compact(value):
    return json.dumps(value, separators=(",", ":"), sort_keys=True, allow_nan=False)


def digest(value):
    return hashlib.sha256(value).hexdigest()


def unique_fields(pairs):
    value = dict(pairs)
    if len(value) != len(pairs):
        raise ValueError("duplicate JSON field")
    return value


def reject_constant(value):
    raise ValueError(f"invalid JSON constant {value}")


def validate(row):
    if not isinstance(row, dict) or row.keys() != FIELDS:
        raise ValueError("unexpected or missing case fields")
    for field in ("group", "stratum"):
        if not isinstance(row[field], str) or not row[field].strip():
            raise ValueError(f"invalid {field}")
    allele = row["allele"]
    if not isinstance(allele, list) or len(allele) != 4:
        raise ValueError("invalid allele key")
    chrom, pos, ref, alt = allele
    if (not isinstance(chrom, str) or not CHROM.fullmatch(chrom)
            or type(pos) is not int or pos < 1
            or any(not isinstance(a, str) or not BASES.fullmatch(a) for a in (ref, alt))
            or ref == alt):
        raise ValueError("invalid allele key")
    kind = "insertion" if len(ref) < len(alt) else "deletion" if len(ref) > len(alt) else "SNV"
    if row["kind"] != kind or min(len(ref), len(alt)) != 1:
        raise ValueError("allele and variant kind disagree")
    if row["lane"] not in ("candidate", "weak", "admitted", "protected") or not isinstance(row["metadata"], dict):
        raise ValueError("invalid lane or metadata")
    evidence = row["evidence"]
    if not isinstance(evidence, dict) or not evidence.keys() <= ROLES:
        raise ValueError("invalid evidence roles")
    for counts in evidence.values():
        if counts is not None and (not isinstance(counts, dict) or counts.keys() != COUNTS
                                   or any(type(n) is not int or n < 0 for n in counts.values())):
            raise ValueError("invalid evidence counts")
    return row["group"], *allele


def freeze(source, target, seed, quota):
    if not seed or quota < 1:
        raise ValueError("expected a nonempty seed and positive quota")
    if os.path.lexists(target):
        raise FileExistsError(target)

    def rank(domain, key):
        return digest(compact([domain, seed, key]).encode())

    cells = defaultdict(list)
    populations = Counter()
    seen = set()
    input_digest = hashlib.sha256()
    with source.open("rb") as handle:
        for line_number, line in enumerate(handle, 1):
            input_digest.update(line)
            try:
                row = json.loads(line, object_pairs_hook=unique_fields, parse_constant=reject_constant)
                key = validate(row)
                compact(row["metadata"])
                if key in seen:
                    raise ValueError("duplicate group and allele")
            except ValueError as error:
                raise ValueError(f"line {line_number}: {error}") from error
            seen.add(key)
            cell = tuple(row[field] for field in ("group", "lane", "kind", "stratum"))
            populations[cell] += 1
            cases = cells[cell]
            # Heap root holds the worst retained rank so the candidate quota bounds memory.
            entry = (-int(rank("sample", key), 16), key, row)
            if row["lane"] == "protected" or len(cases) < quota:
                heapq.heappush(cases, entry)
            else:
                heapq.heappushpop(cases, entry)
    if not cells:
        raise ValueError("empty input")

    selection = []
    denominators = []
    for (group, lane, kind, stratum), cases in sorted(cells.items()):
        denominators.append(dict(group=group, lane=lane, kind=kind, stratum=stratum,
                                 population=populations[group, lane, kind, stratum], selected=len(cases)))
        selection.extend((rank("order", key), rank("blind", key), row) for _, key, row in cases)
    selection.sort()

    tmp = Path(tempfile.mkdtemp(prefix=f".{target.name}.", dir=target.parent))
    try:
        outputs = {}
        for name, fields in (
                ("reviewer.jsonl", ("kind", "evidence")),
                ("restricted.jsonl", ("group", "allele", "kind", "lane", "stratum", "metadata"))):
            content = "".join(compact(dict(blind_id=blind_id, **{f: row[f] for f in fields})) + "\n"
                              for _, blind_id, row in selection).encode()
            (tmp / name).write_bytes(content)
            outputs[name] = digest(content)
        receipt = dict(schema="wes_masked_label_audit.v1", quota=quota, input_sha256=input_digest.hexdigest(),
                       seed=seed, implementation_sha256=digest(Path(__file__).read_bytes()),
                       outputs=outputs, population=len(seen), selected=len(selection), cells=denominators)
        (tmp / "restricted-receipt.json").write_text(compact(receipt) + "\n", encoding="utf-8")
        if os.path.lexists(target):
            raise FileExistsError(target)
        tmp.rename(target)
    finally:
        if tmp.exists():
            shutil.rmtree(tmp)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--seed", required=True)
    parser.add_argument("--per-stratum", type=int, default=20)
    args = parser.parse_args()
    try:
        freeze(args.input, args.output, args.seed, args.per_stratum)
    except (OSError, ValueError) as error:
        parser.exit(1, f"{error}\n")


if __name__ == "__main__":
    main()
