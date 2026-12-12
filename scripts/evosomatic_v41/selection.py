"""Generate the v4.1 donor allocation from upstream records without opening any outcomes."""

import argparse
import csv
import hashlib
import json
import os
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
PILOT = "f3e9fbfee61cfc0d79c95b902bf1937958c4cdb0bd19793cd02d49bb2cdd9ac7"
EXTENSION = "e0a1c6d5e1f9ae501699d8713d7e068941893efcbb126f59236ff67359c0d574"
SNAPSHOT = "fc3bb830ef6086fccba659d0ea3eb5fe51669c4232fdb210cbcc71b242888d79"
CHROMS = {"train": list(range(2, 21)), "valid": [21, 22], "test": [1]}
BAMS = {"normal": "bam_dn", "tumor": "bam_dt", "rna": "bam_rt"}


def require(ok, problem):
    if not ok:
        raise ValueError(problem)


def digest(path):
    value = hashlib.sha256()
    with path.open("rb") as source:
        for chunk in iter(lambda: source.read(4 << 20), b""):
            value.update(chunk)
    return value.hexdigest()


def read_checked(path, expected):
    data = path.read_bytes()
    require(hashlib.sha256(data).hexdigest() == expected, f"checksum mismatch {path}")
    return data


def write(path, data):
    with path.open("xb") as out:
        out.write(data)
        out.flush()
        os.fsync(out.fileno())
    h = hashlib.sha256(data).hexdigest()
    require(digest(path) == h, f"short write {path}")
    return h


def encode(obj):
    return (json.dumps(obj, indent=2, sort_keys=True, allow_nan=False) + "\n").encode()


def checked_copy(source, target, expected):
    value = hashlib.sha256()
    with source.open("rb") as src, target.open("xb") as dst:
        for block in iter(lambda: src.read(4 << 20), b""):
            value.update(block)
            dst.write(block)
        dst.flush()
        os.fsync(dst.fileno())
    require(
        value.hexdigest() == expected and digest(target) == expected,
        f"copy mismatch {target}",
    )


def assign(*, lists, aliases, history, pools, verdicts, sealed, failed):
    """Fix historical arms before identity screening. Never backfill failed donors."""
    all_ids = lists[63]
    legacy = all_ids - history.keys()
    reps = lists[51]
    require(
        lists[6] <= reps
        and lists[12] <= lists[44] <= reps
        and reps == history.keys() - aliases.keys(),
        "unexpected subset",
    )
    require(
        set(aliases) <= history.keys()
        and set(aliases.values()) <= reps
        and all_ids == pools.keys(),
        "incomplete source groups",
    )
    require(not sealed.intersection(all_ids), "reserved donor in input")
    require(
        all(pools[s] == ("reserved" if s in legacy else "train_pool") for s in all_ids),
        "pool/role conflict",
    )
    require(
        set(history.values()) <= CHROMS.keys() and history.keys() <= verdicts.keys(),
        "unknown role or QC",
    )
    excluded = dict.fromkeys(legacy, "legacy")
    excluded.update(dict.fromkeys(aliases, "alias"))
    roles = {r: set() for r in CHROMS}
    for s in reps:
        if any(history[a] != history[s] for a, v in aliases.items() if v == s):
            excluded[s] = "mixed"
        elif verdicts[s] != "PASS":
            excluded[s] = "qc"
        else:
            roles[history[s]].add(s)
    core = sorted(lists[12] & roles["train"])
    archived = sorted((lists[6] & roles["train"]) - set(core))
    extra = sorted((lists[44] & roles["train"]) - set(core) - set(archived))[:5]
    pilot = core + archived + extra
    original_valid = sorted(lists[12] & roles["valid"])
    pilot_valid = original_valid + sorted(roles["valid"] - set(original_valid))[:2]
    test = sorted(lists[12] & roles["test"])
    require(
        (
            len(core),
            len(archived),
            len(extra),
            len(original_valid),
            len(pilot_valid),
            len(test),
        )
        == (4, 3, 5, 2, 4, 2),
        "pilot membership drift",
    )
    require(
        failed <= roles["train"] | roles["valid"]
        and failed.isdisjoint(pilot + pilot_valid),
        "identity failure changes pilot",
    )
    excluded.update(dict.fromkeys(roles["test"] - set(test), "outside_test_roster"))
    excluded.update(dict.fromkeys(failed, "identity"))
    train = pilot + sorted(roles["train"] - set(pilot) - failed)
    valid = pilot_valid + sorted(roles["valid"] - set(pilot_valid) - failed)
    used = train + valid + test + list(excluded)
    require(
        set(used) == all_ids and len(used) == len(all_ids),
        "unassigned or repeated source",
    )
    return {
        "arms": {"4": core, "12": pilot, "all": train},
        "valid": valid,
        "test": test,
        "excluded": excluded,
    }


def table(data, key="sample_id"):
    rows = list(csv.DictReader(data.decode().splitlines(), delimiter="\t"))
    result = {r[key]: r for r in rows}
    require(len(result) == len(rows), "duplicate manifest key")
    return result


def snapshot(archive):
    rows = read_checked(archive / "SHA256SUMS", SNAPSHOT).decode().splitlines()
    return {p: h for h, p in (line.split("  ", 1) for line in rows)}


def derive(data, evo, pilot, archive):
    """Bind all external policy inputs by digest and reconcile the archived feature assignment."""
    sums = snapshot(archive)
    cohort = json.loads(read_checked(pilot / "ctplan-1212-1001.json", PILOT))
    ext = json.loads(read_checked(archive / "extension/cohort.json", EXTENSION))
    screen = json.loads(
        read_checked(
            archive / "development/screen.json", sums["development/screen.json"]
        )
    )
    subsets = ROOT / "records/2026-12-08-evosomatic-dataset-subsets"
    read_checked(
        subsets / "README.md",
        "8f6543b062ee24397678456cbf9f96b9fb8f55308decfd8e3767a1ba63614920",
    )
    lists = {
        int(n): set(read_checked(subsets / f"{n}_sample_ids.txt", h).decode().split())
        for n, h in cohort["sources"].items()
    }
    require(all(len(v) == n for n, v in lists.items()), "subset size")
    aliases = {
        k: r["canonical"]
        for k, r in table(
            read_checked(data / "group_fill_map.tsv", ext["aliases"]), "alias"
        ).items()
    }
    # The upstream fill map omits this pair. PRJNA298310_3812 is unrelated.
    aliases["PRJNA298376_3812"] = "PRJNA298330_3812"
    records = evo / "records"
    identity = json.loads(
        read_checked(
            records / "rna_58s_patient_identity_20261103.json", cohort["identity"]
        )
    )
    seal = json.loads(
        read_checked(
            records / "redesign_confirmation_reservation_20261104.json",
            cohort["reservation"],
        )
    )
    sealed = set(seal["reserved_patient_groups"])
    require(
        len(sealed) == 13
        and seal["status"] == "RESERVED"
        and seal["calibration"]["status"] == "HOLD",
        "reservation changed",
    )
    history = {r["sample_id"]: r["role"] for r in identity["samples"]}
    processed = ROOT / "examples/seq2neo/data/processed"
    split = table(read_checked(processed / "sample_split.tsv", ext["split"]))
    manifest = table(
        read_checked(processed / "training_manifest_65.tsv", cohort["handoff"])
    )
    verdicts = {k: manifest[k]["verdict"] for k in history}
    require(
        all(split[k]["label_qc_verdict"] == v for k, v in verdicts.items()),
        "QC disagreement",
    )
    failed = {
        s
        for s, c in screen["checks"].items()
        if not (c["tumor"]["matched"] and c["rna"]["matched"])
    }
    selection = assign(
        lists=lists,
        aliases=aliases,
        history=history,
        pools={s: r["sample_pool"] for s, r in split.items()},
        verdicts=verdicts,
        sealed=sealed,
        failed=failed,
    )
    train = selection["arms"]["all"]
    valid = selection["valid"]
    test = selection["test"]
    require(set(train + valid) | failed == screen["checks"].keys(), "screen coverage")
    require(
        cohort["control"] == selection["arms"]["4"]
        and cohort["roles"] == {"train": train[:12], "valid": valid[:4], "test": test},
        "archived roster changed",
    )
    v4 = data / "dataset_v4"
    final = v4 / "unified_training_final"
    release = json.loads(
        read_checked(final / "unified_manifest.json", cohort["release"])
    )
    validation = json.loads(
        read_checked(final / "validation_report.json", cohort["validation"])
    )
    stats = {r["sample_id"]: r for r in release["samples"]}
    status = {r["sample_id"]: r for r in validation["results"]}
    require(stats.keys() == status.keys() == lists[63], "release coverage")
    maps = {"normal": {}, "tumor": {}}
    for name, h in cohort["dna_maps"].items():
        key = "normal" if "normal" in name else "tumor"
        p = (v4 if key == "normal" else data / "fragment_qc") / name
        maps[key].update(
            dict(line.split() for line in read_checked(p, h).decode().splitlines())
        )
    entries = cohort["samples"] | ext["samples"]
    require(
        entries.keys() == set(train + valid + test) | failed, "extraction population"
    )
    paths = set()
    for s, row in entries.items():
        role = history[s]
        check = status[s]
        stat = stats[s]
        require(
            row["role"] == role and row["chroms"] == CHROMS[role],
            "role/chromosome drift",
        )
        require(
            check["status"].upper() == "PASS"
            and not check["errors"]
            and not stat["conflicts"]
            and stat["unified_records"] == check["counts"]["records"] == row["count"]
            and stat["unified_sha256"] == row["vcf_sha256"],
            "structural release mismatch",
        )
        require(
            row["files"] == {k: manifest[s][v] for k, v in BAMS.items()}
            and all(row["files"][k] == m[s] for k, m in maps.items()),
            "source assignment drift",
        )
        paths.update(row["files"].values())
    require(len(paths) == len(entries) * 3, "reused assay path")
    selection.update(
        schema="rnadnavar.v4.1.roster.1",
        development_only=True,
        chromosomes=CHROMS,
        aliases=aliases,
        exclusion_counts=Counter(selection["excluded"].values()),
        calibration="HOLD",
        sealed_count=len(sealed),
        hashes={
            k: cohort[k]
            for k in (
                "identity",
                "reservation",
                "handoff",
                "release",
                "validation",
                "dna_maps",
                "sources",
            )
        }
        | {
            "pilot": PILOT,
            "extension": EXTENSION,
            "aliases": ext["aliases"],
            "split": ext["split"],
            "screen": sums["development/screen.json"],
        },
    )
    return selection


def arguments(parser):
    for name in ("data", "evo", "pilot", "archive", "out"):
        parser.add_argument("--" + name, type=Path, required=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    arguments(parser)
    args = parser.parse_args()
    plan = derive(args.data, args.evo, args.pilot, args.archive)
    print(write(args.out, encode(plan)), plan["exclusion_counts"])
