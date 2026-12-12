"""Audit public small-variant truth and scoring territory independently of model calls."""

import argparse
import gzip
import hashlib
import json
from bisect import bisect_right
from collections import Counter, defaultdict
from pathlib import Path

import pysam
from selection import encode, require, write


def merge(rows):
    result = []
    for a, b in sorted(rows):
        if result and a <= result[-1][1]:
            result[-1] = (result[-1][0], max(result[-1][1], b))
        else:
            result.append((a, b))
    return result


def bed(path, lengths):
    groups = defaultdict(list)
    with (gzip.open if path.suffix == ".gz" else open)(path, "rt") as f:
        for line in f:
            if line.startswith(("#", "track", "browser")) or not line.strip():
                continue
            c, low, high = line.split()[:3]
            a, b = int(low), int(high)
            require(0 <= a < b <= lengths[c], "out of reference BED")
            groups[c].append((a, b))
    return {c: merge(rows) for c, rows in groups.items()}


def overlap(left, right, subtract=False):
    """Intersect, or subtract right from left. Inputs are merged half-open runs."""
    result = []
    j = 0
    for a, b in left:
        while j < len(right) and right[j][1] <= a:
            j += 1
        k = j
        while k < len(right) and right[k][0] < b:
            lo, hi = right[k]
            if subtract and a < lo:
                result.append((a, lo))
            if not subtract:
                result.append((max(a, lo), min(b, hi)))
            a = max(a, hi)
            k += 1
        if subtract and a < b:
            result.append((a, b))
    return result


def inside(rows, start, ref):
    i = bisect_right(rows, (start, float("inf"))) - 1
    return i >= 0 and start + len(ref) <= rows[i][1]


def bases(rows):
    return sum(b - a for a, b in rows)


def wes_mask(territory, confidence, lengths):
    targets = bed(next(territory.glob("*.bed6.gz")), lengths)
    hc = bed(confidence, lengths)
    protected = bed(territory / "protected.bed", lengths)
    calling = bed(territory / "calling.bed", lengths)
    scoring = bed(territory / "scoring.bed", lengths)
    rna = bed(territory / "rna-applybqsr.bed", lengths)
    autosomes = {f"chr{i}" for i in range(1, 23)}
    require(
        set(scoring) == autosomes and set(calling) == set(targets), "territory contigs"
    )
    outside = 0
    for c, rows in targets.items():

        def pad(r, n, limit=lengths[c]):
            return merge((max(0, a - n), min(limit, b + n)) for a, b in r)

        permitted = overlap(
            pad(rows, 128), pad(protected.get(c, []), 10000), subtract=True
        )
        require(permitted == calling[c], f"calling region drift {c}")
        if c in autosomes:
            score = overlap(overlap(rows, hc[c]), permitted)
            require(score == scoring[c], f"scoring region drift {c}")
            outside += bases(overlap(score, rna.get(c, []), subtract=True))
    return scoring, {
        "bases": sum(map(bases, scoring.values())),
        "intervals": sum(map(len, scoring.values())),
        "outside_rna_bqsr": outside,
        "calling_bases": sum(map(bases, calling.values())),
    }


def variants(path, ref):
    with gzip.open(path, "rt") as f:
        for row in f:
            if row.startswith("#"):
                continue
            fields = row.rstrip().split("\t")
            c, pos, _, r, alt, _, flt = fields[:7]
            start = int(pos) - 1
            require(ref.fetch(c, start, start + len(r)).upper() == r, "REF mismatch")
            yield c, start, r, alt, flt, fields[9:]


def counts(keys):
    snvs = sum(len(k[2]) == len(k[3]) == 1 for k in keys)
    return {"snv": snvs, "other": len(keys) - snvs}


def wes(root):
    inputs = root / "SEQC2/inputs"
    raw = root / "publisher/SQ"
    report = {}
    with pysam.FastaFile(
        str(inputs / "reference/Homo_sapiens_assembly38.fasta")
    ) as ref:
        scoring, report["mask"] = wes_mask(
            inputs / "territory",
            raw / "High-Confidence_Regions_v1.2.bed",
            dict(zip(ref.references, ref.lengths)),
        )
        confidence = Counter()
        selected = {"publisher_pass": set(), "highconf": set()}
        for file in sorted(raw.glob("*.vcf.gz")):
            for c, a, r, alt, flt, _ in variants(file, ref):
                if not inside(scoring.get(c, []), a, r):
                    continue
                flags = set(flt.split(";"))
                require(
                    flags in ({"PASS", "HighConf"}, {"PASS", "MedConf"}),
                    "unknown confidence",
                )
                confidence[flt] += 1
                for mode, accepted in selected.items():
                    if mode == "highconf" and "HighConf" not in flags:
                        continue
                    for allele in alt.split(","):
                        key = c, a, r, allele
                        require(key not in accepted, "duplicate publisher allele")
                        accepted.add(key)
        for mode, keys in selected.items():
            for view in ("sites", "truth"):
                path = inputs / "truth" / f"full-wes.{mode}.{view}.vcf.gz"
                seen = set()
                for c, a, r, alt, flt, samples in variants(path, ref):
                    require(
                        flt == "PASS"
                        and samples == (["0/1"] if view == "truth" else []),
                        "unexpected truth format",
                    )
                    key = c, a, r, alt
                    require(key not in seen, "duplicate prepared allele")
                    seen.add(key)
                require(
                    seen == keys,
                    f"{mode} difference prepared {len(seen)} source {len(keys)} symmetric {len(seen ^ keys)}",
                )
            report[mode] = counts(keys)
        report["confidence"] = confidence
    require(
        report["publisher_pass"] == {"snv": 1149, "other": 41}
        and report["highconf"] == {"snv": 1077, "other": 38},
        "unexpected WES positives",
    )
    return report


def hg(root, version):
    folder = root / "publisher" / version
    masks = {}
    report = {}
    with pysam.FastaFile(str(root / "HG008/reference.fa")) as ref:
        lengths = dict(zip(ref.references, ref.lengths))
        require(lengths["chr20"] == 64444167, "wrong build")
        for name in ("all", "nogermlineinterference"):
            masks[name] = bed(next(folder.glob(f"*_{name}.bed")), lengths)
        # The released v0.3 BEDs are not strictly nested. Never silently
        # intersect them. Independently verified with bedtools subtract.
        outside = {
            c: overlap(rows, masks["all"][c], subtract=True)
            for c, rows in masks["nogermlineinterference"].items()
        }
        extra = (
            sum(map(len, outside.values())),
            sum(map(bases, outside.values())),
            bases(outside["chr20"]),
        )
        require(
            extra == ((46, 4046, 169) if version == "G3" else (0, 0, 0)),
            "unexpected mask difference",
        )
        report["nogermline_outside_all"] = {
            "intervals": extra[0],
            "bases": extra[1],
            "chr20_bases": extra[2],
            "chr20_intervals": outside["chr20"],
        }
        report["chr20"] = {
            name: {"bases": bases(m["chr20"]), "intervals": len(m["chr20"])}
            for name, m in masks.items()
        }
        vcf = next(folder.glob("*_tumorvariants.vcf.gz"))
        keys = set()
        filters = Counter()
        selected = {k: set() for k in masks}
        chr20 = []
        multi = 0
        for c, a, r, alt, flt, samples in variants(vcf, ref):
            require(len(samples) == 1 and flt in {".", "PASS"}, "unexpected tumor VCF")
            filters[flt] += 1
            multi += int("," in alt)
            if c == "chr20":
                chr20.append((a, r, alt))
            for allele in alt.split(","):
                key = c, a, r, allele
                require(key not in keys, "duplicate HG008 allele")
                keys.add(key)
                if c == "chr20":
                    for name, mask in masks.items():
                        if inside(mask[c], a, r):
                            selected[name].add(key)
        with pysam.TabixFile(str(vcf)) as tabix:
            require(
                len(list(tabix.fetch("chr20"))) == len(chr20), "index coverage mismatch"
            )
        for name, used in selected.items():
            report["chr20"][name].update(
                alt_alleles=counts(used),
                records=sum(inside(masks[name]["chr20"], a, r) for a, r, _ in chr20),
            )
        report["nogermline_outside_all"]["chr20_alleles"] = counts(
            selected["nogermlineinterference"] - selected["all"]
        )
        report.update(
            filters=filters,
            multiallelic_records=multi,
            alt_alleles=counts(keys),
            chr20_records=len(chr20),
            chr20_unmasked_alt=counts([row for row in keys if row[0] == "chr20"]),
        )
    return report


def audit(root):
    sources = json.loads((root / "sources.json").read_bytes())
    require(sources["training_allowed"] is False, "benchmark exposure")
    with (
        pysam.FastaFile(str(root / "HG008/reference.fa")) as bcm,
        pysam.FastaFile(
            str(root / "SEQC2/inputs/reference/Homo_sapiens_assembly38.fasta")
        ) as wes_ref,
    ):

        def sha(ref):
            return hashlib.sha256(ref.fetch("chr20").upper().encode()).hexdigest()

        refs = [sha(bcm), sha(wes_ref)]
        require(refs[0] == refs[1], "incompatible chr20 references")
    report = {"seqc2": wes(root), "chr20_reference_sha256": refs, "hg008": {}}
    print(report, flush=True)
    for v, d in [("0.3", "G3"), ("0.4", "G4/GRCh38")]:
        report["hg008"][v] = hg(root, d)
        print(v, report["hg008"][v], flush=True)
    print(write(root / "truth.json", encode(report)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    audit(parser.parse_args().root)
