"""Build a private, frozen gastric cancer crosswalk and nominate two training donors."""

import argparse
import csv
import gzip
import hashlib
import re
from pathlib import Path

from selection import encode, read_checked, require, write

PINS = {
    "PRJNA505380.metadata.tsv": "6431497d7efb3d4375fb7f00d365e5e8ba0bb89fe555b8419cff50a9796cf597",
    "PRJNA508414.metadata.tsv": "d8b456ab60389a5bbe4d94c0d2f235a060d34c4661abd29dc9fe1f263a6cb141",
    "filelist.txt": "f380a88cb7b54135e763f8db80fe8c98023c2dfb141ad3970d3e6296d4a7b80b",
    "GSE122401_family.soft.gz": "12ceeea69374e90ba9c432303ca3937f60e3aa6f03cc9307c6e45622066f4297",
}
SEED = "rnadnavar-gc-1213-v1"


def read(path):
    return read_checked(path, PINS[path.name])


def runs(path, assay):
    rows = list(csv.DictReader(read(path).decode().splitlines(), delimiter="\t"))
    result = {r["sample_alias"]: r for r in rows}
    require(
        len(result) == len(rows) == len({r["run_accession"] for r in rows}) == 160,
        "ambiguous alias or run",
    )
    require(all(r["library_strategy"] == assay for r in rows), "assay drift")
    return result


def bridge(files, titles, dna, rna):
    # GEO filenames bind the RNA accession to a lab alias. Adjacent tissue
    # establishes the donor link only. It never substitutes for normal DNA.
    links = {}
    for name in files:
        gsm, lab = name.split("_")[:2]
        require(links.setdefault(gsm, lab) == lab, "conflicting GEO files")
    require(
        links.keys() == rna.keys() == titles.keys()
        and set(links.values()) == dna.keys()
        and len(links) == len(dna),
        "non-bijective GEO linkage",
    )
    donors = {}
    for gsm, lab in links.items():
        tissue, pat = titles[gsm].split()
        role = {"adjacent": "N", "Tumor": "T"}[tissue]
        require(
            re.fullmatch("Pat[0-9]+", pat)
            and lab.endswith(role)
            and rna[gsm]["sample_title"] == titles[gsm]
            and dna[lab]["library_name"] == dna[lab]["experiment_alias"] == lab,
            "tissue or alias mismatch",
        )
        pair = donors.setdefault(pat, {})
        require(role not in pair, "duplicate tissue")
        pair[role] = {"gsm": gsm, "lab": lab}
    require(
        all(set(pair) == {"N", "T"} for pair in donors.values()), "incomplete pairing"
    )
    return donors


def pair(row, folder):
    run = row["run_accession"]
    paths = row["fastq_ftp"].split(";")
    if row["library_layout"] != "PAIRED" or len(paths) != 2:
        return None
    files = dict(
        zip(
            (Path(f).name for f in paths),
            zip(
                row["fastq_bytes"].split(";"), row["fastq_md5"].split(";"), strict=True
            ),
            strict=True,
        )
    )
    names = [f"{run}_{i}.fastq.gz" for i in (1, 2)]
    if set(names) != files.keys():
        return None
    out = []
    for name in names:
        path = folder / name
        size, h = files[name]
        if (
            not path.is_file()
            or path.stat().st_size != int(size)
            or not re.fullmatch("[a-f0-9]{32}", h)
        ):
            return None
        out.append({"path": str(path), "bytes": int(size), "md5": h})
    return out


def allocation(eligible):
    ranked = sorted(
        eligible, key=lambda p: hashlib.sha256(f"{SEED}/{p}".encode()).digest()
    )
    require(
        len(ranked) == len(set(ranked)) == 47, "eligibility changed, version the roster"
    )
    return {
        "pilot": ranked[:2],
        "unused_training": ranked[2:20],
        "calibration_reserve": ranked[20:30],
        "evaluation_reserve": ranked[30:],
    }


def create(args):
    dna = runs(args.dna, "WXS")
    rna = runs(args.rna, "RNA-Seq")
    public = args.publisher
    files = set(
        re.findall(r"GSM\d+_[^\s/]+\.txt\.gz", read(public / "filelist.txt").decode())
    )
    require(
        len(files) == 320
        and files
        == {
            p.name for p in args.rsem.glob("GSM*_*") if p.is_file() and p.stat().st_size
        },
        "publisher file inventory",
    )
    soft = gzip.decompress(read(public / "GSE122401_family.soft.gz")).decode()
    titles = {
        s.splitlines()[0].strip(): re.search(
            r"^!Sample_title = (.*)$", s, re.MULTILINE
        )[1].strip()
        for s in soft.split("^SAMPLE = ")[1:]
    }
    donors = bridge(files, titles, dna, rna)
    linked = {}
    excluded = {}
    for pat, row in donors.items():
        raw = {
            "DN": pair(dna[row["N"]["lab"]], args.wes_fastq),
            "DT": pair(dna[row["T"]["lab"]], args.wes_fastq),
            "RT": pair(rna[row["T"]["gsm"]], args.rna_fastq),
        }
        missing = [k for k, v in raw.items() if v is None]
        if missing:
            excluded[pat] = missing
        else:
            linked[pat] = raw
    roles = allocation(linked)
    pilots = {p: linked[p] for p in roles["pilot"]}
    require(
        len(
            {
                mate["md5"]
                for assays in pilots.values()
                for mates in assays.values()
                for mate in mates
            }
        )
        == 12,
        "shared source file",
    )
    roster = {
        "schema": "gc.link.1",
        "metadata": PINS,
        "seed": SEED,
        "links": donors,
        "excluded_assays": excluded,
        "allocation": roles,
        "pilot_inputs": pilots,
        "fit_allowed": False,
    }
    print(
        write(args.out, encode(roster)),
        len(donors),
        len(linked),
        len(pilots),
        flush=True,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("dna", "rna", "publisher", "rsem", "wes-fastq", "rna-fastq", "out"):
        parser.add_argument("--" + arg, type=Path, required=True)
    create(parser.parse_args())
