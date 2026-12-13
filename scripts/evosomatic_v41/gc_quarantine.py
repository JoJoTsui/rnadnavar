"""Isolate repeated DeepSomatic RNA alleles before consensus in the two-donor pilot."""

import argparse
import gzip
import itertools
import shutil
from collections import Counter
from pathlib import Path

import pysam
from selection import digest, encode, read_checked, require, write

MODULE = "modules/nf-core/bcftools/norm/main.nf"
ORIGINAL = "6e60e1ad2e2318d6a70f1c90c75ec66d11540e671dc109cf2455e2698abab09a"


def stage(source, target):
    # Change only a private copy. The unfiltered VCF stays in the task directory.
    body = read_checked(source / MODULE, ORIGINAL).decode()
    body = body.replace(
        '    """\n    bcftools norm',
        '''    def isolate = prefix ==~ /GC0[12]RT(_realign)?_vs_GC0[12]DN[.]deepsomatic[.]variants[.]dec[.]norm/
    def name = "${prefix}.${extension}"
    def raw = isolate ? "source/${name}" : name
    def check = isolate ? "${System.getenv('PY')} -B ${System.getenv('GC_ISOLATE')} split ${raw} ${name}" : ":"
    """
    mkdir source
    bcftools norm''',
    ).replace("--output ${prefix}.${extension}", "--output ${raw}")
    body = body.replace("    # Create index", "    ${check}\n    # Create index")
    require(body.count("${check}") == 1 and "def isolate" in body, "normalizer drift")
    shutil.copytree(
        source,
        target,
        ignore=lambda p, _: ["main.nf"] if Path(p) == (source / MODULE).parent else [],
    )
    write(target / MODULE, body.encode())


def split(source, target):
    require(not target.exists() and target.name == source.name, "unsafe destination")
    excluded = target.with_suffix(".quarantine.tsv")
    counts = Counter(records=0, retained=0, repeated=0, excluded=0, discordant=0)
    with (
        gzip.open(source, "rb") as src,
        pysam.BGZFile(str(target), "wb") as out,
        excluded.open("xb") as audit,
    ):
        for line in src:
            require(line.startswith(b"#"), "missing VCF header")
            out.write(line)
            if line.startswith(b"#CHROM\t"):
                break
        else:
            raise ValueError("missing VCF columns")
        for _, group in itertools.groupby(src, lambda line: line.split(b"\t", 2)[:2]):
            rows = [(tuple(line.split(b"\t", 5)[3:5]), line) for line in group]
            multiplicity = Counter(key for key, _ in rows)
            counts["records"] += len(rows)
            counts["repeated"] += sum(n > 1 for n in multiplicity.values())
            for key, line in rows:
                require(len(key) == 2 and b"," not in key[1], "expected decomposed VCF")
                if multiplicity[key] == 1:
                    out.write(line)
                    counts["retained"] += 1
                else:
                    audit.write(line)
                    counts["excluded"] += 1
            if len(rows) != len(multiplicity):
                counts["discordant"] += sum(
                    len({line for k, line in rows if k == key}) > 1
                    for key in multiplicity
                )
    require(
        counts["records"] == counts["retained"] + counts["excluded"], "incomplete split"
    )
    report = {
        "counts": counts,
        "source": digest(source),
        "retained": digest(target),
        "excluded": digest(excluded),
    }
    write(target.with_suffix(".quarantine.json"), encode(report))
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("stage", "split"))
    parser.add_argument("source", type=Path)
    parser.add_argument("target", type=Path)
    args = parser.parse_args()
    (stage if args.action == "stage" else split)(args.source, args.target)
