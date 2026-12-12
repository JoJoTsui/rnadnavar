"""Restrict each public HG008 truth/mask pair to the actual chr20 extraction."""

import argparse
import gzip
import json
from pathlib import Path

import pysam
from selection import digest, encode, read_checked, require, write
from truth import bases, bed, inside

TRUTH = "4c83253350fde926a620dea710c64c07f704a51582ce989ebe3aae693c08c0a0"


def project(root):
    audit = json.loads(read_checked(root / "truth.json", TRUTH))["hg008"]
    out = root / "HG008/chr20"
    out.mkdir()
    view = {}
    with pysam.FastaFile(str(root / "HG008/reference.fa")) as ref:
        lengths = dict(zip(ref.references, ref.lengths))
    for version, folder in (("0.3", "G3"), ("0.4", "G4/GRCh38")):
        directory = root / "publisher" / folder
        vcf = next(directory.glob("*_tumorvariants.vcf.gz"))
        with gzip.open(vcf, "rb") as f:
            header = [line for line in f if line.startswith(b"#")]
        with pysam.TabixFile(str(vcf)) as reader:
            records = list(reader.fetch("chr20"))
        require(len(records) == audit[version]["chr20_records"], "index drift")
        for mask in ("all", "nogermlineinterference"):
            name = f"v{version}.{mask}"
            regions = bed(next(directory.glob(f"*_{mask}.bed")), lengths)["chr20"]
            expected = audit[version]["chr20"][mask]
            require(bases(regions) == expected["bases"], "mask size drift")
            rows = []
            for row in records:
                fields = row.split("\t")
                if inside(regions, int(fields[1]) - 1, fields[3]):
                    rows.append(row)
            require(len(rows) == expected["records"], "projection count drift")
            roi = out / (name + ".bed")
            truth = out / (name + ".vcf.gz")
            h = write(roi, "".join(f"chr20\t{a}\t{b}\n" for a, b in regions).encode())
            with pysam.BGZFile(str(truth), "wb") as f:
                f.write(b"".join(header))
                f.write(("\n".join(rows) + "\n").encode())
            pysam.tabix_index(str(truth), preset="vcf")
            with pysam.TabixFile(str(truth)) as reader:
                require(list(reader.fetch("chr20")) == rows, "indexed replay mismatch")
            view[name] = {
                "bed": h,
                "vcf.gz": digest(truth),
                "vcf.gz.tbi": digest(Path(str(truth) + ".tbi")),
                "source": digest(vcf),
                "records": len(rows),
                "bases": bases(regions),
            }
    print(write(out / "views.json", encode(view)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    project(parser.parse_args().root)
