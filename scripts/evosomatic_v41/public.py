"""Copy the pinned public benchmark inputs without any prediction outputs."""

import argparse
import hashlib
import json
from pathlib import Path

import pysam
from selection import checked_copy, digest, encode, read_checked, require, write

SEQC = "492f2d0f6d42f41b24b1c558a288efc0bcffb61c6222bdff9a2f48adf67726f9"
HG = "be6c5ddbbaa0655d48cabce0b8319a7c2e9a8625255a20a16faad157d9961136"
PUBLISHER = "1c2debf61f6347ce9dc9baa4c16d2ea3a9141b11e23dc6ac6b476f1858c626a0"


def stage_source(src, dst, h):
    if dst.exists():
        require(not dst.is_symlink() and digest(dst) == h, f"bad partial file {dst}")
    else:
        checked_copy(src, dst, h)


def copy_inputs(src, dst, expected, keep):
    rows = read_checked(src / "SHA256SUMS", expected).decode().splitlines()
    hashes = {}
    for row in rows:
        h, name = row.split("  ", 1)
        if keep(name):
            path = dst / name
            path.parent.mkdir(exist_ok=True, parents=True)
            stage_source(src / name, path, h)
            hashes[name] = h
    return hashes


def publisher(src, dst, seqc):
    hashes = {
        p.relative_to(src).as_posix(): digest(p)
        for p in sorted(src.rglob("*"))
        if p.is_file()
    }
    lines = "".join(f"{h}  {name}\n" for name, h in sorted(hashes.items()))
    require(
        hashlib.sha256(lines.encode()).hexdigest() == PUBLISHER,
        "publisher checksum drift",
    )
    for name, h in hashes.items():
        if name.startswith("SQ/") and not name.endswith(".md"):
            require(
                seqc["inputs/truth/" + Path(name).name] == h, "SEQC2 publisher mismatch"
            )
        target = dst / name
        target.parent.mkdir(parents=True, exist_ok=True)
        stage_source(src / name, target, h)
    if (dst / "SHA256SUMS").exists():
        read_checked(dst / "SHA256SUMS", PUBLISHER)
    else:
        write(dst / "SHA256SUMS", lines.encode())


def verify_matched(path, ref, sample, chroms):
    pysam.quickcheck(str(path))
    with (
        pysam.AlignmentFile(str(path), reference_filename=str(ref)) as bam,
        pysam.FastaFile(str(ref)) as reference,
    ):
        require(
            bam.has_index()
            and {r["SM"] for r in bam.header.to_dict()["RG"]} == {sample},
            "sample or index mismatch",
        )
        for c in chroms:
            require(
                bam.get_reference_length(c) == reference.get_reference_length(c)
                and next(bam.fetch(c), None) is not None,
                "missing or incompatible contig",
            )


def verify_reordered(source, root):
    expected = {}
    for f in ("WES.md5", "SEQC-II_bai.md5"):
        for row in (root / "provenance/seqc2-publisher" / f).read_text().splitlines():
            if row.strip():
                h, path = row.split()
                expected[Path(path).name] = h
    checks = {}
    for key, tag in [("tumor", "T"), ("normal", "N")]:
        original = source / f"WES_LL_{tag}_1.bwa.dedup.bam"
        bai = original.with_suffix(".bai")
        for p in (original, bai):
            with p.open("rb") as f:
                value = hashlib.file_digest(f, "md5").hexdigest()
            require(expected[p.name] == value, "publisher WES DNA mismatch")
            checks[p.name] = value
        with (
            pysam.AlignmentFile(str(original), index_filename=str(bai)) as before,
            pysam.AlignmentFile(
                str(root / f"inputs/alignments/dna_{key}.bam")
            ) as after,
        ):

            def counts(b):
                return {
                    row.contig: (row.mapped, row.unmapped)
                    for row in b.get_index_statistics()
                    if row.mapped or row.unmapped
                }

            # Picard ReorderSam moved records on two absent decoys to unplaced.
            original_counts = counts(before)
            missing = {c: original_counts.pop(c) for c in ("HCV-1", "HCV-2")}
            moved = sum(sum(pair) for pair in missing.values())
            require(
                set(missing).isdisjoint(after.references)
                and counts(after) == original_counts
                and moved == {"tumor": 72, "normal": 95}[key]
                and before.nocoordinate + moved == after.nocoordinate
                and before.mapped + before.unmapped == after.mapped + after.unmapped,
                "unexplained alignment change",
            )
            checks[key + "_unplaced_from_decoys"] = missing
    return checks


def stage(args):
    root = args.out
    root.mkdir(exist_ok=True)
    require(not (root / "sources.json").exists(), "completed benchmark already exists")
    wes = root / "SEQC2"
    hg = root / "HG008"
    paths = (
        "inputs/alignments/",
        "inputs/reference/",
        "inputs/truth/",
        "inputs/territory/",
        "provenance/seqc2-publisher/",
        "provenance/reorder-",
        "provenance/prepared-full-wes.json",
    )
    a = copy_inputs(args.seq, wes, SEQC, lambda name: name.startswith(paths))
    b = copy_inputs(args.hg, hg, HG, lambda name: True)
    publisher(args.publisher, root / "publisher", a)
    records = json.loads(
        read_checked(
            args.features,
            "82b7ff05fcf7ad5fab3f6bda791596e30df0d040966f61d51fade033a8cb6376",
        )
    )["cohorts"]
    require(
        records["HG008"]["domain_sha256"]
        == hashlib.sha256(b"chr20\t0\t64444167\n").hexdigest(),
        "HG008 domain",
    )
    ref = "inputs/reference/Homo_sapiens_assembly38.fasta"
    require(
        records["WES_LL"]["domain_sha256"] == a["inputs/territory/calling.bed"],
        "WES domain",
    )
    for s, src, table, reference, paths in [
        (
            "WES_LL",
            wes,
            a,
            ref,
            {
                "normal": ("inputs/alignments/dna_normal.bam", "WES_LL_N_1"),
                "tumor": ("inputs/alignments/dna_tumor.bam", "WES_LL_T_1"),
                "rna": ("inputs/alignments/rna_tumor.cram", "WES_LL_RT_1"),
            },
        ),
        (
            "HG008",
            hg,
            b,
            "reference.fa",
            {"normal": ("normal.bam", "HG008-N-D"), "tumor": ("tumor.bam", "HG008-T")},
        ),
    ]:
        r = records[s]
        require(
            table[reference] == r["reference_sha256"]
            and r["input_sha256"] == {k: table[v[0]] for k, v in paths.items()}
            and not r["fit_allowed"],
            "feature linkage",
        )
        for name, sample in paths.values():
            verify_matched(src / name, src / reference, sample, r["chromosomes"])
    checks = verify_reordered(args.original, wes)
    report = {
        "WES_LL": a,
        "HG008": b,
        "wes_publisher_checks": checks,
        "publisher_inventory": PUBLISHER,
        "source_lists": {"SEQC2": SEQC, "HG008": HG},
        "features": digest(args.features),
        "training_allowed": False,
    }
    print(write(root / "sources.json", encode(report)), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("seq", "hg", "original", "publisher", "features", "out"):
        parser.add_argument("--" + name, type=Path, required=True)
    stage(parser.parse_args())
