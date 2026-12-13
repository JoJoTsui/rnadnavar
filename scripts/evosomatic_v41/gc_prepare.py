"""Stage the original WES caller privately and combine exactly two authenticated sheets."""

import argparse
import json
from pathlib import Path

from gc_inputs import ROSTER, pilot, sheet
from selection import checked_copy, digest, encode, read_checked, require, write


def samples(raw, people, receipt):
    report = json.loads(read_checked(raw / "inputs.json", receipt))
    require(
        report["roster"] == ROSTER
        and not report["fit_allowed"]
        and set(report["sha256"])
        == {
            Path(m["path"]).name
            for assays in people.values()
            for mates in assays.values()
            for m in mates
        }
        and len(set(report["sha256"].values())) == 12,
        "source receipt",
    )
    rows = []
    for sample, assays in people.items():
        text = read_checked(raw / (sample + ".csv"), report["sheets"][sample])
        require(text == sheet(sample, assays), "source reassignment")
        rows.extend(text.splitlines(keepends=True)[int(bool(rows)) :])
    return b"".join(rows)


def verify(work, people, pin):
    launch = work / "launch"
    read_checked(launch / "SHA256SUMS", pin)
    sources = json.loads((launch / "sources.json").read_bytes())
    require(sources["roster"] == ROSTER, "unexpected launch roster")
    expected = samples(work / "raw", people, sources["inputs"])
    require((launch / "samples.csv").read_bytes() == expected, "launch sheet mismatch")
    panel = json.loads((work / "dna-check/identity.json").read_bytes())
    require(
        panel["roster"] == ROSTER
        and panel["scope"] == "dna_only"
        and panel["controls"] == 36
        and panel["control_identity"] is True
        and panel["passed"] is True
        and set(panel["checks"]) == set(people)
        and all(c["tumor"]["matched"] is True for c in panel["checks"].values()),
        "identity quarantine",
    )


def relocate(data, out, name):
    if name.endswith("/run_deepsomatic.py"):
        dump = b"  logging.info('env = %s', env)\n"
        require(data.count(dump) == 1, "review changed DeepSomatic environment logging")
        data = data.replace(dump, b"")
    prefix = str(out).encode() + b"/"
    relocated = data.replace(b"/opt/", prefix)
    require(relocated.replace(prefix, b"/opt/") == data, "non-path edit")
    return relocated


def prepare(args):
    people = pilot(args.roster)
    if args.verify:
        verify(args.work, people, args.receipt)
        return
    rows = samples(args.work / "raw", people, args.receipt)
    out = args.work / "launch"
    out.mkdir()
    manifest = {"samples.csv": write(out / "samples.csv", rows)}
    # The compute image lacks the login host's /opt installation.
    paths = [
        "deepvariant/bin/deepsomatic/run_deepsomatic",
        "deepvariant/bin/deepsomatic/run_deepsomatic.py",
    ]
    for tool in (
        "call_variants",
        "make_examples_somatic",
        "postprocess_variants",
        "vcf_stats_report",
        "runtime_by_region_vis",
    ):
        paths.extend(("deepvariant/bin/" + tool, "deepvariant/bin/" + tool + ".zip"))
    paths.extend(
        p.relative_to(args.opt).as_posix()
        for p in sorted((args.opt / "models/deepsomatic/wes").rglob("*"))
        if p.is_file()
    )
    require("models/deepsomatic/wes/saved_model.pb" in paths, "WES model missing")
    originals = {}
    for name in paths:
        source = args.opt / name
        target = out / name
        target.parent.mkdir(exist_ok=True, parents=True)
        h = originals[name] = digest(source)
        if name.startswith("deepvariant/") and not name.endswith(".zip"):
            data = read_checked(source, h)
            manifest[name] = write(target, relocate(data, out, name))
            if target.suffix != ".py":
                target.chmod(0o700)
        else:
            checked_copy(source, target, h)
            manifest[name] = h
    manifest["sources.json"] = write(
        out / "sources.json",
        encode({"roster": ROSTER, "inputs": args.receipt, "originals": originals}),
    )
    print(
        write(
            out / "SHA256SUMS",
            "".join(f"{h}  {f}\n" for f, h in sorted(manifest.items())).encode(),
        )
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path)
    parser.add_argument("roster", type=Path)
    parser.add_argument(
        "receipt", help="SHA-256 of inputs.json, or launch/SHA256SUMS for --verify"
    )
    parser.add_argument("--verify", action="store_true")
    parser.add_argument("--opt", type=Path, default=Path("/opt"))
    prepare(parser.parse_args())
