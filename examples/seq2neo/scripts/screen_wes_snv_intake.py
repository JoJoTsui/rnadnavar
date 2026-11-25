"""Screen the canonical SNV intake against both sequenced DNA samples."""
import argparse
import hashlib
import json
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import polars as pl
import pyarrow
import pyarrow.parquet as pq
import pysam

import audit_wes_germline_scout
import batch_wes_template_observations
import review_wes_alt2_templates
from audit_wes_germline_scout import summarize_templates
from batch_wes_template_observations import iter_template_observations


def sha(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as f:
        for b in iter(lambda:f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def stat(path):
    f = Path(path).stat()
    return [f.st_ino, f.st_size, f.st_mtime_ns]


def verify_source(source):
    if (stat(source["bam"]) != source["stat"] or stat(source["index"]) != source["index_stat"]
        or sha(source["index"]) != source["index_sha256"]):
        raise ValueError("BAM or index differs from the pinned source receipt")


def counts(templates, ref, alt, role):
    values = summarize_templates(templates, ref, alt)
    values["alt_reads"] = sum(ob[0] == alt for reads in templates.values() for ob in reads)
    values["concordant_alt_fragments"] = sum(
        {ob[1] for ob in reads if ob[0] == alt} == {64, 128} and all(ob[0] == alt for ob in reads)
        for reads in templates.values()
    )
    return {f"{role}_{key}": value for key, value in values.items()}


def exact_count_columns():
    return ("sample_id", "kind", "chrom", "pos", "ref", "alt", "key", "supervised_eligible")


def scan(sample, receipt, intake, out_dir):
    start = time.monotonic()
    alias = sample["sample_id"]
    pinned = {role:sample["sources"][role] for role in ("tumor","normal")}
    for source in pinned.values():
        verify_source(source)
    original = intake / "masked_candidate_intake" / f"{alias}.parquet"
    if sha(original) != receipt["sha256"]:
        raise ValueError("intake content disagrees with pinned hash")
    frame = pl.read_parquet(original).sort("chrom","pos","ref","alt")
    invalid = frame.filter(
        (pl.col("sample_id") != alias) | (pl.col("kind") != "SNV")
        | pl.col("chrom").is_in(["chr1", "chr21", "chr22"]) | (pl.col("pos") <= 0)
        | ~pl.col("ref").str.contains(r"^[ACGT]$") | ~pl.col("alt").str.contains(r"^[ACGT]$")
        | (pl.col("ref") == pl.col("alt")) | pl.col("supervised_eligible")
    )
    exact_cols = ("chrom", "pos", "ref", "alt")
    if (frame.height != receipt["rows"] or frame["key"].n_unique() != frame.height
        or frame.select(pl.struct(*exact_cols).n_unique()).item() != frame.height
        or any(frame.select(*exact_count_columns()).null_count().row(0)) or invalid.height):
        raise ValueError("invalid SNV intake row, fit identity or exact allele")
    chrom_groups = frame.select("chrom","pos","ref","alt").partition_by("chrom",maintain_order=True)
    collected = {}
    for role, source in pinned.items():
        values = []
        with pysam.AlignmentFile(source["bam"],"rb",index_filename=source["index"],require_index=True) as bam:
            for block in chrom_groups:
                chrom = block["chrom"][0]
                rows = block.select("pos","ref","alt").iter_rows()
                row = next(rows,None)
                positions = block["pos"].unique(maintain_order=True).to_numpy() - 1
                for pos,templates in iter_template_observations(bam,chrom,positions):
                    while row and row[0] == pos+1:
                        key = dict(zip(exact_cols, (chrom, *row), strict=True))
                        values.append(key | counts(templates,row[1],row[2],role))
                        row = next(rows,None)
                if row is not None:
                    raise ValueError("missing aligned locus in batch replay")
        if len(values) != frame.height:
            raise ValueError("unexpected template metrics row count")
        measurements = pl.DataFrame(values, schema_overrides={"pos":frame.schema["pos"]})
        if not measurements.select(*exact_cols).equals(frame.select(*exact_cols)):
            raise ValueError("measurement order differs from intake identity")
        collected[role] = measurements.drop(*exact_cols)
    for source in pinned.values():
        verify_source(source)
    provisional = any(s["index_status"]=="timestamp_older" for s in pinned.values())
    combined = frame.hstack(collected["tumor"]).hstack(collected["normal"]).with_columns(
        index_evidence_provisional=pl.lit(provisional)
    )
    mask = ((pl.col("tumor_concordant_alt_fragments")==1) & (pl.col("tumor_alt")==1) & (pl.col("tumor_alt_reads")==2)
            & (pl.col("normal_depth")>0) & (pl.col("normal_alt_reads")==0))
    selected = combined.filter(mask)
    result = {
        "canonical_sample":alias,"rows":combined.height,
        "q20_one_concordant_and_no_normal_alt_reads":selected.height,
        "q20_one_concordant_by_normal_depth":{"1_to_19":selected.filter(pl.col("normal_depth")<20).height,
                                              "20_plus":selected.filter(pl.col("normal_depth")>=20).height},
        "index_evidence_provisional":provisional,"intake_sha256":receipt["sha256"],"alignments":pinned,
        "seconds":round(time.monotonic()-start,2),
    }
    product = out_dir / f"{alias}.parquet"
    tmp = product.with_suffix(".tmp")
    combined.write_parquet(tmp,compression="zstd")
    if pq.ParquetFile(tmp).metadata.num_rows != combined.height:
        raise ValueError("incomplete evidence parquet")
    tmp.replace(product)
    result["sha256"] = sha(product)
    publish(out_dir/f"{alias}.json",result)
    return result


def publish(path, result):
    tmp = path.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(result,indent=2)+"\n")
    tmp.replace(path)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("intake","sources","roster","output"):
        parser.add_argument(name,type=Path)
    parser.add_argument("--sample",action="append")
    parser.add_argument("--workers",type=int,default=1,choices=range(1,4))
    args = parser.parse_args()
    args.output.mkdir(parents=True)
    manifests = json.loads((args.intake/"summary.json").read_text())
    inputs = json.loads(args.sources.read_text())
    receipts = {row["canonical_sample"]:row["masked_intake_artifact"] for row in manifests["samples"]}
    source = {row["sample_id"]:row for row in inputs["samples"]}
    roster = json.loads(args.roster.read_text())
    groups = {row["canonical_alias"]:tuple(row["source_group"]) for row in roster["samples"]}
    if (receipts.keys() != source.keys() or groups.keys() != source.keys() or len(source) != 44
        or str(args.roster) != manifests["inputs"]["roster"][0]
        or sha(args.roster) != manifests["inputs"]["roster"][1]
        or any(tuple(row["source_group"]) != groups[alias] for alias,row in source.items())):
        raise ValueError("intake and source roster differ")
    selected = args.sample or sorted(source)
    if set(selected)-source.keys() or len(set(selected)) != len(selected):
        raise ValueError("requested unknown or repeated sample")
    done = []
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        for row in pool.map(lambda a:scan(source[a],receipts[a],args.intake,args.output), selected):
            done.append(row)
            print(row["canonical_sample"],row["rows"],row["q20_one_concordant_and_no_normal_alt_reads"],row["seconds"],flush=True)
    modules = (audit_wes_germline_scout, batch_wes_template_observations, review_wes_alt2_templates)
    provenance = (args.sources,args.roster,args.intake/"summary.json",Path(__file__),*(Path(m.__file__) for m in modules))
    result = {"reference":inputs["reference"],
              "environment":{"pysam":pysam.__version__,"htslib":pysam.__samtools_version__,
                             "polars":pl.__version__,"pyarrow":pyarrow.__version__},
              "input_sha256":{str(p):sha(p) for p in provenance},
              "scope":"Q20 raw paired template screen only; no targets, native model parity and negative adjudication pending",
              "samples":done}
    publish(args.output/"receipt.json",result)


if __name__ == "__main__":
    main()
