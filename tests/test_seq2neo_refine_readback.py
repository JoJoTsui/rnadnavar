import gzip

import pysam
import pytest

from scripts.seq2neo_refine_readback import verify_partition

HEADER = (
    "##fileformat=VCFv4.2\n##reference=GRCh38\n"
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
)
INFO = "TRAINING_ELIGIBLE=NO;THREE_CLASS_POLICY=separated_three_class_v2;OTHER=ok"
S = f"chr2\t1\t.\tA\tT\t.\tPASS\tDS_LABEL=somatic;{INFO}\n"
G = f"chr2\t1\t.\tA\tC\t.\tPASS\tDS_LABEL=germline;{INFO}\n"
DEL = f"chr2\t2\t.\tGTCA\tG\t.\tPASS\tDS_LABEL=germline;{INFO}\n"
LAST = f"chr20\t1\t.\tA\tG\t.\tPASS\tDS_LABEL=somatic;{INFO}\n"
LEDGER = "chrom\tpos0\tref\talt\tlabel\tdecision\treasons\n"
KEEP_S = "chr2\t0\tA\tT\tS\tKEEP\t.\n"
KEEP_G = "chr2\t0\tA\tC\tG\tKEEP\t.\n"
HOLD_DEL = "chr2\t1\tGTCA\tG\tG\tHOLD\tlow|review\n"
KEEP_LAST = "chr20\t0\tA\tG\tS\tKEEP\t.\n"


def vcf(path, records, header=HEADER):
    with pysam.BGZFile(str(path), "w", index=None) as stream:
        stream.write((header + records).encode())
    pysam.tabix_index(str(path), preset="vcf")
    return path


def partition(tmp_path, source, retained, rows, header=LEDGER):
    ledger = tmp_path / "ledger.tsv.gz"
    with gzip.open(ledger, "wt") as stream:
        stream.write(header + rows)
    source_path = vcf(tmp_path / "source.gz", source)
    return source_path, vcf(tmp_path / "kept.gz", retained), ledger


def test_reject_nonpass_even_when_copied_exactly(tmp_path):
    low = S.replace("\tPASS\t", "\tLowQual\t")
    with pytest.raises(ValueError):
        verify_partition(*partition(tmp_path, low, low, KEEP_S))


def test_partitions_each_label_in_order_across_missing_chromosomes(tmp_path):
    paths = partition(
        tmp_path,
        S + G + DEL + LAST,
        S + G + LAST,
        KEEP_S + KEEP_G + HOLD_DEL + KEEP_LAST,
    )
    assert verify_partition(*paths) == {
        "source": {"Germline": 2, "Somatic": 2},
        "retained": {"Germline": 1, "Somatic": 2},
        "withheld": {"Germline": 1, "Somatic": 0},
    }


@pytest.mark.parametrize("which", [0, 1])
@pytest.mark.parametrize("damage", ["missing", "wrong-index", "truncated", "gzip"])
def test_requires_both_indexes_to_reproduce_sequential_data(tmp_path, which, damage):
    paths = partition(tmp_path, S + LAST, S + LAST, KEEP_S + KEEP_LAST)
    path = paths[which]
    index = path.with_suffix(".gz.tbi")
    if damage == "missing":
        index.unlink()
    elif damage == "wrong-index":
        other = vcf(tmp_path / "other.gz", S)
        index.write_bytes(other.with_suffix(".gz.tbi").read_bytes())
    elif damage == "gzip":
        path.write_bytes(gzip.compress(gzip.decompress(path.read_bytes())))
    else:
        path.write_bytes(path.read_bytes()[:-15])
    with pytest.raises(ValueError) as err:
        verify_partition(*paths)
    assert str(path) not in str(err.value)


@pytest.mark.parametrize("which", [0, 1])
@pytest.mark.parametrize(
    "bad_header",
    [
        HEADER.replace("GRCh38", "GRCh37"),
        HEADER.replace("VCFv4.2", "VCFv4.1"),
        HEADER.replace("INFO", "INFO\tFORMAT\tSAMPLE"),
        HEADER.replace("##reference=GRCh38\n", ""),
    ],
)
def test_rejects_wrong_header_even_when_all_records_held(tmp_path, which, bad_header):
    paths = list(partition(tmp_path, DEL, "", HOLD_DEL))
    paths[which] = vcf(tmp_path / "wrong.gz", "" if which else DEL, bad_header)
    with pytest.raises(ValueError):
        verify_partition(*paths)


def test_handles_header_only_retained_vcf_and_extra_ledger_columns(tmp_path):
    rows = HOLD_DEL.replace("\n", "\textra\n")
    paths = partition(tmp_path, DEL, "", rows, LEDGER.replace("\n", "\tnote\n"))
    assert verify_partition(*paths)["retained"] == {"Germline": 0, "Somatic": 0}


@pytest.mark.parametrize(
    "rows",
    [
        "",
        KEEP_S * 2,
        KEEP_S.replace("\tS\t", "\tG\t"),
        KEEP_S.replace("\t0\t", "\t1\t"),
        KEEP_S.replace("\tT\t", "\tC\t"),
        KEEP_S.replace("\t.", ""),
        KEEP_S.replace(".", "private"),
    ],
)
def test_ledger_must_match_the_source_and_decision(tmp_path, rows):
    with pytest.raises(ValueError) as err:
        verify_partition(*partition(tmp_path, S, S, rows))
    assert "private" not in str(err.value)


@pytest.mark.parametrize("decision", ["DROP\tlow", "HOLD\t.", "HOLD\t", "HOLD\ta||b"])
def test_held_rows_require_a_decision_and_reasons(tmp_path, decision):
    rows = HOLD_DEL.replace("HOLD\tlow|review", decision)
    with pytest.raises(ValueError):
        verify_partition(*partition(tmp_path, DEL, "", rows))


def test_rejects_invalid_or_truncated_ledger(tmp_path):
    paths = partition(tmp_path, S, S, KEEP_S, LEDGER.replace("pos0", "pos"))
    with pytest.raises(ValueError):
        verify_partition(*paths)
    paths[-1].write_bytes(b"private")
    with pytest.raises(ValueError) as err:
        verify_partition(*paths)
    assert "private" not in str(err.value)


@pytest.mark.parametrize(
    "retained,rows",
    [
        (S + G, KEEP_G + KEEP_S),
        (G + S, KEEP_S + KEEP_G),
        (S, KEEP_S + KEEP_G),
        (S + G + G, KEEP_S + KEEP_G),
        (S + G.replace("OTHER=ok", "OTHER=no"), KEEP_S + KEEP_G),
    ],
)
def test_requires_exact_order_and_unchanged_raw_lines(tmp_path, retained, rows):
    with pytest.raises(ValueError):
        verify_partition(*partition(tmp_path, S + G, retained, rows))


@pytest.mark.parametrize(
    "source,kept,ledger",
    [
        (S + G + S, S + G + S, KEEP_S + KEEP_G + KEEP_S),
        (LAST + S, LAST + S, KEEP_LAST + KEEP_S),
        (S + G, S, KEEP_S + KEEP_G.replace("KEEP\t.", "HOLD\tlow")),
    ],
)
def test_rejects_duplicates_reversed_chromosomes_or_split_sites(
    tmp_path, source, kept, ledger
):
    with pytest.raises(ValueError):
        verify_partition(*partition(tmp_path, source, kept, ledger))


@pytest.mark.parametrize("first_kept", [False, True])
def test_overlap_uses_full_ref_past_a_shorter_nested_record(tmp_path, first_kept):
    nested = f"chr2\t3\t.\tT\tC\t.\tPASS\tDS_LABEL=somatic;{INFO}\n"
    edge = f"chr2\t5\t.\tA\tT\t.\tPASS\tDS_LABEL=somatic;{INFO}\n"
    keep, hold = "KEEP\t.", "HOLD\tlow"
    first, last = (keep, hold) if first_kept else (hold, keep)
    rows = (
        f"chr2\t1\tGTCA\tG\tG\t{first}\n"
        f"chr2\t2\tT\tC\tS\t{first}\n"
        f"chr2\t4\tA\tT\tS\t{last}\n"
    )
    kept = DEL + nested if first_kept else edge
    paths = partition(tmp_path, DEL + nested + edge, kept, rows)
    with pytest.raises(ValueError):
        verify_partition(*paths)


@pytest.mark.parametrize(
    "record,ledger",
    [
        (S.replace("chr2", "chr1"), KEEP_S.replace("chr2", "chr1")),
        (S.replace("T\t.", "T,C\t."), KEEP_S.replace("T\tS", "T,C\tS")),
        (S.replace("somatic", "private"), KEEP_S),
        (S.replace("NO", "YES"), KEEP_S),
        (S.replace("v2", "v1"), KEEP_S),
        (S.replace("DS_LABEL", "OTHER_LABEL"), KEEP_S),
        (S.replace("OTHER=ok", "DS_LABEL=somatic"), KEEP_S),
        (S.rstrip("\n") + "\textra\n", KEEP_S),
    ],
)
def test_rejects_invalid_source_even_if_copied_verbatim(tmp_path, record, ledger):
    with pytest.raises(ValueError) as err:
        verify_partition(*partition(tmp_path, record, record, ledger))
    assert "private" not in str(err.value)
