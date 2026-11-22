"""Exercise the FD tumor recurrence audit at its CLI boundary."""

import hashlib
import json
import subprocess
import sys
from pathlib import Path

import pytest

SCRIPT = (Path(__file__).resolve().parents[2]
          / "examples/seq2neo/scripts/audit_wes_alt2_fd_tumor_recurrence.py")
WGS_COLUMNS = ("CHROM", "POS", "REF", "ALT", "library", "tumor_depth", "tumor_alt")

# (key, group, band, IL depth, IL alt, NS depth, NS alt)
ROWS = [
    (("chr1", 10, "A", "G"), "retained_proxy", "le2", 30, 3, 25, 2),    # both reproduced
    (("chr1", 20, "A", "G"), "retained_proxy", "ge3", 30, 3, 25, 0),    # one reproduced, both assessed
    (("chr1", 30, "A", "G"), "retained_proxy", "ge3", 30, 3, 10, 0),    # one reproduced, other unassessed
    (("chr1", 40, "A", "G"), "retained_proxy", "le2", 25, 0, 22, 0),    # neither, both assessed
    (("chr1", 50, "A", "G"), "retained_proxy", "le2", 25, 0, None, None),  # neither, other unassessed
    (("chr1", 60, "A", "G"), "highconf", "ge3", 30, 4, 28, 3),         # both reproduced
    (("chr1", 70, "A", "G"), "highconf", "le2", 59, 0, 59, 0),         # bilateral zero at dp24 and dp59
    (("chr1", 80, "A", "G"), "highconf", "le2", 58, 0, 24, 0),         # bilateral zero at dp24 only
]


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def write_geometry(path, rows=None, *, reference="GRCh38"):
    rows = ROWS if rows is None else rows
    payload = {
        "reference": reference,
        "rows": [{"key": list(key), "group": group, "raw_alt_band": band,
                  "unrelated_field": "ignored"}
                 for key, group, band, *_ in rows],
    }
    path.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return path


def write_wgs(path, rows=None):
    rows = ROWS if rows is None else rows
    lines = ["\t".join(WGS_COLUMNS)]
    for key, _group, _band, il_depth, il_alt, ns_depth, ns_alt in rows:
        for library, depth, alt in (("IL", il_depth, il_alt), ("NS", ns_depth, ns_alt)):
            lines.append("\t".join((key[0], str(key[1]), key[2], key[3], library,
                                    "" if depth is None else str(depth),
                                    "" if alt is None else str(alt))))
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


@pytest.fixture
def inputs(tmp_path):
    geometry = write_geometry(tmp_path / "geometry.json")
    wgs = write_wgs(tmp_path / "wgs.tsv")
    return geometry, wgs


def invoke(tmp_path, inputs, *, outdir=None, geometry_sha=None, wgs_sha=None):
    geometry, wgs = inputs
    return subprocess.run(
        [sys.executable, "-B", str(SCRIPT),
         "--geometry", str(geometry), "--geometry-sha256", geometry_sha or digest(geometry),
         "--wgs", str(wgs), "--wgs-sha256", wgs_sha or digest(wgs),
         "--outdir", str(outdir or tmp_path / "out")],
        check=False, capture_output=True, text=True)


def test_report_describes_groups_bands_and_recurrence_states(tmp_path, inputs):
    result = invoke(tmp_path, inputs)
    assert result.returncode == 0, result.stderr
    report = json.loads((tmp_path / "out/report.json").read_text())

    assert report["schema"] == "wes_alt2_fd_tumor_recurrence.v1"
    assert report["reference"] == "GRCh38"
    assert report["inputs"]["geometry"]["sha256"] == digest(inputs[0])
    assert report["inputs"]["wgs"]["sha256"] == digest(inputs[1])
    assert report["implementation"]["script_sha256"] == digest(SCRIPT)
    assert report["policy"]["minimum_depth"] == 20
    assert report["policy"]["minimum_alt"] == 2
    assert report["policy"]["zero_depth_strata"] == {"dp24": 24, "dp59": 59}
    assert report["policy"]["libraries"] == ["IL", "NS"]

    retained = report["groups"]["retained_proxy"]
    assert retained["all"]["rows"] == 5
    assert retained["le2"]["rows"] == 3
    assert retained["ge3"]["rows"] == 2
    assert retained["all"]["states"] == {
        "both_reproduced": 1,
        "one_reproduced_both_assessed": 1,
        "one_reproduced_other_unassessed": 1,
        "neither_both_assessed": 1,
        "neither_unassessed": 1,
    }
    assert retained["all"]["both_reproduced_keys"] == [["chr1", 10, "A", "G"]]
    assert retained["all"]["keys"] == [["chr1", 10, "A", "G"], ["chr1", 20, "A", "G"],
                                       ["chr1", 30, "A", "G"], ["chr1", 40, "A", "G"],
                                       ["chr1", 50, "A", "G"]]

    highconf = report["groups"]["highconf"]
    assert highconf["all"]["rows"] == 3
    assert highconf["ge3"]["rows"] == 1
    assert highconf["le2"]["rows"] == 2
    assert highconf["all"]["both_reproduced_keys"] == [["chr1", 60, "A", "G"]]
    assert highconf["all"]["both_zero_dp24_keys"] == [["chr1", 70, "A", "G"], ["chr1", 80, "A", "G"]]
    assert highconf["all"]["both_zero_dp59_keys"] == [["chr1", 70, "A", "G"]]

    assert report["totals"]["rows"] == 8
    assert report["totals"]["both_reproduced"] == 2
    assert report["totals"]["both_zero_dp24"] == 2
    assert report["totals"]["both_zero_dp59"] == 1


def test_depth_and_alt_cutoffs_decide_assessment_and_reproduction(tmp_path, inputs):
    rows = [
        (("chr1", 10, "A", "G"), "retained_proxy", "le2", 20, 2, 19, 2),
        (("chr1", 20, "A", "G"), "retained_proxy", "le2", 19, 1, 20, 1),
    ]
    geometry = write_geometry(tmp_path / "geometry.json", rows=rows)
    wgs = write_wgs(tmp_path / "wgs.tsv", rows=rows)
    result = invoke(tmp_path, (geometry, wgs))
    assert result.returncode == 0, result.stderr
    report = json.loads((tmp_path / "out/report.json").read_text())
    retained = report["groups"]["retained_proxy"]["all"]
    # Depth 20 with 2 ALT templates reproduces; depth 19 is unassessed.
    assert retained["states"]["both_reproduced"] == 0
    assert retained["states"]["one_reproduced_other_unassessed"] == 1
    assert retained["states"]["neither_unassessed"] == 1
    assert retained["states"]["one_reproduced_both_assessed"] == 0
    assert retained["states"]["neither_both_assessed"] == 0


def test_observed_zero_stays_distinct_from_unavailable(tmp_path, inputs):
    result = invoke(tmp_path, inputs)
    assert result.returncode == 0, result.stderr
    report = json.loads((tmp_path / "out/report.json").read_text())
    retained = report["groups"]["retained_proxy"]["all"]
    assert retained["states"]["neither_both_assessed"] == 1      # chr1:40, two observed zeros
    assert retained["states"]["neither_unassessed"] == 1          # chr1:50, one unavailable
    per_library = retained["per_library"]
    assert per_library["IL"]["observed"] == 5
    assert per_library["NS"]["observed"] == 4
    assert per_library["NS"]["unavailable"] == 1


def test_bilateral_zeros_are_reported_at_every_depth_stratum(tmp_path, inputs):
    result = invoke(tmp_path, inputs)
    assert result.returncode == 0, result.stderr
    report = json.loads((tmp_path / "out/report.json").read_text())
    highconf = report["groups"]["highconf"]["all"]
    assert highconf["both_zero_dp24_keys"] == [["chr1", 70, "A", "G"], ["chr1", 80, "A", "G"]]
    assert highconf["both_zero_dp59_keys"] == [["chr1", 70, "A", "G"]]
    assert highconf["both_zero_any_depth_keys"] == [["chr1", 70, "A", "G"], ["chr1", 80, "A", "G"]]
    assert highconf["per_library"]["IL"]["zero_at_least_dp24"] == 2
    assert highconf["per_library"]["NS"]["zero_at_least_dp59"] == 1


def test_zero_depth_is_unassessed_and_excluded_from_observed_zero(tmp_path, inputs):
    rows = [
        (("chr1", 10, "A", "G"), "retained_proxy", "le2", 23, 0, 59, 0),
        (("chr1", 20, "A", "G"), "retained_proxy", "le2", 0, 0, 59, 0),
        (("chr1", 30, "A", "G"), "retained_proxy", "le2", 58, 0, 59, 0),
    ]
    geometry = write_geometry(inputs[0], rows=rows)
    wgs = write_wgs(inputs[1], rows=rows)
    result = invoke(tmp_path, (geometry, wgs))
    assert result.returncode == 0, result.stderr
    report = json.loads((tmp_path / "out/report.json").read_text())
    retained = report["groups"]["retained_proxy"]["all"]
    assert retained["both_zero_any_depth_keys"] == [["chr1", 10, "A", "G"], ["chr1", 30, "A", "G"]]
    assert retained["both_zero_dp24_keys"] == [["chr1", 30, "A", "G"]]
    assert retained["both_zero_dp59_keys"] == []
    assert retained["per_library"]["IL"]["observed"] == 2
    assert retained["per_library"]["IL"]["zero_depth"] == 1


def test_geometry_alias_cannot_replace_contract_field(tmp_path, inputs):
    geometry, wgs = inputs
    payload = json.loads(geometry.read_text())
    payload["sites"] = payload.pop("rows")
    geometry.write_text(json.dumps(payload))
    result = invoke(tmp_path, (geometry, wgs))
    assert result.returncode == 2
    assert "tumor geometry row list" in result.stderr


def test_bands_and_groups_partition_the_geometry_population(tmp_path, inputs):
    result = invoke(tmp_path, inputs)
    assert result.returncode == 0, result.stderr
    report = json.loads((tmp_path / "out/report.json").read_text())
    assert report["geometry"]["rows"] == 8
    assert report["geometry"]["groups"] == {"retained_proxy": 5, "highconf": 3}
    assert report["geometry"]["bands"] == {"le2": 5, "ge3": 3}
    for group in ("retained_proxy", "highconf"):
        banded = report["groups"][group]["le2"]["rows"] + report["groups"][group]["ge3"]["rows"]
        assert banded == report["groups"][group]["all"]["rows"]


@pytest.mark.parametrize("target", ["geometry", "wgs"])
def test_checksum_mismatch_is_rejected(tmp_path, inputs, target):
    result = invoke(tmp_path, inputs, **{f"{target}_sha": "0" * 64})
    assert result.returncode == 2
    assert "checksum mismatch" in result.stderr


def test_missing_library_observation_is_rejected(tmp_path, inputs):
    geometry, wgs = inputs
    write_wgs(wgs, rows=ROWS[:-1])
    result = invoke(tmp_path, (geometry, wgs))
    assert result.returncode == 2
    assert "missing for" in result.stderr


def test_incomplete_library_pair_is_rejected(tmp_path, inputs):
    geometry, wgs = inputs
    lines = wgs.read_text().splitlines()
    wgs.write_text("\n".join(lines[:-1]) + "\n", encoding="utf-8")
    result = invoke(tmp_path, (geometry, wgs))
    assert result.returncode == 2
    assert "complete library pair" in result.stderr


def test_duplicate_library_observation_is_rejected(tmp_path, inputs):
    geometry, wgs = inputs
    lines = wgs.read_text().splitlines()
    wgs.write_text("\n".join(lines + [lines[1]]) + "\n", encoding="utf-8")
    result = invoke(tmp_path, (geometry, wgs))
    assert result.returncode == 2
    assert "duplicate WGS observation" in result.stderr


def test_out_of_scope_observation_is_rejected(tmp_path, inputs):
    geometry, wgs = inputs
    with wgs.open("a", encoding="utf-8") as stream:
        stream.write("chr1\t999\tA\tG\tIL\t30\t2\n")
        stream.write("chr1\t999\tA\tG\tNS\t30\t2\n")
    result = invoke(tmp_path, (geometry, wgs))
    assert result.returncode == 2
    assert "outside the geometry population" in result.stderr


@pytest.mark.parametrize("depth,alt", [("-1", "0"), ("10", "11"), ("abc", "1"), ("10", "-1")])
def test_invalid_counts_are_rejected(tmp_path, inputs, depth, alt):
    geometry, wgs = inputs
    lines = wgs.read_text().splitlines()
    fields = lines[1].split("\t")
    fields[5], fields[6] = depth, alt
    lines[1] = "\t".join(fields)
    wgs.write_text("\n".join(lines) + "\n", encoding="utf-8")
    result = invoke(tmp_path, (geometry, wgs))
    assert result.returncode == 2
    assert "WGS tumor" in result.stderr or "read count" in result.stderr


def test_half_blank_counts_are_rejected(tmp_path, inputs):
    geometry, wgs = inputs
    lines = wgs.read_text().splitlines()
    fields = lines[1].split("\t")
    fields[6] = ""
    lines[1] = "\t".join(fields)
    wgs.write_text("\n".join(lines) + "\n", encoding="utf-8")
    result = invoke(tmp_path, (geometry, wgs))
    assert result.returncode == 2
    assert "jointly observed or jointly blank" in result.stderr


def test_non_grch38_geometry_is_rejected(tmp_path, inputs):
    geometry, _wgs = inputs
    write_geometry(geometry, reference="GRCh37")
    result = invoke(tmp_path, inputs)
    assert result.returncode == 2
    assert "GRCh38" in result.stderr


def test_unknown_geometry_group_is_rejected(tmp_path, inputs):
    geometry, wgs = inputs
    payload = json.loads(geometry.read_text())
    payload["rows"][0]["group"] = "removed_proxy"
    geometry.write_text(json.dumps(payload))
    result = invoke(tmp_path, (geometry, wgs))
    assert result.returncode == 2
    assert "unexpected tumor geometry group" in result.stderr


def test_unknown_geometry_band_is_rejected(tmp_path, inputs):
    geometry, wgs = inputs
    payload = json.loads(geometry.read_text())
    payload["rows"][0]["raw_alt_band"] = "ge5"
    geometry.write_text(json.dumps(payload))
    result = invoke(tmp_path, (geometry, wgs))
    assert result.returncode == 2
    assert "unexpected raw ALT band" in result.stderr


def test_duplicate_geometry_allele_is_rejected(tmp_path, inputs):
    geometry, wgs = inputs
    payload = json.loads(geometry.read_text())
    payload["rows"].append(dict(payload["rows"][0]))
    geometry.write_text(json.dumps(payload))
    result = invoke(tmp_path, (geometry, wgs))
    assert result.returncode == 2
    assert "duplicate tumor geometry allele" in result.stderr


def test_invalid_geometry_key_is_rejected(tmp_path, inputs):
    geometry, wgs = inputs
    payload = json.loads(geometry.read_text())
    payload["rows"][0]["key"] = ["chr1", "10", "A", "G"]
    geometry.write_text(json.dumps(payload))
    result = invoke(tmp_path, (geometry, wgs))
    assert result.returncode == 2
    assert "invalid canonical SNV" in result.stderr


def test_output_directory_must_be_fresh(tmp_path, inputs):
    outdir = tmp_path / "out"
    outdir.mkdir()
    result = invoke(tmp_path, inputs, outdir=outdir)
    assert result.returncode == 2
    assert "must be fresh" in result.stderr


def test_successful_run_leaves_only_the_report(tmp_path, inputs):
    result = invoke(tmp_path, inputs)
    assert result.returncode == 0, result.stderr
    assert sorted(path.name for path in (tmp_path / "out").iterdir()) == ["report.json"]
    report = json.loads((tmp_path / "out/report.json").read_text())
    assert report["study"].startswith("same-donor exploratory study")
