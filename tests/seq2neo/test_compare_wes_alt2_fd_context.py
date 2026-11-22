"""Exercise the fixed FD WES context comparison at its CLI boundary."""

import hashlib
import json
import subprocess
import sys
from pathlib import Path

import pytest

SCRIPT = (Path(__file__).resolve().parents[2]
          / "examples/seq2neo/scripts/compare_wes_alt2_fd_context.py")

# (key, group, modes, band, depth, placement, geometry, haplotype)
ROWS = [
    (("chr1", 10, "A", "G"), "retained_proxy", ["dna"], "le2", 10, True, False, False),
    (("chr1", 20, "A", "G"), "retained_proxy", ["dna", "dna_rna"], "le2", 30, False, True, False),
    (("chr1", 30, "A", "G"), "retained_proxy", ["dna_rna"], "ge3", 70, False, False, True),
    (("chr1", 40, "A", "G"), "retained_proxy", ["dna", "dna_rna"], "ge3", 25, None, None, None),
    (("chr1", 50, "A", "G"), "highconf", ["dna"], "le2", 15, False, False, False),
    (("chr1", 60, "A", "G"), "highconf", ["dna_rna"], "ge3", 80, True, False, False),
    (("chr1", 70, "A", "G"), "highconf", ["dna", "dna_rna"], "ge3", 25, False, False, None),
    (("chr1", 80, "A", "G"), "retained_proxy", ["dna"], "ge3", 5, None, False, None),
]


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def write_frame(path, rows=None, *, reference="GRCh38"):
    rows = ROWS if rows is None else rows
    payload = {
        "reference": reference,
        "rows": [{"key": list(key), "group": group, "modes": list(modes),
                  "raw_alt_band": band, "unrelated_field": "ignored"}
                 for key, group, modes, band, *_ in rows],
    }
    path.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return path


def write_features(path, rows=None, *, reference="GRCh38"):
    rows = ROWS if rows is None else rows
    payload = {
        "reference": reference,
        "rows": [{"key": list(key), "depth": depth, "placement": placement,
                  "geometry": geometry, "haplotype": haplotype}
                 for key, _group, _modes, _band, depth, placement, geometry, haplotype in rows],
    }
    path.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return path


@pytest.fixture
def inputs(tmp_path):
    frame = write_frame(tmp_path / "frame.json")
    features = write_features(tmp_path / "features.json")
    return frame, features


def invoke(tmp_path, inputs, *, outdir=None, frame_sha=None, features_sha=None):
    frame, features = inputs
    return subprocess.run(
        [sys.executable, "-B", str(SCRIPT),
         "--frame", str(frame), "--frame-sha256", frame_sha or digest(frame),
         "--features", str(features), "--features-sha256", features_sha or digest(features),
         "--outdir", str(outdir or tmp_path / "out")],
        check=False, capture_output=True, text=True)


def report_of(tmp_path):
    return json.loads((tmp_path / "out/report.json").read_text())


def test_report_declares_schema_inputs_and_scope_populations(tmp_path, inputs):
    result = invoke(tmp_path, inputs)
    assert result.returncode == 0, result.stderr
    report = report_of(tmp_path)

    assert report["schema"] == "wes_alt2_fd_context.v1"
    assert report["reference"] == "GRCh38"
    assert report["inputs"]["frame"]["sha256"] == digest(inputs[0])
    assert report["inputs"]["features"]["sha256"] == digest(inputs[1])
    assert report["implementation"]["script_sha256"] == digest(SCRIPT)
    assert report["policy"]["features"] == ["placement", "geometry", "haplotype"]
    assert report["policy"]["proxy_removal_threshold"] == "removed*5>=proxies"
    assert report["policy"]["depth_bands"] == ["lt20", "dp20_59", "ge60"]
    assert report["frame"]["rows"] == 8
    assert report["frame"]["groups"] == {"retained_proxy": 5, "highconf": 3}
    assert report["frame"]["bands"] == {"le2": 3, "ge3": 5}
    assert report["frame"]["modes"] == {"dna": 6, "dna_rna": 5}


def test_scopes_report_rows_keys_and_removed_keys(tmp_path, inputs):
    result = invoke(tmp_path, inputs)
    assert result.returncode == 0, result.stderr
    report = report_of(tmp_path)
    scopes = report["scopes"]

    assert set(scopes) == {"union", "dna", "dna_rna"}
    assert scopes["union"]["rows"] == 8
    assert scopes["dna"]["rows"] == 6
    assert scopes["dna_rna"]["rows"] == 5

    assert scopes["union"]["retained_proxy"]["rows"] == 5
    assert scopes["union"]["highconf"]["rows"] == 3
    assert scopes["union"]["retained_proxy"]["removed_keys"] == [["chr1", 10, "A", "G"],
                                                                ["chr1", 20, "A", "G"],
                                                                ["chr1", 30, "A", "G"]]
    assert scopes["union"]["highconf"]["removed_keys"] == [["chr1", 60, "A", "G"]]
    assert scopes["dna"]["retained_proxy"]["removed_keys"] == [["chr1", 10, "A", "G"],
                                                              ["chr1", 20, "A", "G"]]
    assert scopes["dna_rna"]["highconf"]["removed_keys"] == [["chr1", 60, "A", "G"]]
    assert scopes["dna"]["keys"] == [["chr1", 10, "A", "G"], ["chr1", 20, "A", "G"],
                                    ["chr1", 40, "A", "G"], ["chr1", 50, "A", "G"],
                                    ["chr1", 70, "A", "G"], ["chr1", 80, "A", "G"]]


def test_any_true_feature_removes_and_unknowns_never_remove_alone(tmp_path, inputs):
    result = invoke(tmp_path, inputs)
    assert result.returncode == 0, result.stderr
    report = report_of(tmp_path)
    removed = set(tuple(key) for key in report["scopes"]["union"]["removed_keys"])
    assert ("chr1", 10, "A", "G") in removed      # placement true
    assert ("chr1", 20, "A", "G") in removed      # geometry true
    assert ("chr1", 30, "A", "G") in removed      # haplotype true
    assert ("chr1", 40, "A", "G") not in removed  # all unknown
    assert ("chr1", 80, "A", "G") not in removed  # unknown placement and haplotype
    assert ("chr1", 50, "A", "G") not in removed  # all false


def test_feature_flagged_and_unassessed_counts_are_reported(tmp_path, inputs):
    result = invoke(tmp_path, inputs)
    assert result.returncode == 0, result.stderr
    report = report_of(tmp_path)

    assert report["features"] == {
        "placement": {"flagged": 2, "unassessed": 2},
        "geometry": {"flagged": 1, "unassessed": 1},
        "haplotype": {"flagged": 1, "unassessed": 3},
    }
    union = report["scopes"]["union"]
    assert union["features"]["placement"] == {"flagged": 2, "unassessed": 2}
    assert union["retained_proxy"]["features"]["haplotype"] == {"flagged": 1, "unassessed": 2}
    assert union["highconf"]["features"]["placement"] == {"flagged": 1, "unassessed": 0}


def test_strata_cross_raw_alt_band_with_depth(tmp_path, inputs):
    result = invoke(tmp_path, inputs)
    assert result.returncode == 0, result.stderr
    report = report_of(tmp_path)
    strata = report["scopes"]["union"]["strata"]

    assert set(strata) == {"le2", "ge3"}
    assert set(strata["le2"]) == {"lt20", "dp20_59", "ge60"}
    assert strata["le2"]["lt20"]["keys"] == [["chr1", 10, "A", "G"], ["chr1", 50, "A", "G"]]
    assert strata["le2"]["lt20"]["removed"] == 1
    assert strata["le2"]["dp20_59"]["keys"] == [["chr1", 20, "A", "G"]]
    assert strata["ge3"]["ge60"]["keys"] == [["chr1", 30, "A", "G"], ["chr1", 60, "A", "G"]]
    assert strata["ge3"]["ge60"]["highconf"]["removed"] == 1
    assert strata["ge3"]["ge60"]["highconf"]["keys"] == [["chr1", 60, "A", "G"]]
    assert sum(feature["flagged"] for feature in strata["ge3"]["ge60"]["highconf"]["features"].values()) >= 1
    assert strata["ge3"]["dp20_59"]["retained_proxy"]["rows"] == 1
    assert strata["ge3"]["dp20_59"]["highconf"]["rows"] == 1
    assert strata["ge3"]["lt20"]["keys"] == [["chr1", 80, "A", "G"]]


def test_mode_gates_and_both_pass_result(tmp_path, inputs):
    result = invoke(tmp_path, inputs)
    assert result.returncode == 0, result.stderr
    report = report_of(tmp_path)
    gates = report["gates"]

    assert gates["dna"]["proxies"] == 4
    assert gates["dna"]["proxy_removals"] == 2
    assert gates["dna"]["controls"] == 2
    assert gates["dna"]["control_losses"] == 0
    assert gates["dna"]["feasible"] is True
    assert gates["dna"]["pass"] is True

    assert gates["dna_rna"]["proxies"] == 3
    assert gates["dna_rna"]["control_losses"] == 1
    assert gates["dna_rna"]["control_loss_keys"] == [["chr1", 60, "A", "G"]]
    assert gates["dna_rna"]["pass"] is False

    assert gates["both_pass"] is False
    assert report["both_pass"] is False


def test_discrete_twenty_percent_threshold_boundary(tmp_path, inputs):
    # 5 proxies, exactly 1 removal: removed*5 >= 5 holds at the boundary.
    rows = [
        (("chr1", 10, "A", "G"), "retained_proxy", ["dna"], "le2", 30, True, False, False),
        (("chr1", 20, "A", "G"), "retained_proxy", ["dna"], "le2", 30, False, False, False),
        (("chr1", 30, "A", "G"), "retained_proxy", ["dna"], "le2", 30, False, False, False),
        (("chr1", 40, "A", "G"), "retained_proxy", ["dna"], "le2", 30, False, False, False),
        (("chr1", 50, "A", "G"), "retained_proxy", ["dna"], "le2", 30, False, False, False),
        (("chr1", 60, "A", "G"), "highconf", ["dna"], "le2", 30, False, False, False),
    ]
    frame = write_frame(inputs[0], rows=rows)
    features = write_features(inputs[1], rows=rows)
    result = invoke(tmp_path, (frame, features))
    assert result.returncode == 0, result.stderr
    gates = report_of(tmp_path)["gates"]
    assert gates["dna"]["proxy_removals"] == 1
    assert gates["dna"]["removal_threshold_met"] is True
    assert gates["dna"]["pass"] is True


def test_below_threshold_removal_fails_the_mode(tmp_path, inputs):
    rows = [
        (("chr1", 10, "A", "G"), "retained_proxy", ["dna"], "le2", 30, True, False, False),
        (("chr1", 20, "A", "G"), "retained_proxy", ["dna"], "le2", 30, False, False, False),
        (("chr1", 30, "A", "G"), "retained_proxy", ["dna"], "le2", 30, False, False, False),
        (("chr1", 40, "A", "G"), "retained_proxy", ["dna"], "le2", 30, False, False, False),
        (("chr1", 50, "A", "G"), "retained_proxy", ["dna"], "le2", 30, False, False, False),
        (("chr1", 60, "A", "G"), "retained_proxy", ["dna"], "le2", 30, False, False, False),
        (("chr1", 70, "A", "G"), "highconf", ["dna"], "le2", 30, False, False, False),
    ]
    frame = write_frame(inputs[0], rows=rows)
    features = write_features(inputs[1], rows=rows)
    result = invoke(tmp_path, (frame, features))
    assert result.returncode == 0, result.stderr
    gates = report_of(tmp_path)["gates"]
    assert gates["dna"]["proxy_removals"] == 1
    assert gates["dna"]["removal_threshold_met"] is False
    assert gates["dna"]["pass"] is False


def test_mode_without_proxy_or_control_is_not_feasible(tmp_path, inputs):
    rows = [
        (("chr1", 10, "A", "G"), "retained_proxy", ["dna"], "le2", 30, True, False, False),
        (("chr1", 20, "A", "G"), "highconf", ["dna"], "le2", 30, False, False, False),
    ]
    frame = write_frame(inputs[0], rows=rows)
    features = write_features(inputs[1], rows=rows)
    result = invoke(tmp_path, (frame, features))
    assert result.returncode == 0, result.stderr
    gates = report_of(tmp_path)["gates"]
    assert gates["dna_rna"]["feasible"] is False
    assert gates["dna_rna"]["pass"] is False
    assert gates["both_pass"] is False


@pytest.mark.parametrize("target", ["frame", "features"])
def test_checksum_mismatch_is_rejected(tmp_path, inputs, target):
    result = invoke(tmp_path, inputs, **{f"{target}_sha": "0" * 64})
    assert result.returncode == 2
    assert "checksum mismatch" in result.stderr


def test_non_grch38_frame_is_rejected(tmp_path, inputs):
    frame, features = inputs
    write_frame(frame, reference="GRCh37")
    result = invoke(tmp_path, (frame, features))
    assert result.returncode == 2
    assert "GRCh38" in result.stderr


def test_non_grch38_feature_table_is_rejected(tmp_path, inputs):
    frame, features = inputs
    write_features(features, reference="GRCh37")
    result = invoke(tmp_path, (frame, features))
    assert result.returncode == 2
    assert "GRCh38" in result.stderr


def test_duplicate_frame_key_is_rejected(tmp_path, inputs):
    frame, features = inputs
    payload = json.loads(frame.read_text())
    payload["rows"].append(dict(payload["rows"][0]))
    frame.write_text(json.dumps(payload))
    result = invoke(tmp_path, (frame, features))
    assert result.returncode == 2
    assert "duplicate frame allele" in result.stderr


def test_duplicate_feature_key_is_rejected(tmp_path, inputs):
    frame, features = inputs
    payload = json.loads(features.read_text())
    payload["rows"].append(dict(payload["rows"][0]))
    features.write_text(json.dumps(payload))
    result = invoke(tmp_path, (frame, features))
    assert result.returncode == 2
    assert "duplicate feature allele" in result.stderr


@pytest.mark.parametrize("key", [
    ["chr1", 0, "A", "G"], ["chr1", 10, "N", "G"], ["chr1", 10, "A", "GT"],
])
def test_invalid_frame_key_is_rejected(tmp_path, inputs, key):
    frame, _ = inputs
    document = json.loads(frame.read_text())
    document["rows"][0]["key"] = key
    frame.write_text(json.dumps(document))
    result = invoke(tmp_path, inputs)
    assert result.returncode == 2
    assert "invalid canonical SNV" in result.stderr


def test_unknown_frame_group_is_rejected(tmp_path, inputs):
    frame, features = inputs
    payload = json.loads(frame.read_text())
    payload["rows"][0]["group"] = "removed_proxy"
    frame.write_text(json.dumps(payload))
    result = invoke(tmp_path, (frame, features))
    assert result.returncode == 2
    assert "unexpected frame group" in result.stderr


def test_unknown_frame_band_is_rejected(tmp_path, inputs):
    frame, features = inputs
    payload = json.loads(frame.read_text())
    payload["rows"][0]["raw_alt_band"] = "ge5"
    frame.write_text(json.dumps(payload))
    result = invoke(tmp_path, (frame, features))
    assert result.returncode == 2
    assert "unexpected raw ALT band" in result.stderr


@pytest.mark.parametrize("modes", [[], ["wgs"], ["dna", "dna_rna", "wgs"], "dna"])
def test_invalid_frame_modes_are_rejected(tmp_path, inputs, modes):
    frame, features = inputs
    payload = json.loads(frame.read_text())
    payload["rows"][0]["modes"] = modes
    frame.write_text(json.dumps(payload))
    result = invoke(tmp_path, (frame, features))
    assert result.returncode == 2
    assert "mode" in result.stderr


def test_feature_table_missing_a_frame_allele_is_rejected(tmp_path, inputs):
    frame, features = inputs
    payload = json.loads(features.read_text())
    payload["rows"].pop()
    features.write_text(json.dumps(payload))
    result = invoke(tmp_path, (frame, features))
    assert result.returncode == 2
    assert "missing" in result.stderr


def test_feature_table_outside_the_frame_population_is_rejected(tmp_path, inputs):
    frame, features = inputs
    payload = json.loads(features.read_text())
    payload["rows"].append({"key": ["chr9", 900, "A", "G"], "depth": 30,
                            "placement": False, "geometry": False, "haplotype": False})
    features.write_text(json.dumps(payload))
    result = invoke(tmp_path, (frame, features))
    assert result.returncode == 2
    assert "outside the frame population" in result.stderr


def test_missing_feature_is_rejected(tmp_path, inputs):
    frame, features = inputs
    payload = json.loads(features.read_text())
    payload["rows"][0].pop("haplotype")
    features.write_text(json.dumps(payload))
    result = invoke(tmp_path, (frame, features))
    assert result.returncode == 2
    assert "missing haplotype feature" in result.stderr


@pytest.mark.parametrize("value", ["true", 1, 0, "false", []])
def test_non_tri_state_feature_is_rejected(tmp_path, inputs, value):
    frame, features = inputs
    payload = json.loads(features.read_text())
    payload["rows"][0]["placement"] = value
    features.write_text(json.dumps(payload))
    result = invoke(tmp_path, (frame, features))
    assert result.returncode == 2
    assert "true, false or null" in result.stderr


@pytest.mark.parametrize("depth", [-1, "30", 30.5, True])
def test_invalid_depth_is_rejected(tmp_path, inputs, depth):
    frame, features = inputs
    payload = json.loads(features.read_text())
    payload["rows"][0]["depth"] = depth
    features.write_text(json.dumps(payload))
    result = invoke(tmp_path, (frame, features))
    assert result.returncode == 2
    assert "nonnegative integer depth" in result.stderr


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
    report = report_of(tmp_path)
    assert report["study"].startswith("exploratory feasibility screen")
    assert report["totals"]["rows"] == 8
    assert report["totals"]["removed"] == 4
