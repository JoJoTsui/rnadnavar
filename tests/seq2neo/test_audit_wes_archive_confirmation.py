from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "bin"))
from audit_wes_archive_confirmation import lead

SOURCE = {
    "Run": "SRR1", "LibrarySource": "GENOMIC", "BioSample": "S1",
    "BioProject": "P1", "Subject_ID": "D1", "ReadHash": "a" * 32,
    "Experiment": "E1", "LibraryName": "L1", "Tumor": "yes",
    "spots": "10", "bases": "1500",
}


def test_shared_reads_survive_conflicting_archive_identity():
    duplicate = dict(SOURCE, Run="SRR2", BioSample="S2", Subject_ID="D2")
    assert lead(SOURCE, duplicate, "tumor") == "read_duplicate"
    assert lead(SOURCE, dict(duplicate, bases="2000"), "tumor") == "read_hash_count_conflict"


def test_tumor_lead_requires_matching_role_and_tracks_specimen():
    new = dict(SOURCE, Run="SRR2", Experiment="E2", LibraryName="L2", ReadHash="b" * 32)
    assert lead(SOURCE, new, "tumor") == "same_biosample_distinct_archive_library"
    assert lead(SOURCE, dict(new, Tumor="no"), "tumor") == "same_biosample_other_role"
    assert lead(SOURCE, dict(new, BioSample="S2"), "tumor") == (
        "same_submitted_subject_different_biosample_matching_role"
    )
    assert lead(SOURCE, dict(new, BioSample="S2", BioProject="P2"), "tumor") is None
    assert lead(SOURCE, dict(new, BioSample=""), "tumor") == (
        "same_submitted_subject_unresolved_biosample"
    )
    assert lead(SOURCE, dict(new, ReadHash=""), "tumor") == (
        "same_biosample_unknown_read_independence"
    )
