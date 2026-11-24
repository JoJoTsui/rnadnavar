"""Merge exact WES model-test identities while preserving target boundaries."""

from freeze_wes_alt2_expansion import exact_index


def merge_feature_rows(first, second):
    """Keep the latest binding for exact duplicates with consistent evidence."""
    original, newer = exact_index(first), exact_index(second)
    overlap = original.keys() & newer.keys()
    for key in overlap:
        if any(original[key][field] != newer[key][field] for field in ("native_pre_cap", "frozen_prediction")):
            raise ValueError(f"archived inference differs for exact key {key}")
    for row in (*original.values(), *newer.values()):
        if ("training_target" not in row or row["training_target"] is not None
                or row.get("biological_target") is not None or row.get("weak_target") is not None):
            raise ValueError("the inference manifest requires unset class targets")
    return list((original | newer).values()), len(overlap)


def attach_priority_evidence(rows, reviewed):
    """Bind rechecks without altering original inputs or target fields."""
    index = exact_index(rows)
    prior = exact_index(reviewed)
    if not prior.keys() <= index.keys():
        raise ValueError("priority evidence is outside the release roster")
    for key, evidence in prior.items():
        row = index[key]
        for name in ("feature_sha256", "occurrence_id", "native_pre_cap", "frozen_prediction"):
            if row[name] != evidence[name]:
                raise ValueError(f"priority evidence does not match the retained feature binding for {key}")
        replay, normal = evidence["index_recheck"], evidence["other_donor_normal_recurrence"]
        if (replay["sample_id"] != row["sample_id"] or replay["key"] != row["key"]
                or normal["key"] != row["key"] or replay["old_class"] != row["frozen_prediction"]
                or replay["new_class"] != row["frozen_prediction"]
                or not replay["features_equal"] or replay["class_target"] is not None):
            raise ValueError("priority recheck identities, scores, or targets differ")
        index[key] = {**row, "index_recheck": replay, "other_donor_normal_recurrence": normal}
    return list(index.values())
