from audit_wes_alt2_cohort_low_support import parse_key


def identity(value, label):
    if not isinstance(value, str) or not value or value.strip() != value:
        raise ValueError(f"invalid {label} identity")
    return value


def exact_review_join(queue, evidence, molecular):
    """Join queue, evidence, and hard molecular rows on exact sample/allele."""

    def index(rows, sample_field, section):
        indexed = {}
        for row in rows:
            if not isinstance(row, dict):
                raise ValueError(f"invalid {section} row")
            sample = identity(row.get(sample_field), section)
            key = sample, parse_key(row.get("key"), section)
            if key in indexed:
                raise ValueError(f"duplicate {section} key: {key!r}")
            if section != "molecular":
                if row.get("label_status") != "unresolved":
                    raise ValueError(f"{section} label must be unresolved")
                identity(row.get("donor"), "donor")
            indexed[key] = row
        return indexed

    queue_index = index(queue, "sample_id", "queue")
    evidence_index = index(evidence, "sample_id", "evidence")
    molecular_index = index(molecular, "sample", "molecular")
    if not queue_index:
        raise ValueError("queue must not be empty")

    queue_keys = set(queue_index)
    evidence_keys = set(evidence_index)
    molecular_keys = set(molecular_index)

    if queue_keys != evidence_keys:
        missing = queue_keys - evidence_keys
        extra = evidence_keys - queue_keys
        raise ValueError(
            f"queue/evidence key mismatch: missing={missing!r}, extra={extra!r}"
        )

    if queue_keys != molecular_keys:
        missing = queue_keys - molecular_keys
        extra = molecular_keys - queue_keys
        raise ValueError(
            f"queue/molecular key mismatch: missing={missing!r}, extra={extra!r}"
        )

    aliases = {}
    for key, row in queue_index.items():
        donor = row["donor"]
        if donor != evidence_index[key]["donor"] or aliases.setdefault(key[0], donor) != donor:
            raise ValueError(f"donor mismatch for {key!r}")

    return [(queue_index[key], evidence_index[key], molecular_index[key]) for key in sorted(queue_keys)]
