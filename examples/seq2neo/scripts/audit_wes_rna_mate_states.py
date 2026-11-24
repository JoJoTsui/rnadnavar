"""Count reciprocal focal disagreements without retaining read identities."""


def summarize_alt_templates(groups):
    result = {
        "alt_bearing": 0,
        "alt_only": 0,
        "reciprocal_mixed": 0,
        "reciprocal_mixed_alt_read2": 0,
        "other_alt_bearing": 0,
    }

    for rows in groups.values():
        alleles = {row[0] for row in rows}
        if "ALT" not in alleles:
            continue

        result["alt_bearing"] += 1
        if alleles == {"ALT"}:
            result["alt_only"] += 1
            continue

        if len(rows) == 2 and alleles == {"REF", "ALT"}:
            first, second = rows
            if (
                {first[1], second[1]} == {1, 2}
                and first[2] is not None
                and second[2] is not None
                and first[2] == second[3]
                and second[2] == first[3]
            ):
                result["reciprocal_mixed"] += 1
                result["reciprocal_mixed_alt_read2"] += any(
                    allele == "ALT" and mate == 2 for allele, mate, _, _ in rows
                )
                continue

        result["other_alt_bearing"] += 1

    return result
