"""Aggregate focal allele observations without retaining read identities."""

from collections import defaultdict


def summarize_observations(rows):
    reads = {"REF": 0, "ALT": 0, "OTHER": 0, "MIXED": 0}
    templates = {"REF": 0, "ALT": 0, "OTHER": 0, "MIXED": 0}
    position_families = {"REF": 0, "ALT": 0, "OTHER": 0}
    missing_family_reads = 0

    template_alleles = defaultdict(set)
    family_signatures = {
        "REF": set(),
        "ALT": set(),
        "OTHER": set(),
    }

    for row in rows:
        allele = row["allele"]
        template = row["template"]
        family = row["family"]

        reads[allele] += 1
        template_alleles[template].add(allele)

        if family is None:
            missing_family_reads += 1
        else:
            family_signatures[allele].add(family)

    for alleles in template_alleles.values():
        if len(alleles) >= 2:
            templates["MIXED"] += 1
        else:
            templates[next(iter(alleles))] += 1

    for allele in ("REF", "ALT", "OTHER"):
        position_families[allele] = len(family_signatures[allele])

    return {
        "reads": reads,
        "templates": templates,
        "position_families": position_families,
        "missing_family_reads": missing_family_reads,
    }
