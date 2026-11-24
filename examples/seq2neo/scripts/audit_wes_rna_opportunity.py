"""Separate archived and native RNA states in recall-opportunity audits."""


def classify_rna_opportunity(present, precap, q20):
    if not present:
        model = "rna_unavailable"
    elif precap[0] == 0:
        model = "zero_usable"
    elif precap[2] > 0:
        model = "covered_ALT"
    else:
        model = "covered_zero_ALT"

    if q20 is None:
        native = "rna_unavailable"
    elif q20["templates"] == 0:
        native = "zero_usable"
    elif q20["alt_bearing"] == 0:
        native = "covered_zero_ALT"
    elif q20["alt_only"] > 0:
        native = "ALT_only_template"
    elif q20["reciprocal_mixed"] == q20["alt_bearing"]:
        native = "reciprocal_mixed_only"
    else:
        native = "ALT_other_template"

    return model, native
