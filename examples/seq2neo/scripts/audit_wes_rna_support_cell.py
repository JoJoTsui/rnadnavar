"""Build exact cross-class cells for the RNA evidence audit."""


def depth_cell(pos):
    if (
        pos["model_td"] < 20
        or pos["model_nd"] < 20
        or pos["native_td"] < 1
        or pos["rna_dp"] < 1
    ):
        return None

    model_td = (
        "20_29" if pos["model_td"] < 30 else
        "30_39" if pos["model_td"] < 40 else
        "40_plus"
    )
    model_nd = "20_39" if pos["model_nd"] < 40 else "40_plus"
    native_td = (
        "below_20" if pos["native_td"] < 20 else
        "20_39" if pos["native_td"] < 40 else
        "40_plus"
    )
    rna_dp = (
        "1_9" if pos["rna_dp"] < 10 else
        "10_29" if pos["rna_dp"] < 30 else
        "30_plus"
    )

    return (
        pos["sample_id"],
        pos["substitution"],
        model_td,
        model_nd,
        native_td,
        rna_dp,
    )
