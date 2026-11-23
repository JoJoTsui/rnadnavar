from materialize_wes_recall_stress import digest


def select_encoder_templates(
    native_alt, encoder_alt_counts, panel, key, *, depth, seed
):
    if type(depth) is not int or depth < 2:
        raise ValueError("depth must be an integer >= 2")
    if not isinstance(seed, str) or not seed:
        raise ValueError("seed must be a nonempty string")

    if any(
        type(count) is not int or count <= 0
        for count in encoder_alt_counts.values()
    ):
        return None

    model_alt = set(encoder_alt_counts)
    if len(model_alt) != 2 or sum(encoder_alt_counts.values()) != 2:
        return None
    if any(native_alt.get(identity) is not True for identity in model_alt):
        return None

    eligible_filler = [
        identity
        for identity, is_alt in native_alt.items()
        if is_alt is not True and identity not in model_alt
    ]
    if len(eligible_filler) < depth - 2:
        return None

    ranked_filler = sorted(
        eligible_filler,
        key=lambda identity: digest(
            (seed, panel, key, "conditioned", identity)
        ),
    )
    return frozenset(model_alt | set(ranked_filler[: depth - 2]))
