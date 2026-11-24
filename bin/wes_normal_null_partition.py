"""Partition indexed alignment reads into two disjoint fragment arms."""

from hashlib import sha256
import json


def fragment_identity(read):
    name = read.query_name
    if not name or name == "*":
        raise ValueError("normal-null partition requires identified fragments")
    return read.get_tag("RG") if read.has_tag("RG") else "", name


def fragment_arm(read, seed):
    payload = json.dumps([seed, *fragment_identity(read)], separators=(",", ":")).encode()
    return sha256(payload).digest()[0] & 1


class AlignmentPartition:
    """Expose one deterministic fragment view without owning the BAM handle."""

    def __init__(self, alignment, arm, seed):
        if type(arm) is not int or arm not in (0, 1):
            raise ValueError("alignment partition arm must be 0 or 1")
        self._alignment = alignment
        self._arm = arm
        self._seed = seed

    def __getattr__(self, name):
        return getattr(self._alignment, name)

    def fetch(self, chrom, start, end):
        return (read for read in self._alignment.fetch(chrom, start, end)
                if fragment_arm(read, self._seed) == self._arm)
