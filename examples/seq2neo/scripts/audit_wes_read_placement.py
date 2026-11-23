"""Compare center-spanning original and allele-masked nucleotide alignments."""

from dataclasses import dataclass
import re


PRIMARY = {f"chr{i}" for i in range(1, 23)} | {"chrX", "chrY", "chrM"}
BTOP_TOKEN = re.compile(r"\d+|[A-Za-z-]{2}")


@dataclass(frozen=True)
class Hit:
    chrom: str
    qstart: int
    qend: int
    sstart: int
    send: int
    bits: float
    trace: str

    def __post_init__(self):
        tokens = BTOP_TOKEN.findall(self.trace)
        if not tokens or "".join(tokens) != self.trace:
            raise ValueError("malformed BLAST traceback")
        query_span = sum(int(t) if t.isdigit() else t[0] != "-" for t in tokens)
        subject_span = sum(int(t) if t.isdigit() else t[1] != "-" for t in tokens)
        if (query_span != self.qend - self.qstart + 1
                or subject_span != abs(self.send - self.sstart) + 1):
            raise ValueError("BLAST traceback does not match alignment endpoints")

    @property
    def direction(self):
        return 1 if self.send >= self.sstart else -1

    def subject_at(self, query_position):
        """Project a 1-based query coordinate through BLAST BTOP."""
        if not self.qstart <= query_position <= self.qend:
            return None
        qpos, spos = self.qstart, self.sstart
        for token in BTOP_TOKEN.findall(self.trace):
            if token.isdigit():
                size = int(token)
                if qpos <= query_position < qpos + size:
                    return spos + self.direction * (query_position - qpos)
                qpos += size
                spos += self.direction * size
            else:
                if token[0] != "-":
                    if qpos == query_position:
                        return None if token[1] == "-" else spos
                    qpos += 1
                if token[1] != "-":
                    spos += self.direction
        return None

    def covers(self, length):
        return 10 * (self.qend - self.qstart + 1) >= 9 * length


def locus_hits(hits, query_position, length, chrom, position):
    """Return the on-target score and score-bearing distinct loci."""
    local, distant, alternate = [], [], []
    for hit in hits:
        projected = hit.subject_at(query_position)
        if projected is None or not hit.covers(length):
            continue
        if hit.chrom == chrom and projected == position and hit.direction == 1:
            local.append(hit.bits)
        elif hit.chrom not in PRIMARY:
            alternate.append((hit, projected))
        elif hit.chrom != chrom or abs(projected - position) > 1000:
            distant.append((hit, projected))
    return max(local, default=None), distant, alternate


def compare_views(original, masked, center, length, chrom, position):
    """Return placements gaining ten bits in both views at one competitor."""
    orig, far, alt = locus_hits(original, center, length, chrom, position)
    mask, mask_far, mask_alt = locus_hits(masked, center, length, chrom, position)
    supported = []
    if orig is not None and mask is not None:
        for hit, site in far:
            if hit.bits - orig < 10:
                continue
            for other, other_site in mask_far:
                if (other.bits - mask >= 10 and hit.chrom == other.chrom
                        and hit.direction == other.direction and abs(site - other_site) <= 150):
                    supported.append((hit, site, other, other_site))
    return {"source_original": orig, "source_masked": mask,
            "original_primary": far, "masked_primary": mask_far,
            "original_alt_contig": alt, "masked_alt_contig": mask_alt, "supported": supported}
