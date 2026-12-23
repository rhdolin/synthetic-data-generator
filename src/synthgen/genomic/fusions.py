"""Fusion details for the RNA Variant Observation (docs/mapping.md "Fusions"): exon boundaries and
r.HGVS derived from the junction positions, and NCIt codes.

cBioPortal gives each junction's position in both genes (labelled GRCh37 but GRCh38), not exon numbers.
"""

from __future__ import annotations

from synthgen.genomic import annotate as A

# NCIt "Fusion Gene" concepts (checked 2026-12-23): the exact pair first, then the 3' driver gene with any partner
NCIT_PAIR = {("EML4", "ALK"): ("C99724", "EML4/ALK Fusion Gene")}
NCIT_NTRK = ("C212856", "NTRK Family Fusion Gene")
NCIT_3PRIME = {"ALK": ("C212844", "ALK Fusion Gene"), "ROS1": ("C212861", "ROS1 Fusion Gene"),
               "NTRK1": NCIT_NTRK, "NTRK2": NCIT_NTRK, "NTRK3": NCIT_NTRK}


def ncit_code(g5: str, g3: str) -> tuple[str, str] | None:
    return NCIT_PAIR.get((g5, g3)) or NCIT_3PRIME.get(g3)


def exon_at(tx: dict, pos: int, five_prime: bool) -> dict | None:
    """The exon whose edge is exactly the junction position: its 3' end for the 5' partner, its 5' start for the
    3' partner. Returns the exon number, the junction base in r./c. numbering, the coding bases before the
    junction, and the coding length."""
    forward = tx["strand"] > 0
    exons = sorted(tx["exons"], reverse=not forward)
    cds_lo, cds_hi = tx["cds"]
    before = coding = 0  # transcript and coding bases in the exons before this one
    found = None
    cds_first = cds_last = None  # transcript positions (1-based) of the first and last coding base
    for number, (start, end) in enumerate(exons, 1):
        length = end - start + 1
        in_cds = max(0, min(end, cds_hi) - max(start, cds_lo) + 1)
        if in_cds:
            if cds_first is None:
                cds_first = before + 1 + (max(0, cds_lo - start) if forward else max(0, end - cds_hi))
            cds_last = before + 1 + (min(end, cds_hi) - start if forward else end - max(start, cds_lo))
        edge = end if forward == five_prime else start
        if pos == edge:
            found = {"exon": number, "tpos": before + length if five_prime else before + 1,
                     "coding_before": coding + in_cds if five_prime else coding}
        before += length
        coding += in_cds
    if not found:
        return None
    t = found.pop("tpos")
    found["r"] = str(t - cds_first) if t < cds_first else f"*{t - cds_last}" if t > cds_last else str(t - cds_first + 1)
    found["coding_length"] = coding
    return found


def frame(five: dict, three: dict) -> str | None:
    """'in-frame' or 'frameshift' from the matched exons; None when either junction is outside the coding region."""
    if not (0 < five["coding_before"] < five["coding_length"] and 0 < three["coding_before"] < three["coding_length"]):
        return None
    return "in-frame" if five["coding_before"] % 3 == three["coding_before"] % 3 else "frameshift"


def junction(row: dict) -> tuple[dict | None, str]:
    """({'exons': (n5, n3), 'hgvs': ...}, '') when both junction positions are exact exon edges of the partners'
    MANE Select transcripts and the frame they imply doesn't contradict the source; else (None, reason)."""
    sides, names = [], []
    for site, five_prime in ((1, True), (2, False)):
        gene, pos = row.get(f"Site{site}_Hugo_Symbol"), row.get(f"Site{site}_Position")
        tx = A.mane_transcript(gene)
        if not tx or not pos:
            return None, f"no {'junction position' if tx else 'MANE Select transcript'} for {gene}"
        side = exon_at(tx, int(pos), five_prime)
        if not side:
            return None, f"{gene} junction isn't an exon edge of {tx['refseq']}"
        sides.append(side)
        names.append(tx["refseq"])
    implied, source = frame(*sides), (row.get("Site2_Effect_On_Frame") or "").lower()
    if implied and source and implied != source:
        return None, f"the exons imply {implied} but the source says {source}"
    return {"exons": (sides[0]["exon"], sides[1]["exon"]),
            "hgvs": f"{names[0]}:r.?_{sides[0]['r']}::{names[1]}:r.{sides[1]['r']}_?"}, ""
