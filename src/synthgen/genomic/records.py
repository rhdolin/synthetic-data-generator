"""Mongo records for the Genomics Operations server (docs/mapping.md "Genomic: cBioPortal -> Mongo").

Patients, Tests, Variants (PASS mutations; +/-2 copy-number calls) and MolecConseq. No fusions (D20).
MolecConseq comes from VEP: for mutations with HGVS; for structural variants (copy-number records and
large indels) per gene, without HGVS.
"""

from __future__ import annotations

import csv
import hashlib
from pathlib import Path

from synthgen.genomic import annotate as A

# Reportable / matchable: changes the protein. Excludes synonymous and splice-region-only variants.
PROTEIN_CHANGING = {"Missense_Mutation", "Nonsense_Mutation", "Frame_Shift_Del", "Frame_Shift_Ins", "In_Frame_Del",
                    "In_Frame_Ins", "Splice_Site", "Nonstop_Mutation", "Translation_Start_Site"}
SV_MIN_LENGTH = 50  # indels longer than this are structural variants (no SPDI)
# Outside any gene: the MAF still names a nearby gene for flanking variants, but the variant isn't in it
OUTSIDE_GENE = {"IGR", "5'Flank", "3'Flank"}
# Copy number from the discrete gene call (cohorts rarely carry absolute copy number; segment means aren't purity-adjusted)
CN_FROM_CALL = {-2: 0, 2: 8}
SV_FLANK = 5000  # a structural variant's genes: those within this many bases of it
# Loss of function: any of these terms; feature_truncation only together with coding_sequence_variant
LOF_TERMS = {"transcript_ablation", "feature_ablation", "exon_loss_variant", "stop_gained", "frameshift_variant",
             "splice_acceptor_variant", "splice_donor_variant", "start_lost", "stop_lost"}
LOF = [{"system": "http://sequenceontology.org", "code": "SO:0002054", "display": "loss_of_function_variant"}]


def is_lof(terms: list[str]) -> bool:
    t = set(terms)
    return bool(t & LOF_TERMS) or {"feature_truncation", "coding_sequence_variant"} <= t


def read_rows(path: Path) -> list[dict]:
    with open(path, newline="") as fh:
        return list(csv.DictReader((l for l in fh if not l.startswith("#")), delimiter="\t"))


def stable_id(*parts) -> str:
    return hashlib.sha256("|".join(map(str, parts)).encode()).hexdigest()[:32]


def ensembl_input(m: dict, vid: str) -> str:
    """MAF row -> Ensembl default VEP input (handles '-' alleles natively)."""
    chrom, start, end = m["Chromosome"], int(m["Start_Position"]), int(m["End_Position"])
    ref, alt = m["Reference_Allele"], m["Tumor_Seq_Allele2"]
    if ref == "-":  # insertion between Start and End: Ensembl uses start = end + 1
        start, end = end, start
    return f"{chrom} {start} {end} {ref}/{alt} + {vid}"


def mutations(extract: Path, test: dict, notes: list | None = None) -> tuple[list[dict], list[dict], list[dict]]:
    """Returns (variant records, molecconseq records, report-facing details)."""
    notes = notes if notes is not None else []
    rows = [m for m in read_rows(extract / "data_mutations.txt") if m["FILTER"] == "PASS"]
    ids = [stable_id(test["testID"], m["Chromosome"], m["Start_Position"], m["Reference_Allele"], m["Tumor_Seq_Allele2"]) for m in rows]
    annotations = A.vep([ensembl_input(m, vid) for m, vid in zip(rows, ids)])
    # anchor bases for indels (the base before the event)
    anchors_needed = {}
    for m in rows:
        if m["Reference_Allele"] == "-" :
            anchors_needed[m["Chromosome"]+":"+m["Start_Position"]] = f"{m['Chromosome']}:{m['Start_Position']}..{m['Start_Position']}"
        elif m["Tumor_Seq_Allele2"] == "-":
            p = int(m["Start_Position"]) - 1
            anchors_needed[m["Chromosome"]+":"+str(p)] = f"{m['Chromosome']}:{p}..{p}"
    bases = A.ref_bases(list(anchors_needed.values()))
    so = A.consequence_so()
    mane = A.mane()
    variants, conseq, details, sv_items = [], [], [], []
    for m, vid in zip(rows, ids):
        chrom, start = m["Chromosome"], int(m["Start_Position"])
        ref, alt = m["Reference_Allele"], m["Tumor_Seq_Allele2"]
        if ref == "-":  # insertion after Start_Position
            anchor = bases[f"{chrom}:{start}..{start}"]
            pos0, ref, alt = start - 1, anchor, anchor + alt
        elif alt == "-":  # deletion starting at Start_Position
            anchor = bases[f"{chrom}:{start - 1}..{start - 1}"]
            pos0, ref, alt = start - 2, anchor + ref, anchor
        else:
            pos0 = start - 1
        acc = A.GRCH37_ACCESSION[chrom]
        spdi = f"{acc}:{pos0}:{ref}:{alt}"
        structural = max(len(ref), len(alt)) - 1 > SV_MIN_LENGTH
        if len(ref) != len(alt) and not structural:
            try:
                spdi = A.normalize_spdi(spdi)
            except Exception as exc:
                structural = True
                notes.append(f"SPDI not normalized for chr{chrom}:{start}; stored as a structural variant: {str(exc)[-60:]}")
        t_alt, t_ref = int(m["t_alt_count"] or 0), int(m["t_ref_count"] or 0)
        rec = {
            "_id": vid, "patientID": test["patientID"], "testDate": test["testDate"], "testID": test["testID"],
            "specimenID": test["specimenID"], "genomicBuild": test["genomicBuild"],
            "CHROM": f"chr{chrom}", "POS": pos0, "REF": ref, "ALT": alt, "END": pos0 + len(ref),
            "FILTER": "PASS",
            "allelicFrequency": round(t_alt / (t_alt + t_ref), 2) if (t_alt + t_ref) else 0,
            "genomicSourceClass": "somatic", "SPDI": spdi,
        }
        if structural:  # large indel: structural variant, no SPDI, no molecular consequence
            svtype = "DEL" if len(ref) > len(alt) else "INS"
            rec.update({"REF": ref[0], "ALT": f"<{svtype}>", "SVTYPE": svtype})
            del rec["SPDI"]
            notes.append(f"{svtype} of {abs(len(ref) - len(alt))} bp at chr{chrom}:{start} stored as a structural variant")
        gene = m["Hugo_Symbol"]
        if gene and gene != "Unknown" and m["Variant_Classification"] not in OUTSIDE_GENE:
            g = A.hgnc_gene(gene)
            if g:
                rec["geneCode"] = g["hgnc"]
            rec["geneDesc"] = g["symbol"] if g else gene  # current approved symbol
        variants.append(rec)
        if structural:
            span = (pos0 + 2, rec["END"]) if svtype == "DEL" else (pos0 + 1, pos0 + 1)  # deleted bases / anchor
            for g in (A.genes_in_region(chrom, span[0] - SV_FLANK, span[1] + SV_FLANK) if chrom in A.GRCH37_ACCESSION else []):
                sv_items.append({"variant": rec, "svtype": svtype, "start": span[0], "end": span[1], "gene": g})
            details.append({"variant": rec, "maf": m, "gene": gene, "mane": None, "protein_altering": False})
            continue
        # molecular consequences: MANE always, plus the most severe if on another transcript
        ann = annotations.get(vid, {})
        tcs = [t for t in ann.get("transcript_consequences", []) if t.get("transcript_id", "").startswith(("NM_", "XM_", "NR_"))]
        mane_tc = next((t for t in tcs if t["transcript_id"] in mane["select"]), None)
        primary = mane_tc or next((t for t in tcs if t.get("canonical")), None)
        worst_term = ann.get("most_severe_consequence")
        worst = sorted([t for t in tcs if worst_term in t.get("consequence_terms", [])],
                       key=lambda t: (t is not mane_tc, not t["transcript_id"].startswith("NM_"), not t.get("canonical")))
        chosen = [primary] if primary else []
        if worst and (not primary or worst[0]["transcript_id"] != primary["transcript_id"]):
            chosen.append(worst[0])
        for t in chosen:
            phgvs = (t.get("hgvsp") or "").replace("%3D", "=")  # full form, e.g. NP_004976.2:p.Gly12Cys
            c = {"_id": stable_id(vid, "MC", t["transcript_id"]),
                 "patientID": test["patientID"], "variantID": vid, "transcriptRefSeq": t["transcript_id"],
                 "MANE": t["transcript_id"] in mane["select"], "source": "VEP",
                 "cHGVS": t.get("hgvsc") or f"{t['transcript_id']}:?",
                 "featureConsequence": [{"system": "http://sequenceontology.org", "code": so.get(term, ""), "display": term}
                                        for term in t.get("consequence_terms", [])],
                 "impact": t.get("impact")}
            if phgvs:
                c["pHGVS"] = phgvs
            if is_lof(t.get("consequence_terms", [])):
                c["functionalEffect"] = LOF
            conseq.append(c)
        details.append({"variant": rec, "maf": m, "gene": m["Hugo_Symbol"], "mane": mane_tc,
                        "protein_altering": m["Variant_Classification"] in PROTEIN_CHANGING})
    conseq += sv_consequences(sv_items, test["patientID"])
    return variants, conseq, details


def sv_consequences(items: list[dict], patient_id: str) -> list[dict]:
    """MolecConseq for structural variants, per gene (docs/mapping.md "MolecConseq").

    Each item: {variant: record, svtype: DEL/DUP/INS, start, end: the SV's 1-based span (an INS: its anchor base),
    gene: {hgnc, symbol, chrom, start, end}}. The SV is clipped to the gene +/- SV_FLANK and sent to VEP as a
    symbolic VCF allele. From that gene's RefSeq transcripts: MANE Select (else canonical), plus the most severe
    if that's on another transcript. No HGVS.
    """
    # no VEP on patch contigs; and skip a gene the SV doesn't reach (a CNV gene matched to its nearest segment)
    items = [it for it in items if it["gene"]["chrom"] in A.GRCH37_ACCESSION
             and it["start"] <= it["gene"]["end"] + SV_FLANK and it["end"] >= it["gene"]["start"] - SV_FLANK]
    if not items:
        return []
    lines = []
    for i, it in enumerate(items):
        g = it["gene"]
        sv = it["svtype"]
        if sv == "INS":
            pos, end = it["start"], it["start"]
        else:
            pos = max(it["start"], g["start"] - SV_FLANK) - 1  # VCF POS: the base before the event
            end = min(it["end"], g["end"] + SV_FLANK)
        lines.append(f"{g['chrom']} {pos} sv{i} N <{sv}> . . SVTYPE={sv};END={end}")
    annotations = A.vep(lines)
    so, rank, mane = A.consequence_so(), A.consequence_rank(), A.mane()

    def hgnc(symbol):
        h = A.hgnc_gene(symbol)
        return h["hgnc"] if h else None

    def severity(t):
        return min(rank.get(term, 99) for term in t.get("consequence_terms", [])) if t.get("consequence_terms") else 99

    out = []
    for i, it in enumerate(items):
        gene_hgnc = it["gene"]["hgnc"]
        tcs = [t for t in annotations.get(f"sv{i}", {}).get("transcript_consequences", [])
               if t.get("transcript_id", "").startswith(("NM_", "XM_", "NR_")) and t.get("gene_symbol")
               and hgnc(t["gene_symbol"]) == gene_hgnc]
        if not tcs:
            continue
        mane_tc = next((t for t in tcs if t["transcript_id"] in mane["select"]), None)
        primary = mane_tc or next((t for t in tcs if t.get("canonical")), None)
        worst = min(tcs, key=lambda t: (severity(t), t is not mane_tc, not t["transcript_id"].startswith("NM_"),
                                        not t.get("canonical"), t["transcript_id"]))
        chosen = [primary] if primary else []
        if not primary or worst["transcript_id"] != primary["transcript_id"]:
            chosen.append(worst)
        for t in chosen:
            terms = t.get("consequence_terms", [])
            c = {"_id": stable_id(it["variant"]["_id"], "MC", t["transcript_id"]),
                 "patientID": patient_id, "variantID": it["variant"]["_id"], "transcriptRefSeq": t["transcript_id"],
                 "MANE": t["transcript_id"] in mane["select"], "source": "VEP",
                 "featureConsequence": [{"system": "http://sequenceontology.org", "code": so.get(term, ""), "display": term}
                                        for term in terms],
                 "impact": t.get("impact")}
            if is_lof(terms):
                c["functionalEffect"] = LOF
            out.append(c)
    return out


# A segment supports a +/-2 call only if its mean shows a change in that direction beyond noise
# (GISTIC's default amplification and deletion noise thresholds, -ta/-td 0.1).
SEG_MEAN_NOISE = 0.1


def _shows_call(seg: dict, call: int) -> bool:
    mean = float(seg["seg.mean"])
    return mean >= SEG_MEAN_NOISE if call > 0 else mean <= -SEG_MEAN_NOISE


def _segment_for(segs: list[dict], chrom: str, gstart: int, gend: int, call: int) -> dict | None:
    on = [s for s in segs if (s["chrom"] if s["chrom"] != "23" else "X") == chrom]
    if not on:
        return None

    def overlap(s):
        return min(gend, int(s["loc.end"])) - max(gstart, int(s["loc.start"])) + 1
    hits = [s for s in on if overlap(s) > 0]
    if hits:
        return max(hits, key=lambda s: (_shows_call(s, call), overlap(s)))
    return min(on, key=lambda s: -overlap(s))  # nearest: smallest gap


def copy_numbers(extract: Path, test: dict, sample_id: str) -> tuple[list[dict], list[dict], list[dict]]:
    """One CNV record per segment that holds a +/-2 gene call. Returns (records, molecconseq, details).

    Records carry the segment's coordinates and CN (from the call: CN_FROM_CALL), with no gene fields:
    a copy-number record is positional. `details` stays one entry per gene and points at its segment's
    record. MolecConseq covers only the +/-2-called genes, not every gene the segment overlaps.
    Gene -> segment: among overlapping segments, prefer one whose mean shows the call (at least
    SEG_MEAN_NOISE in the call's direction), then the largest overlap; with no overlap (gaps between
    segments, or past the last probe), the nearest segment on the chromosome. The gene's own
    coordinates are used instead when that segment's mean doesn't show the call, or the chromosome
    has no segments.
    """
    with open(extract / "data_cna.txt", newline="") as fh:
        rd = csv.reader(fh, delimiter="\t")
        header = next(rd)
        col = header.index(sample_id)
        calls, seen = [], set()
        for r in rd:  # the matrix repeats some gene symbols (data quirk 17): keep the first call per gene
            if r[col] in ("2", "-2") and r[0] not in seen:
                seen.add(r[0])
                calls.append((r[0], int(r[col])))
    if not calls:
        return [], [], []
    coords = A.gene_coords([g for g, _ in calls])
    segs = [s for s in read_rows(extract / "data_cna_hg19.seg") if s["ID"] == sample_id]

    # group the calls by covering segment (keyed by chrom/start/end)
    groups: dict[tuple, dict] = {}
    for gene, call in calls:
        if gene not in coords:
            continue
        chrom, gstart, gend = coords[gene]
        seg = _segment_for(segs, chrom, gstart, gend, call)
        if seg and _shows_call(seg, call):
            key = (chrom, int(seg["loc.start"]), int(seg["loc.end"]))
        else:  # the segment shows no change in the call's direction, or there's none: use the gene's footprint
            key = (chrom, gstart, gend)
        groups.setdefault(key, []).append((gene, call))

    bases = A.ref_bases([f"{c}:{s}..{s}" for c, s, _ in groups])
    records, details = [], []
    sv_items = {}  # (record id, HGNC id) -> item
    for (chrom, start, end), genes in groups.items():
        call = genes[0][1]  # one direction per group: a segment is only claimed by calls in its own direction
        cn = CN_FROM_CALL[call]
        rec = {
            "_id": stable_id(test["testID"], "CNV", f"{chrom}:{start}-{end}"), "patientID": test["patientID"],
            "testDate": test["testDate"], "testID": test["testID"], "specimenID": test["specimenID"],
            "genomicBuild": test["genomicBuild"],
            "CHROM": f"chr{chrom}", "POS": start - 1, "REF": bases[f"{chrom}:{start}..{start}"], "END": end,
            "FILTER": "PASS", "SVTYPE": "CNV", "CN": cn, "genomicSourceClass": "somatic",
        }
        records.append(rec)
        for gene, call in genes:
            details.append({"variant": rec, "gene": gene, "call": "amplification" if call == 2 else "deep deletion"})
            h = A.hgnc_gene(gene)
            if h:
                gchrom, gstart, gend = coords[gene]
                # a record on the gene's own (Ensembl) footprint means the whole gene: send VEP the gene +/- the
                # flank, so RefSeq transcripts reaching past Ensembl's gene ends aren't read as partly covered
                s, e = (gstart - SV_FLANK, gend + SV_FLANK) if (start, end) == (gstart, gend) else (start, end)
                # the matrix can list one gene under its current and an outdated symbol (TIAF1 = MYO18A), with
                # different Ensembl footprints: annotate it once, from the current symbol's row if there is one
                key = (rec["_id"], h["hgnc"])
                if key in sv_items and gene != h["symbol"]:
                    continue
                sv_items[key] = {"variant": rec, "svtype": "DUP" if cn > 2 else "DEL", "start": s, "end": e,
                                 "gene": {"hgnc": h["hgnc"], "symbol": h["symbol"], "chrom": gchrom,
                                          "start": gstart, "end": gend}}
    return records, sv_consequences(list(sv_items.values()), test["patientID"]), details


def dna_change_types(variants: list[dict]) -> list[str]:
    types = set()
    for v in variants:
        if v.get("SVTYPE"):
            types.add(v["SVTYPE"])  # CNV, or DEL/INS for large indels
        elif len(v["REF"]) == len(v["ALT"]):
            types.add("SNV" if len(v["REF"]) == 1 else "MNV")
        else:
            types.add("DEL" if len(v["REF"]) > len(v["ALT"]) else "INS")
    order = ["SNV", "MNV", "INS", "DEL", "CNV"]
    return [t for t in order if t in types]
