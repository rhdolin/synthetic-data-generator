"""Fusions as RNA Variants: exon boundaries, r.HGVS, frame and NCIt codes (docs/mapping.md "Fusions").

The bundle test reads harvested extracts under data/harvest (not in git) and is skipped when they aren't there.
"""

import datetime as dt
import json
from pathlib import Path

import pytest

from synthgen.genomic import fusions

HARVEST = Path("data/harvest")
# 3 exons; coding from the 11th transcript base; forward strand 100-119, 200-229, 300-349, coding 110-309
PLUS = {"refseq": "NM_1.1", "strand": 1, "exons": [[100, 119], [200, 229], [300, 349]], "cds": [110, 309]}
# the same transcript on the reverse strand
MINUS = {"refseq": "NM_2.1", "strand": -1, "exons": [[931, 950], [821, 850], [701, 750]], "cds": [741, 940]}


@pytest.mark.parametrize("tx, end1, start2, end2, start3", [(PLUS, 119, 200, 229, 300), (MINUS, 931, 850, 821, 750)])
def test_exon_edges_and_numbering(tx, end1, start2, end2, start3):
    assert fusions.exon_at(tx, end1, True) == {"exon": 1, "coding_before": 10, "r": "10", "coding_length": 50}
    assert fusions.exon_at(tx, start2, False) == {"exon": 2, "coding_before": 10, "r": "11", "coding_length": 50}
    assert fusions.exon_at(tx, end2, True)["r"] == "40"
    assert fusions.exon_at(tx, start3, False)["r"] == "41"


def test_only_exact_edges_on_the_right_side_match():
    assert fusions.exon_at(PLUS, 118, True) is None
    assert fusions.exon_at(PLUS, 119, False) is None  # an exon end can't start the 3' partner
    assert fusions.exon_at(PLUS, 200, True) is None


def test_untranslated_positions():
    assert fusions.exon_at(PLUS, 100, False)["r"] == "-10"
    assert fusions.exon_at(PLUS, 349, True)["r"] == "*40"


def _row(p1, p2, frame=""):
    return {"Site1_Hugo_Symbol": "P", "Site1_Position": str(p1), "Site2_Hugo_Symbol": "M", "Site2_Position": str(p2),
            "Site2_Effect_On_Frame": frame}


def test_junction(monkeypatch):
    monkeypatch.setattr(fusions.A, "mane_transcript", lambda g: {"P": PLUS, "M": MINUS}[g])
    good = {"exons": (1, 2), "hgvs": "NM_1.1:r.?_10::NM_2.1:r.11_?"}
    assert fusions.junction(_row(119, 850, "in-frame")) == (good, "")
    assert fusions.junction(_row(119, 850)) == (good, "")
    assert fusions.junction(_row(119, 850, "frameshift"))[0] is None  # contradicts the source
    assert fusions.junction(_row(119, 849))[0] is None


def test_ncit_codes():
    assert fusions.ncit_code("EML4", "ALK")[0] == "C99724"
    assert fusions.ncit_code("KIF5B", "ALK")[0] == "C212844"
    assert fusions.ncit_code("CD74", "ROS1")[0] == "C212861"
    assert fusions.ncit_code("VPS18", "NTRK3")[0] == "C212856"
    assert fusions.ncit_code("KDM2A", "DDR2") is None


def test_eml4_alk_bundle(tmp_path):
    study, pid = "luad_tcga_pan_can_atlas_2018", "TCGA-86-A4P8"
    if not (HARVEST / study / pid).exists():
        pytest.skip("harvested extract not available")
    from synthgen.clinical import tcga
    bundle, _ = tcga.build_patient(HARVEST, study, pid, tmp_path, dt.date(2026, 12, 1))
    by_id = {e["resource"]["id"]: e["resource"] for e in json.loads(bundle.read_text())["entry"]}
    fusion = by_id["mtb-tcga-86-a4p8-fusion-eml4-alk"]
    assert fusion["meta"]["profile"] == ["http://hl7.org/fhir/uv/genomics-reporting/StructureDefinition/rna-variant"]
    values = [(c["code"]["coding"][0]["code"], c.get("extension", [{}])[0].get("valueUnsignedInt"),
               c.get("valueInteger", c.get("valueBoolean"))) for c in fusion["component"]]
    assert ("C185255", 0, 20) in values and ("C185255", 1, 20) in values and ("C189446", None, True) in values
    hgvs = next(c for c in fusion["component"] if c["code"]["coding"][0]["code"] == "rna-hgvs")
    assert hgvs["valueCodeableConcept"]["coding"][0]["code"] == "NM_019063.5:r.?_2242::NM_004304.5:r.3173_?"
    # the RNA finding belongs to an RNA analysis, not the exome one
    exome, rna = (json.dumps(by_id[f"mtb-tcga-86-a4p8-genomic-study-analysis{s}"]) for s in ("", "-rna"))
    assert "SO:0001886" in rna and "SO:0001886" not in exome and "SO:0001565" not in exome
    implications = [r for i, r in by_id.items() if "-tx-eml4-alk-" in i]
    assert implications
    for r in implications:
        assert r["derivedFrom"] == [{"reference": "Observation/mtb-tcga-86-a4p8-fusion-eml4-alk"}]
        assert r["component"][-1]["code"]["coding"][0]["code"] == "therapeutic-implication"
