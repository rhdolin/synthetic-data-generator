"""Copy number from the call, the LOF rule, and SV molecular consequences (sv-consequences-design.md).

The patient tests read the harvested extracts under data/harvest (not in git) and call Ensembl VEP and the
genomics server, cached under data/cache; they're skipped when the extracts aren't there.
"""

from pathlib import Path

import pytest

from synthgen.genomic import records as R

HARVEST = Path("data/harvest")


def test_cn_from_call():
    assert R.CN_FROM_CALL == {-2: 0, 2: 8}


def test_lof_rule():
    assert R.is_lof(["transcript_ablation"])
    assert R.is_lof(["stop_gained"])
    assert R.is_lof(["feature_truncation", "coding_sequence_variant", "intron_variant"])
    assert not R.is_lof(["feature_truncation", "5_prime_UTR_variant", "intron_variant"])  # UTR-only deletion
    assert not R.is_lof(["transcript_amplification"])
    assert not R.is_lof(["missense_variant"])


def _copy_numbers(study, pid):
    d = HARVEST / study / pid
    if not d.exists():
        pytest.skip(f"no harvested extract for {pid}")
    header = (d / "data_cna.txt").open().readline().rstrip("\n").split("\t")
    sample = next(h for h in header if h.startswith(pid))
    test = {"patientID": pid, "testID": f"{pid}-T1", "specimenID": sample, "testDate": "2020-01-01",
            "genomicBuild": "GRCh37"}
    return R.copy_numbers(d, test, sample)


def test_apc_deep_deletion():
    records, conseq, _ = _copy_numbers("luad_tcga_pan_can_atlas_2018", "TCGA-05-4389")
    assert {r["CN"] for r in records} <= {0, 8}
    apc = [c for c in conseq if c["transcriptRefSeq"] == "NM_000038.6"]
    assert len(apc) == 1
    c = apc[0]
    assert c["MANE"] and c["impact"] == "HIGH" and "cHGVS" not in c
    assert "feature_truncation" in [f["display"] for f in c["featureConsequence"]]
    assert c["functionalEffect"][0]["code"] == "SO:0002054"


def test_erbb2_amplification():
    records, conseq, details = _copy_numbers("coadread_tcga_pan_can_atlas_2018", "TCGA-EI-6509")
    erbb2 = next(d for d in details if d["gene"] == "ERBB2")
    assert erbb2["variant"]["CN"] == 8
    c = next(c for c in conseq if c["transcriptRefSeq"] == "NM_004448.4")
    assert [f["display"] for f in c["featureConsequence"]] == ["transcript_amplification"]
    assert "functionalEffect" not in c


def test_gene_coords_primary_chromosomes():
    """Ensembl's symbol lookup puts some genes on patch/unplaced contigs (network, cached under data/cache)."""
    from synthgen.genomic import annotate as A
    coords = A.gene_coords(["SRSF10", "PNRC2", "SRGAP2D", "SEBOX", "KRAS"])
    assert coords["SRSF10"][0] == "1" and coords["PNRC2"][0] == "1"  # also on GL000191.1
    assert "SRGAP2D" not in coords and "SEBOX" not in coords  # only on patches in GRCh37
    assert coords["KRAS"][0] == "12"
