"""Unit tests for molecular descriptors, QED/SA, and PAINS/Brenk filters."""

from beinengda_aging.data.chembl_fetcher import compute_pactivity, standardize_smiles
from beinengda_aging.features.descriptors import compute_drug_likeness, compute_morgan_fingerprints


def test_standardize_smiles_strips_salts():
    # Metformin hydrochloride -> free base
    smi = standardize_smiles("CN(C)C(=N)NC(=N)N.Cl")
    assert smi is not None
    assert "Cl" not in smi


def test_compute_pactivity_priority():
    assert compute_pactivity({"pchembl_value": "7.25"}) == 7.25
    # 100 nM -> pActivity = 7.0
    val = compute_pactivity({"standard_value": "100", "standard_units": "nM", "standard_relation": "="})
    assert abs(val - 7.0) < 1e-6


def test_drug_likeness_resveratrol_and_pains():
    # Resveratrol (trans-3,5,4'-trihydroxystilbene)
    resv = compute_drug_likeness("Oc1ccc(/C=C/c2cc(O)cc(O)c2)cc1")
    assert resv["valid"] is True
    assert 0.5 <= resv["qed"] <= 1.0
    assert 1.0 <= resv["sa_score"] <= 6.0

    # Rhodanine PAINS alert example
    rhodanine = compute_drug_likeness("O=C1NC(=S)SC1=Cc2ccccc2")
    assert rhodanine["valid"] is True
    assert rhodanine["pains_alerts"] >= 1
    assert rhodanine["pass_medchem_filter"] is False


def test_morgan_fingerprints_shape():
    fps = compute_morgan_fingerprints(["CCO", "Oc1ccc(/C=C/c2cc(O)cc(O)c2)cc1"], fp_size=512)
    assert fps.shape == (2, 512)
    assert fps.sum() > 0
