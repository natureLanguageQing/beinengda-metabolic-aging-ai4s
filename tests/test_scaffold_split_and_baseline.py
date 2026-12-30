"""Unit tests for Bemis-Murcko scaffold split and dual-target baseline."""

import numpy as np
import pandas as pd

from beinengda_aging.features.descriptors import annotate_dataframe_medchem
from beinengda_aging.models.dual_target_baseline import (
    compute_dual_target_synergy_score,
    score_candidate_library,
    train_single_target_baseline,
)
from beinengda_aging.models.scaffold_split import get_murcko_scaffold, scaffold_split_indices


def test_scaffold_split_no_leakage():
    smiles = [
        "c1ccccc1C",
        "c1ccccc1CC",
        "c1ccccc1CCC",
        "c1ccncc1C",
        "c1ccncc1CC",
        "c1ccc2ccccc2c1C",
        "c1ccc2ccccc2c1O",
        "O=c1ccc2ccccc2o1",
        "O=c1cc(c2ccccc2)oc3ccccc13",
        "c1ccc2[nH]cnc2c1",
    ]
    tr, va, te = scaffold_split_indices(smiles, 0.6, 0.2, 0.2)
    assert len(tr) + len(va) + len(te) == len(smiles)

    sc_tr = {get_murcko_scaffold(smiles[i]) for i in tr}
    sc_va = {get_murcko_scaffold(smiles[i]) for i in va}
    sc_te = {get_murcko_scaffold(smiles[i]) for i in te}
    assert sc_tr.isdisjoint(sc_va)
    assert sc_tr.isdisjoint(sc_te)
    assert sc_va.isdisjoint(sc_te)


def test_synergy_score_rewards_balanced_dual_target():
    # Balanced (0.8, 0.8) should outscore imbalanced (0.95, 0.15) with identical QED/SA
    scores = compute_dual_target_synergy_score(
        p_ampk=np.array([0.80, 0.95]),
        p_sirt1=np.array([0.80, 0.15]),
        qed=np.array([0.75, 0.75]),
        sa_score=np.array([2.5, 2.5]),
        pass_medchem=np.array([True, True]),
    )
    assert scores[0] > scores[1]


def test_end_to_end_dual_baseline_synthetic():
    smiles_pool = [
        "Oc1ccc(/C=C/c2cc(O)cc(O)c2)cc1",
        "O=c1cc(-c2ccc(O)c(O)c2)oc2cc(O)cc(O)c12",
        "O=c1c(O)c(-c2ccc(O)c(O)c2)oc2cc(O)cc(O)c12",
        "COc1ccc2c(c1)oc1cc(O)ccc1c2=O",
        "O=c1ccc2ccccc2o1",
        "Cc1ccc2nc(C)c(C)cc2c1",
        "c1ccc2[nH]cnc2c1",
        "O=c1[nH]ccc2sccc12",
        "COc1cc(/C=C/C(=O)CC(=O)/C=C/c2ccc(O)c(OC)c2)ccc1O",
        "Oc1ccc(C=CC(=O)O)cc1",
        "CC(=O)Oc1ccccc1C(=O)O",
        "CN1C=NC2=C1C(=O)N(C(=O)N2C)C",
    ]
    ampk_df = pd.DataFrame(
        {
            "canonical_smiles": smiles_pool,
            "is_active": [1, 1, 1, 0, 0, 0, 1, 1, 1, 0, 0, 0],
            "pactivity_median": [6.8, 6.4, 6.2, 5.1, 4.9, 5.0, 7.3, 7.1, 6.3, 5.2, 4.8, 4.5],
        }
    )
    sirt1_df = pd.DataFrame(
        {
            "canonical_smiles": smiles_pool,
            "is_active": [1, 1, 1, 1, 0, 0, 0, 0, 1, 1, 0, 0],
            "pactivity_median": [7.2, 6.6, 6.5, 6.1, 5.0, 4.7, 5.1, 4.9, 6.4, 6.0, 4.6, 4.4],
        }
    )

    ampk_b = train_single_target_baseline(ampk_df, "ampk", fp_size=256, n_estimators=20)
    sirt1_b = train_single_target_baseline(sirt1_df, "sirt1", fp_size=256, n_estimators=20)
    cand = annotate_dataframe_medchem(pd.DataFrame({"canonical_smiles": smiles_pool}))
    ranked = score_candidate_library(cand, ampk_b, sirt1_b, fp_size=256)
    assert len(ranked) == len(smiles_pool)
    assert "dual_synergy_score" in ranked.columns
    assert ranked["dual_synergy_score"].is_monotonic_decreasing
