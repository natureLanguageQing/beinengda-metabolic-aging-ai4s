"""Unit tests for natural product scaffold classification & enrichment."""

import pandas as pd

from beinengda_aging.analysis.np_enrichment import (
    annotate_np_scaffolds,
    classify_np_scaffolds,
    compute_scaffold_enrichment,
)


def test_classify_known_np_scaffolds():
    # Resveratrol -> Stilbenoid
    assert "Stilbenoid (Resveratrol-like)" in classify_np_scaffolds("Oc1ccc(/C=C/c2cc(O)cc(O)c2)cc1")
    # Quercetin -> Flavonoid
    assert "Flavonoid / Chromone" in classify_np_scaffolds("O=c1c(O)c(-c2ccc(O)c(O)c2)oc2cc(O)cc(O)c12")
    # Coumarin -> Coumarin
    assert "Coumarin" in classify_np_scaffolds("O=c1ccc2ccccc2o1")


def test_enrichment_ranks_enriched_scaffold():
    df = pd.DataFrame(
        {
            "canonical_smiles": [
                "Oc1ccc(/C=C/c2cc(O)cc(O)c2)cc1",
                "COc1ccc(/C=C/c2cc(O)cc(O)c2)cc1",
                "c1ccccc1C",
                "c1ccccc1CC",
                "c1ccccc1CCC",
                "c1ccccc1CCCC",
                "c1ccccc1O",
                "c1ccccc1N",
                "c1ccccc1Cl",
                "c1ccccc1F",
            ],
            "dual_synergy_score": [0.95, 0.90, 0.40, 0.35, 0.30, 0.25, 0.20, 0.15, 0.10, 0.05],
        }
    )
    ann = annotate_np_scaffolds(df)
    assert ann["has_np_scaffold"].sum() == 2

    enrich = compute_scaffold_enrichment(ann, top_fraction=0.2)
    top_row = enrich.iloc[0]
    assert top_row["scaffold"] == "Stilbenoid (Resveratrol-like)"
    assert top_row["enrichment_factor"] == 5.0
    assert top_row["p_value"] < 0.05
