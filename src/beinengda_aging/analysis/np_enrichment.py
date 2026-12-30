"""Natural product scaffold enrichment analysis for metabolic aging candidates."""

from __future__ import annotations

import pandas as pd
from rdkit import Chem
from scipy.stats import fisher_exact

# Representative longevity & metabolic-health natural product scaffold SMARTS library
NP_SCAFFOLD_SMARTS: dict[str, dict[str, str]] = {
    "Stilbenoid (Resveratrol-like)": {
        "smarts": "c1ccccc1/C=C/c2ccccc2",
        "chinese": "二苯乙烯类（白藜芦醇骨架）",
    },
    "Flavonoid / Chromone": {
        "smarts": "O=c1cc(c2ccccc2)oc3ccccc13",
        "chinese": "黄酮/色原酮类",
    },
    "Flavan / Catechin": {
        "smarts": "c1ccc(cc1)C2CCc3ccccc3O2",
        "chinese": "黄烷/儿茶素类",
    },
    "Isoquinoline / Berberine-like": {
        "smarts": "c1ccc2cnccc2c1",
        "chinese": "异喹啉/小檗碱类生物碱",
    },
    "Coumarin": {
        "smarts": "O=c1ccc2ccccc2o1",
        "chinese": "香豆素类",
    },
    "Xanthone": {
        "smarts": "O=c1c2ccccc2oc3ccccc13",
        "chinese": "呫吨酮类",
    },
    "Curcuminoid / Diarylheptanoid": {
        "smarts": "c1ccccc1C=CC(=O)CC(=O)C=Cc2ccccc2",
        "chinese": "姜黄素/二芳基庚烷类",
    },
    "Cinnamic / Phenolic Acid": {
        "smarts": "c1ccc(O)cc1C=CC(=O)O",
        "chinese": "肉桂酸/酚酸类",
    },
    "Benzimidazole (AMPK-991-like)": {
        "smarts": "c1ccc2[nH]cnc2c1",
        "chinese": "苯并咪唑类（AMPK 991 药效团）",
    },
    "Thienopyridone (AMPK-A769662-like)": {
        "smarts": "O=c1[nH]ccc2sccc12",
        "chinese": "噻吩并吡啶酮类（AMPK A-769662 药效团）",
    },
}

_COMPILED_PATTERNS = {
    name: Chem.MolFromSmarts(meta["smarts"]) for name, meta in NP_SCAFFOLD_SMARTS.items()
}


def classify_np_scaffolds(smiles: str) -> list[str]:
    """Return list of matched natural product / pharmacophore scaffold classes."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return []
    matched = [
        name
        for name, patt in _COMPILED_PATTERNS.items()
        if patt is not None and mol.HasSubstructMatch(patt)
    ]
    return matched


def annotate_np_scaffolds(df: pd.DataFrame, smiles_col: str = "canonical_smiles") -> pd.DataFrame:
    """Attach matched NP scaffold classes and boolean NP-scaffold flag to DataFrame."""
    out = df.copy()
    matches = [classify_np_scaffolds(smi) for smi in out[smiles_col].tolist()]
    out["np_scaffolds"] = [";".join(m) if m else "Other" for m in matches]
    out["has_np_scaffold"] = [len(m) > 0 for m in matches]
    return out


def compute_scaffold_enrichment(
    scored_df: pd.DataFrame,
    top_fraction: float = 0.15,
    score_col: str = "dual_synergy_score",
    smiles_col: str = "canonical_smiles",
) -> pd.DataFrame:
    """Compute Fisher exact enrichment & fold-enrichment of NP scaffolds in top hits."""
    n_total = len(scored_df)
    if n_total == 0:
        return pd.DataFrame()

    n_top = max(1, int(round(n_total * top_fraction)))
    ranked = scored_df.sort_values(score_col, ascending=False).reset_index(drop=True)
    top_mask = ranked.index < n_top

    all_matches = [set(classify_np_scaffolds(smi)) for smi in ranked[smiles_col].tolist()]
    rows = []
    for scaffold_name, meta in NP_SCAFFOLD_SMARTS.items():
        has_scaf = [scaffold_name in m for m in all_matches]
        a = sum(1 for i, h in enumerate(has_scaf) if top_mask[i] and h)
        b = sum(1 for i, h in enumerate(has_scaf) if top_mask[i] and not h)
        c = sum(1 for i, h in enumerate(has_scaf) if (not top_mask[i]) and h)
        d = sum(1 for i, h in enumerate(has_scaf) if (not top_mask[i]) and not h)

        total_hits = a + c
        bg_rate = total_hits / n_total if n_total > 0 else 0.0
        top_rate = a / n_top if n_top > 0 else 0.0
        enrichment_factor = (top_rate / bg_rate) if bg_rate > 0 else 0.0
        odds_ratio, p_value = fisher_exact([[a, b], [c, d]], alternative="greater")

        rows.append(
            {
                "scaffold": scaffold_name,
                "scaffold_zh": meta["chinese"],
                "top_count": a,
                "total_count": total_hits,
                "top_rate": round(top_rate, 4),
                "background_rate": round(bg_rate, 4),
                "enrichment_factor": round(float(enrichment_factor), 3),
                "odds_ratio": round(float(odds_ratio), 3) if odds_ratio != float("inf") else float("inf"),
                "p_value": float(p_value),
            }
        )

    return pd.DataFrame(rows).sort_values(
        ["enrichment_factor", "top_count"], ascending=[False, False]
    ).reset_index(drop=True)
