"""Molecular descriptors, Morgan fingerprints, QED/SA scoring, and PAINS/Brenk filters."""

from __future__ import annotations

import math
import os
import sys
from typing import Any

import numpy as np
import pandas as pd
from rdkit import Chem, RDConfig
from rdkit.Chem import Descriptors, FilterCatalog, QED, rdFingerprintGenerator, rdMolDescriptors


def _load_rdkit_sascorer():
    """Attempt to import RDKit's official sascorer from RDContrib."""
    sa_dir = os.path.join(RDConfig.RDContribDir, "SA_Score")
    if os.path.isdir(sa_dir) and sa_dir not in sys.path:
        sys.path.append(sa_dir)
    try:
        import sascorer  # type: ignore

        return sascorer.calculateScore
    except Exception:
        return None


_RDKIT_SA_FN = _load_rdkit_sascorer()


def calculate_sa_score(mol: Chem.Mol) -> float:
    """Calculate Synthetic Accessibility score in [1.0 (easy), 10.0 (hard)]."""
    if _RDKIT_SA_FN is not None:
        return float(_RDKIT_SA_FN(mol))
    # Deterministic complexity fallback if RDContrib SA_Score is unavailable
    n_atoms = max(mol.GetNumHeavyAtoms(), 1)
    n_chiral = len(Chem.FindMolChiralCenters(mol, includeUnassigned=True))
    n_spiro = rdMolDescriptors.CalcNumSpiroAtoms(mol)
    n_bridge = rdMolDescriptors.CalcNumBridgeheadAtoms(mol)
    n_rings = rdMolDescriptors.CalcNumRings(mol)
    complexity = (
        1.5
        + 0.045 * n_atoms
        + 0.45 * n_chiral
        + 0.8 * n_spiro
        + 0.8 * n_bridge
        + 0.18 * max(n_rings - 2, 0)
        + 0.25 * math.log1p(n_atoms)
    )
    return float(min(max(complexity, 1.0), 10.0))


def _build_filter_catalogs() -> tuple[FilterCatalog.FilterCatalog, FilterCatalog.FilterCatalog]:
    pains_params = FilterCatalog.FilterCatalogParams()
    pains_params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS)
    brenk_params = FilterCatalog.FilterCatalogParams()
    brenk_params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.BRENK)
    return FilterCatalog.FilterCatalog(pains_params), FilterCatalog.FilterCatalog(brenk_params)


_PAINS_CAT, _BRENK_CAT = _build_filter_catalogs()


def compute_drug_likeness(smiles: str) -> dict[str, Any]:
    """Compute physicochemical properties, QED, SA score, and PAINS/Brenk alerts."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return {"valid": False}

    mw = float(Descriptors.MolWt(mol))
    logp = float(Descriptors.MolLogP(mol))
    tpsa = float(rdMolDescriptors.CalcTPSA(mol))
    hbd = int(rdMolDescriptors.CalcNumHBD(mol))
    hba = int(rdMolDescriptors.CalcNumHBA(mol))
    rot_bonds = int(rdMolDescriptors.CalcNumRotatableBonds(mol))
    fsp3 = float(rdMolDescriptors.CalcFractionCSP3(mol))
    qed_val = float(QED.qed(mol))
    sa_val = calculate_sa_score(mol)

    pains_matches = [m.GetDescription() for m in _PAINS_CAT.GetMatches(mol)]
    brenk_matches = [m.GetDescription() for m in _BRENK_CAT.GetMatches(mol)]

    lipinski_violations = int(mw > 500) + int(logp > 5) + int(hbd > 5) + int(hba > 10)
    pass_medchem = (
        len(pains_matches) == 0
        and len(brenk_matches) == 0
        and qed_val >= 0.40
        and sa_val <= 5.0
        and lipinski_violations <= 1
    )

    return {
        "valid": True,
        "mw": round(mw, 2),
        "logp": round(logp, 3),
        "tpsa": round(tpsa, 2),
        "hbd": hbd,
        "hba": hba,
        "rot_bonds": rot_bonds,
        "fsp3": round(fsp3, 3),
        "qed": round(qed_val, 4),
        "sa_score": round(sa_val, 3),
        "lipinski_violations": lipinski_violations,
        "pains_alerts": len(pains_matches),
        "brenk_alerts": len(brenk_matches),
        "pains_desc": ";".join(pains_matches),
        "brenk_desc": ";".join(brenk_matches),
        "pass_medchem_filter": bool(pass_medchem),
    }


def compute_morgan_fingerprints(
    smiles_list: list[str],
    radius: int = 2,
    fp_size: int = 2048,
) -> np.ndarray:
    """Compute binary Morgan fingerprints as a float32 numpy array."""
    gen = rdFingerprintGenerator.GetMorganGenerator(radius=radius, fpSize=fp_size)
    fps = np.zeros((len(smiles_list), fp_size), dtype=np.float32)
    for idx, smi in enumerate(smiles_list):
        mol = Chem.MolFromSmiles(smi)
        if mol is not None:
            fps[idx] = gen.GetFingerprintAsNumPy(mol).astype(np.float32)
    return fps


def annotate_dataframe_medchem(df: pd.DataFrame, smiles_col: str = "canonical_smiles") -> pd.DataFrame:
    """Annotate a DataFrame with QED, SA, PAINS/Brenk, and Lipinski metrics."""
    records = [compute_drug_likeness(smi) for smi in df[smiles_col].tolist()]
    meta = pd.DataFrame(records, index=df.index)
    return pd.concat([df, meta], axis=1)
