"""Bemis-Murcko scaffold split to prevent structural data leakage."""

from __future__ import annotations

from collections import defaultdict

from rdkit import Chem
from rdkit.Chem.Scaffolds import MurckoScaffold


def get_murcko_scaffold(smiles: str, include_chirality: bool = False) -> str:
    """Return canonical Bemis-Murcko scaffold SMILES (or input SMILES if acyclic)."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return ""
    scaf = MurckoScaffold.MurckoScaffoldSmiles(mol=mol, includeChirality=include_chirality)
    return scaf if scaf else f"ACYCLIC::{smiles}"


def scaffold_split_indices(
    smiles_list: list[str],
    train_frac: float = 0.7,
    val_frac: float = 0.15,
    test_frac: float = 0.15,
) -> tuple[list[int], list[int], list[int]]:
    """Deterministic Bemis-Murcko scaffold split returning (train_idx, val_idx, test_idx)."""
    total_frac = train_frac + val_frac + test_frac
    if abs(total_frac - 1.0) > 1e-6:
        raise ValueError(f"Split fractions must sum to 1.0, got {total_frac}")

    scaffold_to_indices: dict[str, list[int]] = defaultdict(list)
    for idx, smi in enumerate(smiles_list):
        scaffold_to_indices[get_murcko_scaffold(smi)].append(idx)

    # Sort scaffold clusters deterministically: largest clusters first, tie-break by SMILES
    clusters = sorted(
        scaffold_to_indices.items(),
        key=lambda kv: (-len(kv[1]), kv[0]),
    )

    n_total = len(smiles_list)
    train_cutoff = int(round(train_frac * n_total))
    val_cutoff = int(round((train_frac + val_frac) * n_total))

    train_idx: list[int] = []
    val_idx: list[int] = []
    test_idx: list[int] = []

    for _, idxs in clusters:
        if len(train_idx) + len(idxs) <= train_cutoff or not train_idx:
            train_idx.extend(idxs)
        elif len(train_idx) + len(val_idx) + len(idxs) <= val_cutoff or (val_frac > 0 and not val_idx):
            val_idx.extend(idxs)
        else:
            test_idx.extend(idxs)

    return train_idx, val_idx, test_idx
