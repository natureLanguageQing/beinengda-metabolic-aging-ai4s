"""ChEMBL REST API fetcher and bioactivity curation for AMPK & SIRT1."""

from __future__ import annotations

import logging
import math
from typing import Any

import numpy as np
import pandas as pd
import requests
from rdkit import Chem
from rdkit.Chem.MolStandardize import rdMolStandardize

logger = logging.getLogger(__name__)

CHEMBL_API_BASE = "https://www.ebi.ac.uk/chembl/api/data"
VALID_STANDARD_TYPES = {"EC50", "AC50", "IC50", "Ki", "Kd", "Potency"}


def standardize_smiles(smiles: str | None) -> str | None:
    """Strip salts, keep largest organic fragment, and return canonical SMILES."""
    if not smiles or not isinstance(smiles, str):
        return None
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    try:
        largest = rdMolStandardize.LargestFragmentChooser().choose(mol)
        uncharger = rdMolStandardize.Uncharger()
        clean = uncharger.uncharge(largest)
        if clean is None or clean.GetNumHeavyAtoms() < 5:
            return None
        return Chem.MolToSmiles(clean, canonical=True)
    except Exception:
        return None


def compute_pactivity(record: dict[str, Any]) -> float | None:
    """Extract pChEMBL value or convert standard nM value to pActivity."""
    pchembl = record.get("pchembl_value")
    if pchembl is not None:
        try:
            val = float(pchembl)
            if math.isfinite(val):
                return val
        except (TypeError, ValueError):
            pass

    std_val = record.get("standard_value")
    std_units = record.get("standard_units")
    std_rel = record.get("standard_relation")
    if std_val is None or std_units != "nM" or std_rel not in ("=", "~", None):
        return None
    try:
        nm = float(std_val)
        if nm <= 0 or not math.isfinite(nm):
            return None
        return 9.0 - math.log10(nm)
    except (TypeError, ValueError):
        return None


def fetch_target_activities(
    target_chembl_id: str,
    max_records: int | None = None,
    page_size: int = 500,
    timeout: int = 30,
) -> list[dict[str, Any]]:
    """Fetch raw bioactivity records for a single ChEMBL target via REST API."""
    records: list[dict[str, Any]] = []
    offset = 0
    headers = {"Accept": "application/json", "User-Agent": "BeinengdaAI4S/0.1"}

    while True:
        limit = page_size
        if max_records is not None:
            remaining = max_records - len(records)
            if remaining <= 0:
                break
            limit = min(page_size, remaining)

        url = f"{CHEMBL_API_BASE}/activity.json"
        params = {
            "target_chembl_id": target_chembl_id,
            "limit": limit,
            "offset": offset,
        }
        resp = requests.get(url, params=params, headers=headers, timeout=timeout)
        resp.raise_for_status()
        payload = resp.json()
        batch = payload.get("activities", [])
        if not batch:
            break
        records.extend(batch)
        offset += len(batch)
        if payload.get("page_meta", {}).get("next") is None:
            break

    logger.info("Fetched %d raw records for %s", len(records), target_chembl_id)
    return records


def curate_activities(
    raw_records: list[dict[str, Any]],
    target_key: str,
    active_threshold_pactivity: float = 6.0,
) -> pd.DataFrame:
    """Clean, standardize, deduplicate, and label ChEMBL bioactivity records."""
    rows: list[dict[str, Any]] = []
    for rec in raw_records:
        std_type = rec.get("standard_type")
        if std_type not in VALID_STANDARD_TYPES:
            continue
        p_act = compute_pactivity(rec)
        if p_act is None:
            continue
        canon = standardize_smiles(rec.get("canonical_smiles"))
        if canon is None:
            continue
        rows.append(
            {
                "target_key": target_key,
                "target_chembl_id": rec.get("target_chembl_id", ""),
                "molecule_chembl_id": rec.get("molecule_chembl_id", ""),
                "canonical_smiles": canon,
                "standard_type": std_type,
                "pactivity": p_act,
                "assay_type": rec.get("assay_type", ""),
            }
        )

    if not rows:
        return pd.DataFrame(
            columns=[
                "target_key",
                "canonical_smiles",
                "molecule_chembl_id",
                "pactivity_median",
                "pactivity_std",
                "n_measurements",
                "standard_types",
                "is_active",
            ]
        )

    df = pd.DataFrame(rows)
    agg = (
        df.groupby(["target_key", "canonical_smiles"], as_index=False)
        .agg(
            molecule_chembl_id=("molecule_chembl_id", "first"),
            pactivity_median=("pactivity", "median"),
            pactivity_std=("pactivity", lambda s: float(np.std(s, ddof=0))),
            n_measurements=("pactivity", "count"),
            standard_types=("standard_type", lambda s: ",".join(sorted(set(s)))),
        )
        .sort_values("pactivity_median", ascending=False)
        .reset_index(drop=True)
    )
    agg["is_active"] = (agg["pactivity_median"] >= active_threshold_pactivity).astype(int)
    return agg
