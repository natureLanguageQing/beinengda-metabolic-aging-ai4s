"""RCSB PDB metadata & co-crystal ligand verifier for AMPK and SIRT1."""

from __future__ import annotations

from typing import Any

import requests

RCSB_API_BASE = "https://data.rcsb.org/rest/v1/core"
IGNORED_SOLVENTS = {
    "HOH",
    "SO4",
    "PO4",
    "EDO",
    "GOL",
    "DMS",
    "CL",
    "NA",
    "K",
    "MG",
    "CA",
    "ZN",
    "ACT",
    "FMT",
    "PEG",
    "MPD",
}


def fetch_pdb_entry_metadata(pdb_id: str, timeout: int = 20) -> dict[str, Any]:
    """Fetch resolution, method, release date, title, and small-molecule ligands from RCSB."""
    pid = pdb_id.upper()
    headers = {"Accept": "application/json", "User-Agent": "BeinengdaAI4S/0.1"}
    entry = requests.get(f"{RCSB_API_BASE}/entry/{pid}", headers=headers, timeout=timeout)
    entry.raise_for_status()
    data = entry.json()

    info = data.get("rcsb_entry_info", {})
    nonpoly_ids = (
        data.get("rcsb_entry_container_identifiers", {}).get("non_polymer_entity_ids") or []
    )
    ligands: list[dict[str, str]] = []
    for eid in nonpoly_ids:
        ne_resp = requests.get(
            f"{RCSB_API_BASE}/nonpolymer_entity/{pid}/{eid}",
            headers=headers,
            timeout=timeout,
        )
        if ne_resp.status_code != 200:
            continue
        ne = ne_resp.json().get("pdbx_entity_nonpoly", {})
        comp_id = ne.get("comp_id", "")
        if comp_id and comp_id not in IGNORED_SOLVENTS:
            ligands.append({"comp_id": comp_id, "name": ne.get("name", "")})

    res_list = info.get("resolution_combined") or [None]
    return {
        "pdb_id": pid,
        "resolution_angstrom": res_list[0],
        "method": (data.get("exptl") or [{}])[0].get("method", ""),
        "release_date": (data.get("rcsb_accession_info", {}).get("initial_release_date") or "")[:10],
        "title": data.get("struct", {}).get("title", ""),
        "ligands": ligands,
    }
