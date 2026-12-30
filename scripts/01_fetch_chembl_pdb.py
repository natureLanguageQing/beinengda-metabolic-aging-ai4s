#!/usr/bin/env python3
"""Stage 1 Step 1: Fetch & curate ChEMBL bioactivity data and RCSB PDB metadata."""

from __future__ import annotations

import argparse
import json
import logging
from pathlib import Path

import pandas as pd

from beinengda_aging.config import PROJECT_ROOT, load_config
from beinengda_aging.data.chembl_fetcher import curate_activities, fetch_target_activities
from beinengda_aging.data.pdb_metadata import fetch_pdb_entry_metadata

logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s")
logger = logging.getLogger(__name__)


def main() -> None:
    parser = argparse.ArgumentParser(description="Fetch AMPK/SIRT1 ChEMBL & PDB datasets.")
    parser.add_argument("--config", type=str, default=None, help="Path to targets.yaml")
    parser.add_argument(
        "--output-dir",
        type=str,
        default=str(PROJECT_ROOT / "data" / "processed"),
        help="Directory to write curated CSVs and PDB JSON",
    )
    parser.add_argument(
        "--smoke-test",
        action="store_true",
        help="Limit ChEMBL API fetch to 120 records per target for fast verification",
    )
    args = parser.parse_args()

    cfg = load_config(args.config)
    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    max_records = 120 if args.smoke_test else None
    threshold = float(cfg["screening"]["active_threshold_pactivity"])

    summary: dict[str, object] = {"smoke_test": args.smoke_test, "targets": {}, "pdb_structures": []}

    for target_key, target_cfg in cfg["targets"].items():
        all_raw = []
        for cid in target_cfg["chembl_ids"]:
            logger.info("Fetching ChEMBL target %s (%s)...", cid, target_key)
            all_raw.extend(fetch_target_activities(cid, max_records=max_records))

        curated = curate_activities(all_raw, target_key=target_key, active_threshold_pactivity=threshold)
        out_csv = out_dir / f"{target_key}_curated.csv"
        curated.to_csv(out_csv, index=False)
        logger.info("Saved %d curated compounds to %s", len(curated), out_csv)

        summary["targets"][target_key] = {
            "chembl_ids": target_cfg["chembl_ids"],
            "raw_records": len(all_raw),
            "curated_compounds": int(len(curated)),
            "active_compounds": int(curated["is_active"].sum()) if not curated.empty else 0,
            "csv_path": str(out_csv),
        }

        for pdb_entry in target_cfg.get("pdb_structures", []):
            pid = pdb_entry["pdb_id"]
            logger.info("Verifying RCSB PDB structure %s...", pid)
            meta = fetch_pdb_entry_metadata(pid)
            meta["target_key"] = target_key
            summary["pdb_structures"].append(meta)

    summary_path = out_dir / "dataset_verification_summary.json"
    summary_path.write_text(json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8")
    logger.info("Wrote verification summary to %s", summary_path)


if __name__ == "__main__":
    main()
