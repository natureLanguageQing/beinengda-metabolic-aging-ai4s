#!/usr/bin/env python3
"""Stage 1 Step 2: Train dual-target AMPK/SIRT1 baseline, score synergy, and analyze NP enrichment."""

from __future__ import annotations

import argparse
import json
import logging
from pathlib import Path

import pandas as pd

from beinengda_aging.analysis.np_enrichment import annotate_np_scaffolds, compute_scaffold_enrichment
from beinengda_aging.analysis.visualization import plot_dual_target_synergy, plot_np_enrichment
from beinengda_aging.config import PROJECT_ROOT
from beinengda_aging.features.descriptors import annotate_dataframe_medchem
from beinengda_aging.models.dual_target_baseline import (
    score_candidate_library,
    train_single_target_baseline,
)

logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s")
logger = logging.getLogger(__name__)


def main() -> None:
    parser = argparse.ArgumentParser(description="Train AMPK/SIRT1 baseline & run NP enrichment.")
    parser.add_argument(
        "--data-dir",
        type=str,
        default=str(PROJECT_ROOT / "data" / "processed"),
        help="Directory containing ampk_curated.csv and sirt1_curated.csv",
    )
    parser.add_argument(
        "--output-dir",
        type=str,
        default=str(PROJECT_ROOT / "outputs"),
        help="Directory for reports, ranked candidates, and figures",
    )
    parser.add_argument("--n-estimators", type=int, default=300, help="Number of RF trees")
    args = parser.parse_args()

    data_dir = Path(args.data_dir)
    out_dir = Path(args.output_dir)
    reports_dir = out_dir / "reports"
    figures_dir = out_dir / "figures"
    reports_dir.mkdir(parents=True, exist_ok=True)
    figures_dir.mkdir(parents=True, exist_ok=True)

    ampk_df = pd.read_csv(data_dir / "ampk_curated.csv")
    sirt1_df = pd.read_csv(data_dir / "sirt1_curated.csv")
    logger.info("Loaded AMPK (%d) and SIRT1 (%d) curated compounds.", len(ampk_df), len(sirt1_df))

    ampk_bundle = train_single_target_baseline(ampk_df, "ampk", n_estimators=args.n_estimators)
    sirt1_bundle = train_single_target_baseline(sirt1_df, "sirt1", n_estimators=args.n_estimators)
    logger.info("AMPK scaffold-split metrics: %s", ampk_bundle.metrics)
    logger.info("SIRT1 scaffold-split metrics: %s", sirt1_bundle.metrics)

    # Build deduplicated candidate pool across both target spaces
    pool = (
        pd.concat(
            [
                ampk_df[["canonical_smiles", "molecule_chembl_id"]].assign(source="AMPK"),
                sirt1_df[["canonical_smiles", "molecule_chembl_id"]].assign(source="SIRT1"),
            ],
            ignore_index=True,
        )
        .groupby("canonical_smiles", as_index=False)
        .agg(
            molecule_chembl_id=("molecule_chembl_id", "first"),
            sources=("source", lambda s: "+".join(sorted(set(s)))),
        )
    )

    pool = annotate_dataframe_medchem(pool)
    pool = annotate_np_scaffolds(pool)
    scored = score_candidate_library(pool, ampk_bundle, sirt1_bundle)
    enrichment = compute_scaffold_enrichment(scored, top_fraction=0.15)

    scored.to_csv(reports_dir / "dual_target_ranked_candidates.csv", index=False)
    scored[scored["pass_medchem_filter"]].head(50).to_csv(
        reports_dir / "top50_clean_dual_hits.csv", index=False
    )
    enrichment.to_csv(reports_dir / "np_scaffold_enrichment.csv", index=False)

    metrics_payload = {
        "ampk_metrics": ampk_bundle.metrics,
        "sirt1_metrics": sirt1_bundle.metrics,
        "total_unique_candidates": int(len(scored)),
        "medchem_clean_candidates": int(scored["pass_medchem_filter"].sum()),
        "np_scaffold_matched_candidates": int(scored["has_np_scaffold"].sum()),
    }
    (reports_dir / "baseline_metrics.json").write_text(
        json.dumps(metrics_payload, indent=2, ensure_ascii=False), encoding="utf-8"
    )

    plot_dual_target_synergy(scored, figures_dir / "dual_target_synergy_landscape.png")
    plot_np_enrichment(enrichment, figures_dir / "np_scaffold_enrichment.png")
    logger.info("Baseline pipeline completed. Outputs written to %s", out_dir)


if __name__ == "__main__":
    main()
