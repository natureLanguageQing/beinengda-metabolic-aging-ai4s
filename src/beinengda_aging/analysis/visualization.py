"""Academic White-Red (#FFFFFF / #C8102E) visualization utilities."""

from __future__ import annotations

from pathlib import Path

import matplotlib
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from beinengda_aging.config import BRAND_PALETTE


def _apply_beinengda_style(ax: plt.Axes) -> None:
    ax.set_facecolor(BRAND_PALETTE["background"])
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_color(BRAND_PALETTE["charcoal"])
    ax.spines["bottom"].set_color(BRAND_PALETTE["charcoal"])
    ax.tick_params(colors=BRAND_PALETTE["charcoal"])
    ax.grid(True, linestyle="--", alpha=0.35, color=BRAND_PALETTE["light_gray"])


def plot_dual_target_synergy(scored_df: pd.DataFrame, output_path: str | Path) -> Path:
    """Plot AMPK vs SIRT1 predicted activity probabilities with synergy highlights."""
    out = Path(output_path)
    out.parent.mkdir(parents=True, exist_ok=True)

    fig, ax = plt.subplots(figsize=(7.2, 5.6), facecolor=BRAND_PALETTE["background"])
    _apply_beinengda_style(ax)

    bg = scored_df[~scored_df["pass_medchem_filter"]]
    clean = scored_df[scored_df["pass_medchem_filter"]]

    ax.scatter(
        bg["pred_ampk_prob"],
        bg["pred_sirt1_prob"],
        c=BRAND_PALETTE["light_gray"],
        s=18,
        alpha=0.65,
        label="Filtered (PAINS/Brenk/MedChem)",
    )
    sc = ax.scatter(
        clean["pred_ampk_prob"],
        clean["pred_sirt1_prob"],
        c=clean["dual_synergy_score"],
        cmap="Reds",
        vmin=0.0,
        vmax=1.0,
        edgecolors=BRAND_PALETTE["deep_red"],
        linewidths=0.4,
        s=32,
        alpha=0.9,
        label="MedChem-Clean Candidates",
    )
    cbar = fig.colorbar(sc, ax=ax)
    cbar.set_label("Dual-Target Synergy Score", color=BRAND_PALETTE["charcoal"])

    ax.axvline(0.5, color=BRAND_PALETTE["primary_red"], linestyle=":", linewidth=1.1)
    ax.axhline(0.5, color=BRAND_PALETTE["primary_red"], linestyle=":", linewidth=1.1)
    ax.set_xlabel("Predicted AMPK Activity Probability", color=BRAND_PALETTE["charcoal"], fontweight="bold")
    ax.set_ylabel("Predicted SIRT1 Activity Probability", color=BRAND_PALETTE["charcoal"], fontweight="bold")
    ax.set_title(
        "AMPK / SIRT1 Dual-Target Synergy Landscape\nBeinengda Institute of Medicine, Wellness & Longevity",
        color=BRAND_PALETTE["primary_red"],
        fontweight="bold",
        pad=12,
    )
    ax.legend(frameon=True, facecolor=BRAND_PALETTE["background"], edgecolor=BRAND_PALETTE["light_gray"])

    fig.tight_layout()
    fig.savefig(out, dpi=300, facecolor=BRAND_PALETTE["background"])
    plt.close(fig)
    return out


def plot_np_enrichment(enrichment_df: pd.DataFrame, output_path: str | Path) -> Path:
    """Plot horizontal bar chart of natural product scaffold enrichment factors."""
    out = Path(output_path)
    out.parent.mkdir(parents=True, exist_ok=True)

    active_df = enrichment_df[enrichment_df["total_count"] > 0].copy()
    fig, ax = plt.subplots(figsize=(7.6, 4.8), facecolor=BRAND_PALETTE["background"])
    _apply_beinengda_style(ax)

    if not active_df.empty:
        active_df = active_df.sort_values("enrichment_factor", ascending=True)
        colors = [
            BRAND_PALETTE["primary_red"] if ef >= 1.5 else BRAND_PALETTE["soft_red"]
            for ef in active_df["enrichment_factor"]
        ]
        ax.barh(
            active_df["scaffold"],
            active_df["enrichment_factor"],
            color=colors,
            edgecolor=BRAND_PALETTE["deep_red"],
            linewidth=0.6,
        )
        ax.axvline(1.0, color=BRAND_PALETTE["charcoal"], linestyle="--", linewidth=1.0)
    else:
        ax.text(0.5, 0.5, "No matched NP scaffolds in sample", ha="center", va="center")

    ax.set_xlabel("Enrichment Factor (Top Hits vs Background)", color=BRAND_PALETTE["charcoal"], fontweight="bold")
    ax.set_title(
        "Natural Product Scaffold Enrichment in Top Dual-Target Hits\nBeinengda Institute of Medicine, Wellness & Longevity",
        color=BRAND_PALETTE["primary_red"],
        fontweight="bold",
        pad=12,
    )

    fig.tight_layout()
    fig.savefig(out, dpi=300, facecolor=BRAND_PALETTE["background"])
    plt.close(fig)
    return out
