"""Dual-target AMPK & SIRT1 activity prediction baseline and synergy scorer."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any

import numpy as np
import pandas as pd
from sklearn.ensemble import RandomForestClassifier, RandomForestRegressor
from sklearn.metrics import average_precision_score, mean_squared_error, r2_score, roc_auc_score

from beinengda_aging.features.descriptors import compute_morgan_fingerprints
from beinengda_aging.models.scaffold_split import scaffold_split_indices


@dataclass
class TargetModelBundle:
    """Trained classification + regression baseline for one biological target."""

    target_key: str
    classifier: RandomForestClassifier
    regressor: RandomForestRegressor
    metrics: dict[str, float]


def train_single_target_baseline(
    df: pd.DataFrame,
    target_key: str,
    smiles_col: str = "canonical_smiles",
    label_col: str = "is_active",
    pactivity_col: str = "pactivity_median",
    fp_radius: int = 2,
    fp_size: int = 2048,
    n_estimators: int = 300,
    random_state: int = 42,
) -> TargetModelBundle:
    """Train scaffold-split RandomForest classifier & regressor for a target."""
    smiles = df[smiles_col].tolist()
    X = compute_morgan_fingerprints(smiles, radius=fp_radius, fp_size=fp_size)
    y_cls = df[label_col].astype(int).to_numpy()
    y_reg = df[pactivity_col].astype(float).to_numpy()

    train_idx, val_idx, test_idx = scaffold_split_indices(smiles, 0.7, 0.15, 0.15)
    eval_idx = test_idx if len(test_idx) >= 5 else (val_idx + test_idx)
    if not eval_idx:
        eval_idx = train_idx

    clf = RandomForestClassifier(
        n_estimators=n_estimators,
        max_features="sqrt",
        class_weight="balanced_subsample",
        n_jobs=-1,
        random_state=random_state,
    )
    reg = RandomForestRegressor(
        n_estimators=n_estimators,
        max_features="sqrt",
        n_jobs=-1,
        random_state=random_state,
    )

    clf.fit(X[train_idx], y_cls[train_idx])
    reg.fit(X[train_idx], y_reg[train_idx])

    metrics: dict[str, float] = {
        "n_total": float(len(df)),
        "n_train": float(len(train_idx)),
        "n_eval": float(len(eval_idx)),
    }

    y_eval_cls = y_cls[eval_idx]
    if len(np.unique(y_eval_cls)) >= 2:
        prob = clf.predict_proba(X[eval_idx])[:, 1]
        metrics["roc_auc"] = float(roc_auc_score(y_eval_cls, prob))
        metrics["pr_auc"] = float(average_precision_score(y_eval_cls, prob))
    else:
        metrics["roc_auc"] = float("nan")
        metrics["pr_auc"] = float("nan")

    y_eval_reg = y_reg[eval_idx]
    pred_reg = reg.predict(X[eval_idx])
    metrics["rmse"] = float(np.sqrt(mean_squared_error(y_eval_reg, pred_reg)))
    metrics["r2"] = float(r2_score(y_eval_reg, pred_reg)) if len(y_eval_reg) >= 2 else float("nan")

    return TargetModelBundle(
        target_key=target_key,
        classifier=clf,
        regressor=reg,
        metrics=metrics,
    )


def compute_dual_target_synergy_score(
    p_ampk: np.ndarray,
    p_sirt1: np.ndarray,
    qed: np.ndarray,
    sa_score: np.ndarray,
    pass_medchem: np.ndarray,
    weights: dict[str, float] | None = None,
) -> np.ndarray:
    """Compute balanced dual-target AMPK+SIRT1 synergy & drug-likeness composite score in [0, 1].

    Uses harmonic mean of AMPK and SIRT1 predicted activity probabilities to reward
    balanced dual-target modulation over single-target dominance, combined with QED,
    synthetic accessibility, and PAINS/Brenk cleanliness.
    """
    w = weights or {
        "harmonic_dual": 0.45,
        "mean_activity": 0.20,
        "qed": 0.20,
        "sa_ease": 0.15,
    }
    eps = 1e-8
    harmonic = (2.0 * p_ampk * p_sirt1) / np.maximum(p_ampk + p_sirt1, eps)
    mean_act = 0.5 * (p_ampk + p_sirt1)
    sa_ease = np.clip((10.0 - sa_score) / 9.0, 0.0, 1.0)

    raw_score = (
        w["harmonic_dual"] * harmonic
        + w["mean_activity"] * mean_act
        + w["qed"] * np.clip(qed, 0.0, 1.0)
        + w["sa_ease"] * sa_ease
    )
    # Apply soft penalty (0.5x) for compounds failing PAINS/Brenk/MedChem filters
    clean_multiplier = np.where(pass_medchem.astype(bool), 1.0, 0.5)
    return np.clip(raw_score * clean_multiplier, 0.0, 1.0)


def score_candidate_library(
    candidates_df: pd.DataFrame,
    ampk_bundle: TargetModelBundle,
    sirt1_bundle: TargetModelBundle,
    smiles_col: str = "canonical_smiles",
    fp_radius: int = 2,
    fp_size: int = 2048,
) -> pd.DataFrame:
    """Score a candidate library against both AMPK & SIRT1 baselines and rank by synergy."""
    X = compute_morgan_fingerprints(candidates_df[smiles_col].tolist(), radius=fp_radius, fp_size=fp_size)
    out = candidates_df.copy()

    def _pos_prob(clf: RandomForestClassifier, feats: np.ndarray) -> np.ndarray:
        probs = clf.predict_proba(feats)
        if probs.shape[1] == 2:
            return probs[:, 1]
        return np.full(len(feats), float(clf.classes_[0]), dtype=np.float32)

    out["pred_ampk_prob"] = _pos_prob(ampk_bundle.classifier, X)
    out["pred_sirt1_prob"] = _pos_prob(sirt1_bundle.classifier, X)
    out["pred_ampk_pactivity"] = ampk_bundle.regressor.predict(X)
    out["pred_sirt1_pactivity"] = sirt1_bundle.regressor.predict(X)

    out["dual_synergy_score"] = compute_dual_target_synergy_score(
        p_ampk=out["pred_ampk_prob"].to_numpy(),
        p_sirt1=out["pred_sirt1_prob"].to_numpy(),
        qed=out["qed"].to_numpy(),
        sa_score=out["sa_score"].to_numpy(),
        pass_medchem=out["pass_medchem_filter"].to_numpy(),
    )
    return out.sort_values("dual_synergy_score", ascending=False).reset_index(drop=True)
