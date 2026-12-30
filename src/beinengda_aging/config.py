"""Configuration loader and academic visual style constants."""

from __future__ import annotations

from pathlib import Path
from typing import Any

import yaml

# Academic White-Red Palette (贝能达医养康研究院白红学术配色规范)
BRAND_PALETTE = {
    "background": "#FFFFFF",
    "primary_red": "#C8102E",
    "deep_red": "#8B0018",
    "soft_red": "#F4D0D6",
    "charcoal": "#222222",
    "slate": "#555555",
    "light_gray": "#E6E6E6",
}

PROJECT_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_CONFIG_PATH = PROJECT_ROOT / "config" / "targets.yaml"


def load_config(config_path: str | Path | None = None) -> dict[str, Any]:
    """Load YAML configuration for AMPK/SIRT1 targets and screening rules."""
    path = Path(config_path) if config_path is not None else DEFAULT_CONFIG_PATH
    with path.open("r", encoding="utf-8") as fh:
        return yaml.safe_load(fh)
