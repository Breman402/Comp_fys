"""Shared paths for the H1 analysis scripts (independent of the working directory)."""

import re
from pathlib import Path

H1_DIR = Path(__file__).resolve().parents[2]
RESULTS_DIR = H1_DIR / "results"
FIGURES_DIR = H1_DIR / "analysis" / "figures"


def results_dir(task):
    return RESULTS_DIR / task


def figures_dir(task):
    path = FIGURES_DIR / task
    path.mkdir(parents=True, exist_ok=True)
    return path


def load_config():
    """Numeric `#define NAME value` entries of include/config.h (single source of parameters)."""
    pattern = re.compile(r"^#define\s+(\w+)\s+(-?\d+\.?\d*(?:[eE][-+]?\d+)?)\s*(?://.*)?$")
    config = {}
    for line in (H1_DIR / "include" / "config.h").read_text().splitlines():
        match = pattern.match(line)
        if match:
            config[match.group(1)] = float(match.group(2))
    return config


CONFIG = load_config()
