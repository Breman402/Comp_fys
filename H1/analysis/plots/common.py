"""Shared paths for the H1 analysis scripts (independent of the working directory)."""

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
