"""Shared paths for the H1 analysis scripts (independent of the working directory)."""

from pathlib import Path
import yaml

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
    path = RESULTS_DIR / "config.yaml"
    with path.open(encoding="utf-8") as file:
        config = yaml.safe_load(file)
    if not isinstance(config, dict):
        raise ValueError(f"{path} must contain a YAML mapping of settings")
    return config
