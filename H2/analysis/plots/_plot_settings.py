"""Shared paths and Matplotlib settings for the H2 plots."""

from pathlib import Path


ANALYSIS_DIR = Path(__file__).resolve().parent.parent
FIGURES_DIR = ANALYSIS_DIR / "figures"
H2_DIR = ANALYSIS_DIR.parent
WORKSPACE_DIR = H2_DIR.parent

PLOT_STYLE = {
    "font.size": 13,
    "axes.labelsize": 14,
    "axes.titlesize": 16,
    "legend.fontsize": 12,
}


def find_csv(filename):
    """Find a simulation output, preferring the active project's build directory."""
    # CMake writes to build/ and the H2 makefile writes to H2/build/.
    directories = [WORKSPACE_DIR / "build", H2_DIR / "build"]
    if Path.cwd() in (H2_DIR, H2_DIR / "build"):
        directories.reverse()
    for directory in directories:
        path = directory / filename
        if path.is_file():
            return path
    raise FileNotFoundError(
        f"Could not find {filename} in build/ or H2/build/. Run the H2 simulation first."
    )
