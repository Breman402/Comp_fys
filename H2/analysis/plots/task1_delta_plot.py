"""Plot the H2b Metropolis acceptance percentage for each displacement size."""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np


def main():
    script_dir = Path(__file__).resolve().parent
    data_dir = script_dir / "build"
    for parent in (script_dir, *script_dir.parents):
        if (parent / "build").is_dir():
            data_dir = parent / "build"
            break

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-dir", type=Path, default=data_dir,
                        help="CSV directory (defaults to the project build directory).")
    args = parser.parse_args()
    csv_path = args.data_dir / "H2_task1_acceptance.csv"
    if not csv_path.is_file():
        parser.exit(1, f"Could not find {csv_path}. Run the C delta sweep first.\n")

    data = np.genfromtxt(csv_path, delimiter=",", names=True, ndmin=1)
    valid = data[np.isfinite(data["delta"]) & np.isfinite(data["acceptance_percent"])]
    if not valid.size:
        parser.exit(1, f"No measured acceptance values in {csv_path}.\n")
    closest = valid[np.argmin(np.abs(valid["acceptance_percent"] - 50.0))]
    fig, ax = plt.subplots(figsize=(7, 4.5), constrained_layout=True)
    ax.plot(data["delta"], data["acceptance_percent"], "o-", label="Metropolis")
    ax.axhline(50, color="0.45", linestyle="--", label="50% reference")
    delta = closest["delta"]
    percent = closest["acceptance_percent"]
    ax.scatter(delta, percent, marker="*", s=190, color="darkorange",
               edgecolor="black", zorder=4,
               label=f"Closest to 50%: δ = {delta:g} ({percent:.2f}%)")
    ax.set_xlabel(r"Displacement size $\delta$ (Bohr radii)")
    ax.set_ylabel("Accepted moves (%)")
    ax.set_ylim(-2, 102)
    ax.set_yticks(range(0, 101, 10))
    ax.legend()

    fig.savefig(args.data_dir / "task1_acceptance.pdf")
    plt.show()


if __name__ == "__main__":
    main()
