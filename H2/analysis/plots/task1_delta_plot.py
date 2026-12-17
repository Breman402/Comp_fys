"""Plot the H2b Metropolis acceptance percentage for each displacement size."""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np


def main():
    script_dir = Path(__file__).resolve().parent
    figures_dir = script_dir.parent / "figures"
    data_dir = script_dir.parent.parent / "build"

    csv_path = data_dir / "H2_task1_acceptance.csv"
    if not csv_path.is_file():
        raise FileNotFoundError(f"Could not find {csv_path}. Run the C delta sweep first.")

    data = np.genfromtxt(csv_path, delimiter=",", names=True, ndmin=1)
    valid = data[np.isfinite(data["delta"]) & np.isfinite(data["acceptance_percent"])]
    if not valid.size:
        raise ValueError(f"No measured acceptance values in {csv_path}.")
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

    figures_dir.mkdir(parents=True, exist_ok=True)
    fig.savefig(figures_dir / "task1_acceptance.pdf")
    plt.show()


if __name__ == "__main__":
    main()
