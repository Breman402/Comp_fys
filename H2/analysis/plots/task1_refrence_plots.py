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
    parser.add_argument("--samples", type=Path,
                        help="Optional sample CSV with r1_bohr and r2_bohr columns.")
    args = parser.parse_args()

    fig, ax = plt.subplots(figsize=(7, 4.5), constrained_layout=True)

    if args.samples:
        samples = np.genfromtxt(args.data_dir / args.samples, delimiter=",",
                                names=True, ndmin=1)
        radii = np.concatenate((samples["r1_bohr"], samples["r2_bohr"]))
        ax.hist(radii, bins=60, density=True, color="0.8",
                label="Metropolis samples")

    references = [
        ("H2reference_curvesZ2.0.csv", "Z = 2", "-"),
        ("H2reference_curvesZ27.csv", "Z = 27/16", "--"),
    ]
    for filename, label, style in references:
        curve = np.genfromtxt(args.data_dir / filename, delimiter=",", names=True)
        ax.plot(curve["r_bohr"], curve["rho"], style, linewidth=2, label=label)

    ax.set_xlabel(r"Electron–nucleus distance $r$ (Bohr radii)")
    ax.set_ylabel(r"Radial probability density $\rho(r)$ (per Bohr radius)")
    ax.set_xlim(left=0)
    ax.set_ylim(bottom=0)
    ax.legend()

    filename = "task1_comparison.pdf" if args.samples else "task1_reference.pdf"
    fig.savefig(args.data_dir / filename)
    plt.show()


if __name__ == "__main__":
    main()
