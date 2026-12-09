"""Plot the H2b Task 1 radial and angular distributions."""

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
                        help="Sample CSV with r1_bohr, r2_bohr and optionally cos_theta.")
    args = parser.parse_args()

    if args.samples is None and (args.data_dir / "H2_task1_samples.csv").is_file():
        args.samples = Path("H2_task1_samples.csv")

    samples = None
    if args.samples:
        samples = np.genfromtxt(args.data_dir / args.samples, delimiter=",",
                                names=True, ndmin=1)

    if samples is not None and "cos_theta" in samples.dtype.names:
        fig, (ax, angle_ax) = plt.subplots(1, 2, figsize=(11, 4.5),
                                           constrained_layout=True)
        cosine = samples["cos_theta"]
        cosine = cosine[np.isfinite(cosine)]
        if cosine.size == 0:
            parser.error("The sample CSV contains no finite cos_theta values.")
        angle_ax.hist(cosine, bins=40, range=(-1, 1), density=True,
                      color="0.8", label="Metropolis samples")
        angle_ax.axhline(0.5, color="tab:blue", linestyle="--",
                         label="Uncorrelated directions")
        angle_ax.set(xlim=(-1, 1), xlabel=r"$x = \cos\theta$",
                     ylabel=r"Probability density $P(x)$")
        angle_ax.legend()
        print(f"Samples with θ > 90°: {100 * np.mean(cosine < 0):.2f}%")
    else:
        fig, ax = plt.subplots(figsize=(7, 4.5), constrained_layout=True)

    if samples is not None:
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
