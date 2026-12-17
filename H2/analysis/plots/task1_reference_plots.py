"""Plot the H2b Task 1 radial and angular distributions."""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np


def main():
    script_dir = Path(__file__).resolve().parent
    figures_dir = script_dir.parent / "figures"
    data_dir = script_dir.parent.parent / "build"

    samples_path = data_dir / "H2_task1_samples.csv"
    if not samples_path.is_file():
        raise FileNotFoundError(f"Could not find {samples_path}. Run the H2 simulation first.")
    samples = np.genfromtxt(samples_path, delimiter=",", names=True, ndmin=1)

    reference_fig, reference_ax = plt.subplots(figsize=(7, 4.5),
                                                constrained_layout=True)

    if "cos_theta" in samples.dtype.names:
        fig, (ax, angle_ax) = plt.subplots(1, 2, figsize=(11, 4.5),
                                           constrained_layout=True)
        cosine = samples["cos_theta"]
        cosine = cosine[np.isfinite(cosine)]
        if cosine.size == 0:
            raise ValueError("The sample CSV contains no finite cos_theta values.")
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

    radii = np.concatenate((samples["r1_bohr"], samples["r2_bohr"]))
    ax.hist(radii, bins=60, density=True, color="0.8",
            label="Metropolis samples")

    references = [
        ("H2reference_curvesZ2.0.csv", "Z = 2", "-"),
        ("H2reference_curvesZ27.csv", "Z = 27/16", "--"),
    ]
    for filename, label, style in references:
        curve = np.genfromtxt(data_dir / filename, delimiter=",", names=True)
        for radial_ax in (reference_ax, ax):
            radial_ax.plot(curve["r_bohr"], curve["rho"], style,
                           linewidth=2, label=label)

    for radial_ax in (reference_ax, ax):
        radial_ax.set_xlabel(r"Electron-nucleus distance $r$ (Bohr radii)")
        radial_ax.set_ylabel(r"Radial probability density $\rho(r)$ (per Bohr radius)")
        radial_ax.set_xlim(left=0)
        radial_ax.set_ylim(bottom=0)
        radial_ax.legend()

    figures_dir.mkdir(parents=True, exist_ok=True)
    reference_fig.savefig(figures_dir / "task1_reference.pdf")
    fig.savefig(figures_dir / "task1_comparison.pdf")
    plt.show()


if __name__ == "__main__":
    main()
