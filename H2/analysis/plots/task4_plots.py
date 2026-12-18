"""Plot the Task 4 damped steepest descent convergence."""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

# Optimal parameter obtained from Task 3.
TASK3_ALPHA = 0.150
TASK3_ENERGY = -2.87881693

def plot_alpha_convergence(data, figures_dir):

    fig, ax = plt.subplots(figsize=(8, 5))

    # Plot the convergence for each beta.
    for beta in np.unique(data["beta"]):

        runs = data[np.isclose(data["beta"], beta)]

        ax.plot(
            runs["iteration"],
            runs["alpha"],
            linewidth=1.5,
            label=rf"$\beta = {beta:.1f}$"
        )

    # Optimal alpha obtained from Task 3.
    ax.axhline(
        TASK3_ALPHA,
        color="black",
        linestyle="--",
        label=rf"Task 3 ($\alpha = {TASK3_ALPHA:.3f}$)"
    )

    ax.set_xlabel(r"Optimization iteration $p$")
    ax.set_ylabel(r"Variational parameter $\alpha$")
    ax.set_title("Convergence of the variational parameter")
    ax.grid(True, alpha=0.25)
    ax.legend()

    fig.tight_layout()

    fig.savefig(
        figures_dir / "task4_alpha_convergence.pdf",
        bbox_inches="tight"
    )


def plot_energy_convergence(data, figures_dir):

    window = 20

    fig, ax = plt.subplots(figsize=(8, 5))

    # Plot the energy evolution for each beta.
    for beta in np.unique(data["beta"]):

        runs = data[np.isclose(data["beta"], beta)]

        # Plot the energy estimates.
        line, = ax.plot(
            runs["iteration"],
            runs["mean_energy"],
            linewidth=0.8,
            alpha=0.25
        )

        # Calculate a centered moving average.
        average_energy = np.convolve(
            runs["mean_energy"],
            np.ones(window) / window,
            mode="valid"
        )

        average_iteration = np.convolve(
            runs["iteration"],
            np.ones(window) / window,
            mode="valid"
        )

        # Plot the moving average.
        ax.plot(
            average_iteration,
            average_energy,
            color=line.get_color(),
            linewidth=1.5,
            label=rf"$\beta = {beta:.1f}$"
        )


    # Minimum energy obtained from Task 3.
    ax.axhline(
        TASK3_ENERGY,
        color="black",
        linestyle="--",
        label="Task 3 minimum"
    )

    ax.set_xlabel(r"Optimization iteration $p$")
    ax.set_ylabel("Mean local energy (a.u.)")
    ax.set_title("Energy convergence")
    ax.grid(True, alpha=0.25)
    ax.legend()

    fig.tight_layout()

    fig.savefig(
        figures_dir / "task4_energy_convergence.pdf",
        bbox_inches="tight"
    )

def main():

    script_dir = Path(__file__).resolve().parent
    figures_dir = script_dir.parent / "figures"
    data_dir = script_dir.parent.parent / "build"

    figures_dir.mkdir(parents=True, exist_ok=True)

    results_path = data_dir / "H2_task4_results.csv"

    if not results_path.is_file():
        raise FileNotFoundError(
            "Could not find H2_task4_results.csv. "
            "Run the H2 simulation first."
        )

    data = np.genfromtxt(
        results_path, delimiter=",", names=True, ndmin=1
    )

    plot_alpha_convergence(data, figures_dir)
    plot_energy_convergence(data, figures_dir)

    plt.show()


if __name__ == "__main__":
    main()