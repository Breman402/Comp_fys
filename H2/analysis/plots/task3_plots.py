"""Plot the Task 3 alpha search and independent simulation results."""

import matplotlib.pyplot as plt
import numpy as np

if __package__:
    from ._plot_settings import FIGURES_DIR, PLOT_STYLE, find_csv
else:
    from _plot_settings import FIGURES_DIR, PLOT_STYLE, find_csv


@plt.rc_context(PLOT_STYLE)
def plot_alpha_search(result_data, figures_dir):

    alpha = result_data["alpha"]
    energy = result_data["mean_energy"]
    error = result_data["standard_error"]

    # Find the alpha value yielding the lowest mean energy.
    best_index = np.argmin(energy)
    best_alpha = alpha[best_index]
    best_energy = energy[best_index]

    fig, ax = plt.subplots(figsize=(8, 5))

    # Plot mean energies with their standard errors.
    ax.errorbar(
        alpha,
        energy,
        yerr=error,
        fmt="o-",
        markersize=4,
        capsize=3,
        linewidth=1.2,
        label="Mean local energy"
    )

    # Highlight the minimum energy.
    ax.scatter(
        best_alpha,
        best_energy,
        color="red",
        zorder=5,
        label=rf"Minimum ($\alpha = {best_alpha:.3f}$)"
    )
    ax.axhline(
        best_energy,
        color="red",
        linestyle="--",
        label=f"Best energy: {best_energy:.8f} a.u."
    )

    ax.set_xlabel(r"$\alpha$")
    ax.set_ylabel("Mean local energy (a.u.)")
    ax.set_title("Variational energy as a function of alpha")
    ax.grid(True, alpha=0.25)
    ax.legend()

    fig.tight_layout()

    fig.savefig(
        figures_dir / "task3_alpha_search.pdf",
        bbox_inches="tight"
    )

    print(f"Best alpha: {best_alpha:.3f}")
    print(f"Best energy: {best_energy:.8f} +/- "
          f"{error[best_index]:.8f} a.u.")


@plt.rc_context(PLOT_STYLE)
def plot_independent_runs(result_data, run_data, figures_dir):

    # Find the optimal alpha from the combined results.
    best_alpha = result_data["alpha"][
        np.argmin(result_data["mean_energy"])
    ]

    # Investigate representative alpha values, including the optimum.
    alphas = np.unique([0.100, best_alpha, 0.200])

    fig, ax = plt.subplots(
        len(alphas), 1,
        figsize=(10, 3 * len(alphas)),
        sharex=True,
        squeeze=False
    )

    for row, alpha in enumerate(alphas):

        axis = ax[row, 0]

        # Select the independent runs for this alpha.
        runs = run_data[np.isclose(run_data["alpha"], alpha)]

        # Obtain the combined mean energy.
        result = result_data[np.isclose(result_data["alpha"], alpha)][0]

        # Plot the individual run energies and standard errors.
        axis.errorbar(
            runs["run"],
            runs["mean_energy"],
            yerr=runs["standard_error"],
            fmt="o",
            markersize=3,
            linewidth=0.8,
            capsize=2,
            color="tab:blue",
            label="Independent runs"
        )

        # Combined mean energy from all independent runs.
        axis.axhline(
            result["mean_energy"],
            color="black",
            linestyle="--",
            label="Combined mean"
        )

        axis.set_title(rf"$\alpha = {alpha:.3f}$")
        axis.set_ylabel("Mean energy (a.u.)")
        axis.grid(True, alpha=0.25)

    ax[0, 0].legend(loc="lower center", bbox_to_anchor=(0.5, 1.15),
                    ncol=2, frameon=False)
    ax[-1, 0].set_xlabel("Independent run")

    fig.tight_layout()

    fig.savefig(
        figures_dir / "task3_independent_runs.pdf",
        bbox_inches="tight"
    )


def main():

    results_path = find_csv("H2_task3_results.csv")
    run_path = results_path.parent / "H2_task3_runs.csv"
    FIGURES_DIR.mkdir(parents=True, exist_ok=True)

    if not run_path.is_file():
        raise FileNotFoundError(f"Could not find {run_path}. Run the H2 simulation first.")

    result_data = np.genfromtxt(
        results_path, delimiter=",", names=True, ndmin=1
    )

    run_data = np.genfromtxt(
        run_path, delimiter=",", names=True, ndmin=1
    )

    mean_individual_error = np.mean(run_data["standard_error"])
    mean_combined_error = np.mean(result_data["standard_error"])

    print(f"Average individual standard error: {mean_individual_error:.8f} a.u.")
    print(f"Average combined standard error:   {mean_combined_error:.8f} a.u.")
    print(f"Error reduction factor: {mean_individual_error / mean_combined_error:.4f}")

    plot_alpha_search(result_data, FIGURES_DIR)

    plot_independent_runs(
        result_data, run_data, FIGURES_DIR
    )

    plt.show()


if __name__ == "__main__":
    main()
