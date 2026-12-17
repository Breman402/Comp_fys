"""Plot equilibration, autocorrelation and statistical inefficiency for H2b."""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np


LAST_STEP = 1000  # Include the starting configuration at step 0.
PLOT_MAX_LAG = 200  # Display range for the two correlation panels.
WINDOW = 25       # Odd number of samples for the centered moving average.
TASK1_ENERGY = -2.87876236  # Atomic units
S_CORR = 13.2  # Plateau estimate from the Task 2 autocorrelation plot.
FIGURES_DIR = Path(__file__).resolve().parent.parent / "figures"
DATA_DIR = Path(__file__).resolve().parent.parent.parent / "build"


def find_csv():
    path = DATA_DIR / "H2_task2_local_energy.csv"
    if path.is_file():
        return path
    raise FileNotFoundError("Could not find build/H2_task2_local_energy.csv "
                            "in the project. Run task2() first.")


def plot_ensemble(directory):
    paths = sorted(directory.glob("H2_task2_run_*.csv"))
    if len(paths) < 2:
        print("Ensemble plot needs at least two H2_task2_run_*.csv files.")
        return

    runs = []
    for path in paths:
        data = np.genfromtxt(path, delimiter=",", names=True, ndmin=1,
                             max_rows=LAST_STEP + 1)
        if not np.array_equal(data["step"], np.arange(LAST_STEP + 1)):
            raise ValueError(f"{path.name} must contain steps 0 through {LAST_STEP}.")
        energy = data["local_energy_au"]
        if not np.all(np.isfinite(energy)):
            raise ValueError(f"Non-finite energy in {path.name}.")
        runs.append(energy)

    energies = np.stack(runs)
    if not np.allclose(energies[:, 0], energies[0, 0]):
        raise ValueError("Check that all runs start from the same configuration.")
    if np.unique(energies, axis=0).shape[0] != len(runs):
        raise ValueError("Duplicate trajectories detected. Check RNG seeding.")

    # Each column contains the same Metropolis step across independent runs.
    steps = np.arange(LAST_STEP + 1)
    mean = energies.mean(axis=0)
    se = energies.std(axis=0, ddof=1) / np.sqrt(len(runs))
    fig, ax = plt.subplots(figsize=(9, 4.8), constrained_layout=True)
    ax.plot(steps, mean, color="#005a83", linewidth=1.3,
            label=f"Mean of {len(runs)} runs")
    ax.fill_between(steps, mean - 1.96 * se, mean + 1.96 * se,
                    color="#70b7d5", alpha=0.35, label="Approx. 95% pointwise CI")
    ax.axhline(TASK1_ENERGY, color="#b34212", linestyle="--",
               label=f"Task 1 mean ({TASK1_ENERGY:.5f} a.u.)")
    ax.set_xlabel("Metropolis step")
    ax.set_ylabel(r"Mean local energy $E_L$ (a.u.)")
    ax.margins(x=0, y=0.06)
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.01),
              ncol=3, frameon=False, fontsize=9)
    output = FIGURES_DIR / "task2_ensemble.pdf"
    fig.savefig(output)
    print(f"Saved {output}")


def plot_autocorrelation(directory):
    path = directory / "H2_task2_autocorrelation.csv"
    if not path.is_file():
        print(f"Skipping autocorrelation plot. Missing {path}")
        return

    data = np.genfromtxt(path, delimiter=",", names=True, ndmin=1)
    lag = data["lag"]
    correlation = data["autocorrelation"]
    inefficiency = data["statistical_inefficiency"]

    if len(lag) < 2 or not np.array_equal(lag, np.arange(len(lag))):
        raise ValueError(f"{path.name} must contain consecutive lags from zero.")
    if not np.all(np.isfinite(correlation)) or not np.all(np.isfinite(inefficiency)):
        raise ValueError(f"Non-finite correlation or inefficiency in {path.name}.")

    # The C program has already discarded equilibration and calculated s(k).
    visible = lag <= PLOT_MAX_LAG
    lag = lag[visible]
    fig, (left, right) = plt.subplots(1, 2, figsize=(7.2, 3.1),
                                      constrained_layout=True)
    left.axhline(0, color="0.5", linestyle="--", linewidth=1)
    left.plot(lag, correlation[visible], color="#005a83", linewidth=1.5)
    left.set_ylabel(r"Autocorrelation $\Phi(k)$")
    right.plot(lag, inefficiency[visible], color="#b34212", linewidth=1.5)
    right.set_ylabel(r"Statistical inefficiency $s(k)$")
    for ax in (left, right):
        ax.set_xlabel(r"Lag $k$ (Metropolis steps)")
        ax.set_xlim(0, lag[-1])
        ax.grid(axis="y", alpha=0.2)

    output = FIGURES_DIR / "task2_autocorrelation.pdf"
    fig.savefig(output)
    print(f"Saved {output}")


def plot_block_averaging(directory):
    path = directory / "H2_task2_block_averaging.csv"
    if not path.is_file():
        print(f"Skipping block averaging plot. Missing {path}")
        return

    data = np.genfromtxt(path, delimiter=",", names=True, ndmin=1)
    sizes = data["block_size"]
    inefficiency = data["statistical_inefficiency"]
    if not sizes.size or not np.all(np.isfinite(sizes) & (sizes > 0)):
        raise ValueError(f"Missing or invalid block sizes in {path.name}.")
    if not np.all(np.isfinite(inefficiency)):
        raise ValueError(f"Non-finite statistical inefficiency in {path.name}.")

    fig, ax = plt.subplots(figsize=(7.2, 3.6), constrained_layout=True)
    ax.plot(sizes, inefficiency, color="#005a83", linewidth=1.1,
            label="Block averaging")
    ax.axhline(S_CORR, color="#b34212", linestyle="--", linewidth=1.5,
               label=rf"Autocorrelation estimate ($n_s \approx {S_CORR:g}$)")
    ax.set_xlabel(r"Block size $B$ (Metropolis steps)")
    ax.set_ylabel(r"Statistical inefficiency $s(B)$")
    ax.set_xlim(left=0)
    ax.set_ylim(bottom=0)
    ax.grid(axis="y", alpha=0.2)
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.01),
              ncol=2, frameon=False)

    output = FIGURES_DIR / "task2_block_averaging.pdf"
    fig.savefig(output)
    print(f"Saved {output}")


def main():
    path = find_csv()
    if LAST_STEP < 1 or WINDOW < 1 or WINDOW % 2 == 0:
        raise ValueError("Use a positive LAST_STEP and a positive odd WINDOW.")

    # Read only the initial part of the million-step simulation.
    data = np.genfromtxt(path, delimiter=",", names=True, ndmin=1,
                         max_rows=LAST_STEP + 1)
    steps = data["step"]
    energy = data["local_energy_au"]
    if len(energy) < WINDOW:
        raise ValueError("Too few samples for the selected moving-average window.")
    if not np.all(np.isfinite(energy)):
        raise ValueError("Non-finite local energy detected. Check the C output.")

    # Center each average on its middle step and omit incomplete windows.
    average = np.convolve(energy, np.ones(WINDOW) / WINDOW, mode="valid")
    half = WINDOW // 2
    centers = steps[half:half + len(average)]

    fig, ax = plt.subplots(figsize=(9, 4.8), constrained_layout=True)
    ax.plot(steps, energy, color="#94a9bb", linewidth=0.9, label="Local energy")
    ax.plot(centers, average, color="#005a83", linewidth=1.8,
            label=f"{WINDOW}-sample moving average")
    ax.axhline(TASK1_ENERGY, color="#b34212", linestyle="--", linewidth=1.5,
               label=f"Task 1 mean ({TASK1_ENERGY:.5f} a.u.)")
    ax.set_xlabel("Metropolis step")
    ax.set_ylabel(r"Local energy $E_L$ (a.u.)")
    ax.margins(x=0, y=0.06)
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.01),
              ncol=3, frameon=False, fontsize=9)

    FIGURES_DIR.mkdir(parents=True, exist_ok=True)
    output = FIGURES_DIR / "task2_equilibration.pdf"
    fig.savefig(output)
    print(f"Saved {output}")
    plot_ensemble(path.parent)
    plot_autocorrelation(path.parent)
    plot_block_averaging(path.parent)
    plt.show()


if __name__ == "__main__":
    main()
