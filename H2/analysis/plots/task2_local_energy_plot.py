"""Plot single-run and ensemble equilibration for H2b Task 2."""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np


LAST_STEP = 1000  # Include the starting configuration at step 0.
WINDOW = 25       # Odd number of samples for the centered moving average.
TASK1_ENERGY = -2.87876236  # Atomic units


def find_csv():
    for parent in Path(__file__).resolve().parents:
        path = parent / "build" / "H2_task2_local_energy.csv"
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
    output = directory / "task2_ensemble.pdf"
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

    output = path.with_name("task2_equilibration.pdf")
    fig.savefig(output)
    print(f"Saved {output}")
    plot_ensemble(path.parent)
    plt.show()


if __name__ == "__main__":
    main()
