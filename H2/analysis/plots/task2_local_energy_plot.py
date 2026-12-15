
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
    plt.show()


if __name__ == "__main__":
    main()