from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

# Assumes this script is located in the H1 project directory.
PROJECT_DIR = Path(__file__).resolve().parent.parent
BUILD_DIR = PROJECT_DIR / "build"
OUTPUT_DIR = PROJECT_DIR / "Figures" / "Task4"
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

CSV_FILES = {
    "Melting": "H1_task4_melt.csv",
    "Equilibration": "H1_task4_equ.csv",
    "Production (NVE)": "H1_task4_prod.csv",
}

TARGET_TEMPERATURE_K = 973.15  # Task 4 equilibration target (700 C)
TARGET_PRESSURE_BAR = 1.0
SMOOTHING_WINDOW_PS = 0.5  # Moving average; does not affect reported means
SHOW_PLOTS = True

REQUIRED_COLUMNS = {
    "time", "potential_energy", "kinetic_energy", "total_energy",
    "temperature", "pressure_bar", "lattice_parameter"
}

# Read all three stages. Their times are expected to be continuous.
stages = {}
for stage, filename in CSV_FILES.items():
    path = BUILD_DIR / filename
    if not path.exists():
        raise FileNotFoundError(f"Cannot find {path}. Run Task 4 first.")

    df = pd.read_csv(path)
    missing = REQUIRED_COLUMNS - set(df.columns)
    if missing:
        raise ValueError(f"Missing columns in {path.name}: {sorted(missing)}")
    if df.empty:
        raise ValueError(f"No simulation data in {path.name}")

    stages[stage] = df

production = stages["Production (NVE)"]


def smoothed(series, times):
    """Moving average over roughly SMOOTHING_WINDOW_PS picoseconds."""
    time_values = times.to_numpy()
    if len(time_values) < 2:
        return series
    dt = np.median(np.diff(time_values))
    window = max(1, round(SMOOTHING_WINDOW_PS / dt))
    return series.rolling(window=window, min_periods=1, center=True).mean()


def decorate_stages(ax):
    """Mark the end of melting and equilibration on a shared time axis."""
    for stage in ("Melting", "Equilibration"):
        end_time = stages[stage]["time"].iloc[-1]
        ax.axvline(end_time, color="gray", linestyle=":", alpha=0.8)
    ax.grid(alpha=0.3)


def save_plot(filename):
    plt.tight_layout()
    plt.savefig(OUTPUT_DIR / filename, dpi=300)
    if SHOW_PLOTS:
        plt.show()
    plt.close()


# --------------------------------------------------
# Figure 1: Temperature throughout all three stages
# --------------------------------------------------
fig, ax = plt.subplots(figsize=(11, 5))
for stage, df in stages.items():
    ax.plot(df["time"], smoothed(df["temperature"], df["time"]), label=stage)
ax.axhline(TARGET_TEMPERATURE_K, color="black", linestyle="--",
           label="Target liquid temperature (973.15 K)")
decorate_stages(ax)
ax.set(xlabel="Time (ps)", ylabel="Temperature (K)",
       title="Task 4: Temperature during melting, equilibration and production")
ax.legend()
save_plot("Task4_temperature.png")

# --------------------------------------------------
# Figure 2: Pressure throughout all three stages
# --------------------------------------------------
fig, ax = plt.subplots(figsize=(11, 5))
for stage, df in stages.items():
    ax.plot(df["time"], smoothed(df["pressure_bar"], df["time"]), label=stage)
ax.axhline(TARGET_PRESSURE_BAR, color="black", linestyle="--", label="Target (1 bar)")
decorate_stages(ax)
ax.set(xlabel="Time (ps)", ylabel="Pressure (bar)",
       title="Task 4: Pressure (0.5 ps moving average)")
ax.legend()
save_plot("Task4_pressure.png")

# --------------------------------------------------
# Figure 3: Lattice parameter throughout all stages
# --------------------------------------------------
fig, ax = plt.subplots(figsize=(11, 5))
for stage, df in stages.items():
    ax.plot(df["time"], df["lattice_parameter"], label=stage)
decorate_stages(ax)
ax.set(xlabel="Time (ps)", ylabel="Effective lattice parameter (Å)",
       title="Task 4: Evolution of simulation cell size (L / N_cells)")
ax.legend()
save_plot("Task4_lattice_parameter.png")

# --------------------------------------------------
# Figure 4: Energy evolution during NVE production
# --------------------------------------------------
fig, ax = plt.subplots(figsize=(11, 5))
for column, label in [
    ("potential_energy", "Potential energy"),
    ("kinetic_energy", "Kinetic energy"),
    ("total_energy", "Total energy"),
]:
    ax.plot(production["time"], production[column], label=label)
ax.set(xlabel="Time (ps)", ylabel="Energy (eV)",
       title="Task 4: Energy evolution during NVE production")
ax.grid(alpha=0.3)
ax.legend()
save_plot("Task4_energies.png")

# --------------------------------------------------
# Figure 5: Relative energy change during NVE
# --------------------------------------------------
initial_energy = production["total_energy"].iloc[0]
if initial_energy == 0:
    raise ValueError("Cannot calculate relative energy change: initial energy is zero")
energy_change_percent = (
    100 * (production["total_energy"] - initial_energy) / abs(initial_energy)
)
fig, ax = plt.subplots(figsize=(11, 5))
ax.plot(production["time"], energy_change_percent)
ax.axhline(0, color="black", linestyle="--", alpha=0.5)
ax.set(xlabel="Time (ps)", ylabel="Relative energy change (%)",
       title="Task 4: Energy conservation during NVE production")
ax.grid(alpha=0.3)
save_plot("Task4_energy_conservation.png")

# --------------------------------------------------
# Figure 6: Unwrapped particle positions during NVE
# --------------------------------------------------
particle_indices = [i for i in range(3)
                    if all(f"{axis}_{i}" in production.columns for axis in "xyz")]
if particle_indices:
    fig, axes = plt.subplots(len(particle_indices), 1, figsize=(11, 3 * len(particle_indices)),
                             sharex=True, squeeze=False)
    for i, ax in zip(particle_indices, axes[:, 0]):
        for axis in "xyz":
            ax.plot(production["time"], production[f"{axis}_{i}"], label=axis)
        ax.set_ylabel(f"Atom {i} (Å)")
        ax.legend(ncol=3)
        ax.grid(alpha=0.3)
    axes[-1, 0].set_xlabel("Time (ps)")
    fig.suptitle("Task 4: Atomic positions during NVE production", y=1.01)
    save_plot("Task4_particle_positions.png")

    # --------------------------------------------------
    # Figure 7: Distance travelled from start of production
    # --------------------------------------------------
    fig, ax = plt.subplots(figsize=(11, 5))
    for i in particle_indices:
        coords = production[[f"x_{i}", f"y_{i}", f"z_{i}"]].to_numpy()
        displacement = np.linalg.norm(coords - coords[0], axis=1)
        ax.plot(production["time"], displacement, label=f"Atom {i}")
    ax.set(xlabel="Time (ps)", ylabel="Displacement from production start (Å)",
           title="Task 4: Atomic displacement during NVE production")
    ax.legend()
    ax.grid(alpha=0.3)
    save_plot("Task4_particle_displacements.png")
else:
    print("No x_i/y_i/z_i columns found; skipping particle trajectory plots.")

# Time averages requested by Task 4
print("\nNVE production averages:")
print(f"  Temperature:       {production['temperature'].mean():.2f} K")
print(f"  Pressure:          {production['pressure_bar'].mean():.2f} bar")
print(f"  Lattice parameter: {production['lattice_parameter'].mean():.5f} Å")
print(f"  Final energy change: {energy_change_percent.iloc[-1]:.6f} %")
print(f"\nFigures saved to: {OUTPUT_DIR}")
