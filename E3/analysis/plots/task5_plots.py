import numpy as np
import matplotlib.pyplot as plt

from common import (
    FIGURES_DIR,
    DT,
    ETA_HIGH,
    ETA_LOW,
    MAX_LAG_TIME,
    KB,
    TEMPERATURE,
    MASS,
    load_data,
    direct_vacf,
    analytical_vacf
)

def plot_vacf(time_high, vacf_high, time_low, vacf_low):

    # Normalize both numerical correlation functions.
    normalized_high = vacf_high / vacf_high[0]
    normalized_low = vacf_low / vacf_low[0]

    # Time grid for the analytical solutions.
    analytical_time = np.linspace(
        0.0, MAX_LAG_TIME, 2000
    )

    # Calculate the analytical correlation functions.
    analytical_high = analytical_vacf(
        analytical_time, ETA_HIGH
    )

    analytical_low = analytical_vacf(
        analytical_time, ETA_LOW
    )

    # Create the figure.
    fig, ax = plt.subplots(figsize=(8, 5))

    # Numerical results for high pressure.
    ax.plot(
        time_high,
        normalized_high,
        color="red",
        linewidth=1.5,
        label="Numerical: 99.8 kPa"
    )

    # Numerical results for low pressure.
    ax.plot(
        time_low,
        normalized_low,
        color="black",
        linewidth=1.5,
        label="Numerical: 2.75 kPa"
    )

    # Analytical result for high pressure.
    ax.plot(
        analytical_time,
        analytical_high,
        color="red",
        linestyle="--",
        linewidth=1.5,
        label="Analytical: 99.8 kPa"
    )

    # Analytical result for low pressure.
    ax.plot(
        analytical_time,
        analytical_low,
        color="black",
        linestyle="--",
        linewidth=1.5,
        label="Analytical: 2.75 kPa"
    )

    # Horizontal line indicating zero correlation.
    ax.axhline(
        0.0,
        color="gray",
        linewidth=0.8
    )

    # Configure the figure.
    ax.set_xlabel("Time lag (ms)")
    ax.set_ylabel("Normalized VACF")
    ax.set_title("Velocity autocorrelation function")

    ax.set_xlim(0.0, MAX_LAG_TIME)
    ax.set_ylim(-0.7, 1.1)

    ax.grid(True, alpha=0.25)
    ax.legend()

    fig.tight_layout()

    # Save the figure.
    fig.savefig(
        FIGURES_DIR / "task5_vacf.pdf",
        bbox_inches="tight"
    )


# Create the figures directory if it does not exist.
FIGURES_DIR.mkdir(parents=True, exist_ok=True)

# Load the trajectories from Task 3.
_, _, velocity_high = load_data("task3_high_001.csv")
_, _, velocity_low = load_data("task3_low_001.csv")

# Calculate the VACF for high pressure.
print("Calculating VACF for high pressure...")

time_high, vacf_high = direct_vacf(
    velocity_high,
    DT,
    MAX_LAG_TIME
)

# Calculate the VACF for low pressure.
print("Calculating VACF for low pressure...")

time_low, vacf_low = direct_vacf(
    velocity_low,
    DT,
    MAX_LAG_TIME
)

# Calculate the theoretical initial VACF.
theoretical_vacf_zero = KB * TEMPERATURE / MASS

# Print initial values for comparison.
print("\nInitial VACF values:")
print(f"Theoretical:   {theoretical_vacf_zero:.8f}")
print(f"High pressure: {vacf_high[0]:.8f}")
print(f"Low pressure:  {vacf_low[0]:.8f}")

# Calculate the relative deviations.
error_high = 100.0 * (
    vacf_high[0] / theoretical_vacf_zero - 1.0
)

error_low = 100.0 * (
    vacf_low[0] / theoretical_vacf_zero - 1.0
)

print("\nRelative deviations:")
print(f"High pressure: {error_high:.4f}%")
print(f"Low pressure:  {error_low:.4f}%")

# Plot the normalized velocity autocorrelation functions.
plot_vacf(
    time_high,
    vacf_high,
    time_low,
    vacf_low
)

plt.show()