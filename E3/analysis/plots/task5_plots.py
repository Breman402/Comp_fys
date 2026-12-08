import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path

# Directory paths.
ANALYSIS_DIR = Path(__file__).resolve().parents[1]
BUILD_DIR = ANALYSIS_DIR.parent / "build"
FIGURES_DIR = ANALYSIS_DIR / "figures"

# Simulation timestep (ms).
DT = 0.001

# Physical constants.
KB = 1.380649e-8
TEMPERATURE = 297.0

DENSITY = 2.65e-6
DIAMETER = 2.79
VOLUME = (4.0 / 3.0) * np.pi * (DIAMETER / 2.0)**3
MASS = DENSITY * VOLUME

# Angular frequency of the optical trap (rad/ms).
W0 = 2.0 * np.pi * 3.1

# Relaxation times (ms).
TAU_LOW = 0.1473
TAU_HIGH = 0.0485

# Friction coefficients (1/ms).
ETA_LOW = 1.0 / TAU_LOW
ETA_HIGH = 1.0 / TAU_HIGH

# Maximum time lag (ms).
MAX_LAG_TIME = 1.0


def load_velocity(filename):
    # Load the complete velocity trajectory.
    data = np.genfromtxt(
        BUILD_DIR / filename,
        delimiter=",",
        names=True
    )

    return data["Velocity_um_per_ms"]


def direct_vacf(velocity, dt, max_lag_time):
    # Total number of velocity values.
    M = len(velocity)

    # Maximum time-lag index. (l = t / delta_tau)
    max_lag = min(int(round(max_lag_time / dt)), M - 1)

    # Allocate an array for the autocorrelation function. (C(0), C(1), ..., C(max_lag))
    vacf = np.zeros(max_lag + 1)

    # Calculate the corresponding time lags. (t = l * delta_tau)
    time = np.arange(max_lag + 1) * dt

    # Calculate the VACF using the direct approach.
    for lag in range(max_lag + 1):

        # Multiply velocities separated by the current time lag
        # and average over all valid starting times. (Eq. 74 in Wahnström's MD notes)
        vacf[lag] = np.mean(
            velocity[:M - lag] * velocity[lag:]
        )

    return time, vacf


def analytical_vacf(time, eta):
    # Angular frequency of the damped harmonic oscillator.
    # 1 / (2*tau_p)^2 =
    # 1 / tau_p^2 / 4 = 
    #    eta^2 / 4
    w1 = np.sqrt(W0**2 - eta**2 / 4.0)

    # Eq. 2 in Li et al.
    return np.exp(-eta * time / 2.0) * (
        np.cos(w1 * time)
        - (eta / (2.0 * w1)) * np.sin(w1 * time)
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
velocity_high = load_velocity("task3_high_001.csv")
velocity_low = load_velocity("task3_low_001.csv")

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