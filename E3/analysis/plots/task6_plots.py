import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path

# Directory paths.
ANALYSIS_DIR = Path(__file__).resolve().parents[1]
BUILD_DIR = ANALYSIS_DIR.parents[1] / "build"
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

# Maximum time lag used for the VACF (ms).
MAX_LAG_TIME = 1.0

# Maximum frequency to plot (kHz).
MAX_FREQUENCY = 10.0

# Number of segments for the averaged FFT from Task 4.
NUM_SEGMENTS = 100

# Sampling strides from Task 4.
SAMPLING_STRIDES = [50, 25]


def load_velocity(filename):
    # Load the complete velocity trajectory.
    data = np.genfromtxt(
        BUILD_DIR / filename,
        delimiter=",",
        names=True
    )

    return data["Velocity_um_per_ms"]


def direct_vacf(velocity, dt, max_lag_time):
    # Direct autocorrelation calculation from Task 5.
    N = len(velocity)

    max_lag = min(
        int(round(max_lag_time / dt)),
        N - 1
    )

    vacf = np.zeros(max_lag + 1)

    for lag in range(max_lag + 1):
        vacf[lag] = np.mean(
            velocity[:N - lag] * velocity[lag:]
        )

    time = np.arange(max_lag + 1) * dt

    return time, vacf


def power_spectrum_from_vacf(vacf, dt):
    # Calculate the power spectrum using the
    # Wiener-Khinchin theorem.

    # Apply trapezoidal integration weights.
    weighted_vacf = vacf.copy()
    weighted_vacf[0] *= 0.5
    weighted_vacf[-1] *= 0.5

    # Zero-padding provides a denser frequency grid.
    # It does not improve the actual frequency resolution.
    nfft = max(4096, len(weighted_vacf))

    # Fourier transform of the autocorrelation function.
    fft_vacf = np.fft.rfft(weighted_vacf, n=nfft)

    # Calculate the power spectrum.
    # Factor 2 accounts for the negative time lags.
    power = 2.0 * dt * np.real(fft_vacf)

    # Corresponding frequencies (kHz).
    frequency = np.fft.rfftfreq(nfft, d=dt)

    return frequency, power


def power_spectrum_from_velocity(velocity, dt):
    # Power spectrum calculation from Task 4.
    N = len(velocity)

    fft_velocity = np.fft.rfft(velocity)

    power = (dt / N) * np.abs(fft_velocity)**2

    frequency = np.fft.rfftfreq(N, d=dt)

    return frequency, power


def averaged_power_spectrum(velocity, dt, num_segments):
    # Number of samples per segment.
    segment_length = len(velocity) // num_segments

    # Discard samples that do not fit into a segment.
    velocity = velocity[:segment_length * num_segments]

    # Divide the trajectory into equally sized segments.
    segments = velocity.reshape(
        num_segments,
        segment_length
    )

    spectra = []

    # Calculate the power spectrum for each segment.
    for segment in segments:
        frequency, power = power_spectrum_from_velocity(
            segment,
            dt
        )

        spectra.append(power)

    # Average the individual power spectra.
    average_power = np.mean(spectra, axis=0)

    return frequency, average_power


def analytical_spectrum(frequency, eta):
    # Analytical power spectrum from Task 4.
    omega = 2.0 * np.pi * frequency

    numerator = 2.0 * eta * omega**2

    denominator = (
        (omega**2 - W0**2)**2
        + eta**2 * omega**2
    )

    return (KB * TEMPERATURE / MASS) * numerator / denominator


def plot_spectra(velocity_high, velocity_low,
                 vacf_high, vacf_low):

    # Create one column per pressure case and one
    # row per sampling interval.
    fig, ax = plt.subplots(
        2, 2,
        figsize=(12, 8),
        sharex=True,
        sharey=True
    )

    cases = [
        (
            velocity_high,
            vacf_high,
            ETA_HIGH,
            "High pressure (99.8 kPa)"
        ),
        (
            velocity_low,
            vacf_low,
            ETA_LOW,
            "Low pressure (2.75 kPa)"
        )
    ]

    analytical_frequency = np.linspace(
        0.0, MAX_FREQUENCY, 2000
    )

    for row, stride in enumerate(SAMPLING_STRIDES):

        # Sampling interval.
        sampling_dt = stride * DT

        for col, (velocity, vacf, eta, title) in enumerate(cases):

            axis = ax[row, col]

            # Downsample the velocity trajectory.
            sampled_velocity = velocity[::stride]

            # Sample the VACF at the same time intervals.
            sampled_vacf = vacf[::stride]

            # Task 4: Power spectrum from velocity trajectory.
            frequency_velocity, power_velocity = (
                averaged_power_spectrum(
                    sampled_velocity,
                    sampling_dt,
                    NUM_SEGMENTS
                )
            )

            # Task 6: Power spectrum from the VACF.
            frequency_vacf, power_vacf = (
                power_spectrum_from_vacf(
                    sampled_vacf,
                    sampling_dt
                )
            )

            # Analytical power spectrum.
            analytical_power = analytical_spectrum(
                analytical_frequency,
                eta
            )

            # Restrict the plotted frequency interval.
            mask_velocity = (
                (frequency_velocity > 0.0)
                & (frequency_velocity < MAX_FREQUENCY)
            )

            mask_vacf = (
                (frequency_vacf > 0.0)
                & (frequency_vacf < MAX_FREQUENCY)
            )

            # Plot the averaged spectrum from Task 4.
            axis.plot(
                frequency_velocity[mask_velocity],
                power_velocity[mask_velocity],
                color="tab:blue",
                linewidth=1.0,
                alpha=0.8,
                label="Velocity FFT (Task 4)"
            )

            # Plot the spectrum obtained using the VACF.
            axis.plot(
                frequency_vacf[mask_vacf],
                power_vacf[mask_vacf],
                color="tab:orange",
                linewidth=1.5,
                label="VACF FFT (Task 6)"
            )

            # Plot the analytical solution.
            axis.plot(
                analytical_frequency,
                analytical_power,
                color="black",
                linestyle="--",
                linewidth=1.5,
                label="Analytical"
            )

            # Configure the subplot.
            axis.set_title(
                title + "\n"
                + rf"$\Delta\tau = {sampling_dt:.3f}$ ms"
            )

            axis.set_xlim(0.0, MAX_FREQUENCY)
            axis.grid(True, alpha=0.25)
            axis.legend()

            # Horizontal line indicating zero power.
            axis.axhline(0.0, color="gray", linewidth=0.5)

    # Configure the axis labels.
    for row in range(2):
        ax[row, 0].set_ylabel(
            r"$P_v(f)$ ($\mu$m$^2$/ms)"
        )

    for col in range(2):
        ax[1, col].set_xlabel("Frequency (kHz)")

    fig.suptitle(
        "Velocity power spectrum using the Wiener-Khinchin theorem"
    )

    fig.tight_layout()

    # Save the figure.
    fig.savefig(
        FIGURES_DIR / "task6_power_spectrum.pdf",
        bbox_inches="tight"
    )


# Create the figures directory if it does not exist.
FIGURES_DIR.mkdir(parents=True, exist_ok=True)

# Load the trajectories from Task 3.
velocity_high = load_velocity("task3_high_001.csv")
velocity_low = load_velocity("task3_low_001.csv")

# Calculate the unnormalized VACF from Task 5.
print("Calculating VACF for high pressure...")

time_high, vacf_high = direct_vacf(
    velocity_high,
    DT,
    MAX_LAG_TIME
)

print("Calculating VACF for low pressure...")

time_low, vacf_low = direct_vacf(
    velocity_low,
    DT,
    MAX_LAG_TIME
)

# Calculate and compare the power spectra.
print("Calculating power spectra...")

plot_spectra(
    velocity_high,
    velocity_low,
    vacf_high,
    vacf_low
)

print("Task 6 completed.")

plt.show()