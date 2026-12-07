import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path

# Directory paths.
ANALYSIS_DIR = Path(__file__).resolve().parents[1]
BUILD_DIR = ANALYSIS_DIR.parent / "build"
FIGURES_DIR = ANALYSIS_DIR / "figures"

# Simulation parameters.
DT = 0.001  # ms

# Physical constants.
KB = 1.380649e-8  # um^2 ug / (ms^2 K)
TEMPERATURE = 297.0  # K

DENSITY = 2.65e-6  # ug/um^3
DIAMETER = 2.79  # um
VOLUME = (4.0 / 3.0) * np.pi * (DIAMETER / 2.0)**3
MASS = DENSITY * VOLUME  # ug

# Angular frequency of the optical trap.
W0 = 2.0 * np.pi * 3.1  # rad/ms

# Relaxation times.
TAU_LOW = 0.1473  # ms
TAU_HIGH = 0.0485  # ms

# Friction coefficients.
ETA_LOW = 1.0 / TAU_LOW
ETA_HIGH = 1.0 / TAU_HIGH

# Number of segments used when averaging power spectra.
NUM_SEGMENTS = 100

def load_velocity(filename):
    # Load the complete velocity trajectory from CSV.
    data = np.genfromtxt(
        BUILD_DIR / filename,
        delimiter=",",
        names=True
    )

    return data["Velocity_um_per_ms"]


def power_spectrum(velocity, dt):
    # Number of samples.
    N = len(velocity)

    # Fourier transform of the velocity trajectory.
    fft_velocity = np.fft.rfft(velocity)

    # Calculate the power spectrum.
    power = (dt / N) * np.abs(fft_velocity)**2

    # Calculate corresponding frequencies in kHz.
    frequency = np.fft.rfftfreq(N, d=dt)

    return frequency, power


# The analytical power spectrum is the theoretical power spectrum with an infinite trajectory, 
# which the discretized/numerical power spectrum should converge to with long trajectories.
def analytical_spectrum(frequency, eta):
    # Convert ordinary frequency to angular frequency.
    omega = 2.0 * np.pi * frequency

    # Equation (37) in the Brownian Dynamics lecture notes.
    numerator = 2.0 * eta * omega**2

    denominator = (
        (omega**2 - W0**2)**2
        + eta**2 * omega**2
    )

    return (KB * TEMPERATURE / MASS) * numerator / denominator


def averaged_power_spectrum(velocity, dt, num_segments):
    # Number of samples per segment.
    segment_length = len(velocity) // num_segments

    # Discard remaining samples that do not fit into a segment.
    velocity = velocity[:segment_length * num_segments]

    # Divide the trajectory into equally sized segments.
    segments = velocity.reshape(num_segments, segment_length)

    spectra = []

    # Calculate the power spectrum of each segment.
    for segment in segments:
        frequency, power = power_spectrum(segment, dt)
        spectra.append(power)

    # Average the power spectra of all segments.
    average_power = np.mean(spectra, axis=0)

    return frequency, average_power


def plot_spectra(velocity_high, velocity_low,
                 num_segments, output_filename, strides):

    cases = [
        (velocity_high, ETA_HIGH, "High pressure (99.8 kPa)"),
        (velocity_low, ETA_LOW, "Low pressure (2.75 kPa)")
    ]

    # One row per sampling interval and one column per pressure.
    fig, ax = plt.subplots(
        len(strides), len(cases),
        figsize=(12, 4 * len(strides)),
        sharey=True,
        squeeze=False
    )
   
    for row, stride in enumerate(strides):

        # Calculate the sampling interval and Nyquist frequency.
        sampling_dt = stride * DT
        nyquist_frequency = 1.0 / (2.0 * sampling_dt)

        # Frequency grid for the analytical solution.
        analytical_frequency = np.linspace(
            0.0, nyquist_frequency, 2000
        )

        for col, (velocity, eta, title) in enumerate(cases):

            axis = ax[row, col]

            # Downsample the original velocity trajectory.
            sampled_velocity = velocity[::stride]

            # Calculate either a single power spectrum or the
            # average of multiple power spectra.
            if num_segments == 1:
                frequency, power = power_spectrum(
                    sampled_velocity,
                    sampling_dt
                )
            else:
                frequency, power = averaged_power_spectrum(
                    sampled_velocity,
                    sampling_dt,
                    num_segments
                )

            # Plot the numerical power spectrum.
            axis.plot(
                frequency,
                power,
                linewidth=0.8,
                alpha=0.7,
                label=rf"$\Delta\tau = {sampling_dt}$ ms"
            )

            # Calculate the analytical power spectrum.
            analytical_power = analytical_spectrum(
                analytical_frequency,
                eta
            )

            # Plot the analytical solution.
            axis.plot(
                analytical_frequency,
                analytical_power,
                color="black",
                linewidth=2,
                linestyle="--",
                label="Analytical"
            )

            # Configure the subplot.
            axis.set_title(
                title + "\n" +
                rf"$\Delta\tau = {sampling_dt}$ ms")
            axis.set_xlabel("Frequency (kHz)")
            axis.set_xlim(0, nyquist_frequency)
            axis.grid(True, alpha=0.25)
            axis.legend()

        # Shared y-axis label for each row.
        ax[row, 0].set_ylabel(
            r"$P_v(f)$ ($\mu$m$^2$/ms)"
        )

    # Figure title.
    fig.suptitle(
        f"Velocity power spectrum (M = {num_segments})"
    )

    fig.tight_layout()

    # Save the figure for the report.
    fig.savefig(
        FIGURES_DIR / output_filename,
        bbox_inches="tight"
    )


# Create the figures directory if it does not exist.
FIGURES_DIR.mkdir(parents=True, exist_ok=True)

# Load the trajectories obtained with dt = 0.001 ms.
velocity_high = load_velocity("task3_high_001.csv")
velocity_low = load_velocity("task3_low_001.csv")

# Calculate the spectra using the complete trajectories.
plot_spectra(
    velocity_high,
    velocity_low,
    1,
    "task4_single_fft.pdf",
    [50, 25]
)

# Calculate the spectra by averaging multiple segments.
plot_spectra(
    velocity_high,
    velocity_low,
    NUM_SEGMENTS,
    "task4_averaged_fft.pdf",
    [50, 25]
)

# Display the figures.
plt.show()