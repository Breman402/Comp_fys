import numpy as np
import matplotlib.pyplot as plt

from common import (
    DT,
    ETA_HIGH,
    ETA_LOW,
    FIGURES_DIR,
    NUM_SEGMENTS,
    SAMPLING_STRIDES,
    load_data,
    power_spectrum_from_velocity,
    averaged_power_spectrum_from_velocity,
    analytical_spectrum
)

def plot_spectra(velocity_high, velocity_low,
                 num_segments, output_filename):

    cases = [
        (velocity_high, ETA_HIGH, "High pressure (99.8 kPa)"),
        (velocity_low, ETA_LOW, "Low pressure (2.75 kPa)")
    ]

    # One row per sampling interval and one column per pressure.
    fig, ax = plt.subplots(
        len(SAMPLING_STRIDES), len(cases),
        figsize=(12, 4 * len(SAMPLING_STRIDES)),
        sharey=True,
        squeeze=False
    )
   
    for row, stride in enumerate(SAMPLING_STRIDES):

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
                frequency, power = power_spectrum_from_velocity(
                    sampled_velocity,
                    sampling_dt
                )
            else:
                frequency, power = averaged_power_spectrum_from_velocity(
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
                rf"$\Delta\tau = {sampling_dt:.3f}$ ms"
            )
            axis.set_xlabel("Frequency (kHz)")
            axis.set_xlim(0, nyquist_frequency)
            axis.grid(True, alpha=0.25)
            axis.legend()

            # Horizontal line indicating zero power.
            axis.axhline(0.0, color="gray", linewidth=0.5)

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
_, _, velocity_high = load_data("task3_high_001.csv")
_, _, velocity_low = load_data("task3_low_001.csv")

# Calculate the spectra using the complete trajectories.
plot_spectra(
    velocity_high,
    velocity_low,
    1,
    "task4_single_fft.pdf"
)

# Calculate the spectra by averaging multiple segments.
plot_spectra(
    velocity_high,
    velocity_low,
    NUM_SEGMENTS,
    "task4_averaged_fft.pdf"
)

# Display the figures.
plt.show()