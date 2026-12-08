import numpy as np
import matplotlib.pyplot as plt

from common import (
    FIGURES_DIR,
    DT,
    ETA_HIGH,
    ETA_LOW,
    NUM_SEGMENTS,
    SAMPLING_STRIDES,
    MAX_LAG_TIME,
    load_data,
    averaged_power_spectrum_from_velocity,
    analytical_spectrum,
    direct_vacf,
    power_spectrum_from_vacf
)

def plot_spectra(velocity_high, velocity_low,
                 vacf_high, vacf_low, output_filename):

    cases = [
        (velocity_high, vacf_high, ETA_HIGH, "High pressure (99.8 kPa)"),
        (velocity_low, vacf_low, ETA_LOW, "Low pressure (2.75 kPa)")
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

        for col, (velocity, vacf, eta, title) in enumerate(cases):

            axis = ax[row, col]

            # Downsample the original velocity trajectory.
            sampled_velocity = velocity[::stride]

            # Sample the VACF at the same time intervals.
            sampled_vacf = vacf[::stride]

            # Task 4: Power spectrum from velocity trajectory.
            frequency_velocity, power_velocity = (
                averaged_power_spectrum_from_velocity(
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

            # Plot the averaged spectrum from Task 4.
            axis.plot(
                frequency_velocity,
                power_velocity,
                color="tab:blue",
                linewidth=1.0,
                alpha=0.8,
                label="Velocity FFT (Task 4)"
            )

            # Plot the spectrum obtained using the VACF.
            axis.plot(
                frequency_vacf,
                power_vacf,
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

    fig.suptitle(
        "Velocity power spectrum using the Wiener-Khinchin theorem"
    )

    fig.tight_layout()

    # Save the figure.
    fig.savefig(
        FIGURES_DIR / output_filename,
        bbox_inches="tight"
    )


# Create the figures directory if it does not exist.
FIGURES_DIR.mkdir(parents=True, exist_ok=True)

# Load the trajectories from Task 3.
_, _, velocity_high = load_data("task3_high_001.csv")
_, _, velocity_low = load_data("task3_low_001.csv")

# Calculate the unnormalized VACF from Task 5.
print("Calculating VACF for high pressure...")

_, vacf_high = direct_vacf(
    velocity_high,
    DT,
    MAX_LAG_TIME
)

print("Calculating VACF for low pressure...")

_, vacf_low = direct_vacf(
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
    vacf_low,
    "task6_power_spectrum.pdf"
)

print("Task 6 completed.")

plt.show()