import numpy as np
from pathlib import Path

# Directory paths.
ANALYSIS_DIR = Path(__file__).resolve().parents[1]
BUILD_DIR = ANALYSIS_DIR.parent / "build"
FIGURES_DIR = ANALYSIS_DIR / "figures"

# Simulation time step (ms).
DT = 0.001

# Physical constants.
KB = 1.380649e-8  # um^2 ug / (ms^2 K)
TEMPERATURE = 297.0  # K
DENSITY = 2.65e-6  # ug/um^3
DIAMETER = 2.79  # um
VOLUME = (4.0 / 3.0) * np.pi * (DIAMETER / 2.0)**3
MASS = DENSITY * VOLUME  # ug

# Angular frequency of the optical trap (rad/ms).
W0 = 2.0 * np.pi * 3.1

# Relaxation times (ms).
TAU_LOW = 0.1473
TAU_HIGH = 0.0485

# Friction coefficients (1/ms).
ETA_LOW = 1.0 / TAU_LOW
ETA_HIGH = 1.0 / TAU_HIGH

# Number of segments used when averaging power spectra.
NUM_SEGMENTS = 100

# Sampling strides.
SAMPLING_STRIDES = [50, 25]

# Maximum time lag used for the VACF (ms).
MAX_LAG_TIME = 1.0


def load_data(filename, max_time=None):
    # Load simulation data from CSV.
    data = np.genfromtxt(
        BUILD_DIR / filename,
        delimiter=",",
        names=True
    )

    # Extract the relevant quantities.
    time = data["Time_ms"]
    position = data["Position_um"]
    velocity = data["Velocity_um_per_ms"]

    # Only keep data within the desired time interval, if specified.
    if max_time is not None:
        mask = time <= max_time
        time = time[mask]
        position = position[mask]
        velocity = velocity[mask]

    # Convert position from um to nm.
    position = position * 1000.0

    # Velocity requires no conversion:
    # 1 um/ms = 1 mm/s.

    return time, position, velocity


def power_spectrum_from_velocity(velocity, dt):
    # Number of samples.
    N = len(velocity)

    # Fourier transform of the velocity trajectory.
    fft_velocity = np.fft.rfft(velocity)

    # Calculate the power spectrum.
    power = (dt / N) * np.abs(fft_velocity)**2

    # Calculate corresponding frequencies in kHz.
    frequency = np.fft.rfftfreq(N, d=dt)

    return frequency, power

def averaged_power_spectrum_from_velocity(velocity, dt, num_segments):
    # Number of samples per segment.
    segment_length = len(velocity) // num_segments

    # Discard remaining samples that do not fit into a segment.
    velocity = velocity[:segment_length * num_segments]

    # Divide the trajectory into equally sized segments.
    segments = velocity.reshape(num_segments, segment_length)

    spectra = []

    # Calculate the power spectrum of each segment.
    for segment in segments:
        frequency, power = power_spectrum_from_velocity(segment, dt)
        spectra.append(power)

    # Average the power spectra of all segments.
    average_power = np.mean(spectra, axis=0)

    return frequency, average_power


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


def power_spectrum_from_vacf(vacf, dt):
    # Zero-padding provides a denser frequency grid.
    # It does not improve the actual frequency resolution.
    N = max(4096, len(vacf))

    # Fourier transform of the autocorrelation function.
    fft_vacf = np.fft.rfft(vacf, n=N)

    # Calculate the power spectrum using the Wiener-Khinchin theorem.
    # Discretizing and using symmetry ( C_l = C_{-l}):
    #   P(omega) ≈ dt * [C_0 + 2 * sum_{l=1}^{L} C_l * cos(omega * l * dt)].
    # Real part of the FFT:
    #   Re[FFT(C)] = sum_{l=0}^{L} C_l * cos(omega * l * dt),
    # and because cos(0) = 1:
    #   Re[FFT(C)] = C_0 + sum_{l=1}^{L} C_l * cos(omega * l * dt).
    # Multiplying by 2 and subtracting C_0 to avoid
    # double-counting the zero-lag contribution gives:
    power = dt * (2.0 * np.real(fft_vacf) - vacf[0])

    # Corresponding frequencies (kHz).
    frequency = np.fft.rfftfreq(N, d=dt)

    return frequency, power

