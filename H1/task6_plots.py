"""Task 6: FFT-based velocity autocorrelation and comparison with task6.c.

Inputs (build/): H1_task4_prod.xyz, H1_task6_direct.csv,
                 H1_task4_prod.csv (optional, for temperature comparison).
Requires: numpy, pandas, matplotlib.
"""

from pathlib import Path
import argparse
import warnings

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

# Match the settings in task6.c.
N_ATOMS = 256
TRAJECTORY_DT_PS = 0.01
CHUNK_SIZE = 2000
MAX_LAG = 500  # 5 ps
ZOOM_TIME_PS = 0.5

# Constants used in simulation.c (atomic simulation units).
KB = 8.617333262e-5  # eV/K
AL_MASS = 26.9815 / 9649.0  # eV ps^2 / Angstrom^2

XYZ_FILE = "H1_task4_prod.xyz"
DIRECT_FILE = "H1_task6_direct.csv"
PRODUCTION_FILE = "H1_task4_prod.csv"


def locate_build_dir(explicit_dir=None):
    if explicit_dir is not None:
        candidates = [Path(explicit_dir).expanduser()]
    else:
        here = Path(__file__).resolve().parent
        candidates = [here / "build", here.parent / "build",
                      Path.cwd() / "build", Path.cwd(), here]
    for folder in candidates:
        if (folder / XYZ_FILE).is_file() and (folder / DIRECT_FILE).is_file():
            return folder.resolve()
    raise FileNotFoundError(
        f"Could not find {XYZ_FILE} and {DIRECT_FILE} together. "
        "Run Task 6 in C first, or specify --build-dir PATH."
    )


def read_velocity_chunks(path):
    """Read extended XYZ frames in the same order as task6.c."""
    chunk = np.empty((CHUNK_SIZE, N_ATOMS, 3), dtype=np.float64)
    frame = 0
    count = 0
    with path.open("r", encoding="utf-8") as file:
        while True:
            line = file.readline()
            if line == "":
                break
            if int(line.strip()) != N_ATOMS:
                raise ValueError(f"Unexpected atom count in frame {frame}")
            if not file.readline():
                raise ValueError(f"Missing XYZ comment in frame {frame}")
            for atom in range(N_ATOMS):
                fields = file.readline().split()
                if len(fields) != 7:
                    raise ValueError(f"Invalid atom record in frame {frame}, atom {atom}")
                # XYZ format: element x y z vx vy vz
                chunk[count, atom] = [float(value) for value in fields[4:7]]
            count += 1
            frame += 1
            if count == CHUNK_SIZE:
                if not np.isfinite(chunk).all():
                    raise ValueError(f"Non-finite velocities near frame {frame}")
                yield chunk
                count = 0
    # Like task6.c, ignore an incomplete final chunk.
    if count:
        print(f"Ignored {count} remaining frames (incomplete chunk).")


def calculate_fft_vacf(xyz_path):
    """Compute the atom-averaged, pair-count-normalized VACF."""
    n_fft = 2 * CHUNK_SIZE  # Pad each velocity series with CHUNK_SIZE zeros.
    lags = np.arange(CHUNK_SIZE)
    vacf_sum = np.zeros(CHUNK_SIZE)
    power_sum = np.zeros(n_fft // 2 + 1)
    n_chunks = 0

    for velocities in read_velocity_chunks(xyz_path):
        # FFT along the time axis, separately for each atom and component.
        # rfft stores only non-negative frequencies for real-valued data.
        v_fft = np.fft.rfft(velocities, n=n_fft, axis=0)
        # Sum squared Fourier amplitudes over atoms and x, y, z.
        power = np.sum(np.abs(v_fft)**2, axis=(1, 2))
        # irfft includes the factor 1/n_fft. Zero padding avoids wraparound.
        correlation = np.fft.irfft(power, n=n_fft)[:CHUNK_SIZE]
        # Match the direct algorithm: average over atoms and valid time pairs.
        vacf_sum += correlation / (N_ATOMS * (CHUNK_SIZE - lags))
        power_sum += power
        n_chunks += 1
        print(f"FFT: processed chunk {n_chunks}")

    if n_chunks == 0:
        raise ValueError("Not enough XYZ frames for a complete chunk.")

    vacf = vacf_sum / n_chunks
    mean_power = power_sum / n_chunks
    time = lags * TRAJECTORY_DT_PS
    omega = 2 * np.pi * np.fft.rfftfreq(n_fft, d=TRAJECTORY_DT_PS)

    # Two-sided periodogram convention, stored at non-negative frequencies.
    # Units: A^2/ps. Do not double positive-frequency bins.
    # This is the spectrum of the finite-window, biased VACF (denominator M),
    # NOT exactly the transform of the pair-count-corrected VACF above.
    # Keep raw amplitudes as well, so Task 7 can choose its spectral estimator.
    spectrum = TRAJECTORY_DT_PS * mean_power / (N_ATOMS * CHUNK_SIZE)
    return time, vacf, omega, mean_power, spectrum, n_chunks


def load_direct(path, n_chunks):
    data = pd.read_csv(path)
    cols = ["time_ps", "vacf_A2_ps2", "num_origins"]
    if not set(cols).issubset(data.columns):
        raise ValueError(f"{path.name} must contain {cols}")
    data = data.sort_values("time_ps")
    if len(data) != MAX_LAG + 1 or not np.isfinite(data[cols].to_numpy()).all():
        raise ValueError("Unexpected direct VACF data. Check the C settings.")
    lags = np.arange(MAX_LAG + 1)
    if not np.allclose(data["time_ps"], lags * TRAJECTORY_DT_PS, atol=1e-8, rtol=0):
        raise ValueError("Direct VACF time lags do not match the Python settings.")
    if not np.array_equal(data["num_origins"].to_numpy(), n_chunks * (CHUNK_SIZE - lags)):
        raise ValueError("Direct VACF origin counts do not match the FFT chunks. Rerun task6.c.")
    return data["vacf_A2_ps2"].to_numpy(dtype=float)


def plot_results(time, direct, fft, folder, show):
    folder.mkdir(parents=True, exist_ok=True)
    for filename, limit in [("Task6_vacf_comparison.png", time[-1]),
                            ("Task6_vacf_zoom.png", ZOOM_TIME_PS)]:
        fig, ax = plt.subplots(figsize=(10, 5))
        ax.plot(time, direct, label="Direct time-correlation", linewidth=1.8)
        ax.plot(time, fft, "--", label="Fast Correlation Algorithm", linewidth=1.5)
        ax.axhline(0, color="black", linewidth=0.8, alpha=0.6)
        ax.set(xlabel="Time lag (ps)", ylabel=r"$\Phi(t)$ ($\mathrm{\AA^2/ps^2}$)",
               title="Velocity autocorrelation of liquid aluminium", xlim=(0, min(limit, time[-1])))
        ax.grid(alpha=0.25)
        ax.legend()
        fig.tight_layout()
        fig.savefig(folder / filename, dpi=300)
    # Difference plot makes discrepancies visible when curves overlap.
    fig, ax = plt.subplots(figsize=(10, 4))
    ax.plot(time, fft - direct)
    ax.axhline(0, color="black", linewidth=0.8, alpha=0.6)
    ax.set(xlabel="Time lag (ps)", ylabel=r"$\Phi_{\rm FFT}-\Phi_{\rm direct}$ ($\mathrm{\AA^2/ps^2}$)",
           title="Difference between the two correlation methods")
    ax.grid(alpha=0.25)
    fig.tight_layout()
    fig.savefig(folder / "Task6_vacf_difference.png", dpi=300)
    if show:
        plt.show()
    plt.close("all")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--build-dir", type=Path)
    parser.add_argument("--output-dir", type=Path)
    parser.add_argument("--no-show", action="store_true", help="Save without opening plot windows")
    args = parser.parse_args()
    if not 0 <= MAX_LAG < CHUNK_SIZE:
        raise ValueError("MAX_LAG must be smaller than CHUNK_SIZE.")
    build = locate_build_dir(args.build_dir)
    figures = args.output_dir or build.parent / "Figures" / "Task6"
    time_all, vacf_all, omega, power, spectrum, chunks = calculate_fft_vacf(build / XYZ_FILE)
    time = time_all[:MAX_LAG + 1]
    fft = vacf_all[:MAX_LAG + 1]
    direct = load_direct(build / DIRECT_FILE, chunks)

    # Save the complete FFT VACF, plus the spectral data needed for Task 7.
    pd.DataFrame({"time_ps": time_all, "vacf_A2_ps2": vacf_all,
                  "num_origins": chunks * (CHUNK_SIZE - np.arange(CHUNK_SIZE))
                  }).to_csv(build / "H1_task6_fft.csv", index=False)
    pd.DataFrame({"omega_rad_ps": omega, "frequency_THz": omega / (2*np.pi),
                  "mean_squared_fft_amplitude": power,
                  "spectrum_A2_ps": spectrum
                  }).to_csv(build / "H1_task6_spectrum.csv", index=False)

    print("\nTask 6 results")
    print(f"Complete chunks: {chunks}")
    print(f"Frames used: {chunks * CHUNK_SIZE}")
    print(f"Sampling interval: {TRAJECTORY_DT_PS:g} ps")
    print(f"Direct VACF(0): {direct[0]:.10g} A^2/ps^2")
    print(f"FFT VACF(0):    {fft[0]:.10g} A^2/ps^2")
    difference = fft - direct
    print(f"Maximum absolute difference: {np.max(np.abs(difference)):.6g} A^2/ps^2")
    print(f"RMSE: {np.sqrt(np.mean(difference**2)):.6g} A^2/ps^2")
    if not np.allclose(direct, fft, rtol=1e-8, atol=1e-8):
        warnings.warn("Direct and FFT results differ beyond numerical tolerance. Check inputs and settings.")

    production_path = build / PRODUCTION_FILE
    if production_path.is_file():
        temperature = pd.read_csv(production_path, usecols=["temperature"])["temperature"].mean()
        if np.isfinite(temperature) and temperature > 0:
            theoretical = 3 * KB * temperature / AL_MASS
            print(f"Average NVE temperature: {temperature:.6f} K")
            print(f"Theoretical VACF(0): {theoretical:.10g} A^2/ps^2")
            for label, value in [("Direct", direct[0]), ("FFT", fft[0])]:
                print(f"{label} deviation from theoretical: {100*abs(value-theoretical)/theoretical:.6g}%")
    else:
        print(f"{PRODUCTION_FILE} not found; skipping temperature-based comparison.")

    print(f"FFT VACF and spectrum saved in {build}")
    print(f"Figures saved in {figures}")
    plot_results(time, direct, fft, figures, not args.no_show)


if __name__ == "__main__":
    main()
