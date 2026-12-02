"""Task 7: velocity spectrum and self-diffusion coefficient.

Uses results/task6/spectrum.csv (from task6_plots.py) and results/task6/direct.csv.
The self-diffusion coefficient is D_s = Phi_hat(0) / 6, with
Phi_hat(w) = int Phi(t) exp(i w t) dt = 2 int_0^inf Phi(t) cos(w t) dt.
It is compared with the Task 5 value from the slope of the liquid MSD.

Outputs: figures in analysis/figures/task7/.
"""

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from common import figures_dir, results_dir
from task5_plots import LIQUID_FIT_RANGE_PS

A2_PS_TO_M2_S = 1e-8  # 1 Å^2/ps = 1e-8 m^2/s

def diffusion_from_spectrum(spectrum):
    # Phi_hat(0) is the zero frequency component of the spectrum
    return spectrum["spectrum_A2_ps"].iloc[0] / 6.0


def diffusion_from_integral(direct):
    # Green-Kubo: D_s = (1/3) int_0^inf Phi(t) dt, truncated at the maximum lag
    t = direct["time_ps"].to_numpy()
    phi = direct["vacf_A2_ps2"].to_numpy()
    return np.trapezoid(phi, t) / 3.0


def diffusion_from_msd():
    msd = pd.read_csv(results_dir("task5") / "liquid.csv")
    start, end = LIQUID_FIT_RANGE_PS
    selection = msd[msd["time_ps"].between(start, end)]
    slope, _ = np.polyfit(selection["time_ps"], selection["msd_A2"], deg=1)
    return slope / 6.0


def plot_spectrum(spectrum, output_dir):
    omega = spectrum["omega_rad_ps"]
    phi_hat = spectrum["spectrum_A2_ps"]

    fig, ax = plt.subplots(figsize=(8, 4.5))
    ax.plot(omega, phi_hat)
    ax.plot(omega.iloc[0], phi_hat.iloc[0], "o", color="red",
            label=rf"$\hat{{\Phi}}(0)$ = {phi_hat.iloc[0]:.4f} $\mathrm{{\AA^2/ps}}$")
    ax.set(xlabel=r"$\omega$ (rad/ps)", ylabel=r"$\hat{\Phi}(\omega)$ ($\mathrm{\AA^2/ps}$)")
    ax.legend()
    ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(output_dir / "Task7_spectrum.pdf", bbox_inches="tight")
    plt.close(fig)


def main():
    output_dir = figures_dir("task7")
    spectrum = pd.read_csv(results_dir("task6") / "spectrum.csv")
    direct = pd.read_csv(results_dir("task6") / "direct.csv")

    plot_spectrum(spectrum, output_dir)

    d_spectrum = diffusion_from_spectrum(spectrum)
    d_integral = diffusion_from_integral(direct)
    d_msd = diffusion_from_msd()

    peak_index = spectrum["spectrum_A2_ps"].idxmax()
    peak_omega = spectrum.loc[peak_index, "omega_rad_ps"]
    peak_value = spectrum.loc[peak_index, "spectrum_A2_ps"]

    print("\nTask 7 results")
    print(f"Spectrum peak: omega = {peak_omega:.6g} rad/ps, Phi_hat = {peak_value:.6g} A^2/ps")
    print(f"Phi_hat(0): {spectrum['spectrum_A2_ps'].iloc[0]:.6g} A^2/ps")
    print(f"D_s from Phi_hat(0)/6:           {d_spectrum:.6g} A^2/ps = {d_spectrum * A2_PS_TO_M2_S:.4e} m^2/s")
    print(f"D_s from integrating Phi(t)/3:   {d_integral:.6g} A^2/ps = {d_integral * A2_PS_TO_M2_S:.4e} m^2/s")
    print(f"D_s from MSD slope (Task 5):     {d_msd:.6g} A^2/ps = {d_msd * A2_PS_TO_M2_S:.4e} m^2/s")
    print(f"Relative difference spectrum vs MSD: {100 * (d_spectrum - d_msd) / d_msd:.2f}%")
    print(f"Figure saved in {output_dir}")


if __name__ == "__main__":
    main()
