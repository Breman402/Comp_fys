"""Plot Task 5 mean squared displacement (MSD) results from the C program.

Expected input files (normally in build/):
    H1_task5_solid.csv
    H1_task5_liquid.csv

Expected CSV columns:
    time_ps,msd_A2,num_origins

The solid plateau and liquid diffusion fit are estimated from user-selectable
intervals. The default intervals are *initial suggestions*; inspect the plots
and adjust them before reporting numerical values.

Requires: numpy, pandas, matplotlib
"""

from pathlib import Path
import argparse

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


# Set these to (start_ps, end_ps) to select exact intervals, or leave as None
# to use fractions of the available time-lag range.
SOLID_PLATEAU_RANGE_PS = None  # Default: last 40% of the solid time-lag range
LIQUID_FIT_RANGE_PS = None     # Default: 20%-80% of the liquid time-lag range
SHOW_PLOTS = True

SOLID_CSV = "H1_task5_solid.csv"
LIQUID_CSV = "H1_task5_liquid.csv"
REQUIRED_COLUMNS = {"time_ps", "msd_A2", "num_origins"}
ANGSTROM2_PER_PS_TO_M2_PER_S = 1e-8


def locate_build_dir(explicit_dir=None):
    if explicit_dir is not None:
        folder = Path(explicit_dir).expanduser().resolve()
        if not (folder / SOLID_CSV).is_file() or not (folder / LIQUID_CSV).is_file():
            raise FileNotFoundError(f"Both Task 5 CSV files must exist in {folder}")
        return folder

    here = Path(__file__).resolve().parent
    candidates = [
        here / "build",       # Script next to build/
        here.parent / "build",  # H1/src/ and sibling build/
        Path.cwd() / "build", # Run from the project root
        Path.cwd(),           # Run directly inside build/
        here,                 # Script copied into build/
    ]
    for folder in dict.fromkeys(path.resolve() for path in candidates):
        if (folder / SOLID_CSV).is_file() and (folder / LIQUID_CSV).is_file():
            return folder

    raise FileNotFoundError(
        f"Could not find {SOLID_CSV} and {LIQUID_CSV} together. "
        "Run Task 5 first, or specify --build-dir PATH."
    )


def load_msd(csv_path):
    df = pd.read_csv(csv_path)
    missing = REQUIRED_COLUMNS - set(df.columns)
    if missing:
        raise ValueError(f"{csv_path.name} is missing columns: {sorted(missing)}")
    if df.empty:
        raise ValueError(f"{csv_path.name} is empty")

    df = df.sort_values("time_ps").reset_index(drop=True)
    values = df[["time_ps", "msd_A2", "num_origins"]].to_numpy(dtype=float)
    if not np.all(np.isfinite(values)):
        raise ValueError(f"{csv_path.name} contains non-finite values")
    if len(df) < 3 or df["time_ps"].iloc[-1] <= 0:
        raise ValueError(f"{csv_path.name} needs at least 3 time-lag data points")
    if df["time_ps"].duplicated().any():
        raise ValueError(f"{csv_path.name} contains duplicate time lags")
    if (df["num_origins"] <= 0).any():
        raise ValueError(f"{csv_path.name} contains invalid origin counts")
    return df


def select_interval(df, requested, start_fraction, end_fraction, label):
    max_time = float(df["time_ps"].max())
    if requested is None:
        start, end = max_time * start_fraction, max_time * end_fraction
    else:
        start, end = map(float, requested)

    if not (0 <= start < end <= max_time):
        raise ValueError(
            f"Invalid {label} interval ({start:g}, {end:g}) ps. "
            f"The available time-lag range is 0-{max_time:g} ps."
        )
    chosen = df.loc[df["time_ps"].between(start, end)]
    if len(chosen) < 3:
        raise ValueError(f"Only {len(chosen)} points in the {label} interval; need at least 3")
    return chosen, (start, end)


def save_figure(fig, output_dir, filename):
    fig.tight_layout()
    fig.savefig(output_dir / filename, dpi=300, bbox_inches="tight")
    print(f"Saved: {output_dir / filename}")


def make_figures(solid, liquid, solid_range, liquid_range, output_dir, show):
    solid_selection, (s_start, s_end) = select_interval(
        solid, solid_range, 0.60, 1.00, "solid plateau"
    )
    liquid_selection, (l_start, l_end) = select_interval(
        liquid, liquid_range, 0.20, 0.80, "liquid fit"
    )

    plateau = float(solid_selection["msd_A2"].mean())
    plateau_spread = float(solid_selection["msd_A2"].std(ddof=1))
    times = liquid_selection["time_ps"].to_numpy()
    values = liquid_selection["msd_A2"].to_numpy()
    slope, intercept = np.polyfit(times, values, deg=1)
    fitted = slope * times + intercept
    ss_res = float(np.sum((values - fitted) ** 2))
    ss_tot = float(np.sum((values - np.mean(values)) ** 2))
    r_squared = float(1 - ss_res / ss_tot) if ss_tot > 0 else float("nan")
    diffusion_a2_ps = slope / 6.0
    diffusion_m2_s = diffusion_a2_ps * ANGSTROM2_PER_PS_TO_M2_PER_S

    # Figure 1: Solid MSD and plateau estimate
    fig, ax = plt.subplots(figsize=(11, 5))
    ax.plot(solid["time_ps"], solid["msd_A2"], label="Solid aluminium (500 °C)")
    ax.axvspan(s_start, s_end, alpha=0.12, label="Plateau averaging interval")
    ax.axhline(plateau, linestyle="--",
               label=f"Mean plateau = {plateau:.5g} Å²")
    ax.set(
        xlabel="Time lag (ps)", ylabel="MSD (Å²)",
        title="Task 5: Mean squared displacement of solid aluminium"
    )
    ax.grid(alpha=0.3)
    ax.legend()
    save_figure(fig, output_dir, "Task5_solid_msd.png")

    # Figure 2: Liquid MSD and linear fit
    fig, ax = plt.subplots(figsize=(11, 5))
    ax.plot(liquid["time_ps"], liquid["msd_A2"], label="Liquid aluminium (700 °C)")
    ax.axvspan(l_start, l_end, alpha=0.12, label="Linear fitting interval")
    ax.plot(times, fitted, linestyle="--", linewidth=2,
            label=f"Linear fit: slope = {slope:.5g} Å²/ps")
    ax.set(
        xlabel="Time lag (ps)", ylabel="MSD (Å²)",
        title="Task 5: Mean squared displacement of liquid aluminium"
    )
    ax.grid(alpha=0.3)
    ax.legend()
    save_figure(fig, output_dir, "Task5_liquid_msd.png")

    # Figure 3: Direct comparison, including the small solid curve
    fig, ax = plt.subplots(figsize=(11, 5))
    ax.plot(solid["time_ps"], solid["msd_A2"], label="Solid aluminium (500 °C)")
    ax.plot(liquid["time_ps"], liquid["msd_A2"], label="Liquid aluminium (700 °C)")
    ax.set(
        xlabel="Time lag (ps)", ylabel="MSD (Å²)",
        title="Task 5: Solid and liquid MSD comparison"
    )
    ax.grid(alpha=0.3)
    ax.legend()
    save_figure(fig, output_dir, "Task5_comparison.png")

    print("\n--- Task 5 results for the report ---")
    print(f"Solid plateau interval: {s_start:.3f} - {s_end:.3f} ps")
    print(f"Solid mean MSD plateau: {plateau:.8g} Å²")
    print(f"Solid plateau sample spread: {plateau_spread:.5g} Å²")
    print(f"Liquid linear fit interval: {l_start:.3f} - {l_end:.3f} ps")
    print(f"Liquid MSD slope: {slope:.8g} Å²/ps")
    print(f"Liquid linear fit intercept: {intercept:.8g} Å²")
    print(f"Liquid linear fit R²: {r_squared:.5f}")
    print(f"Liquid diffusion coefficient Ds: {diffusion_a2_ps:.8g} Å²/ps")
    print(f"Liquid diffusion coefficient Ds: {diffusion_m2_s:.8g} m²/s")
    print("NOTE: Verify the selected solid plateau and liquid linear region visually")
    print("before copying these estimates into the report.")

    if show:
        plt.show()
    plt.close("all")


def main():
    parser = argparse.ArgumentParser(description="Plot MSD results from Task 5")
    parser.add_argument("--build-dir", type=Path, default=None,
                        help="Directory containing the two Task 5 CSV files")
    parser.add_argument("--output-dir", type=Path, default=None,
                        help="Directory to save figures (default: Figures/Task5 next to script)")
    parser.add_argument("--solid-range", nargs=2, type=float, metavar=("START", "END"),
                        default=SOLID_PLATEAU_RANGE_PS,
                        help="Solid plateau interval in ps")
    parser.add_argument("--liquid-range", nargs=2, type=float, metavar=("START", "END"),
                        default=LIQUID_FIT_RANGE_PS,
                        help="Liquid linear fit interval in ps")
    parser.add_argument("--no-show", action="store_true", help="Save figures without opening plot windows")
    args = parser.parse_args()

    build_dir = locate_build_dir(args.build_dir)
    output_dir = (args.output_dir or (Path(__file__).resolve().parent / "Figures" / "Task5"))
    output_dir.mkdir(parents=True, exist_ok=True)

    solid = load_msd(build_dir / SOLID_CSV)
    liquid = load_msd(build_dir / LIQUID_CSV)
    print(f"Reading Task 5 results from: {build_dir}")

    make_figures(
        solid, liquid, args.solid_range, args.liquid_range,
        output_dir, show=(SHOW_PLOTS and not args.no_show)
    )


if __name__ == "__main__":
    main()
