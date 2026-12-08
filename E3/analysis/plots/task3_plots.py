import matplotlib.pyplot as plt

from common import (
    FIGURES_DIR,
    load_data
)

# Time interval to plot (ms).
PLOT_TIME = 2.0

def plot_task3(high_filename, low_filename, dt, output_filename):

    # Load data for both pressure cases.
    t_high, x_high, v_high = load_data(high_filename, PLOT_TIME)
    t_low, x_low, v_low = load_data(low_filename, PLOT_TIME)

    # Create a 2x2 figure.
    # Share the x-axis and y-axis scale within each row.
    fig, ax = plt.subplots(
        2, 2,
        figsize=(10, 7),
        sharex=True,
        sharey="row"
    )

    # A: Position at high pressure.
    ax[0, 0].plot(t_high, x_high, color="red", linewidth=1)
    ax[0, 0].set_title("A: High pressure (99.8 kPa)")
    ax[0, 0].set_ylabel("Position (nm)")

    # B: Position at low pressure.
    ax[0, 1].plot(t_low, x_low, color="black", linewidth=1)
    ax[0, 1].set_title("B: Low pressure (2.75 kPa)")

    # C: Velocity at high pressure.
    ax[1, 0].plot(t_high, v_high, color="red", linewidth=1)
    ax[1, 0].set_title("C: High pressure (99.8 kPa)")
    ax[1, 0].set_ylabel("Velocity (mm/s)")
    ax[1, 0].set_xlabel("Time (ms)")

    # D: Velocity at low pressure.
    ax[1, 1].plot(t_low, v_low, color="black", linewidth=1)
    ax[1, 1].set_title("D: Low pressure (2.75 kPa)")
    ax[1, 1].set_xlabel("Time (ms)")

    # Configure the axes of all four subplots.
    for axis in ax.flat:
        axis.set_xlim(0, PLOT_TIME)
        axis.grid(True, alpha=0.25)

    # Figure title.
    fig.suptitle(
        rf"Brownian motion ($\Delta t = {dt}$ ms)"
    )

    fig.tight_layout()

    fig.savefig(
        FIGURES_DIR / output_filename,
        bbox_inches="tight"
    )


FIGURES_DIR.mkdir(parents=True, exist_ok=True)

# Generate figure for dt = 0.005 ms.
plot_task3(
    "task3_high_005.csv",
    "task3_low_005.csv",
    0.005,
    "task3_dt_005.pdf"
)

# Generate figure for dt = 0.001 ms.
plot_task3(
    "task3_high_001.csv",
    "task3_low_001.csv",
    0.001,
    "task3_dt_001.pdf"
)

plt.show()
