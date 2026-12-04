import pandas as pd
import matplotlib.pyplot as plt

from common import figures_dir, load_config, results_dir

CONFIG = load_config()


def analyze(filename, output_dir, equilibration):
    df = pd.read_csv(filename)

    name = "equilibration" if equilibration else "production"

    # Plot simulation data
    fig, ax = plt.subplots(3, 1, sharex=True, figsize=(10, 8))

    ax[0].plot(df["time"], df["temperature"])
    ax[0].axhline(CONFIG["SOLID_TEMPERATURE_K"], color="red", linestyle="--")
    ax[0].set_ylabel("Temperature [K]")

    ax[1].plot(df["time"], df["pressure_bar"])
    ax[1].axhline(CONFIG["PRESSURE_BAR"], color="red", linestyle="--")
    ax[1].set_ylabel("Pressure [bar]")

    ax[2].plot(df["time"], df["lattice_parameter"])
    ax[2].set_ylabel("Lattice parameter [Å]")
    ax[2].set_xlabel("Time [ps]")

    fig.tight_layout()
    fig.savefig(output_dir / f"{name}.pdf")
    plt.close(fig)

    if not equilibration:
        fig, ax = plt.subplots(4, 1, sharex=True, figsize=(10, 10))

        for i in range(4):
            ax[i].plot(df["time"], df[f"x_{i}"], label="x")
            ax[i].plot(df["time"], df[f"y_{i}"], label="y")
            ax[i].plot(df["time"], df[f"z_{i}"], label="z")

            ax[i].set_ylabel("Position [Å]")
            ax[i].set_title(f"Particle {i}")
            ax[i].legend(loc="upper right")

        ax[-1].set_xlabel("Time [ps]")

        fig.tight_layout()
        fig.savefig(output_dir / "particle_positions.pdf")
        plt.close(fig)

        # Save statistics for the production run
        results = []
        
        A_lat = df["lattice_parameter"].iloc[0]

        T_avg = df["temperature"].mean()
        P_avg = df["pressure_bar"].mean()

        T_std = df["temperature"].std()
        P_std = df["pressure_bar"].std()

        results.extend([
            f"Lattice parameter: {A_lat:.6f} Å",
            f"Average temperature: {T_avg:.4f} K",
            f"Average pressure: {P_avg:.4f} bar",
            f"Temperature standard deviation: {T_std:.4f} K",
            f"Pressure standard deviation: {P_std:.4f} bar"
        ])

        # Print and save statistics
        result_text = "\n".join(results)

        print(result_text)
        print()

        (output_dir / f"production_stats.txt").write_text(
            result_text + "\n",
            encoding="utf-8"
        )


def main():
    output_dir = figures_dir("task3")
    output_dir.mkdir(parents=True, exist_ok=True)
    run_dir = results_dir("task3")

    analyze(run_dir / "equ.csv", output_dir, equilibration=True)
    analyze(run_dir / "prod.csv", output_dir, equilibration=False)

    print(f"Results saved to {output_dir}/")


if __name__ == "__main__":
    main()
