#include "H2_tasks.h"
#include "H2_tools.h"

static void write_local_energy_csv(const char *filename, double alpha,
                                   double delta, int num_steps,
                                   double positions[ATOM_ELECTRONS][3],
                                   double *energies, gsl_rng *rng)
{
    FILE *file = fopen(filename, "w");
    if (file == NULL)
    {
        perror(filename);
        return;
    }

    fputs("step,local_energy_au\n", file);

    for (int step = 0; step <= num_steps && !ferror(file); step++)
    {
        // Record the initial configuration at step zero.
        if (step > 0)
        {
            metropolis_step(positions, alpha, delta, rng);
        }

        // Calculate distances from the nucleus.
        double r1 =
            hypot(hypot(positions[0][0], positions[0][1]), positions[0][2]);

        double r2 =
            hypot(hypot(positions[1][0], positions[1][1]), positions[1][2]);

        // Calculate angular correlation and local energy.
        double cos_theta = electron_angle_cosine(positions);
        double energy = local_energy(r1, r2, cos_theta, alpha);

        if (energies != NULL)
        {
            energies[step] = energy;
        }
        double row[] = {step, energy};
        write_csv_row(file, row, 2);
    }

    int write_failed = ferror(file);
    if (fclose(file) != 0 || write_failed)
    {
        fprintf(stderr, "Could not finish writing %s\n", filename);
    }
}

static void write_autocorrelation_csv(const char *filename,
                                      const double *values, int num_samples,
                                      int max_lag)
{
    FILE *file = fopen(filename, "w");
    if (file == NULL)
    {
        perror(filename);
        return;
    }

    fputs("lag,autocorrelation,statistical_inefficiency\n", file);

    // Calculate mean and variance for normalization.
    double mean = 0.0;
    double variance = 0.0;

    for (int i = 0; i < num_samples; i++)
    {
        mean += values[i];
        variance += values[i] * values[i];
    }

    mean /= num_samples;
    variance = variance / num_samples - mean * mean;

    // Calculate autocorrelation and cumulative statistical inefficiency.
    double statistical_inefficiency = 1.0;

    for (int lag = 0; lag <= max_lag && !ferror(file); lag++)
    {
        double correlation =
            autocorrelation(values, num_samples, lag, mean, variance);

        // Exclude lag zero since its contribution is already included.
        if (lag > 0)
        {
            statistical_inefficiency += 2.0 * correlation;
        }

        double row[] = {lag, correlation, statistical_inefficiency};
        write_csv_row(file, row, 3);
    }

    int write_failed = ferror(file);
    if (fclose(file) != 0 || write_failed)
    {
        fprintf(stderr, "Could not finish writing %s\n", filename);
    }
}

static void write_block_averaging_csv(const char *filename,
                                      const double *values, int num_samples,
                                      int max_block_size, int block_step)
{
    if (block_step < 1 || max_block_size < 1 ||
        max_block_size > num_samples / 2)
    {
        fprintf(stderr, "Invalid block averaging parameters.\n");
        return;
    }

    double variance = calculate_variance(values, num_samples);

    if (!isfinite(variance) || variance <= 0.0)
    {
        fprintf(stderr, "Invalid energy variance.\n");
        return;
    }

    FILE *file = fopen(filename, "w");
    if (file == NULL)
    {
        perror(filename);
        return;
    }

    // Allocate memory once and reuse it for each block size.
    double *block_averages = malloc(num_samples * sizeof(double));

    if (block_averages == NULL)
    {
        fprintf(stderr, "Could not allocate block averages.\n");
        fclose(file);
        return;
    }

    fputs("block_size,num_blocks,statistical_inefficiency\n", file);

    for (int block_size = 1; block_size <= max_block_size && !ferror(file);
         block_size += block_step)
    {
        int num_blocks = num_samples / block_size;

        double statistical_inefficiency = block_averaging(
            values, num_samples, block_size, variance, block_averages);

        double row[] = {block_size, num_blocks, statistical_inefficiency};

        write_csv_row(file, row, 3);
    }

    free(block_averages);

    int write_failed = ferror(file);
    if (fclose(file) != 0 || write_failed)
    {
        fprintf(stderr, "Could not finish writing %s\n", filename);
    }
}

void task2(void)
{
    const double alpha = 0.1;
    const double delta = 0.7;
    const int num_steps = 1000000;

    double *energies = malloc(sizeof(double) * (num_steps + 1));
    if (energies == NULL)
    {
        fprintf(stderr, "Could not allocate memory for energies.\n");
        return;
    }

    // Initialize the random number generator.
    gsl_rng *rng = gsl_rng_alloc(gsl_rng_default);
    if (rng == NULL)
    {
        fprintf(stderr, "Could not allocate the random number generator.\n");
        free(energies);
        return;
    }

    // Initial unlikely configuration for the main simulation.
    double positions[ATOM_ELECTRONS][3] = {{5.0, 0.0, 0.0}, {-5.0, 0.0, 0.0}};

    // Perform the main simulation and store all local energies.
    write_local_energy_csv("H2_task2_local_energy.csv", alpha, delta, num_steps,
                           positions, energies, rng);

    // Generate independent simulations for ensemble averaging.
    const int num_runs = 100;
    const int ensemble_steps = 1000;

    for (int run = 0; run < num_runs; run++)
    {
        // Reset the initial configuration for each simulation.
        double initial_positions[ATOM_ELECTRONS][3] = {{5.0, 0.0, 0.0},
                                                       {-5.0, 0.0, 0.0}};

        char filename[64];
        snprintf(filename, sizeof(filename), "H2_task2_run_%03d.csv", run);

        write_local_energy_csv(filename, alpha, delta, ensemble_steps,
                               initial_positions, NULL, rng);
    }

    // Discard the initial configuration and equilibration steps.
    const int discard_steps = 200;

    double *equilibrated_energies = energies + discard_steps + 1;
    const int num_samples = num_steps - discard_steps;

    write_autocorrelation_csv("H2_task2_autocorrelation.csv",
                              equilibrated_energies, num_samples, 200);

    // Statistical inefficiency analysis using block averaging.
    const int max_block_size = 1000;
    const int block_step = 1;

    write_block_averaging_csv("H2_task2_block_averaging.csv",
                              equilibrated_energies, num_samples,
                              max_block_size, block_step);

    gsl_rng_free(rng);
    free(energies);
}