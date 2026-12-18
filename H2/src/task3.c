#include "H2_tasks.h"
#include "H2_tools.h"

typedef struct
{
    double mean_energy;   // Estimated mean energy of run j.
    double mean_variance; // Estimated variance of the mean energy of run j.
} sim_t;

static sim_t simulate(
    double alpha,
    double delta,
    double statistical_inefficiency,
    int equilibration_steps,
    int production_steps,
    double positions[ATOM_ELECTRONS][3],
    double *energies,
    gsl_rng *rng)
{
    // Equilibration
    for (int step = 0; step < equilibration_steps; step++)
    {
        metropolis_step(positions, alpha, delta, rng);
    }

    // Production
    for (int step = 0; step < production_steps; step++)
    {
        metropolis_step(positions, alpha, delta, rng);

        // Calculate distances from the nucleus.
        double r1 = hypot(hypot(positions[0][0], positions[0][1]), positions[0][2]);
        double r2 = hypot(hypot(positions[1][0], positions[1][1]), positions[1][2]);

        // Calculate angular correlation and local energy.
        double cos_theta = electron_angle_cosine(positions);
        energies[step] = local_energy(r1, r2, cos_theta, alpha);
    }

    sim_t result;

    result.mean_energy = gsl_stats_mean(energies, 1, production_steps);

    double energy_variance = gsl_stats_variance_with_fixed_mean(
        energies, 1, production_steps, result.mean_energy);

    // Estimate the variance of the mean energy (Eq. 73).
    result.mean_variance = statistical_inefficiency * energy_variance / production_steps;

    return result;
}

void task3(void)
{
    FILE *result_file = fopen("H2_task3_results.csv", "w");
    FILE *run_file = fopen("H2_task3_runs.csv", "w");
    if (result_file == NULL || run_file == NULL)
    {
        perror("Could not open .csv files");
        if (result_file != NULL) fclose(result_file);
        if (run_file != NULL) fclose(run_file);
        return;
    }

    fputs("alpha,mean_energy,standard_error\n", result_file);
    fputs("alpha,run,mean_energy,standard_error\n", run_file);

    // 0.075 < alpha < 0.225
    const double alpha_min = 0.08;
    const double alpha_max = 0.22;
    const double alpha_step = 0.005;

    const double delta = 0.7;
    const double statistical_inefficiency = 13.2;

    const int equilibration_steps = 200;
    const int production_steps = 100000;
    const int independent_runs = 100;

    const int num_alphas = (int)round((alpha_max - alpha_min) / alpha_step) + 1;

    // Initialize the random number generator.
    gsl_rng *rng = gsl_rng_alloc(gsl_rng_default);
    if (rng == NULL)
    {
        fprintf(stderr, "Could not allocate the random number generator.\n");
        fclose(result_file);
        fclose(run_file);
        return;
    }

    // Allocate single energy array for reuse in independent runs
    double *energies = malloc(production_steps * sizeof(double));
    if (energies == NULL)
    {
        fprintf(stderr, "Could not allocate memory for energies array.\n");
        fclose(result_file);
        fclose(run_file);
        gsl_rng_free(rng);
        return;
    }

    double best_alpha = alpha_min;
    double best_energy = INFINITY;

    for (int a = 0; a < num_alphas; a++)
    {
        double alpha = alpha_min + a * alpha_step;

        double mean_energy_sum = 0.0;
        double mean_variance_sum = 0.0;

        for (int run = 0; run < independent_runs; run++)
        {
            double positions[ATOM_ELECTRONS][3];

            // Initialize different coordinates for each independent run
            for (int i = 0; i < ATOM_ELECTRONS; i++)
            {
                for (int j = 0; j < 3; j++)
                {
                    positions[i][j] = gsl_ran_flat(rng, -2.0, 2.0);
                }
            }

            sim_t result = simulate(
                alpha,
                delta,
                statistical_inefficiency,
                equilibration_steps,
                production_steps,
                positions,
                energies,
                rng);

            double standard_error = sqrt(result.mean_variance);

            double row[] = {alpha, run, result.mean_energy, standard_error};

            write_csv_row(run_file, row, 4);

            mean_energy_sum += result.mean_energy;
            mean_variance_sum += result.mean_variance;
        }

        // Calculate the mean energy and its standard error for this alpha.
        double mean_energy = mean_energy_sum / independent_runs;

        // Could be simplified to sqrt(mean_variance_sum) / independent_runs.
        double mean_variance = mean_variance_sum / (independent_runs * independent_runs);
        double standard_error = sqrt(mean_variance);

        if (mean_energy < best_energy)
        {
            best_energy = mean_energy;
            best_alpha = alpha;
        }

        double row[] = {alpha, mean_energy, standard_error};
        write_csv_row(result_file, row, 3);
    }

    printf("Best alpha = %.3f, Best energy = %.8f\n", best_alpha, best_energy);

    free(energies);
    gsl_rng_free(rng);
    fclose(result_file);
    fclose(run_file);
}