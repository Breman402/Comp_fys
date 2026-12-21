#include "H2_tasks.h"
#include "H2_tools.h"

#include <gsl/gsl_statistics_double.h>
#include <math.h>
#include <stdio.h>

static sim_t simulate(double alpha, double delta,
                      double statistical_inefficiency, int equilibration_steps,
                      int production_steps, double positions[ATOM_ELECTRONS][3],
                      double *energies, gsl_rng *rng)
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
        double r1 =
            hypot(hypot(positions[0][0], positions[0][1]), positions[0][2]);
        double r2 =
            hypot(hypot(positions[1][0], positions[1][1]), positions[1][2]);

        // Calculate angular correlation and local energy.
        double cos_theta = electron_angle_cosine(positions);
        energies[step] = local_energy(r1, r2, cos_theta, alpha);
    }

    sim_t result;

    result.mean_energy = gsl_stats_mean(energies, 1, production_steps);

    double energy_variance = gsl_stats_variance_with_fixed_mean(
        energies, 1, production_steps, result.mean_energy);

    // Estimate the variance of the mean energy (Eq. 73).
    result.mean_variance =
        statistical_inefficiency * energy_variance / production_steps;
    result.energy_gradient = 0.0; // Not calculated in this task.

    return result;
}


void task5(void)
{
    // Optimized alpha obtained from Task 4.
    const double alpha = 0.1435;

    // Optimized delta obtained from Task 1.
    const double delta = 0.7;

    // Statistical inefficiency obtained from Task 2.
    const double statistical_inefficiency = 13.2;

    // 200 steps as determined in Task 2
    const int equilibration_steps = 200;

    // Since we want a "careful simulation" we'll use a larger number of steps
    const int production_steps = 1000000;
    
    const int independent_runs = 100;

    // Reference energies provided in the assignment.
    const double hartree_energy = -2.862;
    const double experimental_energy = -2.9033;

    // Initialize the random number generator.
    gsl_rng *rng = gsl_rng_alloc(gsl_rng_default);
    if (rng == NULL)
    {
        fprintf(stderr, "Could not allocate the random number generator.\n");
        return;
    }

    // Use a different seed from previous tasks.
    unsigned long int seed = 1337;
    gsl_rng_set(rng, seed);

    // Allocate a single energy array for reuse in independent runs.
    double *energies = malloc(production_steps * sizeof(double));
    if (energies == NULL)
    {
        fprintf(stderr, "Could not allocate memory for energies array.\n");
        gsl_rng_free(rng);
        return;
    }

    double mean_energy_sum = 0.0;
    double mean_variance_sum = 0.0;

    for (int run = 0; run < independent_runs; run++)
    {
        double positions[ATOM_ELECTRONS][3];

        // Initialize different coordinates for each independent run.
        for (int i = 0; i < ATOM_ELECTRONS; i++)
        {
            for (int j = 0; j < 3; j++)
            {
                positions[i][j] = gsl_ran_flat(rng, -2.0, 2.0);
            }
        }

        sim_t result = simulate(alpha, delta, statistical_inefficiency,
                                equilibration_steps, production_steps,
                                positions, energies, rng);

        mean_energy_sum += result.mean_energy;
        mean_variance_sum += result.mean_variance;
    }

    // Calculate the mean energy and its standard error.
    double mean_energy = mean_energy_sum / independent_runs;

    double mean_variance =
        mean_variance_sum / (independent_runs * independent_runs);

    double standard_error = sqrt(mean_variance);

    // Calculate relative deviations from the reference energies.
    // fabs is abs for floating point numbers.
    double hartree_deviation =
        fabs((mean_energy - hartree_energy) / hartree_energy) * 100.0;

    double experimental_deviation =
        fabs((mean_energy - experimental_energy) / experimental_energy) * 100.0;

    printf("Optimized alpha = %.6f\n", alpha);
    printf("Estimated ground state energy = %.8f +/- %.8f a.u.\n", mean_energy,
           standard_error);

    printf("Hartree energy = %.6f a.u.\n", hartree_energy);
    printf("Experimental energy = %.6f a.u.\n", experimental_energy);

    printf("Deviation from Hartree energy = %.4f%%\n", hartree_deviation);
    printf("Deviation from experimental energy = %.4f%%\n",
           experimental_deviation);

    free(energies);
    gsl_rng_free(rng);
}