#include "H2_tasks.h"
#include "H2_tools.h"

typedef struct
{
    double mean_energy;     // Estimated mean energy of run j.
    double mean_variance;   // Estimated variance of the mean energy of run j.
    double energy_gradient;
} sim_t;

static sim_t simulate(
    double alpha,
    double delta,
    double statistical_inefficiency,
    int equilibration_steps,
    int production_steps,
    double positions[ATOM_ELECTRONS][3],
    double *energies,
    double *derivatives,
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

        // Calculate the distance between the electrons.
        double r12 = sqrt(r1 * r1 + r2 * r2 - 2.0 * r1 * r2 * cos_theta);

        energies[step] = local_energy(r1, r2, cos_theta, alpha);
        derivatives[step] = log_wavefunction_derivative(r12, alpha);
    }

    sim_t result;

    result.mean_energy = gsl_stats_mean(energies, 1, production_steps);

    double energy_variance = gsl_stats_variance_with_fixed_mean(
        energies, 1, production_steps, result.mean_energy);

    // Estimate the variance of the mean energy (Eq. 73).
    result.mean_variance = statistical_inefficiency * energy_variance / production_steps;
    
    double mean_derivative = gsl_stats_mean(derivatives, 1, production_steps);

    double mean_energy_derivative = 0.0;
    for (int step = 0; step < production_steps; step++) 
        mean_energy_derivative += energies[step] * derivatives[step];
    mean_energy_derivative /= production_steps;
    
    // Calculate the energy gradient (Eq. 38 in the QS lecture notes).
    result.energy_gradient = 2.0 * (
        mean_energy_derivative - result.mean_energy * mean_derivative
    );

    return result;
}

void task4(void)
{
    FILE *file = fopen("H2_task4_results.csv", "w");
    if (file == NULL)
    {
        perror("Could not open H2_task4_results.csv");
        return;
    }

    fputs("beta,iteration,alpha,mean_energy,mean_variance,"
          "standard_error,energy_gradient,gamma\n", file);
    
    const double initial_alpha = 0.08;
    
    const double delta = 0.7;
    const double statistical_inefficiency = 13.2;

    // Scaling factor A is just 1
    const double betas[] = {0.6, 0.8, 1.0};

    const int equilibration_steps = 200;
    const int production_steps = 100000;
    const int optimization_steps = 200;
    const int independent_runs = 100;

    const int num_betas = sizeof(betas)/sizeof(betas[0]);

    // Initialize the random number generator.
    gsl_rng *rng = gsl_rng_alloc(gsl_rng_default);
    if (rng == NULL)
    {
        fprintf(stderr, "Could not allocate the random number generator.\n");
        fclose(file);
        return;
    }

    // Allocate arrays for reuse in independent runs.
    // Could just sum the energies and derivatives,
    // but GSL is more numerically stable so I kept it.
    double *energies = malloc(production_steps * sizeof(double));
    double *derivatives = malloc(production_steps * sizeof(double));
    if (energies == NULL || derivatives == NULL)
    {
        fprintf(stderr, "Could not allocate memory for energies array.\n");
        fclose(file);
        gsl_rng_free(rng);
        if (derivatives != NULL) free(derivatives);
        if (energies != NULL) free(energies);
        return;
    }

    for (int b = 0; b < num_betas; b++)
    {
        double alpha = initial_alpha;
        
        double positions[ATOM_ELECTRONS][3];

        // Initialize different coordinates for each independent run
        for (int i = 0; i < ATOM_ELECTRONS; i++)
        {
            for (int j = 0; j < 3; j++)
            {
                positions[i][j] = gsl_ran_flat(rng, -2.0, 2.0);
            }
        }
        
        for (int p = 1; p <= optimization_steps; p++)
        {
            sim_t result = simulate(
                alpha,
                delta,
                statistical_inefficiency,
                equilibration_steps,
                production_steps,
                positions,
                energies,
                derivatives,
                rng);

            // Scaling factor (Eq. 9 in the assignment or Eq. 40 in the QS lecture notes).
            double gamma = pow(p, -betas[b]);

            double standard_error = sqrt(result.mean_variance);

            // Save results for the current alpha.
            double row[] = {
                betas[b],
                p,
                alpha,
                result.mean_energy,
                result.mean_variance,
                standard_error,
                result.energy_gradient,
                gamma
            };

            write_csv_row(file, row, 8);

            // Damped steepest descent (Eq. 8 in the assignment or Eq. 39 in the QS lecture notes).
            alpha -= gamma * result.energy_gradient;

            if (!isfinite(alpha) || alpha <= 0.0)
            {
                fprintf(stderr, "Invalid alpha at iteration %d for beta = %.1f\n", p, betas[b]);
                break;
            }
        }

        // Evaluation
        double mean_energy_sum = 0.0;
        double mean_variance_sum = 0.0;

        for (int run = 0; run < independent_runs; run++)
        {
            // Initialize new electron coordinates.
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
                derivatives,
                rng);

            mean_energy_sum += result.mean_energy;
            mean_variance_sum += result.mean_variance;
        }

        // Calculate the mean energy and its standard error for this alpha.
        double mean_energy = mean_energy_sum / independent_runs;

        // Could be simplified to sqrt(mean_variance_sum) / independent_runs.
        double mean_variance = mean_variance_sum / (independent_runs * independent_runs);
        double standard_error = sqrt(mean_variance);

        printf("Beta = %.1f, Final alpha = %.6f, Energy = %.8f +/- %.8f a.u.\n",
            betas[b],
            alpha,
            mean_energy,
            standard_error);
    }

    free(energies);
    free(derivatives);
    gsl_rng_free(rng);
    fclose(file);
}