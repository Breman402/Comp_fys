#include "H2_tasks.h"
#include "H2_tools.h"

static void write_local_energy_csv(const char* filename, double alpha,
                                   double delta, int num_steps,
                                   double positions[ATOM_ELECTRONS][3],
                                   gsl_rng* rng) {
  FILE* file = fopen(filename, "w");
  if (file == NULL) {
    perror(filename);
    return;
  }

  fputs("step,local_energy_au\n", file);

  for (int step = 0; step <= num_steps && !ferror(file); step++) {
    // Record the initial configuration at step zero.
    if (step > 0) {
      metropolis_step(positions, alpha, delta, rng);
    }

    // Calculate distances from the nucleus.
    double r1 = hypot(hypot(positions[0][0], positions[0][1]),
                      positions[0][2]);

    double r2 = hypot(hypot(positions[1][0], positions[1][1]),
                      positions[1][2]);

    // Calculate angular correlation and local energy.
    double cos_theta = electron_angle_cosine(positions);
    double energy = local_energy(r1, r2, cos_theta, alpha);

    double row[] = {step, energy};
    write_csv_row(file, row, 2);
  }

  int write_failed = ferror(file);
  if (fclose(file) != 0 || write_failed) {
    fprintf(stderr, "Could not finish writing %s\n", filename);
  }
}

void task2(void) {
  const double alpha = 0.1;
  const double delta = 0.7;
  const int num_steps = 1000000;

  // Initialize the random number generator.
  gsl_rng* rng = gsl_rng_alloc(gsl_rng_default);
  if (rng == NULL) {
    fprintf(stderr, "Could not allocate the random number generator.\n");
    return;
  }

  // Generate independent simulations for ensemble averaging.
  const int num_runs = 100;
  const int ensemble_steps = 1000;

  for (int run = 0; run < num_runs; run++) {
    // Reset the initial configuration for each simulation with an unlikely
    // configuration.
    double initial_positions[ATOM_ELECTRONS][3] = {
        {5.0, 0.0, 0.0},
        {-5.0, 0.0, 0.0}};

    char filename[64];
    snprintf(filename, sizeof(filename),
             "H2_task2_run_%03d.csv", run);

    write_local_energy_csv(filename, alpha, delta,
                           ensemble_steps, initial_positions, rng);
  }

  gsl_rng_free(rng);
}