#include "H2_tasks.h"
#include "H2_tools.h"

static double radial_density(double r, double z) {
  return 4.0 * z * z * z * r * r * exp(-2.0 * z * r);
}

void write_csv_row(FILE* file, const double values[], size_t num_columns) {
  for (size_t i = 0; i < num_columns; i++) {
    if (i > 0) {
      fputc(',', file);
    }
    fprintf(file, "%.12g", values[i]);
  }
  fputc('\n', file);
}

void write_reference_curves_csv(const char* filename, double r_max, int num_points, double z) {
  if (filename == NULL || !isfinite(r_max) || r_max <= 0.0 ||
      num_points < 2 || !isfinite(z) || z <= 0.0) {
    fprintf(stderr, "Invalid reference curve parameters\n");
    return;
  }

  FILE* file = fopen(filename, "w");
  if (file == NULL) {
    perror(filename);
    return;
  }

  fputs("r_bohr,rho\n", file);

  for (int i = 0; i < num_points && !ferror(file); i++) {
    double r = r_max * ((double)i / (num_points - 1));
    double row[] = {r, radial_density(r, z)};
    write_csv_row(file, row, 2);
  }

  int write_failed = ferror(file);
  if (fclose(file) != 0 || write_failed) {
    fprintf(stderr, "Could not finish writing %s\n", filename);
  }
}

static void write_acceptance_csv(const char* filename, double alpha,
                                 double delta_start, double delta_step,
                                 int num_delta_values, int num_steps,
                                 gsl_rng* rng) {
  if (num_delta_values < 1 || num_steps < 1 ||
      delta_start <= 0.0 || delta_step <= 0.0) {
    fprintf(stderr, "Invalid parameters for the delta sweep.\n");
    return;
  }

  FILE* file = fopen(filename, "w");
  if (file == NULL) {
    perror(filename);
    return;
  }

  fputs("delta,total_steps,accepted_steps,acceptance_percent\n", file);

  for (int i = 0; i < num_delta_values && !ferror(file); i++) {
    double delta = delta_start + i * delta_step;
    int accepted_steps = 0;

    // Start each delta from the same electron positions.
    double positions[ATOM_ELECTRONS][3] = {
        {1.0, 0.0, 0.0},
        {-1.0, 0.0, 0.0}};

    for (int step = 0; step < num_steps; step++) {
      if (metropolis_step(positions, alpha, delta, rng)) {
        accepted_steps++;
      }
    }

    double acceptance_percent = 100.0 * accepted_steps / num_steps;
    double row[] = {delta, num_steps, accepted_steps, acceptance_percent};
    write_csv_row(file, row, 4);
  }

  int write_failed = ferror(file);
  if (fclose(file) != 0 || write_failed) {
    fprintf(stderr, "Could not finish writing %s\n", filename);
  }
}

static void write_samples_csv(const char* filename, double alpha, double delta,
                              int num_equilibration_steps, int num_samples,
                              gsl_rng* rng) {
  FILE* file = fopen(filename, "w");
  if (file == NULL) {
    perror(filename);
    return;
  }

  double positions[ATOM_ELECTRONS][3] = {
      {1.0, 0.0, 0.0},
      {-1.0, 0.0, 0.0}};

  // Let the chain move away from its starting configuration.
  for (int step = 0; step < num_equilibration_steps; step++) {
    metropolis_step(positions, alpha, delta, rng);
  }

  fputs("r1_bohr,r2_bohr,cos_theta\n", file);

  double total_energy = 0.0;

  for (int step = 0; step < num_samples && !ferror(file); step++) {
    metropolis_step(positions, alpha, delta, rng);

    // hypot is hypotenuse, which computes sqrt(x^2 + y^2)
    double r1 = hypot(hypot(positions[0][0], positions[0][1]), positions[0][2]);
    double r2 = hypot(hypot(positions[1][0], positions[1][1]), positions[1][2]);
    double cos_theta = electron_angle_cosine(positions);

    double energy = local_energy(r1, r2, cos_theta, alpha);
    total_energy += energy;

    double row[] = {r1, r2, cos_theta, energy};
    write_csv_row(file, row, 4);
  }

  printf("Estimated ground state energy: %.8f a.u.\n", total_energy / num_samples);

  int write_failed = ferror(file);
  if (fclose(file) != 0 || write_failed) {
    fprintf(stderr, "Could not finish writing %s\n", filename);
  }
}

void task1(void) {
  write_reference_curves_csv("H2reference_curvesZ2.0.csv", 5.0, 501, 2.0);
  write_reference_curves_csv("H2reference_curvesZ27.csv", 5.0, 501, 27.0 / 16.0);

  const double alpha = 0.1;
  const double delta_start = 0.1;
  const double delta_step = 0.1;    // Increase delta by this much each run
  const int num_delta_values = 35;  // Test 0.1, 0.2, ..., 1.5
  const int num_steps = 10000;      // Metropolis attempts per delta

  gsl_rng* rng = gsl_rng_alloc(gsl_rng_default);
  if (rng == NULL) {
    fprintf(stderr, "Could not allocate the random number generator.\n");
    return;
  }

  write_acceptance_csv("H2_task1_acceptance.csv", alpha, delta_start,
                       delta_step, num_delta_values, num_steps, rng);

  // After looking at the results delta = 0.7 seems to be the best choice.
  const double best_delta = 0.7;

  const int num_equilibration_steps = 10000;
  const int num_samples = 500000;

  write_samples_csv("H2_task1_samples.csv", alpha, best_delta,
                    num_equilibration_steps, num_samples, rng);

  gsl_rng_free(rng);
}