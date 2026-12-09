#include <math.h>

#include "H2_tools.h"

double* get_random_coordinate(double positions[ATOM_ELECTRONS][3], gsl_rng* rng) {
  // Return one of the ATOM_ELECTRONS*3 coordinates randomly selected from the positions array

  static double coordinate[3];
  int index = gsl_rng_uniform_int(rng, ATOM_ELECTRONS);
  coordinate[0] = positions[index][0];
  coordinate[1] = positions[index][1];
  coordinate[2] = positions[index][2];

  return coordinate;
}

double* get_random_displacement(const double delta, gsl_rng* rng) {
  // Return a random displacement vector with each component drawn uniformly from [-delta, delta]

  static double displacement[3];
  for (int i = 0; i < 3; i++) {
    displacement[i] = gsl_rng_uniform(rng) * 2 * delta - delta;
  }

  return displacement;
}

double trial_wavefunction(const double positions[ATOM_ELECTRONS][3], double alpha) {
  double exponent = 0.0;

  for (int i = 0; i < ATOM_ELECTRONS; i++) {
    const double* ri = positions[i];

    // Distance from electron i to the nucleus at the origin.
    double r_i = sqrt(ri[0] * ri[0] + ri[1] * ri[1] + ri[2] * ri[2]);
    exponent -= 2.0 * r_i;

    // Include each electron pair once.
    for (int j = i + 1; j < ATOM_ELECTRONS; j++) {
      double dx = ri[0] - positions[j][0];
      double dy = ri[1] - positions[j][1];
      double dz = ri[2] - positions[j][2];
      double r_ij = sqrt(dx * dx + dy * dy + dz * dz);

      exponent += r_ij / (2.0 * (1.0 + alpha * r_ij));
    }
  }

  return exp(exponent);
}

bool metropolis_step(double positions[ATOM_ELECTRONS][3], const double alpha, const double delta, gsl_rng* rng) {
  double* coordinate = get_random_coordinate(positions, rng);
  double* displacement = get_random_displacement(delta, rng);

  // Evaluate the wave function before moving the selected electron.
  double psi_old = trial_wavefunction(positions, alpha);
  double old_coordinate[3];

  for (int i = 0; i < 3; i++) {
    old_coordinate[i] = coordinate[i];
    coordinate[i] += displacement[i];
  }

  // positions now contains the proposed configuration.
  double psi_new = trial_wavefunction(positions, alpha);
  double ratio = psi_new / psi_old;
  double probability_ratio = ratio * ratio;

  // Accept or reject the move based on the Metropolis criterion.
  if (probability_ratio >= 1.0 ||
      gsl_rng_uniform(rng) < probability_ratio) {
    return true;
  }

  // Rejected move: put the electron back where it was.
  for (int i = 0; i < 3; i++) {
    coordinate[i] = old_coordinate[i];
  }

  return false;
}