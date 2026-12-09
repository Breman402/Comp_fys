#include <math.h>

#include "H2_tools.h"

double electron_angle_cosine(const double positions[ATOM_ELECTRONS][3]) {
  const double* r1 = positions[0];
  const double* r2 = positions[1];

  double dot = 0.0;
  double r1_squared = 0.0;
  double r2_squared = 0.0;

  for (int i = 0; i < 3; i++) {
    dot += r1[i] * r2[i];
    r1_squared += r1[i] * r1[i];
    r2_squared += r2[i] * r2[i];
  }

  if (r1_squared == 0.0 || r2_squared == 0.0) {
    return NAN;  // The angle is undefined if an electron is at the nucleus.
  }

  double cosine = dot / (sqrt(r1_squared) * sqrt(r2_squared));
  return fmax(-1.0, fmin(1.0, cosine));  // Guard against roundoff.
}