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

void task1() {
  // Comparison result
  write_reference_curves_csv("H2reference_curvesZ2.0.csv", 5.0, 501, 2.0);
  write_reference_curves_csv("H2reference_curvesZ27.csv", 5.0, 501, 27.0 / 16.0);
}