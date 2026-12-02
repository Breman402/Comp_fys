#include <errno.h>

#include "md_simulation.h"
#include "tasks.h"

/**
 * Task 2: NVE velocity Verlet from randomly displaced fcc positions with zero
 * initial velocities, no thermostat or barostat, and no equilibration.
 * @param lattice_param The lattice parameter.
 * @param timestep The time step in ps.
 * @return 0 on success, 1 on failure.
 */
int task2(double lattice_param, double timestep) {
  int status = 1;

  const unsigned int steps = (unsigned int)(TASK2_TOTAL_TIME_PS / timestep + 0.5);
  double cell_length = N_CELLS * lattice_param;

  double** positions = create_2D_array(N_ATOMS, 3);
  double** velocities = create_2D_array(N_ATOMS, 3);
  double** forces = create_2D_array(N_ATOMS, 3);

  char path[256];
  FILE* output_file = NULL;

  if (!positions || !velocities || !forces) {
    fprintf(stderr, "Memory allocation failed\n");
    goto cleanup;
  }

  // Reproducible random displacements
  srand(RANDOM_SEED);
  initialize_system(positions, velocities, lattice_param);

  snprintf(path, sizeof(path), TASK2_DIR "/dt_%gps.csv", timestep);
  output_file = fopen(path, "w");
  if (output_file == NULL) {
    perror(path);
    goto cleanup;
  }
  write_csv_header(output_file);

  if (run_simulation(
          output_file,
          NULL,
          positions,
          velocities,
          forces,
          &cell_length,
          timestep,
          steps,
          0.0,
          0,  // Thermostat disabled
          0,  // Barostat disabled
          SOLID_TEMPERATURE_K,
          PRESSURE_BAR * BAR_TO_INTERNAL) != 0) {
    goto cleanup;
  }

  status = 0;

cleanup:
  if (output_file != NULL) {
    fclose(output_file);
  }
  destroy_2D_array(positions);
  destroy_2D_array(velocities);
  destroy_2D_array(forces);
  return status;
}
