
#include "md_simulation.h"
#include "tasks.h"

int task4(void) {
  int status = 1;

  double cell_length = N_CELLS * EQUILIBRIUM_LATTICE_PARAMETER;

  double** positions = create_2D_array(N_ATOMS, 3);
  double** velocities = create_2D_array(N_ATOMS, 3);
  double** forces = create_2D_array(N_ATOMS, 3);

  FILE* output_file = NULL;
  FILE* trajectory_file = NULL;

  if (!positions || !velocities || !forces) {
    fprintf(stderr, "Memory allocation failed\n");
    goto cleanup;
  }

  // Reproducible random displacements
  srand(RANDOM_SEED);

  initialize_system(
      positions,
      velocities,
      EQUILIBRIUM_LATTICE_PARAMETER);

  /*
   * MELTING
   */

  output_file = fopen(TASK4_DIR "/melt.csv", "w");

  if (output_file == NULL) {
    perror("Failed to open melting CSV");
    goto cleanup;
  }

  write_csv_header(output_file);

  if (run_simulation(
          output_file,
          NULL,  // No trajectory output during melting
          positions,
          velocities,
          forces,
          &cell_length,
          MD_TIMESTEP_PS,
          MELTING_STEPS,
          0.0,
          1,  // Thermostat enabled
          1,  // Barostat enabled
          MELT_TEMPERATURE_K,
          PRESSURE_INTERNAL) != 0) {
    goto cleanup;
  }

  fclose(output_file);
  output_file = NULL;

  /*
   * EQUILIBRATION
   */

  output_file = fopen(TASK4_DIR "/equ.csv", "w");

  if (output_file == NULL) {
    perror("Failed to open equilibration CSV");
    goto cleanup;
  }

  write_csv_header(output_file);

  if (run_simulation(
          output_file,
          NULL,  // No trajectory output during equilibration
          positions,
          velocities,
          forces,
          &cell_length,
          MD_TIMESTEP_PS,
          EQUILIBRATION_STEPS,
          TASK4_MELT_TIME_PS,
          1,  // Thermostat enabled
          1,  // Barostat enabled
          LIQUID_TEMPERATURE_K,
          PRESSURE_INTERNAL) != 0) {
    goto cleanup;
  }

  fclose(output_file);
  output_file = NULL;

  printf(
      "Equilibrated liquid lattice parameter: %.8f Å\n",
      cell_length / N_CELLS);

  /*
   * PRODUCTION
   */

  output_file = fopen(TASK4_DIR "/prod.csv", "w");
  trajectory_file = fopen(TASK4_DIR "/prod.xyz", "w");

  if (output_file == NULL || trajectory_file == NULL) {
    fprintf(stderr, "Failed to open production files\n");
    goto cleanup;
  }

  write_csv_header(output_file);

  if (run_simulation(
          output_file,
          trajectory_file,  // Save trajectories during NVE
          positions,
          velocities,
          forces,
          &cell_length,
          MD_TIMESTEP_PS,
          PRODUCTION_STEPS,
          TASK4_MELT_TIME_PS + EQUILIBRATION_TIME_PS,
          0,  // Thermostat disabled
          0,  // Barostat disabled
          LIQUID_TEMPERATURE_K,
          PRESSURE_INTERNAL) != 0) {
    goto cleanup;
  }

  status = 0;

cleanup:

  if (output_file != NULL) {
    fclose(output_file);
  }

  if (trajectory_file != NULL) {
    fclose(trajectory_file);
  }

  destroy_2D_array(positions);
  destroy_2D_array(velocities);
  destroy_2D_array(forces);

  return status;
}
