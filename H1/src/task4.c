
#include "simulation.h"
#include "tasks.h"

// Target temperatures (K)
#define T_MELT 1500.0
#define T_EQ 973.15

// Target pressure (1 bar)
#define P_EQ (1.0 * BAR_TO_INTERNAL)

// Simulation timestep (ps)
#define timeStep 0.001

// Simulation durations (ps)
#define MELTING_TIME 20.0
#define EQUILIBRATION_TIME 20.0
#define PRODUCTION_TIME 100.0

#define MELTING_STEPS \
  ((unsigned int)(MELTING_TIME / timeStep))

#define EQUILIBRATION_STEPS \
  ((unsigned int)(EQUILIBRATION_TIME / timeStep))

#define PRODUCTION_STEPS \
  ((unsigned int)(PRODUCTION_TIME / timeStep))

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
  srand(42);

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
          timeStep,
          MELTING_STEPS,
          0.0,
          1,  // Thermostat enabled
          1,  // Barostat enabled
          T_MELT,
          P_EQ) != 0) {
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
          timeStep,
          EQUILIBRATION_STEPS,
          MELTING_TIME,
          1,  // Thermostat enabled
          1,  // Barostat enabled
          T_EQ,
          P_EQ) != 0) {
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
          timeStep,
          PRODUCTION_STEPS,
          MELTING_TIME + EQUILIBRATION_TIME,
          0,  // Thermostat disabled
          0,  // Barostat disabled
          T_EQ,
          P_EQ) != 0) {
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
