
#include "tasks.h"
#include "simulation.h"

#define T_EQ 773.15
#define P_EQ (1.0 * BAR_TO_INTERNAL)

#define timeStep 0.001 // ps

#define EQUILIBRATION_TIME 10.0 // ps
#define PRODUCTION_TIME 10.0    // ps

#define EQUILIBRATION_STEPS ((unsigned int)(EQUILIBRATION_TIME / timeStep))
#define PRODUCTION_STEPS ((unsigned int)(PRODUCTION_TIME / timeStep))

int task3(void)
{
    int status = 1;

    double cell_length = N_CELLS * EQUILIBRIUM_LATTICE_PARAMETER;

    double **positions = create_2D_array(N_ATOMS, 3);
    double **velocities = create_2D_array(N_ATOMS, 3);
    double **forces = create_2D_array(N_ATOMS, 3);

    FILE *equilibration_file = NULL;
    FILE *production_file = NULL;
    FILE *trajectory_file = NULL;

    if (!positions || !velocities || !forces) {
        fprintf(stderr, "Memory allocation failed\n");
        goto cleanup;
    }

    // Reproducible random displacements
    srand(42);

    initialize_system(
        positions,
        velocities,
        EQUILIBRIUM_LATTICE_PARAMETER
    );

    /*
     * EQUILIBRATION
     */

    equilibration_file = fopen(TASK3_DIR "/equ.csv", "w");

    if (equilibration_file == NULL) {
        goto cleanup;
    }

    write_csv_header(equilibration_file);

    if (run_simulation(
        equilibration_file,
        NULL, // No trajectory output during equilibration
        positions,
        velocities,
        forces,
        &cell_length,
        timeStep,
        EQUILIBRATION_STEPS,
        0.0,
        1, // Thermostat enabled
        1, // Barostat enabled
        T_EQ,
        P_EQ
    ) != 0) {
        goto cleanup;
    }

    printf(
        "Equilibrated lattice parameter: %.8f Å\n",
        cell_length / N_CELLS
    );

    /*
     * CONSTANT
     */

    production_file = fopen(TASK3_DIR "/prod.csv", "w");
    trajectory_file = fopen(TASK3_DIR "/prod.xyz", "w");

    if (production_file == NULL || trajectory_file == NULL) {
        fprintf(stderr, "Failed to open production files\n");
        goto cleanup;
    }

    write_csv_header(production_file);

    if (run_simulation(
        production_file,
        trajectory_file, // Save atomic trajectories during NVE
        positions,
        velocities,
        forces,
        &cell_length,
        timeStep,
        PRODUCTION_STEPS,
        EQUILIBRATION_STEPS * timeStep,
        0, // Thermostat disabled
        0, // Barostat disabled
        T_EQ,
        P_EQ
    ) != 0) {
        goto cleanup;
    }

    status = 0;

cleanup:

    if (equilibration_file != NULL) {
        fclose(equilibration_file);
    }

    if (production_file != NULL) {
        fclose(production_file);
    }

    if (trajectory_file != NULL) {
        fclose(trajectory_file);
    }

    destroy_2D_array(positions);
    destroy_2D_array(velocities);
    destroy_2D_array(forces);

    return status;
}
