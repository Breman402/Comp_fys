
#include "tasks.h"
#include "md_simulation.h"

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
    srand(RANDOM_SEED);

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
        MD_TIMESTEP_PS,
        EQUILIBRATION_STEPS,
        0.0,
        1, // Thermostat enabled
        1, // Barostat enabled
        SOLID_TEMPERATURE_K,
        PRESSURE_INTERNAL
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
        MD_TIMESTEP_PS,
        PRODUCTION_STEPS,
        EQUILIBRATION_STEPS * MD_TIMESTEP_PS,
        0, // Thermostat disabled
        0, // Barostat disabled
        SOLID_TEMPERATURE_K,
        PRESSURE_INTERNAL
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
