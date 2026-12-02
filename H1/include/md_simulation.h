#pragma once

#include <stdio.h>

#include "config.h"

void initialize_system(
    double** positions,
    double** velocities,
    double lattice_parameter);

void write_csv_header(FILE* output_file);

int run_simulation(
    FILE* output_file,
    FILE* trajectory_file,
    double** positions,
    double** velocities,
    double** forces,
    double* cell_length,
    double timestep,
    unsigned int steps,
    double start_time,
    int thermostat,
    int barostat,
    double target_temperature,
    double target_pressure);
