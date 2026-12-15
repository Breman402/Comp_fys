#pragma once

#include <gsl/gsl_rng.h>
#include <math.h>
#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>

#include "H2_config.h"

bool metropolis_step(double positions[ATOM_ELECTRONS][3], const double alpha,
                     const double delta, gsl_rng *rng);

double electron_angle_cosine(const double positions[ATOM_ELECTRONS][3]);

double local_energy(double r1, double r2, double cos_theta, double alpha);

double autocorrelation(const double *values, int num_samples, int lag,
                       double mean, double variance);

void write_csv_row(FILE *file, const double values[], size_t num_columns);

double calculate_variance(const double *values, int num_samples);

double block_averaging(const double *values, int num_samples, int block_size,
                       double variance, double *block_averages);