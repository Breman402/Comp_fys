#pragma once

#include <gsl/gsl_rng.h>
#include <gsl/gsl_randist.h>
#include <gsl/gsl_statistics_double.h>
#include <math.h>
#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>

#include "H2_config.h"

typedef struct
{
    double mean_energy;     // Estimated mean energy of run j.
    double mean_variance;   // Estimated variance of the mean energy of run j.
    double energy_gradient;
} sim_t;

bool metropolis_step(double positions[ATOM_ELECTRONS][3], const double alpha,
                     const double delta, gsl_rng *rng);

double electron_angle_cosine(const double positions[ATOM_ELECTRONS][3]);

double log_wavefunction_derivative(double r12, double alpha);

double local_energy(double r1, double r2, double cos_theta, double alpha);

double autocorrelation(const double *values, int num_samples, int lag,
                       double mean, double variance);

void write_csv_row(FILE *file, const double values[], size_t num_columns);

double block_averaging(const double *values, int num_samples, int block_size,
                       double variance, double *block_averages);