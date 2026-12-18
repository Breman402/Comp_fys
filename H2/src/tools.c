#include "H2_tools.h"

double electron_angle_cosine(const double positions[ATOM_ELECTRONS][3])
{
    const double *r1 = positions[0];
    const double *r2 = positions[1];

    double dot = 0.0;
    double r1_squared = 0.0;
    double r2_squared = 0.0;

    for (int i = 0; i < 3; i++)
    {
        dot += r1[i] * r2[i];
        r1_squared += r1[i] * r1[i];
        r2_squared += r2[i] * r2[i];
    }

    if (r1_squared == 0.0 || r2_squared == 0.0)
    {
        return NAN; // The angle is undefined if an electron is at the nucleus.
    }

    double cosine = dot / (sqrt(r1_squared) * sqrt(r2_squared));
    return fmax(-1.0, fmin(1.0, cosine)); // Guard against roundoff.
}

double log_wavefunction_derivative(double r12, double alpha)
{   
    double denominator = 1.0 + alpha * r12;

    return -r12 * r12 / (2.0 * denominator * denominator);
}

double local_energy(double r1, double r2, double cos_theta, double alpha)
{
    // Distance between the two electrons
    double r12 = sqrt(r1 * r1 + r2 * r2 - 2.0 * r1 * r2 * cos_theta);

    double q = 1.0 + alpha * r12;

    // Local energy according to Eq. 7 in the assignment 
    return -4.0 + (r1 + r2) * (1.0 - cos_theta) / (r12 * q * q) -
           1.0 / (r12 * q * q * q) - 1.0 / (4.0 * q * q * q * q) + 1.0 / r12;
}

double autocorrelation(const double *values, int num_samples, int lag,
                       double mean, double variance)
{
    double correlation = 0.0;

    for (int i = 0; i < num_samples - lag; i++)
    {   
        // In a stationary system:
        // <f_i * f_{i+lag}> - <f>^2 = <(f_i - <f>)(f_{i+lag} - <f>)>
        correlation += (values[i] - mean) * (values[i + lag] - mean);
    }

    // Autocorrelation (Eq. 74 in Wahnström's notes)
    return correlation / ((num_samples - lag) * variance);
}

double block_averaging(const double *values, int num_samples, int block_size,
                       double variance, double *block_averages)
{
    int num_blocks = num_samples / block_size;

    // Calculate the mean of each complete block.
    for (int j = 0; j < num_blocks; j++)
    {
        const double *block_start = values + j * block_size;

        block_averages[j] = gsl_stats_mean(block_start, 1, block_size);
    }

    // Calculate the variance of the block averages.
    double block_variance = gsl_stats_variance_with_fixed_mean(
        block_averages, 1, num_blocks, gsl_stats_mean(block_averages, 1, num_blocks)
    );

    // Statistical inefficiency according to Eq. 78 in Wahnström's notes.
    return block_size * block_variance / variance;
}

void write_csv_row(FILE *file, const double values[], size_t num_columns)
{
    for (size_t i = 0; i < num_columns; i++)
    {
        if (i > 0)
        {
            fputc(',', file);
        }
        fprintf(file, "%.12g", values[i]);
    }
    fputc('\n', file);
}