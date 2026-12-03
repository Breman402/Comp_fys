#include <string.h>
#include <gsl/gsl_rng.h>
#include <gsl/gsl_randist.h>
#include <math.h>
// #include "attempt.h"

#define PI 3.141592653589


typedef struct {
    double position;
    double velocity; 
} result_t;


/* **********************************************
 *
 * Perform one step of the BD3 algorithm and
 * store the positions and velocities in result
 *
 * Parameters
 * ----------
 *  initial_position  - the initial position of the 
 *                      particle
 *  initial_veclotity - the initial velocity of the 
 *                      particle
 *  w0                - the angular frequency of the
 *                      optical trap
 *  dt                - the timestep
 *  eta               - 1 / relaxation time
 *  kB                - Boltzmann constant
 *  mass              - mass of particle
 *  T                 - The temperature
 *  k                 - GSL random number generator object
 *
 * Returns
 * -------
 *  Struct with the result
 *
 * **********************************************/
result_t BD3(double initial_position, double initial_velocity, double w0, double dt, double eta, double kB, double mass, double T, gsl_rng *k)
{
    result_t result;

    // Calculate the damping coefficient and thermal velocity.
    const double c0 = exp(-eta * dt);
    const double vth = sqrt(kB * T / mass);

    // Two independent Gaussian random numbers.
    const double G1 = gsl_ran_gaussian(k, 1.0);
    const double G2 = gsl_ran_gaussian(k, 1.0);    

    // Inital acceleration
    const double a0 = -w0 * w0 * initial_position;

    // Step 1: intermediate velocity
    const double v_tilde = 0.5 * a0 * dt + sqrt(c0) * initial_velocity + vth * sqrt(1.0 - c0) * G1;

    // Step 2: Calculate the new position
    result.position = initial_position + v_tilde * dt;

    // Step 3: Calculate the new acceleration
    const double a = -w0 * w0 * result.position;

    // step 4: Calculate the new velocity
    result.velocity = 0.5 * sqrt(c0) * a * dt + sqrt(c0) * v_tilde + vth * sqrt(1.0 - c0) * G2;
    
    return result;
}

int main(int argc, char* argv[])
{
    // Parameters
    const double w0 = 2.0 * PI * 3.1; // rad/ms
    const double dt = 0.001;           // ms
    const double eta = 1.0 / 0.1;      // 1/ms
    const double kB = 1.380649e-23 * (1e12 * 1e9) / 1e6; // um^2 ug/(ms^2 K)
    const double mass = 2.65 * (4.0 / 3.0) * PI * pow(2.79 / 2.0, 3); // ug
    const double T = 297.0;            // K

    // Initialize GSL random number generator
    gsl_rng_env_setup();
    gsl_rng *k = gsl_rng_alloc(gsl_rng_default);

    // Initial conditions
    double initial_position = 0.0;
    double initial_velocity = 0.0;

    // Perform one step of the BD3 algorithm
    result_t result = BD3(initial_position, initial_velocity, w0, dt, eta, kB, mass, T, k);

    // Print the results
    printf("New position: %.10f\n", result.position);
    printf("New velocity: %.10f\n", result.velocity);

    // Free GSL random number generator
    gsl_rng_free(k);

    return 0;
}
