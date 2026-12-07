#include <string.h>
#include <stdio.h>
#include <stdlib.h>
#include <gsl/gsl_rng.h>
#include <gsl/gsl_randist.h>
#include <math.h>

#define SILICA_PARTICLE_DENSITY_gcm3 2.65   // g/cm^3
#define SILICA_PARTICLE_DIAMETER_um 2.79    // um
#define BOLTZMANN_CONSTANT_SI 1.380649e-23  // J/K
#define TRAP_FREQUENCY_kHz 3.1              // kHz
#define TEMPERATURE_K 297.0                 // K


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

void run_sim(double w0, double dt, double tau, double kB, double mass, double T, gsl_rng *k, const char *filename) {
    // Parameters
    const double eta =  1.0 / tau;

    const double equilibrium_time = 5.0 * tau; // several relaxation times; ms
    const double simulation_time = 1000.0; // ms

    const int equilibration_steps = (int)ceil(equilibrium_time / dt);
    const int simulation_steps = (int)(simulation_time / dt);

    // Inital conditions
    result_t state;
    state.position = 0.0;
    state.velocity = 0.0;

    // Equilibrium phase
    for (int i = 0; i < equilibration_steps; i++)
    {   
        // State is not saved during equilibration
        state = BD3(state.position, state.velocity, w0, dt, eta, kB, mass, T, k);
    }

    // Open or create csv file
    FILE *file = fopen(filename, "w");
    if (file == NULL) {
        perror(filename);
        exit(EXIT_FAILURE);
    }

    fprintf(file, "Time_ms,Position_um,Velocity_um_per_ms\n");

    // Production phase
    for (int i = 0; i < simulation_steps; i++)
    {
        double time = i * dt;

        // State is saved during the production phase (to simulation_time - dt)
        fprintf(file, "%.6f,%.6f,%.6f\n", time, state.position, state.velocity);

        state = BD3(state.position, state.velocity, w0, dt, eta, kB, mass, T, k);
    }

    fclose(file);
}


int main(void)
{
    // From task 1:
    const double silica_density = (SILICA_PARTICLE_DENSITY_gcm3 * 1e6) / 1e12;  // g/cm^3 to ug/um^3
    const double particle_volume = (4.0 / 3.0) * M_PI * (SILICA_PARTICLE_DIAMETER_um / 2.0) * (SILICA_PARTICLE_DIAMETER_um / 2.0) * (SILICA_PARTICLE_DIAMETER_um / 2.0);  // um^3
    const double particle_mass = silica_density * particle_volume;  // ug
    const double boltzmann_constant = BOLTZMANN_CONSTANT_SI * (1e12 * 1e9) / 1e6;
    const double angular_frequency = 2.0 * M_PI * TRAP_FREQUENCY_kHz;
    // const double thermal_velocity = sqrt(boltzmann_constant * TEMPERATURE_K / particle_mass);

    // Task 3:

    // Initialise the random number generator.
    gsl_rng_env_setup();
    gsl_rng *k = gsl_rng_alloc(gsl_rng_mt19937);
    gsl_rng_set(k, 42);

    // Relaxation times converted from us to ms.
    const double tau_low = 147.3 / 1000.0;
    const double tau_high = 48.5 / 1000.0;

    // Low pressure, dt = 0.005 ms.
    printf("Running simulation for low pressure, dt = 0.005 ms\n");
    run_sim(angular_frequency, 0.005, tau_low, boltzmann_constant, particle_mass, 297.0, k, "task3_low_005.csv");

    // Low pressure, dt = 0.001 ms.
    printf("Running simulation for low pressure, dt = 0.001 ms\n");
    run_sim(angular_frequency, 0.001, tau_low, boltzmann_constant, particle_mass, 297.0, k, "task3_low_001.csv");

    // High pressure, dt = 0.005 ms.
    printf("Running simulation for high pressure, dt = 0.005 ms\n");
    run_sim(angular_frequency, 0.005, tau_high, boltzmann_constant, particle_mass, 297.0, k, "task3_high_005.csv");

    // High pressure, dt = 0.001 ms.
    printf("Running simulation for high pressure, dt = 0.001 ms\n");
    run_sim(angular_frequency, 0.001, tau_high, boltzmann_constant, particle_mass, 297.0, k, "task3_high_001.csv");

    gsl_rng_free(k);
        return 0;
}
