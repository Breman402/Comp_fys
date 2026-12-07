#include <math.h>
#include <stdio.h>


#define SILICA_PARTICLE_DENSITY_gcm3 2.65   // g/cm^3
#define SILICA_PARTICLE_DIAMETER_um 2.79    // um
#define BOLTZMANN_CONSTANT_SI 1.380649e-23  // J/K
#define TRAP_FREQUENCY_kHz 3.1              // kHz
#define TEMPERATURE_K 297.0                 // K

int main(void) {
    // Task 1:
    const double silica_density = (SILICA_PARTICLE_DENSITY_gcm3 * 1e6) / 1e12;  // g/cm^3 to ug/um^3
    printf("Task 1: Silica particle density = %.10f ug/um^3\n", silica_density);

    const double particle_volume = (4.0 / 3.0) * M_PI * (SILICA_PARTICLE_DIAMETER_um / 2.0) * (SILICA_PARTICLE_DIAMETER_um / 2.0) * (SILICA_PARTICLE_DIAMETER_um / 2.0);  // um^3
    printf("Task 1: Silica particle volume = %.10f um^3\n", particle_volume);

    const double particle_mass = silica_density * particle_volume;  // ug
    printf("Task 1: Silica particle mass = %.10f ug\n", particle_mass);

    const double boltzmann_constant = BOLTZMANN_CONSTANT_SI * (1e12 * 1e9) / 1e6;
    printf("Task 1: Boltzmann constant = %.10f um^2 ug/(ms^2 K)\n", boltzmann_constant);

    const double angular_frequency = 2.0 * M_PI * TRAP_FREQUENCY_kHz;
    printf("Task 1: Angular frequency = %.10f rad/ms\n", angular_frequency);

    const double thermal_velocity = sqrt(boltzmann_constant * TEMPERATURE_K / particle_mass);
    printf("Task 1: Thermal velocity = %.10f um/ms\n", thermal_velocity);

    return 0;
}