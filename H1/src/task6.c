#include "simulation.h"
#include "tasks.h"

#include <stdio.h>
#include <stdlib.h>
#include <math.h>

// One XYZ frame is saved every 10 MD steps (0.001 ps each).
#define TRAJECTORY_DT_PS 0.01

// Use the same settings for the direct and FFT algorithms.
#define CHUNK_SIZE 2000
#define MAX_LAG 500 // 5 ps with a sampling interval of 0.01 ps

// Read the velocities of all atoms in one XYZ frame.
// Returns 1 for a complete frame, 0 at EOF and -1 on error.
static int read_xyz_velocity_frame(FILE *file, double *velocities) {
    char line[1024];
    int natoms;

    if (!fgets(line, sizeof(line), file)) {
        return feof(file) && !ferror(file) ? 0 : -1;
    }

    if (sscanf(line, "%d", &natoms) != 1 || natoms != N_ATOMS) {
        return -1;
    }

    // Skip the XYZ metadata line.
    if (!fgets(line, sizeof(line), file)) {
        return -1;
    }

    for (int i = 0; i < N_ATOMS; i++) {
        char element[16];
        double x, y, z, vx, vy, vz;

        if (!fgets(line, sizeof(line), file) ||
            sscanf(line, "%15s %lf %lf %lf %lf %lf %lf",
                   element, &x, &y, &z, &vx, &vy, &vz) != 7 ||
            !isfinite(vx) || !isfinite(vy) || !isfinite(vz)) {
            return -1;
        }

        // Store velocities, not positions.
        velocities[3 * i] = vx;
        velocities[3 * i + 1] = vy;
        velocities[3 * i + 2] = vz;
    }

    return 1;
}

// Calculate the direct VACF for a complete chunk and add it
// to the accumulated results from the previous chunks.
static void calculate_vacf_chunk(const double *velocities, double *vacf) {
    const size_t frame_size = (size_t)N_ATOMS * 3;

    for (size_t lag = 0; lag <= MAX_LAG; lag++) {
        double sum = 0.0;
        size_t num_origins = CHUNK_SIZE - lag;

        // Use every available starting time within this chunk.
        for (size_t origin = 0; origin < num_origins; origin++) {
            const double *a = velocities + origin * frame_size;
            const double *b = velocities + (origin + lag) * frame_size;

            // Sum the velocity dot products of all atoms.
            for (size_t atom = 0; atom < N_ATOMS; atom++) {
                size_t offset = atom * 3;

                sum += a[offset]     * b[offset]
                     + a[offset + 1] * b[offset + 1]
                     + a[offset + 2] * b[offset + 2];
            }
        }

        // Average over atoms and starting times.
        vacf[lag] += sum / ((double)N_ATOMS * num_origins);
    }
}

int task6(void) {
    int status = 1;
    const char *input_name = "H1_task4_prod.xyz";
    const char *output_name = "H1_task6_direct.csv";

    FILE *input = NULL;
    FILE *output = NULL;
    double *velocities = NULL;
    double *vacf = NULL;

    const size_t frame_size = (size_t)N_ATOMS * 3;
    size_t num_chunks = 0;
    size_t frames_in_chunk = 0;

    if (MAX_LAG >= CHUNK_SIZE) {
        fprintf(stderr, "MAX_LAG must be smaller than CHUNK_SIZE\n");
        goto cleanup;
    }

    input = fopen(input_name, "r");
    if (input == NULL) {
        perror(input_name);
        goto cleanup;
    }

    // Only one chunk needs to be stored in memory at a time.
    velocities = malloc(CHUNK_SIZE * frame_size * sizeof(double));
    vacf = calloc(MAX_LAG + 1, sizeof(double));

    if (velocities == NULL || vacf == NULL) {
        fprintf(stderr, "Memory allocation failed\n");
        goto cleanup;
    }

    // Read and process the liquid trajectory one chunk at a time.
    while (1) {
        int result = read_xyz_velocity_frame(
            input, velocities + frames_in_chunk * frame_size);

        if (result == 0) {
            break;
        }
        if (result < 0) {
            fprintf(stderr, "Invalid XYZ frame %zu in %s\n",
                    num_chunks * (size_t)CHUNK_SIZE + frames_in_chunk,
                    input_name);
            goto cleanup;
        }

        frames_in_chunk++;

        if (frames_in_chunk == CHUNK_SIZE) {
            calculate_vacf_chunk(velocities, vacf);
            num_chunks++;
            frames_in_chunk = 0;
            printf("Task 6: processed chunk %zu\n", num_chunks);
        }
    }

    if (num_chunks == 0) {
        fprintf(stderr, "Not enough frames for a complete chunk\n");
        goto cleanup;
    }

    // Only complete, equally sized chunks are used in both methods.
    if (frames_in_chunk > 0) {
        printf("Task 6: ignored %zu remaining frames\n", frames_in_chunk);
    }

    output = fopen(output_name, "w");
    if (output == NULL) {
        perror(output_name);
        goto cleanup;
    }

    fprintf(output, "time_ps,vacf_A2_ps2,num_origins\n");

    // Average the correlation functions obtained from each chunk.
    for (size_t lag = 0; lag <= MAX_LAG; lag++) {
        double time = lag * TRAJECTORY_DT_PS;
        double correlation = vacf[lag] / num_chunks;
        size_t num_origins = num_chunks * (CHUNK_SIZE - lag);

        fprintf(output, "%.8f,%.12g,%zu\n",
                time, correlation, num_origins);
    }

    if (ferror(output)) {
        fprintf(stderr, "Failed to write %s\n", output_name);
        goto cleanup;
    }
    if (fclose(output) != 0) {
        output = NULL;
        perror(output_name);
        goto cleanup;
    }
    output = NULL;

    printf("Number of chunks: %zu\n", num_chunks);
    printf("Initial VACF: %.8f A^2/ps^2\n", vacf[0] / num_chunks);
    printf("Wrote %s\n", output_name);
    status = 0;

cleanup:
    if (input != NULL) {
        fclose(input);
    }
    if (output != NULL) {
        fclose(output);
    }
    free(velocities);
    free(vacf);

    return status;
}
