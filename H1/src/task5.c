#include <stdio.h>
#include <stdlib.h>

#include "simulation.h"
#include "tasks.h"

// Must match the frequency used when saving XYZ frames in simulation.c.
// A 0.001 ps MD timestep with an XYZ frame every 10 steps gives 0.01 ps.
#define TRAJECTORY_DT_PS 0.01

// Use every tenth frame for lag times and time origins.
// This reduces the cost of the direct algorithm for long trajectories.
#define LAG_STRIDE 10
#define ORIGIN_STRIDE 10

static double* read_xyz_positions(const char* filename, size_t* num_frames) {
  FILE* file = fopen(filename, "r");
  if (!file) {
    perror(filename);
    return NULL;
  }

  double* positions = NULL;
  size_t frames = 0;
  size_t capacity = 0;
  char line[1024];

  while (fgets(line, sizeof(line), file)) {
    int natoms = 0;
    if (sscanf(line, "%d", &natoms) != 1 || natoms != N_ATOMS) {
      fprintf(stderr, "%s: invalid XYZ atom count in frame %zu\n",
              filename, frames);
      goto error;
    }

    // The second XYZ line contains the cell and property metadata.
    if (!fgets(line, sizeof(line), file)) {
      goto error;
    }

    if (frames == capacity) {
      size_t new_capacity = capacity ? capacity * 2 : 256;
      double* resized = realloc(
          positions,
          new_capacity * (size_t)N_ATOMS * 3 * sizeof(double));
      if (!resized) {
        fprintf(stderr, "Could not allocate trajectory memory\n");
        goto error;
      }
      positions = resized;
      capacity = new_capacity;
    }

    for (int atom = 0; atom < N_ATOMS; atom++) {
      char element[16];
      double x, y, z, vx, vy, vz;

      if (!fgets(line, sizeof(line), file) ||
          sscanf(line, "%15s %lf %lf %lf %lf %lf %lf",
                 element, &x, &y, &z, &vx, &vy, &vz) != 7) {
        fprintf(stderr, "%s: invalid atom data in frame %zu\n",
                filename, frames);
        goto error;
      }

      size_t index = ((frames * (size_t)N_ATOMS) + (size_t)atom) * 3;
      positions[index] = x;
      positions[index + 1] = y;
      positions[index + 2] = z;
    }
    frames++;
  }

  fclose(file);
  if (frames < 2) {
    fprintf(stderr, "%s: not enough trajectory frames\n", filename);
    free(positions);
    return NULL;
  }

  *num_frames = frames;
  return positions;

error:
  fclose(file);
  free(positions);
  return NULL;
}

static int calculate_msd(const char* trajectory_file, const char* output_file) {
  size_t num_frames = 0;
  double* positions = read_xyz_positions(trajectory_file, &num_frames);
  if (!positions) return 1;

  FILE* output = fopen(output_file, "w");
  if (!output) {
    perror(output_file);
    free(positions);
    return 1;
  }

  fprintf(output, "time_ps,msd_A2,num_origins\n");

  // Only calculate up to half of the trajectory length, so that
  // each lag still has plenty of available starting times.
  size_t max_lag = (num_frames - 1) / 2;

  for (size_t lag = 0; lag <= max_lag; lag += LAG_STRIDE) {
    double sum_squared_displacements = 0.0;
    size_t num_origins = 0;

    for (size_t origin = 0; origin + lag < num_frames;
         origin += ORIGIN_STRIDE) {
      size_t a = origin * (size_t)N_ATOMS * 3;
      size_t b = (origin + lag) * (size_t)N_ATOMS * 3;

      for (size_t atom = 0; atom < (size_t)N_ATOMS; atom++) {
        size_t offset = atom * 3;
        double dx = positions[b + offset] - positions[a + offset];
        double dy = positions[b + offset + 1] - positions[a + offset + 1];
        double dz = positions[b + offset + 2] - positions[a + offset + 2];

        sum_squared_displacements += dx * dx + dy * dy + dz * dz;
      }
      num_origins++;
    }

    double msd = sum_squared_displacements /
                 ((double)N_ATOMS * (double)num_origins);
    fprintf(output, "%.8f,%.12g,%zu\n",
            lag * TRAJECTORY_DT_PS, msd, num_origins);
  }

  printf("Wrote %s (%zu frames read)\n", output_file, num_frames);
  fclose(output);
  free(positions);
  return 0;
}

int task5(void) {
  if (calculate_msd(TASK3_DIR "/prod.xyz", TASK5_DIR "/solid.csv") != 0)
    return 1;

  if (calculate_msd(TASK4_DIR "/prod.xyz", TASK5_DIR "/liquid.csv") != 0)
    return 1;

  return 0;
}
