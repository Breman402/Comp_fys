#include <errno.h>
#include <sys/stat.h>

#include "tasks.h"

static int make_results_dirs(void) {
  const char* dirs[] = {RESULTS_DIR, TASK1_DIR, TASK2_DIR, TASK3_DIR, TASK4_DIR, TASK5_DIR, TASK6_DIR};
  for (size_t i = 0; i < sizeof(dirs) / sizeof(dirs[0]); i++) {
#ifdef _WIN32
    if (mkdir(dirs[i]) != 0 && errno != EEXIST) {
#else
    if (mkdir(dirs[i], 0755) != 0 && errno != EEXIST) {
#endif
      perror(dirs[i]);
      return 1;
    }
  }
  return 0;
}

// Which tasks run, and with what parameters, is set in config.h.
int run(int argc, char* argv[]) {
  if (make_results_dirs() != 0) return 1;

  if (RUN_TASK_1) {
    fprintf(stdout, "Starting task1\n");
    if (task1(LATTICE_START, LATTICE_END, LATTICE_STEP_SIZE) != 0) {
      fprintf(stderr, "Error occurred while running task1\n");
      return 1;
    }
  }

  if (RUN_TASK_2) {
    const double timesteps[] = TASK2_TIMESTEPS_PS;
    for (size_t i = 0; i < sizeof(timesteps) / sizeof(timesteps[0]); i++) {
      fprintf(stdout, "Starting task2 with dt = %g ps\n", timesteps[i]);
      if (task2(EQUILIBRIUM_LATTICE_PARAMETER, timesteps[i]) != 0) {
        fprintf(stderr, "Error occurred while running task2\n");
        return 1;
      }
    }
  }

  if (RUN_TASK_3) {
    fprintf(stdout, "Starting task3\n");
    if (task3() != 0) {
      fprintf(stderr, "Error occurred while running task3\n");
      return 1;
    }
  }

  if (RUN_TASK_4) {
    fprintf(stdout, "Starting task4\n");
    if (task4() != 0) {
      fprintf(stderr, "Error occurred while running task4\n");
      return 1;
    }
  }

  if (RUN_TASK_5) {
    fprintf(stdout, "Starting task5\n");
    if (task5() != 0) {
      fprintf(stderr, "Error occurred while running task5\n");
      return 1;
    }
  }

  if (RUN_TASK_6) {
    fprintf(stdout, "Starting task6\n");
    if (task6() != 0) {
      fprintf(stderr, "Error occurred while running task6\n");
      return 1;
    }
  }

  return 0;
}
