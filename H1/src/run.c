#include "tasks.h"

// Macros for running what tasks are found in tasks.h
// E.g
//   #define RUN_TASK_1 0
//   #define RUN_TASK_2 1
//   ...
int run(int argc, char* argv[]) {
  if (RUN_TASK_1) {
    fprintf(stdout, "Starting task1\n");
    if (task1(LATTICE_START, LATTICE_END, LATTICE_STEP_SIZE) != 0) {
      fprintf(stderr, "Error occurred while running task1\n");
      return 1;
    }
  }

  if (RUN_TASK_2) {
    fprintf(stdout, "Starting task2 with equilibrium lattice parameter %.3f\n", EQUILIBRIUM_LATTICE_PARAMETER);
    if (task2(EQUILIBRIUM_LATTICE_PARAMETER) != 0) {
      fprintf(stderr, "Error occurred while running task2\n");
      return 1;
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
