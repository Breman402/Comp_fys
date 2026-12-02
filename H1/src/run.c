#include "tasks.h"

#define RUN_TASK_1 0
#define RUN_TASK_2 0
#define RUN_TASK_3 0
#define RUN_TASK_4 1

int run(int argc, char* argv[]) {
  
  
  if (RUN_TASK_1 && task1(LATTICE_START, LATTICE_END, LATTICE_STEP_SIZE) != 0) {
    fprintf(stderr, "Error occurred while running task1\n");
    return 1;
  } else {
    fprintf(stdout, "Task1 completed successfully\n");
  }

  fprintf(stdout, "Starting task2 with equilibrium lattice parameter %.3f\n", EQUILIBRIUM_LATTICE_PARAMETER);
  if (RUN_TASK_2 && task2(EQUILIBRIUM_LATTICE_PARAMETER) != 0) {
    fprintf(stderr, "Error occurred while running task2\n");
    return 1;
  }

  fprintf(stdout, "Starting task3\n");
  if (RUN_TASK_3 && task3() != 0) {
    fprintf(stderr, "Error occurred while running task3\n");
    return 1;
  }

  fprintf(stdout, "Starting task4\n");
  if (RUN_TASK_4 && task4() != 0) {
    fprintf(stderr, "Error occurred while running task4\n");
    return 1;
  }

  return 0;
}
