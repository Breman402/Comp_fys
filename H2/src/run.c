#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#include "H2_tasks.h"
#include "H2_tools.h"

int run(int argc, char* argv[]) {
  printf("Running H2 Task 1 simulation... \n");
  if (TASK1) {
    task1();
  }

  printf("Running H2 Task 2 simulation... \n");
  if (TASK2) {
    task2();
  }

  printf("Running H2 Task 3 simulation... \n");
  if (TASK3) {
    task3();
  }

  printf("Running H2 Task 4 simulation... \n");
  if (TASK4) {
    task4();
  }

  printf("Running H2 Task 5 simulation... \n");
  if (TASK5) {
    task5();
  }

  return 0;
}
