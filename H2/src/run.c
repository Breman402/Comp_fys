#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#include "H2_tasks.h"
#include "H2_tools.h"

int run(int argc, char* argv[]) {
  // Write your code here
  // This makes it possible to test
  // 100% of you code

  printf("Running H2 Task 1 simulation... \n");
  if (TASK1) {
    task1();
  }

  printf("Running H2 Task 2 simulation... \n");
  if (TASK2) {
    task2();
  }

  return 0;
}
