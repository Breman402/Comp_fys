#pragma once

#include <gsl/gsl_randist.h>
#include <gsl/gsl_rng.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#include "config.h"
#include "lattice.h"
#include "paths.h"
#include "potential.h"
#include "tools.h"

int task1(const double lattice_start, const double lattice_end, const double lattice_step_size);
int task2(const double lattice_param, const double timestep);
int task3(void);
int task4(void);
int task5(void);
int task6(void);
