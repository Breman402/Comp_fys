#pragma once

/*
 * Single place for all H1 parameters.
 *
 * Keep every parameter that the Python analysis also needs as a plain numeric
 * literal (#define NAME 1.23): analysis/plots/common.py parses this file.
 * Times are in ps, lengths in Å, temperatures in K, pressures in bar.
 */

/* ---------- Which tasks to run (1 = run, 0 = skip) ---------- */
#define RUN_TASK_1 1
#define RUN_TASK_2 1
#define RUN_TASK_3 1
#define RUN_TASK_4 1
#define RUN_TASK_5 1
#define RUN_TASK_6 1

/* ---------- System ---------- */
#define N_CELLS 4                                  // Unit cells in each direction
#define N_ATOMS (N_CELLS * N_CELLS * N_CELLS * 4)  // fcc: 4 atoms per cell
#define EQUILIBRIUM_LATTICE_PARAMETER 4.03         // From task 1, used as the starting lattice in tasks 2-4

/* ---------- Units and material (atomic simulation units) ---------- */
#define BAR_TO_INTERNAL (1e5 * 1e-30 / 1.602176634e-19)  // bar -> eV/Å^3
#define AU_FACTOR 9649.0
#define KB_EV_PER_K 8.617333262e-5
#define AL_MASS_AMU 26.9815
#define AL_MASS (AL_MASS_AMU / AU_FACTOR)
#define BULK_MODULUS_GPA 76.0  // Same value for solid and liquid (task 3 text)
#define COMPRESSIBILITY (1.0 / (BULK_MODULUS_GPA * 10000.0 * BAR_TO_INTERNAL))

/* ---------- Shared MD settings (tasks 3-6) ---------- */
#define MD_TIMESTEP_PS 0.001
#define THERMOSTAT_TAU_STEPS 500.0  // tau_T = THERMOSTAT_TAU_STEPS * dt (0.5 ps)
#define BAROSTAT_TAU_STEPS 500.0    // tau_P = BAROSTAT_TAU_STEPS * dt (0.5 ps)
#define PRESSURE_BAR 1.0
#define SOLID_TEMPERATURE_K 773.15   // 500 C (task 3)
#define LIQUID_TEMPERATURE_K 973.15  // 700 C (task 4)
#define MELT_TEMPERATURE_K 1500.0    // Temporary overheating to melt the system (task 4)
#define EQUILIBRATION_TIME_PS 20.0   // NVT/NPT equilibration, same for every run
#define PRODUCTION_TIME_PS 80.0      // NVE production, same for every run
#define RANDOM_SEED 42

/* ---------- Output ---------- */
#define CSV_WRITE_INTERVAL 1  // Write a csv row every this many MD steps (last step always written)
#define TRAJECTORY_STRIDE 10  // Save an XYZ frame every this many MD steps during NVE

/* ---------- Task 1: energy vs lattice constant ---------- */
#define LATTICE_START 3.9
#define LATTICE_END 4.08
#define LATTICE_STEP_SIZE 0.001

/* ---------- Task 2: velocity Verlet and time step ---------- */
#define RANDOM_DISPLACEMENT_FACTOR 0.065  // Uniform random displacement of +-6.5% of the lattice constant (tasks 2-4)
#define TASK2_TOTAL_TIME_PS 5.0
#define TASK2_TIMESTEPS_PS {0.001, 0.01, 0.05, 0.1}  // One run per time step

/* ---------- Task 3: solid (equilibration + production as above) ---------- */

/* ---------- Task 4: liquid ---------- */
#define TASK4_MELT_TIME_PS 20.0  // Extra heating stage before the equilibration

/* ---------- Task 5: mean squared displacement (uses the task 3 and task 4 production runs) ---------- */
#define TASK5_LAG_STRIDE 10     // In trajectory frames
#define TASK5_ORIGIN_STRIDE 10  // In trajectory frames

/* ---------- Task 6/7: velocity correlation function and spectrum ---------- */
#define TASK6_CHUNK_SIZE 2000  // Trajectory frames per chunk
#define TASK6_MAX_LAG 500      // Trajectory frames
