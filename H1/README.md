# FKA121/FIM540 Computational Physics 2022

## C programs for HOMEWORK H1

Three C functions are provided:

- `potential.c`: Contains functions that calculates the energy, forces, and
  virial using an Neuroevolution potential (NEP) for aluminum.
- `lattice.c`: Contains a function that generates the positions of atoms in a
  fcc lattice.
- `run.c`: You should write your MD program in this file.
  This makes it possible to test 100% of your code.
  Since you can't have two main functions in one program.
- `tools.c`: Add your library from C4 here (and the corresponding header file
  under include).

The instruction on how to use the functions in lattice.c and potential.c is
in the corresponding header files.

## Directory layout

```
H1/
├── makefile
├── H1                  executable (created by `make`)
├── data/nep.txt        NEP parameters (input)
├── include/, src/      headers and C sources (src/nepc/ is the NEP code)
├── unit-test/          unit tests
├── build/              compiler output: obj/, obj_nep/, obj_test/, lib/ (ignored)
├── results/task1..6/   raw simulation output, CSV/XYZ (ignored)
└── analysis/
    ├── plots/          Python plotting scripts (+ common.py with shared paths)
    └── figures/task1..6/  generated PDF figures (committed)
```

Run `make` to compile, then `./H1` from this directory. All parameters
(which tasks run, time step, temperatures, durations, task 2 time steps,
analysis settings) are set in
`include/config.h`; the Python scripts read the numeric ones from there.
Output paths are defined in `include/paths.h`. Every run uses the same
equilibration (20 ps) and production (80 ps) times from `config.h`; task 4 adds a 20 ps melt.
Run `make plots` to regenerate all figures from `results/`.
`make clean` removes `build/` and the binary; `make distclean` also removes `results/`.

Additionally `data/nep.txt` is provided, which defines the parameters
for the NEP (don't touch this file) and `src/nepc/` where the code for the NEP
is implemented (we don't recommend touching this either).

## Unit testing

You have the possibility to unit test your code. Write your unit tests in
`unit-test/src/` and do `make test && ./run-test`.
