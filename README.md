# Lennard-Jones Molecular Dynamics in C++

This project is a small three-dimensional molecular-dynamics engine written in C++17. It simulates particles interacting through a Lennard-Jones potential with a finite cutoff and periodic boundary conditions. The main focus is the neighbour-search routine: instead of checking every particle pair, the code uses a cell-linked list to restrict force calculations to nearby particles.

## Code layout

```text
.
├── CMakeLists.txt
├── include/
│   └── physics.hpp
└── src/
    ├── main.cpp
    ├── physics.cpp
    └── benchmark.cpp
```

`md_sim` runs an example simulation. `benchmark_sim` compares the cell-linked-list force calculation with a brute-force pair loop.

## Implementation

### Particle storage

`md::ParticleSystem` keeps each position, velocity and force component in a separate `std::vector<double>`. For example, all x-coordinates are stored in `x`, all y-coordinates in `y`, and so on. This is a Structure-of-Arrays (SoA) layout. The cell-linked list is stored in two integer arrays: `head` records the first particle in each cell, and `next` links particles assigned to the same cell.

### Neighbour search and forces

`computeForces()` first clears the force arrays and assigns every particle to a cell. It then visits each cell and the surrounding 26 cells. Candidate pairs are evaluated once, using `i < j`, and the resulting forces are added with opposite signs to the two particles.

The pair force is derived from the Lennard-Jones potential and is evaluated only for separations below `2.5 * sigma`. Periodic boundaries are handled with the minimum-image convention. At fixed number density and fixed cutoff, the average number of nearby particles remains bounded, so the neighbour-search work is expected to grow approximately linearly with particle count. That scaling assumption depends on the density and spatial distribution of the particles.

### Time integration and observables

The example in `main.cpp`:

1. Places particles on a simple-cubic lattice.
2. Relaxes the initial configuration with a force-based displacement minimisation routine.
3. Assigns Gaussian-distributed velocities and removes centre-of-mass motion.
4. Advances the system with velocity-Verlet integration.
5. Prints total energy, temperature and pressure during the run.

`computeObservables()` calculates kinetic energy, the cutoff-shifted Lennard-Jones potential energy, and pressure using the virial contribution.

## Build

Requirements:

- CMake 3.10 or newer.
- A C++17 compiler.

Build from the repository root:

```bash
cmake -S . -B build
cmake --build build -j
```

The current CMake file enables `-O3` and `-march=native`. The latter allows the compiler to target the CPU used for the build, but can make the resulting executable less portable to other machines.

## Run

Run the example simulation:

```bash
./build/md_sim
```

Run the force-calculation benchmark:

```bash
./build/benchmark_sim
```

The benchmark uses particle counts of 1,000, 2,000, 4,000, 8,000 and 16,000. It expands the simulation box to keep number density approximately constant, then prints the measured time for the brute-force and cell-linked-list calculations and their ratio.

## Benchmark caveats

The benchmark currently takes one timed measurement per method and particle count. Its output can be affected by CPU model, compiler, build flags and system load. For a performance comparison intended for publication or a formal evaluation, the measurements should be repeated and summarised (for example, with a median), with the hardware and compiler details recorded. The repository does not contain a saved benchmark-results table, so this README does not quote a fixed speedup.

## Example system size

`main.cpp` sets `n_side = 22`, which creates `22^3 = 10,648` particles. A couple of the console messages in the current source still say `N=1000`; those labels should be corrected to match the actual configuration.

## Scope

This is a compact implementation for learning and experimenting with molecular-dynamics algorithms. It demonstrates particle storage, cell-linked neighbour search, Lennard-Jones force evaluation, integration and basic thermodynamic measurements. It is not intended to be a general-purpose replacement for an established molecular-dynamics package.
