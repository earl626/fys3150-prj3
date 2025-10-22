
# Penning Trap Simulation — FYS3150 Project 3

## Overview
This repository contains the implementation for **Project 3** in the course *FYS3150 – Computational Physics*.
The project explores the dynamics of charged particles confined in a **Penning trap**, using both analytical methods and numerical simulations.

We implement object-oriented C++ code to simulate particle motion under the influence of
static electric and magnetic fields, as well as Coulomb interactions between particles.
Numerical integration is performed using both **Forward Euler** and **Runge–Kutta 4 (RK4)** methods,
with comparisons to analytical solutions.

---

## Project Goals
- Derive and analyze the equations of motion for charged particles in a Penning trap.  
- Implement an **object-oriented simulation framework** with `Particle` and `PenningTrap` classes.  
- Compare **numerical solutions** (Euler, RK4) with analytical results for single-particle motion.  
- Extend the simulation to **multi-particle systems** with Coulomb interactions.  
- Investigate **resonance phenomena** by applying time-dependent perturbations to the trap potential.  

---

## Repository Structure
```
├── src/                        # Source code (C++ implementation)
│   ├── many_particle_sim.cpp   # Examines trapping stability by varying driving frequency and amplitude.
│   ├── penning_trap.cpp        # Implementation of PenningTrap class
│   ├── single_particle_sim.cpp # Simulates motion with RK4 for single particle
│   ├── two_particle_sim.cpp    # Simulations for two particles with and without Coulomb
|   └── test.cpp                # Contains unit test for RK4
│
├── include/                    # Header files
│   ├── particle.hpp
│   └── penningtrap.hpp
│
│
├── output/             # Output data and plots
├── script/             # Python scripts to generate plots from the data
│   ├── many_particle_plot.py
│   ├── rel_error_plot.py
│   ├── single_particle_z.py
│   └── two_particle_plot.py
|
├── Makefile            # Build system
└── README.md           # Project documentation (this file)
```

---

## Compilation & Execution
### Prerequisites
- **C++17** or later
- [Armadillo](http://arma.sourceforge.net/) (linear algebra library)
- GNU Make (for build automation)
- OpenMP
- Python 3 with `numpy` and `matplotlib` (for plotting results)

### Build Instructions

Compile using make

```bash
make tests
make single_particle_sim
make two_particle_sim
make many_particle_sim
```

### Run Simulation
```bash
build/run_tests

build/run_single_particle_sim 50.0 8000

build/run_two_particle_sim 50.0 8000
build/run_two_particle_sim 50.0 8000 --enable-interactions

build/run_many_particle_sim 500.0 0.2 2.5 256 resonance_scan --enable-time-dependent-E
build/run_many_particle_sim 500.0 1.0 1.75 256 resonance_zoom_without_coulomb --enable-time-dependent-E
build/run_many_particle_sim 500.0 1.0 1.75 64 resonance_zoom_with_coulomb --enable-interactions --enable-time-dependent-E
```

### NB!

For the time being some scripts and simulations require modifying variables
within the file to produce the desired results.

---

## Validation
- **tests.cpp**: Contains a unit test for RK4

---

## Authors
- *Solveig Juntunen*
- *Erling Sandbekk*  

---

## References
- [Project description and background](https://anderkve.github.io/FYS3150/book/projects/project3.html)  
- Course: *FYS3150 – Computational Physics* (University of Oslo)  

---

# TODO

- Implement comprehensive **unit tests** to ensure correctness and stability  
- Refactor code to utilize the **ODE solver class** for integration  
- Extend **PenningTrap** to record the full history of all particles at each timestep
- Rewrite the **PenningTrap** from using **std::vector<arma::vec>** to using arma::mat (for performance)
- Add a system for **parsing and handling program arguments**  
- Write complete **documentation** for all functions, including parameters and usage
