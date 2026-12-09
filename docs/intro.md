
# ASC-ODE

## Numerical Simulation and Scientific Computing I

TU Wien — Winter Semester 2026/27

**Project Authors**

- Youssef Hosan
- Ferreira Rambo Nicolas
- Guryca Simon

This project extends the ASC-ODE C++ library with
numerical integration methods, automatic differentiation,
adaptive time-stepping and mechanical system simulations.

## Documentation

```{toc}
:context: project
:depth: 2
```

## Numerical Simulations

The documentation includes numerical experiments,
convergence studies, stability analysis, energy
comparisons and mechanical system simulations.

![Mass-spring system](pictures/massspring_phase.png)

## Available Time-Stepping Methods

| Method | Order |
|---|---:|
| Explicit Euler | 1 |
| Improved Euler | 2 |
| Implicit Euler | 1 |
| Crank-Nicolson | 2 |
| Classical Runge-Kutta | 4 |
| Gauss-Legendre | $2s$ |
| Radau IIA | $2s-1$ |
| Bogacki-Shampine | 3(2) |
| Newmark | 2 |
| Generalized-alpha | 2 |
| Stoermer-Verlet | 2 |

## Installation

```bash
git clone --recurse-submodules https://github.com/hozanoo/ASC-ODE.git
cd ASC-ODE

cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j4

ctest --test-dir build --output-on-failure
```
