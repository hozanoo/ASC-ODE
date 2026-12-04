
# Exercise 19.5 – Runge-Kutta Methods

## Implementation

`src/implicitRK.hpp` provides implicit Runge-Kutta methods
with arbitrary Butcher tableaus.

`src/explicitRK.hpp` implements explicit Runge-Kutta
methods with the same constructor interface.

The explicit stage slopes are computed as

$$
k_i=f\left(y_n+\tau\sum_{j=0}^{i-1}a_{ij}k_j\right).
$$

The solution is updated by

$$
y_{n+1}=y_n+\tau\sum_{i=0}^{s-1}b_i k_i.
$$

The implementation checks the tableau dimensions and
requires a strictly lower triangular coefficient matrix.

## Numerical Comparison

Gauss-Legendre and Radau IIA methods with one, two
and three stages are tested on the mass-spring system,
the RC circuit and the nonlinear pendulum.

### Mass-Spring System

Final state errors for $T=4\pi$ and $N=100$:

| Stages | Gauss-Legendre | Radau IIA |
|---:|---:|---:|
| 1 | 1.649743e-02 | 5.449516e-01 |
| 2 | 4.348189e-06 | 3.458703e-04 |
| 3 | 4.906180e-10 | 5.465324e-08 |

![Mass-spring comparison](comparison/mass_spring_short_N100_comparison.png)

![Long-term comparison](comparison/mass_spring_long_N1000_comparison.png)

### RC Circuit

Maximum absolute errors for $T=0.1$ and $N=50$:

| Stages | Gauss (Case A) | Radau (Case A) | Gauss (Case B) | Radau (Case B) |
|---:|---:|---:|---:|---:|
| 1 | 5.060294e-05 | 1.986702e-03 | 9.025267e-01 | 5.617455e-02 |
| 2 | 1.120566e-07 | 7.356890e-06 | 5.498438e-01 | 7.026845e-02 |
| 3 | 9.569237e-11 | 8.727533e-09 | 3.026426e-01 | 6.288359e-02 |

![Non-stiff RC circuit](comparison/rc_case_A_N50_comparison.png)

![Stiff RC circuit](comparison/rc_case_B_N50_comparison.png)

Gauss-Legendre methods are A-stable, whereas Radau IIA
methods are both A-stable and L-stable.

Radau IIA provides stronger damping of the fast transient
in the stiff RC circuit for large time steps.

### Nonlinear Pendulum

Parameters:

- Length: 1 m
- Gravity: 9.81 m/s²
- Initial angle: 1 rad
- Initial angular velocity: 0
- End-time: 10 s

A three-stage Gauss-Legendre solution with 20000 time
steps is used as the numerical reference.

Final state errors for $N=100$:

| Stages | Gauss-Legendre | Radau IIA |
|---:|---:|---:|
| 1 | 3.188045e-01 | 2.649397e+00 |
| 2 | 3.854563e-04 | 2.406963e-02 |
| 3 | 3.232946e-07 | 2.524690e-05 |

![Pendulum comparison](comparison/pendulum_N100_comparison.png)

### Error Comparison

![Runge-Kutta error comparison](comparison/rk_error_comparison.png)

## Butcher Tableaus

The function `computeABfromC` reconstructs the
coefficients $A$ and $b$ from the nodes $c$.

The computed coefficients are compared with the
analytical Butcher tableaus.

| Method | Maximum A error | Maximum b error |
|---|---:|---:|
| Gauss-Legendre 2 | 1.11022302e-16 | 1.11022302e-16 |
| Gauss-Legendre 3 | 1.11022302e-16 | 2.22044605e-16 |
| Radau IIA 2 | 1.11022302e-16 | 1.11022302e-16 |
| Radau IIA 3 | 1.11022302e-16 | 1.11022302e-16 |

All four tableaus agree with the analytical coefficients
within floating-point accuracy.

## Convergence Orders

The mass-spring system is solved up to $T=2\pi$
with $N=2^4,\ldots,2^{12}$ time steps.

The convergence order is estimated using

$$
p=\log_2\left(\frac{e(\tau)}{e(\tau/2)}\right).
$$

| Method | Stages | Expected order | Measured order |
|---|---:|---:|---:|
| Gauss-Legendre | 1 | 2 | 1.999609 |
| Gauss-Legendre | 2 | 4 | 3.999379 |
| Gauss-Legendre | 3 | 6 | 5.993503 |
| Radau IIA | 1 | 1 | 0.996525 |
| Radau IIA | 2 | 3 | 2.999159 |
| Radau IIA | 3 | 5 | 4.998109 |

![Convergence orders](convergence/rk_convergence_orders.png)

The measured orders agree with $p=2s$ for Gauss-Legendre
and $p=2s-1$ for Radau IIA.

For very small time steps, rounding errors become
dominant, particularly for the higher-order methods.
The measured convergence orders then become unreliable.

## Gauss Points using AutoDiff

`src/gauss_points.hpp` implements the computation of
Gauss points using Legendre polynomials, AutoDiff
and Newton iteration.

The initial guesses are

$$
x_j^{(0)}=
\cos\left(\pi\frac{j+3/4}{s+1/2}\right).
$$

Newton iteration:

$$
x_j^{(k+1)}
=
x_j^{(k)}
-\frac{P_s(x_j^{(k)})}{P_s'(x_j^{(k)})}.
$$

The roots are transformed to the interval $[0,1]$:

$$
c_j=\frac{x_j+1}{2}.
$$

The computed points are compared with `GaussLegendre`
for stage counts from 1 to 10.

| Stages | Maximum point error | Maximum residual |
|---:|---:|---:|
| 1 | 0 | 0 |
| 2 | 0 | 5.55111512e-17 |
| 3 | 0 | 0 |
| 4 | 0 | 4.99600361e-16 |
| 5 | 0 | 1.06581410e-15 |
| 6 | 0 | 5.18104078e-16 |
| 7 | 0 | 1.90323947e-15 |
| 8 | 0 | 1.33226763e-15 |
| 9 | 5.55111512e-17 | 6.41462192e-16 |
| 10 | 5.55111512e-17 | 1.42108547e-15 |

All 55 computed Gauss points passed the checks.

## Explicit Runge-Kutta and RK4

The general `ExplicitRungeKutta` implementation is tested
using Explicit Euler, Explicit Midpoint and classical RK4.

The RK4 Butcher tableau is

$$
\begin{array}{c|cccc}
0&0&0&0&0\\
\frac12&\frac12&0&0&0\\
\frac12&0&\frac12&0&0\\
1&0&0&1&0\\
\hline
&\frac16&\frac13&\frac13&\frac16
\end{array}
$$

RK4 convergence test:

| Quantity | Value |
|---|---:|
| Coarse steps | 64 |
| Fine steps | 128 |
| Coarse error | 4.86358588476e-06 |
| Fine error | 3.0399597591e-07 |
| Expected order | 4 |
| Measured order | 3.999896263 |

All explicit Runge-Kutta tests passed, including
the rejection of an implicit Butcher tableau.

## Build and Run

```bash
cmake -S . -B build
cmake --build build -j4

ctest --test-dir build --output-on-failure

python3 demos/compare_rk_19_5.py
python3 demos/convergence_rk_19_5.py

./build/demo_butcher_19_5
./build/demo_gauss_points_19_5
```

Test results:

```text
100% tests passed, 0 tests failed out of 20
```

## Results

- [Numerical comparison](comparison/rk_comparison.csv)
- [Butcher tableau comparison](butcher_tableaus/butcher_comparison.csv)
- [Convergence results](convergence/rk_convergence_results.csv)
- [Convergence summary](convergence/rk_convergence_summary.csv)
- [Gauss point comparison](gauss_points/gauss_points_comparison.csv)
