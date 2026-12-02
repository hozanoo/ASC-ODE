
# Exercise 17.2.2 – Explicit and Improved Euler Methods

## Mass-Spring System

The undamped mass-spring system is described by

$$
m\ddot{u}(t)+ku(t)=0.
$$

Introducing the velocity $v(t)=\dot{u}(t)$ gives

$$
y'=f(y)=
\begin{pmatrix}
v\\
-\frac{k}{m}u
\end{pmatrix},
\qquad
y=
\begin{pmatrix}
u\\
v
\end{pmatrix}.
$$

For all experiments,

$$
m=k=1,\qquad u(0)=1,\qquad v(0)=0.
$$

The exact solution is

$$
u(t)=\cos(t),\qquad v(t)=-\sin(t).
$$

The mechanical energy remains constant:

$$
E(t)=\frac{1}{2}(u(t)^2+v(t)^2)=\frac{1}{2}.
$$

## Time-Stepping Methods

Both methods are implemented in `src/timestepper.hpp`
as derived classes of `TimeStepper`.

### Explicit Euler

$$
y_{n+1}=y_n+\tau f(y_n).
$$

Global convergence order: 1.

### Improved Euler

$$
\widetilde{y}=y_n+\frac{\tau}{2}f(y_n),
$$

$$
y_{n+1}=y_n+\tau f(\widetilde{y}).
$$

Global convergence order: 2.

## Experimental Setup

Both methods are tested with the following parameters:

| T | N | Step size |
|---|---:|---:|
| 4π | 100 | 0.125664 |
| 4π | 1000 | 0.012566 |
| 4π | 10000 | 0.001257 |
| 40π | 1000 | 0.125664 |
| 40π | 10000 | 0.012566 |
| 40π | 100000 | 0.001257 |

The time-step size, final state error, maximum state
error and energy ratio are defined as

$$
\tau=\frac{T}{N},
$$

$$
e_N=\|y_N-y(T)\|_2,
$$

$$
e_{\max}=\max_{0\leq n\leq N}\|y_n-y(t_n)\|_2,
$$

$$
r_E=\frac{E_N}{E_0}.
$$

## Numerical Results

### Final State Error

| T | N | Explicit Euler | Improved Euler |
|---|---:|---:|---:|
| 4π | 100 | 1.192844e+00 | 3.311314e-02 |
| 4π | 1000 | 8.215375e-02 | 3.307332e-04 |
| 4π | 10000 | 7.926933e-03 | 3.307336e-06 |
| 40π | 1000 | 2.524192e+03 | 3.343234e-01 |
| 40π | 10000 | 1.202348e+00 | 3.307376e-03 |
| 40π | 100000 | 8.215757e-02 | 3.307336e-05 |

### Energy Ratio

| T | N | Explicit Euler | Improved Euler |
|---|---:|---:|---:|
| 4π | 100 | 4.791282 | 1.006253 |
| 4π | 1000 | 1.171050 | 1.000006 |
| 4π | 10000 | 1.015917 | 1.000000 |
| 40π | 1000 | 6.375548e+06 | 1.064324 |
| 40π | 10000 | 4.850162 | 1.000062 |
| 40π | 100000 | 1.171065 | 1.000000 |

The energy ratios are rounded. A displayed value of
1.000000 does not imply exact energy conservation.

## Time Evolution and Phase Portraits

### Explicit Euler

T = 4π, N = 100

![Time evolution](explicit_euler_T4pi_N100_time.png)

![Phase portrait](explicit_euler_T4pi_N100_phase.png)

### Improved Euler

T = 4π, N = 100

![Time evolution](improved_euler_T4pi_N100_time.png)

![Phase portrait](improved_euler_T4pi_N100_phase.png)

### Long-Term Behaviour

T = 40π, N = 1000

**Explicit Euler**

![Time evolution](explicit_euler_T40pi_N1000_time.png)

![Phase portrait](explicit_euler_T40pi_N1000_phase.png)

**Improved Euler**

![Time evolution](improved_euler_T40pi_N1000_time.png)

![Phase portrait](improved_euler_T40pi_N1000_phase.png)

Explicit Euler produces an outward spiral in phase space
due to artificial energy growth.

Improved Euler remains much closer to the exact unit
circle, although it also introduces energy growth.

## Convergence and Stability

![Numerical comparison](euler_comparison.png)

For a fixed simulation interval, reducing the step size
by a factor of ten reduces the final error approximately by:

- a factor of 10 for Explicit Euler;
- a factor of 100 for Improved Euler.

This agrees with the expected convergence orders.

The mass-spring system can be written as

$$
y'=Ay,
\qquad
A=
\begin{pmatrix}
0 & 1\\
-1 & 0
\end{pmatrix},
$$

with eigenvalues $\lambda_{1,2}=\pm i$.

### Explicit Euler

The stability function is

$$
g_{\mathrm{EE}}(z)=1+z.
$$

For the harmonic oscillator,

$$
|g_{\mathrm{EE}}(i\tau)|^2=1+\tau^2.
$$

The numerical energy therefore satisfies

$$
E_{n+1}=(1+\tau^2)E_n.
$$

### Improved Euler

The stability function is

$$
g_{\mathrm{mid}}(z)=1+z+\frac{z^2}{2}.
$$

For the harmonic oscillator,

$$
|g_{\mathrm{mid}}(i\tau)|^2
=1+\frac{\tau^4}{4}.
$$

The numerical energy satisfies

$$
E_{n+1}=
\left(1+\frac{\tau^4}{4}\right)E_n.
$$

Both methods introduce artificial energy growth.
For small step sizes, the energy growth of Improved Euler
is considerably weaker.

Neither method is exactly energy-preserving.

## Files

| File | Description |
|---|---|
| `src/timestepper.hpp` | Time-stepping methods |
| `demos/test_ode.cpp` | Mass-spring simulation |
| `demos/experiment_17_2_2.py` | Explicit Euler experiments |
| `demos/compare_euler_17_2_2.py` | Comparison of both methods |

## Build and Run

```bash
git submodule update --init --recursive

cmake -S . -B build
cmake --build build

python3 demos/experiment_17_2_2.py
python3 demos/compare_euler_17_2_2.py
```

The Python scripts require NumPy and Matplotlib.

## Results

- [Numerical results (CSV)](euler_comparison.csv)
- [Comparison plots](euler_comparison.png)

All numerical solution files and generated plots are
available in this directory.
