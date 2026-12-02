
# Exercise 17.2.2 – Explicit and Improved Euler Methods

**Course:** Numerical Simulation and Scientific Computing I  
**Semester:** WS 2026/2027  
**University:** TU Wien

## 1. Objective

The objective of this exercise is to investigate the accuracy
and long-term behaviour of the Explicit Euler method and
compare its numerical results with the Improved Euler method
(explicit midpoint method).

The investigation is based on a mass-spring system with
different time-step sizes and simulation intervals.

## 2. Mathematical Model

We consider an undamped mass-spring system governed by

$$
m\ddot{u}(t)+ku(t)=0.
$$

Introducing the velocity $v(t)=\dot{u}(t)$, we obtain the
first-order system

$$
y'(t)=f(y(t))=
\begin{pmatrix}
v(t)\\
-\frac{k}{m}u(t)
\end{pmatrix},
\qquad
y(t)=
\begin{pmatrix}
u(t)\\
v(t)
\end{pmatrix}.
$$

For all experiments, the parameters and initial conditions are

$$
m=k=1,\qquad u(0)=1,\qquad v(0)=0.
$$

The exact solution is

$$
u(t)=\cos(t),\qquad v(t)=-\sin(t).
$$

The total mechanical energy is

$$
E(t)=\frac{1}{2}\left(u(t)^2+v(t)^2\right).
$$

For the exact solution, the energy remains constant:

$$
E(t)=E(0)=\frac{1}{2}.
$$

Consequently, the exact phase portrait is a unit circle.

## 3. Numerical Methods

### 3.1 Explicit Euler

The Explicit Euler method is defined by

$$
y_{n+1}=y_n+\tau f(y_n),
$$

where $\tau=T/N$ is the time-step size.

The method has first-order global accuracy:

$$
\|y(T)-y_N\|=\mathcal{O}(\tau).
$$

### 3.2 Improved Euler

The Improved Euler method is implemented in
`src/timestepper.hpp` as a derived class of `TimeStepper`.

The method is defined by

$$
\tilde{y}=y_n+\frac{\tau}{2}f(y_n),
$$

$$
y_{n+1}=y_n+\tau f(\tilde{y}).
$$

It evaluates the right-hand side at an approximate midpoint
and achieves second-order global accuracy:

$$
\|y(T)-y_N\|=\mathcal{O}(\tau^2).
$$

## 4. Experimental Setup

Both methods are investigated using the same six
combinations of simulation end-time and number of time steps.

| End-time | Steps | Step size |
|---|---:|---:|
| 4π | 100 | 0.125664 |
| 4π | 1,000 | 0.012566 |
| 4π | 10,000 | 0.001257 |
| 40π | 1,000 | 0.125664 |
| 40π | 10,000 | 0.012566 |
| 40π | 100,000 | 0.001257 |

The experiments allow us to investigate two effects:

- Decreasing the time-step size for a fixed simulation interval.
- Increasing the simulation interval while keeping the time-step
  size fixed.

The following quantities are used for the numerical comparison.

**Final state error:**

$$
e_N=\|y_N-y(T)\|_2.
$$

**Maximum state error:**

$$
e_{\max}=\max_{0\leq n\leq N}\|y_n-y(t_n)\|_2.
$$

**Energy ratio:**

$$
r_E=\frac{E(T)}{E(0)},
$$

where the final energy is evaluated numerically.

An energy-preserving numerical method would produce
$r_E=1$ up to floating-point errors.

## 5. Numerical Results

### 5.1 Explicit Euler

| End-time | Steps | Final error | Energy ratio |
|---|---:|---:|---:|
| 4π | 100 | 1.192844e+00 | 4.791282 |
| 4π | 1,000 | 8.215375e-02 | 1.171050 |
| 4π | 10,000 | 7.926933e-03 | 1.015917 |
| 40π | 1,000 | 2.524192e+03 | 6.375548e+06 |
| 40π | 10,000 | 1.202348e+00 | 4.850162 |
| 40π | 100,000 | 8.215757e-02 | 1.171065 |

#### Time evolution

![Explicit Euler time evolution](explicit_euler_T4pi_N100_time.png)

#### Phase portrait

![Explicit Euler phase portrait](explicit_euler_T4pi_N100_phase.png)

The Explicit Euler method introduces artificial energy
growth. Instead of remaining on the unit circle, the numerical
trajectory forms an outward spiral in phase space.

Reducing the step size improves accuracy over a fixed
simulation interval. However, the energy growth accumulates
over longer simulation intervals.

### 5.2 Improved Euler

| End-time | Steps | Final error | Energy ratio |
|---|---:|---:|---:|
| 4π | 100 | 3.311314e-02 | 1.006253 |
| 4π | 1,000 | 3.307332e-04 | 1.000006 |
| 4π | 10,000 | 3.307336e-06 | 1.000000 |
| 40π | 1,000 | 3.343234e-01 | 1.064324 |
| 40π | 10,000 | 3.307376e-03 | 1.000062 |
| 40π | 100,000 | 3.307336e-05 | 1.000000 |

The energy ratios are rounded. A displayed value of
1.000000 does not imply exact energy conservation.

#### Time evolution

![Improved Euler time evolution](improved_euler_T4pi_N100_time.png)

#### Phase portrait

![Improved Euler phase portrait](improved_euler_T4pi_N100_phase.png)

The Improved Euler method provides substantially more accurate
results for the same time-step size. Its phase trajectory
remains much closer to the exact unit circle.

### 5.3 Long-term behaviour

The difference between the two methods becomes particularly
pronounced for T = 40π and N = 1,000.

| Quantity | Explicit Euler | Improved Euler |
|---|---:|---:|
| Final state error | 2524.192 | 0.334323 |
| Energy ratio | 6375548 | 1.064324 |

#### Explicit Euler

![Explicit Euler long-term phase portrait](explicit_euler_T40pi_N1000_phase.png)

#### Improved Euler

![Improved Euler long-term phase portrait](improved_euler_T40pi_N1000_phase.png)

Although Improved Euler also introduces artificial energy
growth, this effect is considerably weaker.

## 6. Convergence and Stability Analysis

### 6.1 Convergence

![Numerical comparison](euler_comparison.png)

For a fixed end-time of T = 4π, reducing the time-step size
by a factor of ten reduces the final error approximately by

- a factor of 10 for Explicit Euler;
- a factor of 100 for Improved Euler.

These observations agree with the theoretical convergence
orders of the two methods.

### 6.2 Stability and Energy Growth

The mass-spring system can be written as

$$
y'(t)=Ay(t),
\qquad
A=
\begin{pmatrix}
0 & 1\\
-1 & 0
\end{pmatrix}.
$$

The eigenvalues of $A$ are $\lambda_{1,2}=\pm i$.

For Explicit Euler, the stability function is

$$
R_{\mathrm{EE}}(z)=1+z.
$$

On the imaginary axis,

$$
|R_{\mathrm{EE}}(i\tau)|^2=1+\tau^2>1
$$

for every positive time-step size.

Therefore, the numerical energy satisfies

$$
E_{n+1}=(1+\tau^2)E_n.
$$

For Improved Euler, the stability function is

$$
R_{\mathrm{IE}}(z)=1+z+\frac{z^2}{2}.
$$

Consequently,

$$
|R_{\mathrm{IE}}(i\tau)|^2
=1+\frac{\tau^4}{4}>1.
$$

The numerical energy satisfies

$$
E_{n+1}=
\left(1+\frac{\tau^4}{4}\right)E_n.
$$

Neither method preserves the energy of the harmonic oscillator
exactly. However, the energy amplification per time step
is significantly smaller for Improved Euler when the
time-step size is small.

This explains the observed differences in long-term behaviour.

## 7. Conclusion

The numerical experiments demonstrate that:

- Explicit Euler achieves first-order convergence.
- Improved Euler achieves second-order convergence.
- Improved Euler produces substantially smaller numerical
  errors for the investigated time-step sizes.
- Both methods introduce artificial energy growth.
- Explicit Euler exhibits particularly poor long-term behaviour
  for oscillatory systems.
- Improved Euler reduces numerical energy growth considerably,
  but does not eliminate it completely.

Improved Euler is therefore more accurate for the investigated
mass-spring system, although neither method is suitable for
exact long-term energy conservation.

## 8. Implementation and Reproducibility

The following source files were added or extended:

| File | Description |
|---|---|
| `src/timestepper.hpp` | Implementation of ImprovedEuler |
| `demos/test_ode.cpp` | Configurable simulation parameters and method selection |
| `demos/experiment_17_2_2.py` | Automated Explicit Euler experiments |
| `demos/compare_euler_17_2_2.py` | Improved Euler experiments and method comparison |

The numerical simulations are implemented in C++.
Python, NumPy and Matplotlib are used for experiment
automation, numerical evaluation and visualisation.

To reproduce the experiments, execute the following commands
from the repository root:

```bash
git submodule update --init --recursive

cmake -S . -B build
cmake --build build

python3 demos/experiment_17_2_2.py
python3 demos/compare_euler_17_2_2.py
```

The numerical data, time evolution plots, phase portraits
and comparative analysis are stored in this directory.

The complete quantitative results, including the maximum
state errors, are available in:

- [Numerical comparison (CSV)](euler_comparison.csv)
- [Comparison plots](euler_comparison.png)

## 9. Reference

- J. Schöberl, Introduction to Scientific Computing,
  [Section 17.2 – Implementing the explicit Euler method](https://jschoeberl.github.io/IntroSC/ODEs/implementation_ee.html).
