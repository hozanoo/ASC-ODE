
# Exercise 20.6 – Automatic Step-Size Control

## Adaptive Time-Stepping

The adaptive solver is implemented in `src/adaptive.hpp`.

| Class or function | Description |
|---|---|
| `EmbeddedTimeStepper` | Time-stepper interface with error estimation |
| `PairedTimeStepper` | Combination of two independent time-steppers |
| `AdaptiveErrorNorm` | Euclidean and scaled RMS error norms |
| `AdaptiveStats` | Accepted steps, rejected steps and Newton failures |
| `SolveODE_Adaptive` | Adaptive integration loop |

The local error is estimated by

$$
\mathrm{err}=\|y_{\mathrm{high}}-y_{\mathrm{low}}\|_2.
$$

Two error control strategies are supported.

### Error per Unit Time

$$
\mathrm{err}\leq\tau\,\mathrm{tol},
$$

$$
\tau_{\mathrm{new}}
=\tau\left(
\frac{0.5\,\tau\,\mathrm{tol}}{\mathrm{err}}
\right)^{1/p}.
$$

### Error per Step

$$
\mathrm{err}\leq\mathrm{tol},
$$

$$
\tau_{\mathrm{new}}
=\tau\left(
\frac{0.9\,\mathrm{tol}}{\mathrm{err}}
\right)^{1/(p+1)}.
$$

The step-size change is limited to

$$
0.2\tau\leq\tau_{\mathrm{new}}\leq5\tau.
$$

Rejected steps and failed Newton iterations leave the
last accepted state unchanged. The final step is adjusted
to reach the requested end-time.

## Bogacki-Shampine Method

The embedded Runge-Kutta implementation in
`src/embeddedRK.hpp` uses shared stage evaluations
from `ExplicitRungeKutta`.

The Bogacki-Shampine 3(2) tableau is

$$
\begin{array}{c|cccc}
0&0&0&0&0\\
\frac12&\frac12&0&0&0\\
\frac34&0&\frac34&0&0\\
1&\frac29&\frac13&\frac49&0\\
\hline
b&\frac29&\frac13&\frac49&0\\
\hat b&\frac7{24}&\frac14&\frac13&\frac18
\end{array}
$$

The higher-order solution is accepted, while the
difference between both solutions provides the error
estimate.

### Convergence Tests

| Weights | Expected order | Measured order |
|---|---:|---:|
| b | 3 | 2.999708 |
| b_hat | 2 | 2.002321 |

Both convergence tests passed.

The current implementation uses four right-hand side
evaluations per trial step without FSAL optimisation.

## Tolerance and Global Error

The harmonic oscillator is solved up to $T=2\pi$
using different error tolerances.

| Tolerance | Error per unit time | Error per step |
|---:|---:|---:|
| 1e-2 | 2.609703e-02 | 8.425258e-02 |
| 1e-3 | 9.423222e-04 | 1.040540e-02 |
| 1e-4 | 3.064714e-05 | 1.099123e-03 |
| 1e-5 | 9.760534e-07 | 1.125033e-04 |
| 1e-6 | 3.076956e-08 | 1.129563e-05 |
| 1e-7 | 9.732905e-10 | 1.129700e-06 |

For the Bogacki-Shampine pair, the expected global
error scaling is

$$
e(T)=\mathcal{O}(\mathrm{tol}^{3/2})
$$

for error control per unit time, and

$$
e(T)=\mathcal{O}(\mathrm{tol})
$$

for error control per step.

| Error control | Expected exponent | Measured exponent |
|---|---:|---:|
| Per unit time | 1.5 | 1.499579 |
| Per step | 1.0 | 0.996250 |

![Tolerance and global error](tolerance/adaptive_tolerance_comparison.png)

The measured error scaling agrees with the expected
asymptotic behaviour.

## Arenstorf Orbit

The Arenstorf equations are implemented in
`src/arenstorf.hpp`.

$$
x_1''=x_1+2x_2'
-\hat{\mu}\frac{x_1+\mu}{N_1}
-\mu\frac{x_1-\hat{\mu}}{N_2},
$$

$$
x_2''=x_2-2x_1'
-\hat{\mu}\frac{x_2}{N_1}
-\mu\frac{x_2}{N_2},
$$

where

$$
N_1=((x_1+\mu)^2+x_2^2)^{3/2},
$$

$$
N_2=((x_1-\hat{\mu})^2+x_2^2)^{3/2},
$$

$$
\mu=0.012277471,\qquad
\hat{\mu}=1-\mu.
$$

The initial state is

$$
y(0)=
\begin{pmatrix}
0.994\\
0\\
0\\
-2.0015851063790825
\end{pmatrix}.
$$

The simulation end-time is $T=17.0652166$.

One distance unit corresponds to approximately
384000 km. The required final position accuracy is
therefore

$$
\varepsilon=\frac{1}{384000}.
$$

A fixed-step RK4 solution with 1048576 steps is used
as the numerical reference.

### Numerical Comparison

| Quantity | Adaptive BS 3(2) | Fixed-step RK4 |
|---|---:|---:|
| Accepted steps | 5141 | 108544 |
| Rejected steps | 3 | 0 |
| RHS evaluations | 20576 | 434176 |
| Final position error [km] | 0.440832 | 0.944400 |
| Orbit closure error [km] | 0.412982 | 0.973727 |

The adaptive tolerance is 1e-8.

Both methods achieve the required accuracy of 1 km.
The fixed-step count is an experimentally determined
sufficient value.

The adaptive method requires approximately 21 times
fewer right-hand side evaluations.

![Arenstorf orbit](arenstorf/arenstorf_orbit.png)

![Adaptive step sizes](arenstorf/arenstorf_step_sizes.png)

![Accuracy comparison](arenstorf/arenstorf_accuracy.png)

## Oregonator

The Oregonator system is implemented in
`src/oregonator.hpp`.

The reaction rates are

$$
r_1=k_1c_1c_2,\qquad
r_2=k_2c_2c_3,
$$

$$
r_3=k_3c_1c_3,\qquad
r_4=k_4c_3^2,\qquad
r_5=k_5c_5.
$$

The differential equations are

$$
\begin{aligned}
c_1'&=-r_1-r_3+r_4,\\
c_2'&=-r_1-r_2+r_5,\\
c_3'&=r_1-r_2+r_3-2r_4,\\
c_4'&=r_1+2r_2+r_4,\\
c_5'&=r_3-r_5.
\end{aligned}
$$

The Jacobian is computed using `AutoDiff<5>`.

### Parameters

| Parameter | Value |
|---|---:|
| k1 | 1.34 |
| k2 | 1.6e9 |
| k3 | 8.0e3 |
| k4 | 4.0e7 |
| k5 | 1.0 |

The initial concentrations are

$$
c(0)=
\begin{pmatrix}
0.05\\
10^{-4}\\
10^{-10}\\
0.1\\
10^{-4}
\end{pmatrix}.
$$

Both methods are applied on the interval [0, 300].

### Scaled Error Norm

$$
\mathrm{err}=
\sqrt{
\frac{1}{5}
\sum_{i=1}^{5}
\left(
\frac{c_i^{\mathrm{high}}-c_i^{\mathrm{low}}}
{\mathrm{atol}+\mathrm{rtol}|c_i^{\mathrm{old}}|}
\right)^2
}.
$$

The absolute and relative tolerances are

$$
\mathrm{atol}=10^{-12},
\qquad
\mathrm{rtol}=10^{-4}.
$$

A step is accepted if the scaled error is at most 1
and the resulting concentrations are nonnegative.

### Numerical Results

| Quantity | Bogacki-Shampine | Implicit Euler / Radau IIA |
|---|---:|---:|
| Accepted steps | 12633303 | 9757 |
| Rejected steps | 10972659 | 145 |
| Total trial steps | 23605962 | 9902 |
| Newton failures | 0 | 0 |
| Runtime [s] | 4.067 | 0.039 |

### Final Concentrations

| Component | Explicit | Implicit | Absolute difference |
|---|---:|---:|---:|
| c1 | 4.6806480011e-02 | 4.6806484201e-02 | 4.1902559408e-09 |
| c2 | 7.3262901225e-05 | 7.3266430765e-05 | 3.5295401732e-09 |
| c3 | 3.7130747253e-11 | 3.9326038244e-11 | 2.1952909910e-12 |
| c4 | 1.0645040123e-01 | 1.0645039108e-01 | 1.0148474575e-08 |
| c5 | 1.4788079342e-08 | 1.4788085458e-08 | 6.1158109274e-15 |

![Oregonator concentrations](oregonator/oregonator_concentrations.png)

![Concentration comparison](oregonator/oregonator_comparison.png)

![Time-step sizes](oregonator/oregonator_step_sizes.png)

![Step count comparison](oregonator/oregonator_step_comparison.png)

The explicit method requires approximately 1295 times
more accepted steps and 2384 times more trial steps.

Its step size is strongly restricted by numerical
stability, even in relatively smooth solution regions.

Implicit Euler and Radau IIA are L-stable and can
use substantially larger step sizes for this stiff system.

The implicit method is approximately 103 times faster
in this experiment.

Both simulations use the same error tolerances.
The differences between their final concentrations
are not estimates of the exact global error.

Runtime measurements depend on the hardware and build
configuration.

## Files

| File | Description |
|---|---|
| `src/adaptive.hpp` | Adaptive integration and error control |
| `src/explicitRK.hpp` | Explicit RK methods and shared stage evaluations |
| `src/embeddedRK.hpp` | Embedded RK and Bogacki-Shampine |
| `src/arenstorf.hpp` | Arenstorf equations |
| `src/oregonator.hpp` | Oregonator equations and AutoDiff Jacobian |
| `tests/test_adaptive.cpp` | Adaptive integration tests |
| `tests/test_convergence.cpp` | Convergence tests |

## Build and Run

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j4

ctest --test-dir build --output-on-failure

python3 demos/experiment_adaptive_20_6.py
python3 demos/experiment_arenstorf_20_6.py
python3 demos/experiment_oregonator_20_6.py
```

All 28 Catch2 test cases passed.

## Results

- [Tolerance results](tolerance/adaptive_tolerance_results.csv)
- [Error scaling summary](tolerance/adaptive_tolerance_summary.csv)
- [Arenstorf results](arenstorf/arenstorf_results.csv)
- [Arenstorf comparison](arenstorf/arenstorf_summary.csv)
- [Arenstorf reference](arenstorf/arenstorf_reference.csv)
- [Oregonator comparison](oregonator/oregonator_summary.csv)
