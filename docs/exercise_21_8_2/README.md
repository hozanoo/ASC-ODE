
# Exercise 21.8.2 – Energy and Constraints

## Stoermer-Verlet Method

The second-order integration method is implemented in
`mechsystem/Verlet.hpp`.

For a mechanical system

$$
\ddot{x}=a(x),
$$

the integration steps are

$$
v_{n+\frac12}=v_n+\frac{\tau}{2}a(x_n),
$$

$$
x_{n+1}=x_n+\tau v_{n+\frac12},
$$

$$
v_{n+1}=v_{n+\frac12}+\frac{\tau}{2}a(x_{n+1}).
$$

The acceleration is reused in the next time step.
The method requires neither Newton iterations nor
Jacobian evaluations.

## Long-Time Energy Behaviour

The nonlinear pendulum equation is

$$
\ddot{\alpha}=-\frac{g}{l}\sin(\alpha).
$$

Its total energy is

$$
E(t)=\frac12 ml^2\dot{\alpha}^2
+mgl(1-\cos\alpha).
$$

### Parameters

| Parameter | Value |
|---|---:|
| Mass | 1 kg |
| Length | 1 m |
| Gravity | 9.81 m/s² |
| Initial angle | 1 rad |
| Initial angular velocity | 0 |
| Period | 2.139137601 s |
| Number of periods | 1000 |
| Time steps | 200000 |
| Step size | 0.010695688 s |

The period is calculated using the complete elliptic integral of the first kind.

### Numerical Results

| Method | Initial energy | Final energy | Max. absolute relative energy error |
|---|---:|---:|---:|
| Explicit Euler | 4.509634379 | 1093.070091 | 2.423084464e2 |
| Implicit Euler | 4.509634379 | 4.227540094e-17 | 1.0 |
| Crank-Nicolson | 4.509634379 | 4.509625187 | 4.298005e-5 |
| Stoermer-Verlet | 4.509634379 | 4.509593885 | 2.590661e-4 |

Explicit Euler produces substantial energy growth,
while implicit Euler introduces strong numerical dissipation.

Crank-Nicolson and Stoermer-Verlet exhibit small
energy deviations over the simulated interval.
Crank-Nicolson produces the smaller maximum energy
error for this particular experiment.

Stoermer-Verlet is symplectic, whereas
Crank-Nicolson is not generally symplectic for
nonlinear Hamiltonian systems.

![Energy comparison](energy/energy_comparison.png)

![Second-order methods](energy/second_order_energy_error.png)

![First five periods](energy/energy_first_five_periods.png)

![Phase-space comparison](energy/pendulum_phase_comparison.png)

## Stability of Stoermer-Verlet

A chain of six masses and seven springs with fixed
endpoints is used to investigate numerical stability.

| Parameter | Value |
|---|---:|
| Number of masses | 6 |
| Mass | 1 kg |
| Spring stiffness | 100 N/m |
| Spring rest length | 1 m |
| Initial perturbation amplitude | 1e-5 |
| Steps per experiment | 2000 |
| Instability growth threshold | 100 |

For the linearized system

$$
M\ddot{x}=-Kx,
$$

the theoretical stability boundary is

$$
\tau_{\mathrm{crit}}
=\frac{2}{\sqrt{\lambda_{\max}(M^{-1}K)}}.
$$

The analytical longitudinal eigenvalues are

$$
\lambda_j=\frac{4k}{m}
\sin^2\left(\frac{j\pi}{2(N+1)}\right),
\qquad j=1,\ldots,N.
$$

The remaining twelve eigenvalues of the
three-dimensional linearized system are zero.

The eigenvalues obtained from the exact Jacobian
agree with the analytical values.

### Stability Results

| Quantity | Value |
|---|---:|
| Largest eigenvalue | 380.1937735805 |
| Maximum eigenfrequency | 19.4985582436 |
| Theoretical critical step | 0.1025716863 |
| Largest observed stable step | 0.1025716863 |
| Smallest observed unstable step | 0.1025723124 |
| Experimental critical step | 0.1025719994 |
| Relative difference | 3.051758e-6 |
| Percentage difference | 0.000305% |

The experimental stability boundary is determined
by bisection. The classification depends on the
initial perturbation, observation interval and
selected growth threshold.

Stability at the theoretical boundary is not
guaranteed for arbitrary initial conditions.

![Eigenvalues](stability/chain_eigenvalues.png)

![Amplitude growth](stability/verlet_amplitude_growth.png)

![Stability boundary](stability/verlet_stability_boundary.png)

## Pendulum as a DAE

The constrained pendulum is described by

$$
m\ddot{x}=m\mathbf g+2\lambda x,
$$

$$
c(x)=x^Tx-l^2=0.
$$

Differentiating the constraint twice gives

$$
x^T\ddot{x}+\dot{x}^T\dot{x}=0.
$$

The physical multiplier reconstructed from the
numerical position and velocity is

$$
\lambda_{\mathrm{ref}}
=-\frac{m}{2l^2}
\left(\|\dot{x}\|^2+x^T\mathbf g\right).
$$

### Parameters

| Parameter | Value |
|---|---:|
| Mass | 1 kg |
| Length | 1 m |
| Gravity | 9.81 m/s² |
| Initial position | (1, 0, 0) |
| Initial velocity | (0, 0, 0) |
| End time | 3 s |
| Step size | 0.01 s |
| Time steps | 300 |

The generalized-alpha method is applied with
$\rho_\infty=1$ and $\rho_\infty=0.8$.

### Numerical Results

| Quantity | rhoinf = 1 | rhoinf = 0.8 |
|---|---:|---:|
| Max. position constraint residual | 2.9754e-14 | 6.4834e-11 |
| Max. velocity constraint residual | 2.3303e-3 | 1.3966e-3 |
| Max. multiplier deviation | 4.886457 | 5.161588e-3 |
| RMS multiplier deviation | 1.148708 | 2.802494e-3 |
| Initial energy | 9.81 | 9.81 |
| Final energy | 9.798300 | 9.802496 |
| Max. relative energy error | 1.192653e-3 | 7.881076e-4 |

Both simulations satisfy the position constraint
to high numerical accuracy.

The maximum multiplier deviation is approximately
947 times smaller for $\rho_\infty=0.8$.

The reconstructed multiplier is calculated from
the numerical state and is not an independent
exact reference solution.

An initial experiment over 20 seconds failed
with a Newton convergence error for
$\rho_\infty=1$.

The comparison was therefore performed over
3 seconds without modifying the integrator,
Newton tolerance or time-step size.

![Position and velocity constraints](dae/dae_constraints.png)

![Constraint residuals](dae/dae_constraint_residual.png)

![Lagrange multipliers](dae/dae_lagrange_multipliers.png)

![Multiplier deviation](dae/dae_multiplier_error.png)

![Energy error](dae/dae_energy_error.png)

![Pendulum trajectory](dae/dae_trajectory.png)

## Build and Run

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j4

ctest --test-dir build --output-on-failure

python3 mechsystem/experiment_energy_21_8_2.py
python3 mechsystem/experiment_stability_21_8_2.py
python3 mechsystem/experiment_dae_21_8_2.py
```

All 30 Catch2 test cases passed.

## Results

- [Energy summary](energy/energy_summary.csv)
- [Chain Jacobian](stability/chain_jacobian.csv)
- [Eigenvalues](stability/chain_eigenvalues.csv)
- [Stability results](stability/stability_results.csv)
- [Stability summary](stability/stability_summary.csv)
- [DAE summary](dae/dae_summary.csv)
- [Undamped DAE trajectory](dae/pendulum_rho_1_0.csv)
- [Damped DAE trajectory](dae/pendulum_rho_0_8.csv)
