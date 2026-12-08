
# Exercise 21.8.1 – Mass-Spring Systems

## Distance Constraints

Distance constraints are implemented in `mechsystem/mass_spring.hpp` and exposed through the Python bindings in `mechsystem/bind_mass_spring.cpp`.

The constraint between two connected points is

$$
c_{ij}(x)=\|x_i-x_j\|^2-l_{ij}^2=0.
$$

The corresponding constraint forces are

$$
F_i^c=2\lambda_{ij}(x_i-x_j),
\qquad
F_j^c=-F_i^c.
$$

The extended state contains the mass positions and the Lagrange multipliers. Since `MSS_Function` returns mass-normalized forces, the extended mass matrix is represented by a `Projector`:

$$
\widetilde M=
\begin{pmatrix}
I&0\\
0&0
\end{pmatrix}.
$$

Consistent initial accelerations and multipliers are computed using

$$
CM^{-1}C^T\lambda
=-Ca_{\mathrm{free}}-\dot C v.
$$

### Constraint Tests

| Test | Result |
|---|---:|
| Stationary pendulum multiplier | -9.81 |
| Moving pendulum residual | 6.89e-11 |
| Connected masses, first constraint | 1.35e-14 |
| Connected masses, second constraint | 2.13e-14 |

All distance constraint tests passed.

## Exact Jacobian

For a spring with stiffness $k$, rest length $l$ and relative position $r=x_i-x_j$, the force is

$$
F_i=-k\left(1-\frac{l}{\|r\|}\right)r.
$$

Define

$$
H=k\left[
\left(1-\frac{l}{\|r\|}\right)I
+\frac{l}{\|r\|^3}rr^T
\right].
$$

The spring contributes four blocks to the force Jacobian:

$$
J_{\mathrm{spring}}=
\begin{pmatrix}
-H&H\\
H&-H
\end{pmatrix}.
$$

The corresponding acceleration derivatives are obtained by dividing each row block by its mass.

For distance constraints, the Jacobian additionally contains derivatives with respect to the Lagrange multipliers.

The original numerical differentiation remains available through `evaluateDerivNumerical()`.

### Jacobian Comparison

| Configuration | Maximum absolute error | Maximum scaled error |
|---|---:|---:|
| 2D spring | 3.04e-8 | 6.08e-9 |
| 3D configuration 1 | 7.01e-8 | 5.79e-8 |
| 3D configuration 2 | 1.18e-7 | 8.76e-8 |
| 3D configuration 3 | 8.37e-8 | 8.28e-8 |

All scaled errors are below the test tolerance of 5e-6.

Both Jacobian tests passed, including 402 assertions.

## Mechanical Structures

The simulations use the generalized-alpha method with $\rho_\infty=0.8$.

| Structure | Masses | Springs | Constraints | Step size | End time |
|---|---:|---:|---:|---:|---:|
| Chain | 6 | 6 | 0 | 0.005 | 8 |
| Crane | 9 | 21 | 0 | 0.002 | 5 |
| Double pendulum | 2 | 0 | 2 | 0.005 | 8 |
| Spinning top | 3 | 0 | 6 | 0.002 | 6 |

### Chain

Six masses connected by elastic springs.

![Chain simulation](structures/chain_structure.png)

![Chain displacement](structures/chain_displacement.png)

### Crane

A triangulated mass-spring structure with a suspended load.

![Crane simulation](structures/crane_structure.png)

![Crane displacement](structures/crane_displacement.png)

#### Interactive 3D Visualization

```{iframe} https://hozanoo.github.io/ASC-ODE/visualizations/crane.html
:width: 100%
```


### Constrained Double Pendulum

The two springs are replaced by rigid distance constraints.

Maximum constraint residual: 1.0535e-11.

![Double pendulum](structures/double_pendulum_structure.png)

![Constraint residuals](structures/double_pendulum_constraints.png)

#### Interactive 3D Visualization

```{iframe} https://hozanoo.github.io/ASC-ODE/visualizations/double_pendulum.html
:width: 100%
```

### Spinning Top

Three masses are connected by six distance constraints, including the connections to a fixed pivot.

The initial velocities correspond to rigid-body rotation:

$$
v_i(0)=\omega\times x_i(0).
$$

The initial angular speed is 12 rad/s.

Maximum constraint residual: 8.0378e-12.

![Spinning top](structures/spinning_top_structure.png)

![Angular momentum](structures/spinning_top_angular_momentum.png)

![Constraint residuals](structures/spinning_top_constraints.png)

## Build and Run

```bash
cmake -S . -B build
cmake --build build -j4

ctest --test-dir build --output-on-failure

python3 mechsystem/test_constraints.py
python3 mechsystem/experiment_structures_21_8_1.py
```

The original Python example and the Jupyter notebook
`mechsystem/mass_spring.ipynb` were also executed successfully.

The notebook requires `pythreejs` and `ipykernel`.

## Results

- [Simulation summary](structures/structures_summary.csv)
- [Chain trajectory](structures/chain_trajectory.csv)
- [Crane trajectory](structures/crane_trajectory.csv)
- [Double pendulum trajectory](structures/double_pendulum_trajectory.csv)
- [Spinning top trajectory](structures/spinning_top_trajectory.csv)
