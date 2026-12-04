
# Exercise 18.6 – Nonlinear Pendulum with AutoDiff

## Pendulum Model

$$
\alpha''=-\frac{g}{l}\sin(\alpha).
$$

With $x_0=\alpha$ and $x_1=\alpha'$, the first-order
system is

$$
f(x)=
\begin{pmatrix}
x_1\\
-\frac{g}{l}\sin(x_0)
\end{pmatrix}.
$$

The analytical Jacobian is

$$
Df(x)=
\begin{pmatrix}
0 & 1\\
-\frac{g}{l}\cos(x_0) & 0
\end{pmatrix}.
$$

## Implementation

The class `PendulumAD` is implemented in
`src/pendulum_ad.hpp`.

The templated function `T_evaluate` is used with
two different data types:

| Type | Computation |
|---|---|
| `double` | Function evaluation |
| `AutoDiff<2>` | Automatic Jacobian evaluation |

The right-hand side is implemented only once.

## Tests

The automatically computed Jacobian is compared with
the analytical Jacobian for the following parameters:

- Pendulum length: 2 m
- Gravity: 9.81 m/s²
- Angular velocity: 0.7 rad/s
- Angles: 0, 0.5, -1.2 and 2.5 rad
- Absolute tolerance: 1e-12 for the Jacobian entries

The function values and all Jacobian entries passed
the Catch2 test.

## Run

```bash
cmake --build build -j4
ctest --test-dir build --output-on-failure
```
