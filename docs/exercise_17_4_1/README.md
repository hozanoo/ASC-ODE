
# Exercise 17.4.1 – Implicit Euler and Crank-Nicolson

## Time-Stepping Methods

The following time-stepping methods are available in
`src/timestepper.hpp`:

| Class | Method | Order |
|---|---|---:|
| `ExplicitEuler` | Explicit Euler | 1 |
| `ImprovedEuler` | Explicit midpoint | 2 |
| `ImplicitEuler` | Implicit Euler | 1 |
| `CrankNicolson` | Crank-Nicolson | 2 |

The Crank-Nicolson method was implemented using the
existing function algebra and Newton solver:

$$
y_{n+1}=y_n+\frac{\tau}{2}
\left(f(y_n)+f(y_{n+1})\right).
$$

The equation solved in each time step is

$$
F(y)=y-y_n-\frac{\tau}{2}
\left(f(y_n)+f(y)\right)=0.
$$

## Mass-Spring System

The system is described by

$$
m\ddot{u}+ku=0.
$$

With $v=\dot{u}$, the first-order system becomes

$$
y'=
\begin{pmatrix}
v\\
-\frac{k}{m}u
\end{pmatrix}.
$$

For $m=k=1$ and $y(0)=(1,0)^T$, the exact solution is

$$
u(t)=\cos(t),\qquad v(t)=-\sin(t).
$$

The mechanical energy is

$$
E(t)=\frac{1}{2}(u(t)^2+v(t)^2).
$$

### Final State Error

| T | N | Explicit Euler | Implicit Euler | Crank-Nicolson |
|---|---:|---:|---:|---:|
| 4π | 100 | 1.192844e+00 | 5.449516e-01 | 1.649743e-02 |
| 4π | 1000 | 8.215375e-02 | 7.591709e-02 | 1.653629e-04 |
| 4π | 10000 | 7.926933e-03 | 7.864591e-03 | 1.653668e-06 |
| 40π | 1000 | 2.524192e+03 | 9.996860e-01 | 1.647892e-01 |
| 40π | 10000 | 1.202348e+00 | 5.459491e-01 | 1.653629e-03 |
| 40π | 100000 | 8.215757e-02 | 7.592016e-02 | 1.653668e-05 |

### Energy Ratio

| T | N | Explicit Euler | Implicit Euler | Crank-Nicolson |
|---|---:|---:|---:|---:|
| 4π | 100 | 4.791282 | 0.208712 | 1.000000 |
| 4π | 1000 | 1.171050 | 0.853934 | 1.000000 |
| 4π | 10000 | 1.015917 | 0.984333 | 1.000000 |
| 40π | 1000 | 6.375548e+06 | 1.568493e-07 | 1.000000 |
| 40π | 10000 | 4.850162 | 0.206179 | 1.000000 |
| 40π | 100000 | 1.171065 | 0.853924 | 1.000000 |

### Time Evolution and Phase Portraits

T = 4π, N = 100

![Mass-spring comparison](comparison_T4pi_N100.png)

T = 40π, N = 1000

![Long-term comparison](comparison_T40pi_N1000.png)

T = 40π, N = 100000

![Fine time-step comparison](comparison_T40pi_N100000.png)

![Error and energy comparison](mass_spring_convergence.png)

Explicit Euler increases the amplitude and energy,
while Implicit Euler introduces artificial damping.

Crank-Nicolson preserves the energy of the harmonic
oscillator up to numerical errors, but still introduces
a phase error.

For the eigenvalues $\lambda=\pm i$, the energy
amplification factors are

$$
\frac{E_{n+1}}{E_n}
=
\begin{cases}
1+\tau^2 & \text{Explicit Euler},\\
(1+\tau^2)^{-1} & \text{Implicit Euler},\\
1 & \text{Crank-Nicolson}.
\end{cases}
$$

## Convergence Orders

The mass-spring system is solved up to $T=2\pi$ with
$N=2^4,2^5,\ldots,2^{12}$ time steps.

The exact final state is $y(T)=(1,0)^T$.

The error and estimated convergence order are computed as

$$
e(\tau)=\|y_N-y(T)\|_2,
$$

$$
p=\log_2\left(\frac{e(\tau)}{e(\tau/2)}\right).
$$

### Final State Errors

| N | Explicit Euler | Improved Euler | Implicit Euler | Crank-Nicolson |
|---:|---:|---:|---:|---:|
| 16 | 2.212642e+00 | 1.644984e-01 | 7.024650e-01 | 7.890717e-02 |
| 32 | 8.385503e-01 | 4.045729e-02 | 4.577934e-01 | 2.007010e-02 |
| 64 | 3.600318e-01 | 1.009501e-02 | 2.648713e-01 | 5.039306e-03 |
| 128 | 1.666114e-01 | 2.523299e-03 | 1.428274e-01 | 1.261193e-03 |
| 256 | 8.014252e-02 | 6.308208e-04 | 7.419698e-02 | 3.153837e-04 |
| 512 | 3.930426e-02 | 1.577057e-04 | 3.781790e-02 | 7.885126e-05 |
| 1024 | 1.946336e-02 | 3.942650e-05 | 1.909177e-02 | 1.971315e-05 |
| 2048 | 9.684858e-03 | 9.856628e-06 | 9.591961e-03 | 4.928308e-06 |
| 4096 | 4.830770e-03 | 2.464157e-06 | 4.807546e-03 | 1.232078e-06 |

### Measured Orders

| Method | Expected order | Measured order |
|---|---:|---:|
| Explicit Euler | 1 | 1.003478 |
| Improved Euler | 2 | 2.000000 |
| Implicit Euler | 1 | 0.996525 |
| Crank-Nicolson | 2 | 1.999998 |

The measured orders are calculated using N = 2048
and N = 4096.

![Convergence orders](convergence/convergence_orders.png)

All four methods achieve their expected convergence orders.

## Automated Tests

The convergence tests are implemented in
`tests/test_convergence.cpp` using Catch2.

The function `requireConvergenceOrder` computes the
numerical convergence order and checks

```cpp
REQUIRE(
  std::abs(measuredOrder - expectedOrder)
  <= tolerance
);
```

The tolerance is 0.1.

| Test | Result |
|---|---|
| Explicit Euler convergence | PASSED |
| Improved Euler convergence | PASSED |
| Implicit Euler convergence | PASSED |
| Crank-Nicolson convergence | PASSED |

```text
All tests passed (20 assertions in 4 test cases)
```

The test function can be reused for additional
time-stepping methods.

Run the tests with:

```bash
ctest --test-dir build --output-on-failure
```

## RC Circuit

The RC circuit is implemented in `demos/test_rc.cpp`.

Using Ohm's law and Kirchhoff's voltage law,

$$
U_R=RI,\qquad
I=C\frac{dU_C}{dt},
$$

$$
U_0=U_R+U_C,
$$

we obtain

$$
RC\frac{dU_C}{dt}+U_C=\cos(100\pi t),
\qquad U_C(0)=0.
$$

Introducing time as an additional state variable gives
the autonomous system

$$
y=
\begin{pmatrix}
s\\
U_C
\end{pmatrix},
\qquad
y'=
\begin{pmatrix}
1\\
\frac{\cos(100\pi s)-U_C}{RC}
\end{pmatrix}.
$$

The Jacobian is

$$
Df(y)=
\begin{pmatrix}
0 & 0\\
-\frac{100\pi\sin(100\pi s)}{RC}
&
-\frac{1}{RC}
\end{pmatrix}.
$$

### Exact Solution

With $a=RC$ and $\omega=100\pi$,

$$
U_C(t)=
\frac{
\cos(\omega t)+a\omega\sin(\omega t)-e^{-t/a}
}{
1+(a\omega)^2
}.
$$

### Parameters

| Parameter | Case A | Case B |
|---|---:|---:|
| R | 1 | 100 |
| C | 1 | 1e-6 |
| RC | 1 | 1e-4 |
| Eigenvalue | -1 | -10000 |

The simulation end-time is T = 0.1.

The number of time steps is varied between
50 and 5000.

### Case A – Maximum Absolute Error

| N | Explicit Euler | Implicit Euler | Crank-Nicolson |
|---:|---:|---:|---:|
| 50 | 1.993289e-03 | 1.986702e-03 | 1.011077e-04 |
| 250 | 3.981302e-04 | 3.978657e-04 | 4.209436e-06 |
| 500 | 1.990320e-04 | 1.989659e-04 | 1.053801e-06 |
| 1000 | 9.950774e-05 | 9.949121e-05 | 2.634375e-07 |
| 5000 | 1.990056e-05 | 1.990007e-05 | 9.070375e-09 |

![Case A, N=50](rc_circuit/case_A_N50_comparison.png)

![Case A, N=5000](rc_circuit/case_A_N5000_comparison.png)

All three methods remain stable. Crank-Nicolson
produces smaller errors than both Euler methods.

### Case B – Maximum Absolute Error

| N | Explicit Euler | Implicit Euler | Crank-Nicolson |
|---:|---:|---:|---:|
| 50 | 8.739064e+63 | 5.617455e-02 | 8.178940e-01 |
| 250 | 1.908723e+119 | 1.830807e-01 | 3.513040e-01 |
| 500 | 1.136188e+00 | 1.984604e-01 | 1.352018e-01 |
| 1000 | 3.680098e-01 | 1.322369e-01 | 3.451202e-02 |
| 5000 | 4.022612e-02 | 3.402361e-02 | 1.230394e-03 |

![Case B, N=50](rc_circuit/case_B_N50_comparison.png)

![Case B, N=250](rc_circuit/case_B_N250_comparison.png)

![Case B, N=500](rc_circuit/case_B_N500_comparison.png)

![Case B, N=1000](rc_circuit/case_B_N1000_comparison.png)

![Case B, N=5000](rc_circuit/case_B_N5000_comparison.png)

## Stability and Stiffness

For the decaying mode of the RC circuit,

$$
\lambda=-\frac{1}{RC},
\qquad z=\tau\lambda.
$$

The stability functions are

$$
g_{\mathrm{EE}}(z)=1+z,
$$

$$
g_{\mathrm{IE}}(z)=\frac{1}{1-z},
$$

$$
g_{\mathrm{CN}}(z)=\frac{2+z}{2-z}.
$$

The stability condition for Explicit Euler is

$$
|g_{\mathrm{EE}}(z)|\leq 1
\quad\Longrightarrow\quad
\tau\leq 2RC.
$$

For Case A, the stability limit is 2.
For Case B, it is 0.0002.

| Step size | Explicit Euler amplification magnitude (Case B) |
|---:|---:|
| 0.002 | 19 |
| 0.0004 | 3 |
| 0.0002 | 1 |
| 0.0001 | 0 |
| 0.00002 | 0.8 |

Explicit Euler becomes unstable for step sizes
above the stability limit. At the boundary, its
homogeneous mode oscillates without decay.

Implicit Euler and Crank-Nicolson are A-stable.
However,

$$
\lim_{z\to-\infty}g_{\mathrm{IE}}(z)=0,
$$

$$
\lim_{z\to-\infty}g_{\mathrm{CN}}(z)=-1.
$$

Implicit Euler is L-stable and strongly damps fast
decaying modes. Crank-Nicolson is not L-stable and
can produce artificial transient oscillations.

For Case B with N = 50, the maximum error of
Crank-Nicolson is approximately 0.818, compared
with 0.056 for Implicit Euler.

The period of the voltage source is 0.02.
Case B has a decay time of RC = 0.0001, which is
200 times smaller than the forcing period.

Case B is therefore stiff, while Case A is non-stiff.

| Method | A-stable | L-stable |
|---|---|---|
| Explicit Euler | No | No |
| Implicit Euler | Yes | Yes |
| Crank-Nicolson | Yes | No |

![Stability comparison](rc_circuit/rc_stability_comparison.png)

## Files

| File | Description |
|---|---|
| `src/timestepper.hpp` | Time-stepping methods |
| `demos/test_ode.cpp` | Mass-spring simulation |
| `demos/test_rc.cpp` | RC circuit simulation |
| `tests/test_convergence.cpp` | Catch2 convergence tests |
| `demos/compare_methods_17_4_1.py` | Mass-spring experiments |
| `demos/convergence_17_4_1.py` | Convergence measurements |
| `demos/experiment_rc_17_4_1.py` | RC circuit experiments |

## Build and Run

```bash
git submodule update --init --recursive

cmake -S . -B build
cmake --build build -j4

ctest --test-dir build --output-on-failure

python3 demos/compare_methods_17_4_1.py
python3 demos/convergence_17_4_1.py
python3 demos/experiment_rc_17_4_1.py
```

The experiment scripts require NumPy and Matplotlib.
Catch2 is downloaded automatically during CMake configuration.

## Results

- [Mass-spring results](mass_spring_comparison.csv)
- [Convergence results](convergence/convergence_results.csv)
- [Convergence summary](convergence/convergence_summary.csv)
- [RC circuit results](rc_circuit/rc_comparison.csv)
