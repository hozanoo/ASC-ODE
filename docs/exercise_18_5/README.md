
# Exercise 18.5 – Automatic Differentiation

## AutoDiff Extensions

The `AutoDiff` class in `src/autodiff.hpp` supports:

- Addition, subtraction, multiplication and division
- Unary minus
- Arithmetic operations with scalars
- Mathematical functions: `sin`, `cos`, `exp`, `log`
- Nested AutoDiff for higher-order derivatives

## Legendre Polynomials

The function `LegendrePolynomials` in `src/legendre.hpp`
implements the recurrence relation

$$
P_0(x)=1,\qquad P_1(x)=x,
$$

$$
P_n(x)=
\frac{2n-1}{n}xP_{n-1}(x)
-\frac{n-1}{n}P_{n-2}(x).
$$

The polynomials and their first derivatives are evaluated
using `AutoDiff<1>` at 1001 points on the interval [-1, 1].

![Legendre polynomials](legendre_polynomials.png)

![Legendre derivatives](legendre_derivatives.png)

## Numerical Validation

The results are compared with NumPy's Legendre polynomials
and their derivatives.

| Degree | Maximum value error | Maximum derivative error |
|---:|---:|---:|
| 0 | 0 | 0 |
| 1 | 0 | 0 |
| 2 | 0 | 0 |
| 3 | 8.88178420e-16 | 1.77635684e-15 |
| 4 | 7.77156117e-16 | 5.32907052e-15 |
| 5 | 1.05471187e-15 | 9.76996262e-15 |

All errors are within the tolerance of 1e-12.

## Tests

The Catch2 tests in `tests/test_autodiff.cpp` verify
arithmetic operators, scalar operations, mathematical
functions and second derivatives.

All five AutoDiff test cases passed.

## Build and Run

```bash
cmake -S . -B build
cmake --build build -j4

ctest --test-dir build --output-on-failure

python3 demos/experiment_legendre_18_5.py
```

## Results

- [Polynomial and derivative data](legendre_data.txt)
- [Numerical errors](legendre_errors.csv)
