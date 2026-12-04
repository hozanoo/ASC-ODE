
from pathlib import Path
import subprocess
import numpy as np
import matplotlib.pyplot as plt
from numpy.polynomial.legendre import Legendre

root = Path(__file__).resolve().parents[1]
folder = root / "docs" / "exercise_18_5"
folder.mkdir(parents=True, exist_ok=True)

order = 5
datafile = folder / "legendre_data.txt"

# Evaluate polynomials and derivatives using C++ AutoDiff
with open(datafile, "w") as file:
    subprocess.run(
        [str(root / "build" / "demo_legendre")],
        stdout=file,
        check=True,
    )

data = np.loadtxt(datafile)

x = data[:, 0]
values = data[:, 1:7]
derivatives = data[:, 7:13]

# Validate against NumPy Legendre polynomials
results = []

print(
    f"{'Degree':>6} "
    f"{'Max value error':>20} "
    f"{'Max derivative error':>22}"
)

for n in range(order + 1):

    polynomial = Legendre.basis(n)

    exact_values = polynomial(x)
    exact_derivatives = polynomial.deriv()(x)

    value_error = np.max(
        np.abs(values[:, n] - exact_values)
    )

    derivative_error = np.max(
        np.abs(derivatives[:, n] - exact_derivatives)
    )

    results.append(
        [n, value_error, derivative_error]
    )

    np.testing.assert_allclose(
        values[:, n],
        exact_values,
        rtol=0,
        atol=1e-12,
    )

    np.testing.assert_allclose(
        derivatives[:, n],
        exact_derivatives,
        rtol=0,
        atol=1e-12,
    )

    print(
        f"{n:6d} "
        f"{value_error:20.8e} "
        f"{derivative_error:22.8e}"
    )

np.savetxt(
    folder / "legendre_errors.csv",
    results,
    delimiter=",",
    header="degree,max_value_error,max_derivative_error",
    comments="",
    fmt=["%d", "%.16e", "%.16e"],
)

# Legendre polynomials
fig, ax = plt.subplots(figsize=(10, 6))

for n in range(order + 1):
    ax.plot(x, values[:, n], label=rf"$P_{n}(x)$")

ax.set_title("Legendre Polynomials")
ax.set_xlabel("x")
ax.set_ylabel(r"$P_n(x)$")
ax.set_xlim(-1, 1)
ax.axhline(0, color="black", linewidth=0.5)
ax.legend()
ax.grid(True)

fig.tight_layout()
fig.savefig(
    folder / "legendre_polynomials.png",
    dpi=300,
)
plt.close(fig)

# Derivatives computed using AutoDiff
fig, ax = plt.subplots(figsize=(10, 6))

for n in range(order + 1):
    ax.plot(
        x,
        derivatives[:, n],
        label=rf"$P'_{n}(x)$",
    )

ax.set_title("Legendre Polynomial Derivatives using AutoDiff")
ax.set_xlabel("x")
ax.set_ylabel(r"$P'_n(x)$")
ax.set_xlim(-1, 1)
ax.axhline(0, color="black", linewidth=0.5)
ax.legend()
ax.grid(True)

fig.tight_layout()
fig.savefig(
    folder / "legendre_derivatives.png",
    dpi=300,
)
plt.close(fig)

print("\nAll polynomial and derivative checks passed.")
print("Results saved in:", folder)
