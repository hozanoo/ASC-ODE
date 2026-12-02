
from pathlib import Path
import subprocess
import tempfile
import csv
import numpy as np
import matplotlib.pyplot as plt

root = Path(__file__).resolve().parents[1]
folder = root / "docs" / "exercise_17_4_1" / "convergence"
folder.mkdir(parents=True, exist_ok=True)

T = 2 * np.pi
step_counts = [2**k for k in range(4, 13)]

methods = {
    "explicit": ("Explicit Euler", 1),
    "improved": ("Improved Euler", 2),
    "implicit": ("Implicit Euler", 1),
    "crank_nicolson": ("Crank-Nicolson", 2),
}

results = []
summary = []

fig, ax = plt.subplots(figsize=(10, 7))

with tempfile.TemporaryDirectory() as tempdir:

    datafile = Path(tempdir) / "solution.txt"

    for method, (label, expected_order) in methods.items():

        errors = []
        step_sizes = []
        orders = []

        print(f"\n{label}")
        print(
            f"{'N':>8} {'tau':>14} "
            f"{'End error':>16} {'Order p':>12}"
        )

        for steps in step_counts:

            tau = T / steps

            # Run the numerical simulation up to T = 2*pi
            subprocess.run(
                [
                    str(root / "build/test_ode"),
                    str(steps),
                    "2",
                    str(datafile),
                    method,
                ],
                check=True,
                stdout=subprocess.DEVNULL,
            )

            t, u, v = np.loadtxt(datafile).T

            # Exact final state: y(T) = (1, 0)
            error = np.hypot(u[-1] - 1.0, v[-1])

            # Estimate the convergence order
            if errors:
                order = np.log2(errors[-1] / error)
                orders.append(order)
            else:
                order = None

            errors.append(error)
            step_sizes.append(tau)

            results.append({
                "method": label,
                "steps": steps,
                "tau": tau,
                "final_position": u[-1],
                "final_velocity": v[-1],
                "end_error": error,
                "estimated_order": order,
                "expected_order": expected_order,
            })

            order_text = (
                f"{order:.6f}" if order is not None else "-"
            )

            print(
                f"{steps:8d} {tau:14.8e} "
                f"{error:16.8e} {order_text:>12}"
            )

        # Estimate the asymptotic order from the finest grids
        measured_order = orders[-1]

        summary.append({
            "method": label,
            "measured_order": measured_order,
            "expected_order": expected_order,
            "absolute_deviation": abs(
                measured_order - expected_order
            ),
        })

        ax.loglog(
            step_sizes,
            errors,
            "o-",
            label=f"{label} (p = {measured_order:.3f})",
        )

# Reference slopes
tau_ref = np.array([
    T / step_counts[-1],
    T / step_counts[0],
])

ax.loglog(
    tau_ref,
    tau_ref,
    "k--",
    alpha=0.5,
    label=r"$O(\tau)$",
)

ax.loglog(
    tau_ref,
    tau_ref**2,
    "k:",
    alpha=0.5,
    label=r"$O(\tau^2)$",
)

ax.set_xlabel(r"Step size $\tau$")
ax.set_ylabel(r"Final state error $\|y_N-y(T)\|_2$")
ax.set_title(
    r"Convergence of time-stepping methods ($T=2\pi$)"
)
ax.grid(True, which="both")
ax.legend()

fig.tight_layout()
fig.savefig(
    folder / "convergence_orders.png",
    dpi=300,
)
plt.close(fig)

# Save detailed numerical results
with open(
    folder / "convergence_results.csv",
    "w",
    newline=""
) as file:

    writer = csv.DictWriter(
        file,
        fieldnames=list(results[0].keys()),
    )

    writer.writeheader()
    writer.writerows(results)

# Save measured convergence orders
with open(
    folder / "convergence_summary.csv",
    "w",
    newline=""
) as file:

    writer = csv.DictWriter(
        file,
        fieldnames=list(summary[0].keys()),
    )

    writer.writeheader()
    writer.writerows(summary)

# Print summary
print("\nConvergence order summary:")
print(
    f"{'Method':<18} {'Measured p':>12} "
    f"{'Expected p':>12} {'Deviation':>12}"
)

for r in summary:

    print(
        f"{r['method']:<18} "
        f"{r['measured_order']:12.6f} "
        f"{r['expected_order']:12d} "
        f"{r['absolute_deviation']:12.6f}"
    )

print("\nResults saved in:", folder)
