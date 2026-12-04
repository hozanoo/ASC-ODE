
from pathlib import Path
import subprocess
import tempfile
import csv
import numpy as np
import matplotlib.pyplot as plt

root = Path(__file__).resolve().parents[1]
folder = root / "docs" / "exercise_19_5" / "convergence"
folder.mkdir(parents=True, exist_ok=True)

T = 2 * np.pi
step_counts = [2**k for k in range(4, 13)]
exact = np.array([1.0, 0.0])

# Method, number of stages, expected order, coarse test grid
methods = [
    ("gauss", 1, 2, 128),
    ("gauss", 2, 4, 64),
    ("gauss", 3, 6, 16),
    ("radau", 1, 1, 2048),
    ("radau", 2, 3, 64),
    ("radau", 3, 5, 32),
]

results = []
summary = []

fig, axes = plt.subplots(1, 2, figsize=(14, 6))

with tempfile.TemporaryDirectory() as temp:

    datafile = Path(temp) / "solution.txt"

    for method, stages, expected, test_steps in methods:

        name = (
            "Gauss-Legendre"
            if method == "gauss"
            else "Radau IIA"
        )

        label = f"{name} ({stages})"

        errors = []
        taus = []
        orders = []

        previous_error = None

        print(f"\n{label} - Expected order: {expected}")
        print(
            f"{'N':>6} {'tau':>14} "
            f"{'End error':>16} {'Order':>12}"
        )

        for steps in step_counts:

            tau = T / steps

            subprocess.run(
                [
                    str(root / "build/test_ode"),
                    str(steps),
                    "2",
                    str(datafile),
                    method,
                    str(stages),
                ],
                check=True,
                stdout=subprocess.DEVNULL,
            )

            data = np.loadtxt(datafile)

            if data.shape != (steps + 1, 3):
                raise RuntimeError("Incomplete simulation")

            if not np.all(np.isfinite(data)):
                raise RuntimeError("Non-finite solution")

            final = data[-1, 1:]
            error = np.linalg.norm(final - exact)

            p = np.nan

            if (
                previous_error is not None
                and previous_error > 0
                and error > 0
            ):
                p = np.log2(previous_error / error)

            results.append({
                "method": name,
                "stages": stages,
                "expected_order": expected,
                "steps": steps,
                "tau": tau,
                "final_u": final[0],
                "final_v": final[1],
                "end_error": error,
                "measured_order": p,
            })

            taus.append(tau)
            errors.append(error)
            orders.append(p)

            previous_error = error

            print(
                f"{steps:6d} "
                f"{tau:14.6e} "
                f"{error:16.8e} "
                f"{p:12.6f}"
            )

        # Measure the order before roundoff dominates
        coarse_index = step_counts.index(test_steps)
        fine_index = coarse_index + 1

        measured = orders[fine_index]

        summary.append({
            "method": name,
            "stages": stages,
            "expected_order": expected,
            "coarse_steps": test_steps,
            "fine_steps": 2 * test_steps,
            "coarse_error": errors[coarse_index],
            "fine_error": errors[fine_index],
            "measured_order": measured,
            "order_deviation": abs(measured - expected),
            "finest_grid_error": errors[-1],
        })

        # Error and theoretical reference slope
        tau_array = np.array(taus)
        error_array = np.array(errors)

        line, = axes[0].loglog(
            tau_array,
            np.where(error_array > 0, error_array, np.nan),
            "o-",
            label=f"{label}, p={expected}",
        )

        reference = (
            errors[0]
            * (tau_array / tau_array[0])**expected
        )

        axes[0].loglog(
            tau_array,
            reference,
            "--",
            color=line.get_color(),
            alpha=0.5,
        )

        # Observed convergence orders
        axes[1].semilogx(
            tau_array[1:],
            orders[1:],
            "o-",
            color=line.get_color(),
            label=label,
        )


axes[0].axhline(
    np.finfo(float).eps,
    color="black",
    linestyle=":",
    label="Machine epsilon",
)

axes[0].set_title("Global Error")
axes[0].set_xlabel("Step size")
axes[0].set_ylabel("Final state error")

axes[1].set_title("Observed Convergence Order")
axes[1].set_xlabel("Step size")
axes[1].set_ylabel("Estimated order")

for ax in axes:
    ax.grid(True, which="both")
    ax.legend(fontsize=8)

fig.tight_layout()
fig.savefig(folder / "rk_convergence_orders.png", dpi=300)
plt.close(fig)


# Save detailed measurements and selected convergence orders
for filename, rows in [
    ("rk_convergence_results.csv", results),
    ("rk_convergence_summary.csv", summary),
]:

    with open(folder / filename, "w", newline="") as file:

        writer = csv.DictWriter(
            file,
            fieldnames=list(rows[0].keys()),
        )

        writer.writeheader()
        writer.writerows(rows)


print("\nConvergence summary:")
print(
    f"{'Method':<18} {'Stages':>6} "
    f"{'Expected':>10} {'Measured':>12} "
    f"{'Deviation':>12}"
)

for r in summary:

    print(
        f"{r['method']:<18} "
        f"{r['stages']:6d} "
        f"{r['expected_order']:10d} "
        f"{r['measured_order']:12.6f} "
        f"{r['order_deviation']:12.6f}"
    )

print(f"\nCompleted {len(results)} simulations.")
print("Results saved in:", folder)
