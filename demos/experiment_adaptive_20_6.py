
from pathlib import Path
import subprocess
import csv
import numpy as np
import matplotlib.pyplot as plt

root = Path(__file__).resolve().parents[1]
folder = root / "docs" / "exercise_20_6" / "tolerance"
folder.mkdir(parents=True, exist_ok=True)

datafile = folder / "adaptive_tolerance_results.csv"

# Run the adaptive C++ simulations
with open(datafile, "w") as file:
    subprocess.run(
        [str(root / "build" / "demo_adaptive_20_6")],
        stdout=file,
        check=True,
    )

with open(datafile, newline="") as file:
    results = list(csv.DictReader(file))

if len(results) != 12:
    raise RuntimeError("Unexpected number of simulations")

controls = {
    "per_unit_time": ("Per Unit Time", 1.5),
    "per_step": ("Per Step", 1.0),
}

summary = []

fig, axes = plt.subplots(2, 2, figsize=(13, 10))

for control, (label, expected) in controls.items():

    rows = sorted(
        [r for r in results if r["control"] == control],
        key=lambda r: float(r["tolerance"]),
        reverse=True,
    )

    tol = np.array([
        float(r["tolerance"]) for r in rows
    ])

    end_error = np.array([
        float(r["end_error"]) for r in rows
    ])

    max_error = np.array([
        float(r["max_error"]) for r in rows
    ])

    accepted = np.array([
        int(r["accepted"]) for r in rows
    ])

    rejected = np.array([
        int(r["rejected"]) for r in rows
    ])

    mean_tau = np.array([
        float(r["mean_tau"]) for r in rows
    ])

    if not np.all(np.isfinite(end_error)):
        raise RuntimeError("Non-finite numerical error")

    if np.any(end_error <= 0):
        raise RuntimeError("Non-positive numerical error")

    # Fit the error scaling using the four smallest tolerances
    slope, intercept = np.polyfit(
        np.log(tol[-4:]),
        np.log(end_error[-4:]),
        1,
    )

    summary.append({
        "control": control,
        "expected_scaling": expected,
        "measured_scaling": slope,
        "absolute_deviation": abs(slope - expected),
    })

    print(f"\n{label}")

    print(
        f"{'Tolerance':>12} "
        f"{'End error':>14} "
        f"{'Max error':>14} "
        f"{'Accepted':>10} "
        f"{'Rejected':>10} "
        f"{'Mean tau':>14}"
    )

    for i in range(len(tol)):

        print(
            f"{tol[i]:12.2e} "
            f"{end_error[i]:14.6e} "
            f"{max_error[i]:14.6e} "
            f"{accepted[i]:10d} "
            f"{rejected[i]:10d} "
            f"{mean_tau[i]:14.6e}"
        )

    print(f"Expected scaling: {expected:.6f}")
    print(f"Measured scaling: {slope:.6f}")

    # Final error and theoretical scaling
    line, = axes[0, 0].loglog(
        tol,
        end_error,
        "o-",
        label=label,
    )

    reference = (
        end_error[-1]
        * (tol / tol[-1])**expected
    )

    axes[0, 0].loglog(
        tol,
        reference,
        "--",
        color=line.get_color(),
        alpha=0.6,
        label=f"Reference slope {expected:g}",
    )

    # Maximum state error
    axes[0, 1].loglog(
        tol, max_error, "o-", label=label
    )

    # Accepted and rejected steps
    line, = axes[1, 0].loglog(
        tol,
        accepted,
        "o-",
        label=f"{label}: accepted",
    )

    axes[1, 0].loglog(
        tol,
        np.where(rejected > 0, rejected, np.nan),
        "s--",
        color=line.get_color(),
        label=f"{label}: rejected",
    )

    # Mean accepted step size
    axes[1, 1].loglog(
        tol,
        mean_tau,
        "o-",
        label=label,
    )


axes[0, 0].set_title("Final State Error")
axes[0, 0].set_ylabel("Final state error")

axes[0, 1].set_title("Maximum State Error")
axes[0, 1].set_ylabel("Maximum state error")

axes[1, 0].set_title("Accepted and Rejected Steps")
axes[1, 0].set_ylabel("Number of steps")

axes[1, 1].set_title("Mean Step Size")
axes[1, 1].set_ylabel("Mean step size")

for ax in axes.flat:
    ax.set_xlabel("Tolerance")
    ax.grid(True, which="both")
    ax.legend(fontsize=9)

fig.tight_layout()

fig.savefig(
    folder / "adaptive_tolerance_comparison.png",
    dpi=300,
)

plt.close(fig)


# Save measured error scaling
with open(
    folder / "adaptive_tolerance_summary.csv",
    "w",
    newline="",
) as file:

    writer = csv.DictWriter(
        file,
        fieldnames=list(summary[0].keys()),
    )

    writer.writeheader()
    writer.writerows(summary)


print("\nError scaling summary:")

for row in summary:

    print(
        f"{row['control']:<16} "
        f"expected={row['expected_scaling']:.6f} "
        f"measured={row['measured_scaling']:.6f}"
    )

print("\nResults saved in:", folder)
