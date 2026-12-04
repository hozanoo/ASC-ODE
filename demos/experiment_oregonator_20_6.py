
from pathlib import Path
import subprocess
import csv
import io
import numpy as np
import matplotlib.pyplot as plt

root = Path(__file__).resolve().parents[1]
folder = root / "docs" / "exercise_20_6" / "oregonator"
folder.mkdir(parents=True, exist_ok=True)

T = 300.0
atol = 1e-12
rtol = 1e-4

methods = {
    "implicit": "Implicit Euler / Radau IIA",
    "explicit": "Bogacki-Shampine 3(2)",
}

results = []
trajectories = {}

for method, label in methods.items():

    print(f"\nRunning {label}", flush=True)

    datafile = folder / f"oregonator_{method}.txt"

    process = subprocess.run(
        [
            str(root / "build" / "demo_oregonator_20_6"),
            method,
            str(atol),
            str(rtol),
            str(datafile),
        ],
        stdout=subprocess.PIPE,
        text=True,
        check=True,
    )

    rows = list(
        csv.DictReader(io.StringIO(process.stdout))
    )

    if len(rows) != 1:
        raise RuntimeError("Invalid simulation summary")

    row = rows[0]

    results.append(row)

    data = np.loadtxt(datafile)

    if (
        data.ndim != 2
        or data.shape[1] != 7
        or data.shape[0] != int(row["saved_points"])
        or not np.all(np.isfinite(data))
        or data[0, 0] != 0.0
        or data[-1, 0] != T
        or not np.all(np.diff(data[:, 0]) > 0)
        or np.any(data[:, 1:6] < 0)
    ):
        raise RuntimeError("Invalid Oregonator trajectory")

    trajectories[method] = data

    print(f"Accepted steps: {row['accepted']}")
    print(f"Rejected steps: {row['rejected']}")
    print(f"Newton failures: {row['newton_failures']}")
    print(f"Runtime: {float(row['runtime_seconds']):.3f} s")
    print(f"Saved points: {row['saved_points']}")


# Concentrations on a logarithmic scale
fig, axes = plt.subplots(
    2, 1, figsize=(13, 10), sharex=True
)

for ax, (method, label) in zip(axes, methods.items()):

    data = trajectories[method]

    for i in range(5):

        concentration = data[:, i+1]

        ax.semilogy(
            data[:, 0],
            np.where(
                concentration > 0,
                concentration,
                np.nan,
            ),
            label=rf"$c_{i+1}$",
        )

    ax.set_title(label)
    ax.set_ylabel("Concentration")
    ax.grid(True, which="both")
    ax.legend(ncol=5)

axes[-1].set_xlabel("Time")

fig.tight_layout()
fig.savefig(
    folder / "oregonator_concentrations.png",
    dpi=300,
)
plt.close(fig)


# Direct comparison of individual concentrations
fig, axes = plt.subplots(
    3, 2, figsize=(14, 12)
)

for i in range(5):

    ax = axes.flat[i]

    for method, label in methods.items():

        data = trajectories[method]
        concentration = data[:, i+1]

        ax.semilogy(
            data[:, 0],
            np.where(
                concentration > 0,
                concentration,
                np.nan,
            ),
            label=label,
        )

    ax.set_title(rf"$c_{i+1}$")
    ax.set_xlabel("Time")
    ax.set_ylabel("Concentration")
    ax.grid(True, which="both")
    ax.legend()

axes.flat[-1].axis("off")

fig.tight_layout()
fig.savefig(
    folder / "oregonator_comparison.png",
    dpi=300,
)
plt.close(fig)


# Sampled accepted time-step sizes
fig, ax = plt.subplots(figsize=(12, 6))

for method, label in methods.items():

    data = trajectories[method]

    ax.semilogy(
        data[1:, 0],
        data[1:, 6],
        label=label,
    )

ax.set_title("Adaptive Time-Step Sizes")
ax.set_xlabel("Time")
ax.set_ylabel("Step size")
ax.grid(True, which="both")
ax.legend()

fig.tight_layout()
fig.savefig(
    folder / "oregonator_step_sizes.png",
    dpi=300,
)
plt.close(fig)


# Compare accepted and rejected steps
fig, ax = plt.subplots(figsize=(9, 6))

x = np.arange(len(results))
width = 0.35

accepted = np.array([
    int(r["accepted"]) for r in results
])

rejected = np.array([
    int(r["rejected"]) for r in results
])

ax.bar(
    x - width/2,
    accepted,
    width,
    label="Accepted",
)

ax.bar(
    x + width/2,
    rejected,
    width,
    label="Rejected",
)

ax.set_xticks(
    x,
    [methods[r["method"]] for r in results],
)

ax.set_yscale("log")
ax.set_ylabel("Number of steps")
ax.set_title("Computational Cost")
ax.grid(True, axis="y", which="both")
ax.legend()

fig.tight_layout()
fig.savefig(
    folder / "oregonator_step_comparison.png",
    dpi=300,
)
plt.close(fig)


# Save numerical results
with open(
    folder / "oregonator_summary.csv",
    "w",
    newline="",
) as file:

    writer = csv.DictWriter(
        file,
        fieldnames=list(results[0].keys()),
    )

    writer.writeheader()
    writer.writerows(results)


# Final comparison
print("\nNumerical comparison:")

print(
    f"{'Method':<28} "
    f"{'Accepted':>12} "
    f"{'Rejected':>12} "
    f"{'Newton failures':>16} "
    f"{'Runtime [s]':>14}"
)

for row in results:

    print(
        f"{methods[row['method']]:<28} "
        f"{int(row['accepted']):12d} "
        f"{int(row['rejected']):12d} "
        f"{int(row['newton_failures']):16d} "
        f"{float(row['runtime_seconds']):14.3f}"
    )

explicit = next(
    r for r in results
    if r["method"] == "explicit"
)

implicit = next(
    r for r in results
    if r["method"] == "implicit"
)

explicit_total = (
    int(explicit["accepted"])
    + int(explicit["rejected"])
)

implicit_total = (
    int(implicit["accepted"])
    + int(implicit["rejected"])
)

print(
    "\nAccepted-step ratio (explicit / implicit):",
    int(explicit["accepted"])
    / int(implicit["accepted"]),
)

print(
    "Total-step ratio (explicit / implicit):",
    explicit_total / implicit_total,
)

print(
    "Runtime ratio (explicit / implicit):",
    float(explicit["runtime_seconds"])
    / float(implicit["runtime_seconds"]),
)


# Compare final concentrations
print("\nFinal concentrations:")

print(
    f"{'Component':<12} "
    f"{'Explicit':>18} "
    f"{'Implicit':>18} "
    f"{'Difference':>18}"
)

for i in range(1, 6):

    key = f"c{i}"

    e = float(explicit[key])
    m = float(implicit[key])

    print(
        f"{key:<12} "
        f"{e:18.10e} "
        f"{m:18.10e} "
        f"{abs(e-m):18.10e}"
    )

print("\nResults saved in:", folder)
