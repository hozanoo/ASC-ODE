
from pathlib import Path
import subprocess
import csv
import numpy as np
import matplotlib.pyplot as plt

root = Path(__file__).resolve().parents[1]

folder = root / "docs" / "exercise_21_8_2" / "energy"
folder.mkdir(parents=True, exist_ok=True)

methods = {
    "explicit": "Explicit Euler",
    "implicit": "Implicit Euler",
    "crank_nicolson": "Crank-Nicolson",
    "verlet": "Stoermer-Verlet",
}

results = {}
summary = []

for method, label in methods.items():

    print(f"\nRunning {label}", flush=True)

    filename = folder / f"{method}_trajectory.csv"

    with open(filename, "w") as file:

        subprocess.run(
            [
                str(
                    root / "build" / "mechsystem"
                    / "demo_pendulum_energy"
                ),
                method,
            ],
            stdout=file,
            check=True,
        )

    data = np.genfromtxt(
        filename,
        delimiter=",",
        names=True,
    )

    values = np.column_stack([
        data[name] for name in data.dtype.names
    ])

    if not np.all(np.isfinite(values)):
        raise RuntimeError("Non-finite simulation results")

    if not np.isclose(data["periods"][-1], 1000.0):
        raise RuntimeError("Final time not reached")

    results[method] = data

    E0 = data["energy"][0]
    Efinal = data["energy"][-1]

    summary.append({
        "method": method,
        "initial_energy": E0,
        "final_energy": Efinal,
        "final_relative_energy_error": (Efinal-E0)/E0,
        "max_sampled_relative_energy_error": np.max(
            np.abs(data["relative_energy_error"])
        ),
    })


# Energy comparison over 1000 periods
fig, ax = plt.subplots(figsize=(12, 6))

for method, label in methods.items():

    data = results[method]

    normalized_energy = (
        data["energy"]/data["energy"][0]
    )

    ax.semilogy(
        data["periods"],
        np.where(
            normalized_energy > 0,
            normalized_energy,
            np.nan,
        ),
        label=label,
    )

ax.axhline(
    1.0,
    color="black",
    linestyle="--",
    label="Exact energy",
)

ax.set_xlabel("Number of periods")
ax.set_ylabel("Normalized energy E(t)/E(0)")
ax.set_title("Long-Time Energy Behaviour")
ax.grid(True, which="both")
ax.legend()

fig.tight_layout()
fig.savefig(
    folder / "energy_comparison.png",
    dpi=300,
)
plt.close(fig)


# Relative energy errors of the second-order methods
fig, ax = plt.subplots(figsize=(12, 6))

for method in ["crank_nicolson", "verlet"]:

    data = results[method]

    ax.plot(
        data["periods"],
        data["relative_energy_error"],
        label=methods[method],
        linewidth=0.8,
    )

ax.axhline(
    0.0,
    color="black",
    linestyle="--",
)

ax.set_xlabel("Number of periods")
ax.set_ylabel("Relative energy error")
ax.set_title("Energy Error of Second-Order Methods")
ax.grid(True)
ax.legend()

fig.tight_layout()
fig.savefig(
    folder / "second_order_energy_error.png",
    dpi=300,
)
plt.close(fig)


# Energy behaviour during the first five periods
fig, axes = plt.subplots(
    2, 2, figsize=(13, 9)
)

for ax, (method, label) in zip(
    axes.flat, methods.items()
):

    data = results[method]
    mask = data["periods"] <= 5.0

    ax.plot(
        data["periods"][mask],
        data["energy"][mask]/data["energy"][0],
    )

    ax.axhline(
        1.0,
        color="black",
        linestyle="--",
        label="Exact energy",
    )

    ax.set_xlabel("Number of periods")
    ax.set_ylabel("Normalized energy")
    ax.set_title(label)
    ax.grid(True)
    ax.legend()

fig.tight_layout()
fig.savefig(
    folder / "energy_first_five_periods.png",
    dpi=300,
)
plt.close(fig)


# Phase-space comparison
fig, axes = plt.subplots(
    2, 2, figsize=(13, 9)
)

for ax, (method, label) in zip(
    axes.flat, methods.items()
):

    data = results[method]

    angle = (
        (data["angle"] + np.pi) % (2*np.pi)
        - np.pi
    )

    ax.plot(
        angle,
        data["velocity"],
        linewidth=0.5,
        alpha=0.7,
    )

    ax.set_xlabel("Angle [rad]")
    ax.set_ylabel("Angular velocity [rad/s]")
    ax.set_title(label)
    ax.grid(True)

fig.tight_layout()
fig.savefig(
    folder / "pendulum_phase_comparison.png",
    dpi=300,
)
plt.close(fig)


# Save numerical summary
with open(
    folder / "energy_summary.csv",
    "w",
    newline="",
) as file:

    writer = csv.DictWriter(
        file,
        fieldnames=list(summary[0].keys()),
    )

    writer.writeheader()
    writer.writerows(summary)


print("\nEnergy comparison")

print(
    f"{'Method':<22} "
    f"{'Initial E':>14} "
    f"{'Final E':>14} "
    f"{'Relative error':>16} "
    f"{'Max sampled error':>18}"
)

for row in summary:

    print(
        f"{methods[row['method']]:<22} "
        f"{row['initial_energy']:14.6e} "
        f"{row['final_energy']:14.6e} "
        f"{row['final_relative_energy_error']:16.6e} "
        f"{row['max_sampled_relative_energy_error']:18.6e}"
    )

print("\nResults saved in:", folder)
