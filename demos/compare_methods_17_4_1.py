
from pathlib import Path
import subprocess
import csv
import numpy as np
import matplotlib.pyplot as plt

root = Path(__file__).resolve().parents[1]
folder = root / "docs" / "exercise_17_4_1"
folder.mkdir(parents=True, exist_ok=True)

previous = root / "docs" / "exercise_17_2_2"

experiments = [
    (4, 100),
    (4, 1000),
    (4, 10000),
    (40, 1000),
    (40, 10000),
    (40, 100000),
]

methods = {
    "explicit": "Explicit Euler",
    "implicit": "Implicit Euler",
    "crank_nicolson": "Crank-Nicolson",
}

results = []

for end_time, steps in experiments:

    tau = end_time * np.pi / steps
    experiment = f"T{end_time}pi_N{steps}"

    fig, axes = plt.subplots(3, 2, figsize=(14, 14))

    for row, (method, label) in enumerate(methods.items()):

        name = f"{method}_{experiment}"
        datafile = folder / f"{name}.txt"

        # Reuse previously computed Explicit Euler data
        old_file = previous / f"explicit_euler_{experiment}.txt"

        if method == "explicit" and old_file.exists():
            datafile = old_file
        else:
            subprocess.run(
                [
                    str(root / "build/test_ode"),
                    str(steps),
                    str(end_time),
                    str(datafile),
                    method,
                ],
                check=True,
                stdout=subprocess.DEVNULL,
            )

        t, u, v = np.loadtxt(datafile).T

        # Exact solution
        u_exact = np.cos(t)
        v_exact = -np.sin(t)

        # Numerical error and energy
        error = np.hypot(u - u_exact, v - v_exact)
        energy = 0.5 * (u**2 + v**2)

        results.append({
            "method": label,
            "T_pi": end_time,
            "steps": steps,
            "tau": tau,
            "end_error": error[-1],
            "max_error": np.max(error),
            "energy_ratio": energy[-1] / energy[0],
        })

        # Time evolution
        ax = axes[row, 0]

        ax.plot(t, u, label="Position")
        ax.plot(t, v, label="Velocity")
        ax.plot(t, u_exact, "--", label="Exact position")

        ax.set_title(f"{label} - Time evolution")
        ax.set_xlabel("Time")
        ax.set_ylabel("Value")
        ax.legend()
        ax.grid()

        # Phase portrait
        ax = axes[row, 1]

        theta = np.linspace(0, 2 * np.pi, 1000)

        ax.plot(u, v, label=label)
        ax.plot(
            np.cos(theta),
            -np.sin(theta),
            "--",
            label="Exact solution",
        )

        ax.set_title(f"{label} - Phase portrait")
        ax.set_xlabel("Position")
        ax.set_ylabel("Velocity")
        ax.set_aspect("equal", adjustable="box")
        ax.legend()
        ax.grid()

    fig.suptitle(
        f"Mass-Spring System: T = {end_time}π, N = {steps}"
    )

    fig.tight_layout()
    fig.savefig(
        folder / f"comparison_{experiment}.png",
        dpi=300,
    )
    plt.close(fig)

    print(f"Completed: {experiment}")

# Save quantitative results
with open(
    folder / "mass_spring_comparison.csv",
    "w",
    newline=""
) as file:

    writer = csv.DictWriter(
        file,
        fieldnames=list(results[0].keys()),
    )

    writer.writeheader()
    writer.writerows(results)

# Print numerical results
print("\nNumerical comparison:")
print(
    f"{'Method':<16} {'T':>5} {'N':>8} "
    f"{'tau':>12} {'End error':>14} "
    f"{'Max error':>14} {'Energy ratio':>14}"
)

for r in results:
    print(
        f"{r['method']:<16} "
        f"{r['T_pi']:>3}pi "
        f"{r['steps']:8d} "
        f"{r['tau']:12.6f} "
        f"{r['end_error']:14.6e} "
        f"{r['max_error']:14.6e} "
        f"{r['energy_ratio']:14.6e}"
    )

# Convergence and energy comparison
fig, axes = plt.subplots(2, 2, figsize=(12, 9))

for col, end_time in enumerate([4, 40]):

    for label in methods.values():

        subset = sorted(
            [
                r for r in results
                if r["method"] == label
                and r["T_pi"] == end_time
            ],
            key=lambda r: r["tau"],
        )

        tau = [r["tau"] for r in subset]
        errors = [r["end_error"] for r in subset]
        ratios = [r["energy_ratio"] for r in subset]

        axes[0, col].loglog(
            tau, errors, "o-", label=label
        )

        axes[1, col].semilogy(
            tau, ratios, "o-", label=label
        )

    axes[0, col].set_title(f"Final error - T = {end_time}π")
    axes[0, col].set_ylabel("Final state error")
    axes[0, col].set_xlabel("Step size")

    axes[1, col].set_title(f"Energy ratio - T = {end_time}π")
    axes[1, col].set_ylabel("E(T) / E(0)")
    axes[1, col].set_xlabel("Step size")
    axes[1, col].set_xscale("log")
    axes[1, col].axhline(
        1, color="black", linestyle="--",
        label="Exact energy"
    )

    for ax in axes[:, col]:
        ax.grid(True, which="both")
        ax.legend()

fig.tight_layout()
fig.savefig(
    folder / "mass_spring_convergence.png",
    dpi=300,
)
plt.close(fig)

print("\nResults saved in:", folder)
