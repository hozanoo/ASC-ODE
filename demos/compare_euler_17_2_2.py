
from pathlib import Path
import subprocess
import csv
import numpy as np
import matplotlib.pyplot as plt

root = Path(__file__).resolve().parents[1]
folder = root / "docs" / "exercise_17_2_2"
folder.mkdir(parents=True, exist_ok=True)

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
    "improved": "Improved Euler",
}

results = []

for end_time, steps in experiments:
    for method, label in methods.items():

        name = f"{method}_euler_T{end_time}pi_N{steps}"
        datafile = folder / f"{name}.txt"

        # Run the simulation
        # Preserve existing Explicit Euler results
        if method == "improved" or not datafile.exists():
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
        tau = end_time * np.pi / steps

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

        if method == "improved":

            # Time evolution
            plt.figure(figsize=(10, 5))
            plt.plot(t, u, label="Position")
            plt.plot(t, v, label="Velocity")
            plt.plot(t, u_exact, "--", label="Exact position")
            plt.xlabel("Time")
            plt.ylabel("Value")
            plt.title(
                f"{label} - T = {end_time}π, N = {steps}"
            )
            plt.legend()
            plt.grid()
            plt.tight_layout()
            plt.savefig(folder / f"{name}_time.png", dpi=300)
            plt.close()

            # Phase portrait
            plt.figure(figsize=(6, 6))
            plt.plot(u, v, label=label)

            theta = np.linspace(0, 2 * np.pi, 1000)
            plt.plot(
                np.cos(theta),
                -np.sin(theta),
                "--",
                label="Exact solution",
            )

            plt.xlabel("Position")
            plt.ylabel("Velocity")
            plt.title(
                f"{label} - T = {end_time}π, N = {steps}"
            )
            plt.axis("equal")
            plt.legend()
            plt.grid()
            plt.tight_layout()
            plt.savefig(folder / f"{name}_phase.png", dpi=300)
            plt.close()

# Save numerical results as CSV
with open(folder / "euler_comparison.csv", "w", newline="") as file:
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

# Comparison of both methods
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
        energy_errors = [
            abs(r["energy_ratio"] - 1)
            for r in subset
        ]

        axes[0, col].loglog(tau, errors, "o-", label=label)
        axes[1, col].loglog(tau, energy_errors, "o-", label=label)

    axes[0, col].set_title(f"End error - T = {end_time}π")
    axes[0, col].set_ylabel("End error")

    axes[1, col].set_title(f"Energy error - T = {end_time}π")
    axes[1, col].set_ylabel("|E(T)/E(0) - 1|")

    for ax in axes[:, col]:
        ax.set_xlabel("Step size")
        ax.grid(True, which="both")
        ax.legend()

fig.tight_layout()
fig.savefig(folder / "euler_comparison.png", dpi=300)
plt.close(fig)

print("\nResults saved in:", folder)
