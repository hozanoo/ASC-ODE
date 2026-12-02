
from pathlib import Path
import subprocess
import csv
import numpy as np
import matplotlib.pyplot as plt

root = Path(__file__).resolve().parents[1]
folder = root / "docs" / "exercise_17_4_1" / "rc_circuit"
folder.mkdir(parents=True, exist_ok=True)

T = 0.1
omega = 100 * np.pi

cases = {
    "A": (1.0, 1.0),
    "B": (100.0, 1e-6),
}

step_counts = [50, 250, 500, 1000, 5000]

methods = {
    "explicit": "Explicit Euler",
    "implicit": "Implicit Euler",
    "crank_nicolson": "Crank-Nicolson",
}

results = []


# Exact solution of the RC circuit
def exact_voltage(t, R, C):
    a = R * C

    return (
        np.cos(omega * t)
        + a * omega * np.sin(omega * t)
        - np.exp(-t / a)
    ) / (1 + (a * omega)**2)


# Stability functions
def stability_function(method, z):

    if method == "explicit":
        return 1 + z

    if method == "implicit":
        return 1 / (1 - z)

    if method == "crank_nicolson":
        return (2 + z) / (2 - z)

    raise ValueError(f"Unknown method: {method}")


t_exact = np.linspace(0, T, 10001)

for case, (R, C) in cases.items():

    eigenvalue = -1 / (R * C)
    tau_critical = 2 * R * C

    print(f"\nCase {case}: R = {R:g}, C = {C:g}")
    print(f"Eigenvalue: {eigenvalue:.6e}")
    print(f"Explicit Euler stability limit: {tau_critical:.6e}")

    for steps in step_counts:

        tau = T / steps
        z = tau * eigenvalue

        experiment = f"case_{case}_N{steps}"

        # Additional transient plots for the stiff case
        columns = 2 if case == "B" else 1

        fig, axes = plt.subplots(
            3,
            columns,
            figsize=(14 if columns == 2 else 10, 12),
            squeeze=False,
        )

        for row, (method, label) in enumerate(methods.items()):

            name = f"{experiment}_{method}"
            datafile = folder / f"{name}.txt"

            # Execute the C++ simulation
            subprocess.run(
                [
                    str(root / "build/test_rc"),
                    str(steps),
                    str(T),
                    str(R),
                    str(C),
                    str(datafile),
                    method,
                ],
                check=True,
                stdout=subprocess.DEVNULL,
            )

            t, u = np.loadtxt(datafile).T

            if len(t) != steps + 1:
                raise RuntimeError(
                    f"Unexpected number of time steps: {name}"
                )

            if not np.all(np.isfinite(u)):
                raise RuntimeError(
                    f"Non-finite numerical solution: {name}"
                )

            # Exact solution and numerical errors
            u_exact = exact_voltage(t, R, C)
            error = np.abs(u - u_exact)

            end_error = abs(
                u[-1] - exact_voltage(T, R, C)
            )

            amplification = abs(
                stability_function(method, z)
            )

            results.append({
                "case": case,
                "R": R,
                "C": C,
                "method": label,
                "T": T,
                "steps": steps,
                "tau": tau,
                "lambda": eigenvalue,
                "z": z,
                "stability_factor": amplification,
                "final_voltage": u[-1],
                "exact_final_voltage": exact_voltage(T, R, C),
                "end_error": end_error,
                "max_error": np.max(error),
                "max_abs_voltage": np.max(np.abs(u)),
            })

            # Full time interval
            ax = axes[row, 0]

            ax.plot(
                t_exact,
                exact_voltage(t_exact, R, C),
                "--",
                label="Exact solution",
            )

            ax.plot(
                t, u,
                "o-",
                markersize=2,
                markevery=max(1, steps // 100),
                label=label,
            )

            ax.set_title(
                f"{label} - |g(z)| = {amplification:.6f}"
            )
            ax.set_xlabel("Time [s]")
            ax.set_ylabel("Capacitor voltage [V]")
            ax.legend()
            ax.grid()

            # Initial transient in the stiff case
            if case == "B":

                ax = axes[row, 1]

                transient_end = 0.006

                mask = t <= transient_end + 1e-12
                t_zoom = np.linspace(
                    0, transient_end, 2000
                )

                ax.plot(
                    t_zoom,
                    exact_voltage(t_zoom, R, C),
                    "--",
                    label="Exact solution",
                )

                ax.plot(
                    t[mask],
                    u[mask],
                    "o-",
                    markersize=3,
                    label=label,
                )

                ax.set_xlim(0, transient_end)
                ax.set_title(f"{label} - Initial transient")
                ax.set_xlabel("Time [s]")
                ax.set_ylabel("Capacitor voltage [V]")
                ax.legend()
                ax.grid()

        fig.suptitle(
            f"RC Circuit - Case {case}\n"
            f"R = {R:g}, C = {C:g}, "
            f"N = {steps}, tau = {tau:.2e}"
        )

        fig.tight_layout(rect=(0, 0, 1, 0.95))

        fig.savefig(
            folder / f"{experiment}_comparison.png",
            dpi=300,
        )

        plt.close(fig)

        print(f"Completed: {experiment}")


# Save all quantitative results
with open(
    folder / "rc_comparison.csv",
    "w",
    newline=""
) as file:

    writer = csv.DictWriter(
        file,
        fieldnames=list(results[0].keys()),
    )

    writer.writeheader()
    writer.writerows(results)


# Error comparison and stability analysis
fig, axes = plt.subplots(2, 2, figsize=(13, 10))

for col, (case, (R, C)) in enumerate(cases.items()):

    tau_critical = 2 * R * C
    eigenvalue = -1 / (R * C)

    for method, label in methods.items():

        subset = sorted(
            [
                r for r in results
                if r["case"] == case
                and r["method"] == label
            ],
            key=lambda r: r["tau"],
        )

        tau = np.array([r["tau"] for r in subset])
        errors = [r["max_error"] for r in subset]

        axes[0, col].loglog(
            tau, errors, "o-", label=label
        )

        # Stability function over a continuous range
        tau_range = np.geomspace(
            min(tau), max(tau), 2000
        )

        factors = np.abs(
            stability_function(
                method,
                tau_range * eigenvalue
            )
        )

        axes[1, col].semilogx(
            tau_range, factors, label=label
        )

    axes[0, col].set_title(
        f"Case {case} - Maximum error"
    )
    axes[0, col].set_ylabel("Maximum absolute error")

    axes[1, col].set_title(
        f"Case {case} - Stability functions"
    )
    axes[1, col].set_ylabel("|g(tau * lambda)|")

    axes[1, col].axhline(
        1,
        color="black",
        linestyle="--",
        label="Stability boundary",
    )

    # Mark the Explicit Euler stability limit
    if min(tau) <= tau_critical <= max(tau):

        for ax in axes[:, col]:

            ax.axvline(
                tau_critical,
                color="red",
                linestyle=":",
                label="Explicit Euler critical step",
            )

    for ax in axes[:, col]:

        ax.set_xlabel("Step size")
        ax.grid(True, which="both")
        ax.legend()

fig.tight_layout()

fig.savefig(
    folder / "rc_stability_comparison.png",
    dpi=300,
)

plt.close(fig)


# Print numerical results
print("\nNumerical comparison:")
print(
    f"{'Case':<6} {'Method':<18} {'N':>6} "
    f"{'tau':>12} {'|g(z)|':>12} "
    f"{'End error':>14} {'Max error':>14}"
)

for r in results:

    print(
        f"{r['case']:<6} "
        f"{r['method']:<18} "
        f"{r['steps']:6d} "
        f"{r['tau']:12.6e} "
        f"{r['stability_factor']:12.6f} "
        f"{r['end_error']:14.6e} "
        f"{r['max_error']:14.6e}"
    )

print("\nResults saved in:", folder)
