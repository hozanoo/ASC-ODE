
from pathlib import Path
import subprocess
import csv
import numpy as np
import matplotlib.pyplot as plt

root = Path(__file__).resolve().parents[1]
folder = root / "docs" / "exercise_19_5" / "comparison"
folder.mkdir(parents=True, exist_ok=True)

methods = {
    "gauss": "Gauss-Legendre",
    "radau": "Radau IIA",
}

cases = [
    {
        "name": "mass_spring_short",
        "type": "mass_spring",
        "T": 4 * np.pi,
        "steps": [100, 1000],
    },
    {
        "name": "mass_spring_long",
        "type": "mass_spring",
        "T": 40 * np.pi,
        "steps": [1000, 10000],
    },
    {
        "name": "rc_case_A",
        "type": "rc",
        "T": 0.1,
        "R": 1.0,
        "C": 1.0,
        "steps": [50, 500, 1000],
    },
    {
        "name": "rc_case_B",
        "type": "rc",
        "T": 0.1,
        "R": 100.0,
        "C": 1e-6,
        "steps": [50, 500, 1000],
    },
    {
        "name": "pendulum",
        "type": "pendulum",
        "T": 10.0,
        "steps": [100, 1000],
    },
]


# Execute the corresponding C++ simulation
def simulate(case, steps, method, stages, datafile):

    T = case["T"]

    if case["type"] == "mass_spring":

        command = [
            str(root / "build/test_ode"),
            str(steps),
            str(T / np.pi),
            str(datafile),
            method,
            str(stages),
        ]

    elif case["type"] == "rc":

        command = [
            str(root / "build/test_rc"),
            str(steps),
            str(T),
            str(case["R"]),
            str(case["C"]),
            str(datafile),
            method,
            str(stages),
        ]

    else:

        command = [
            str(root / "build/test_pendulum"),
            str(steps),
            str(T),
            str(datafile),
            method,
            str(stages),
        ]

    subprocess.run(
        command,
        check=True,
        stdout=subprocess.DEVNULL,
    )

    data = np.loadtxt(datafile)

    if data.shape[0] != steps + 1:
        raise RuntimeError(f"Incomplete simulation: {datafile}")

    if not np.all(np.isfinite(data)):
        raise RuntimeError(f"Non-finite solution: {datafile}")

    return data[:, 0], data[:, 1:]


# Fine-grid numerical reference for the nonlinear pendulum
pendulum_case = cases[-1]

reference_t, reference_y = simulate(
    pendulum_case,
    20000,
    "gauss",
    3,
    folder / "pendulum_reference.txt",
)


# Exact or numerical reference solution
def reference_solution(case, t):

    if case["type"] == "mass_spring":

        return np.column_stack([
            np.cos(t),
            -np.sin(t),
        ])

    if case["type"] == "rc":

        a = case["R"] * case["C"]
        omega = 100 * np.pi

        voltage = (
            np.cos(omega * t)
            + a * omega * np.sin(omega * t)
            - np.exp(-t / a)
        ) / (1 + (a * omega)**2)

        return voltage[:, None]

    return np.column_stack([
        np.interp(t, reference_t, reference_y[:, 0]),
        np.interp(t, reference_t, reference_y[:, 1]),
    ])


# Mechanical energy
def energy(case, y):

    if case["type"] == "mass_spring":

        return 0.5 * (
            y[:, 0]**2 + y[:, 1]**2
        )

    if case["type"] == "pendulum":

        return (
            0.5 * y[:, 1]**2
            + 9.81 * (1 - np.cos(y[:, 0]))
        )

    return None


results = []

for case in cases:

    name = case["name"]
    T = case["T"]

    print(f"\n{name}")

    t_dense = np.linspace(0, T, 10001)
    y_dense = reference_solution(case, t_dense)

    for steps in case["steps"]:

        tau = T / steps

        fig, axes = plt.subplots(
            3, 1, figsize=(12, 13)
        )

        reference_label = (
            "Numerical reference"
            if case["type"] == "pendulum"
            else "Exact solution"
        )

        axes[0].plot(
            t_dense,
            y_dense[:, 0],
            "k--",
            label=reference_label,
        )

        if case["type"] == "rc":

            zoom_end = min(0.006, T)

            mask = t_dense <= zoom_end

            axes[1].plot(
                t_dense[mask],
                y_dense[mask, 0],
                "k--",
                label=reference_label,
            )

        else:

            axes[1].plot(
                y_dense[:, 0],
                y_dense[:, 1],
                "k--",
                label=reference_label,
            )

        for method, method_name in methods.items():

            for stages in [1, 2, 3]:

                label = f"{method_name} ({stages})"

                datafile = folder / (
                    f"{name}_N{steps}_{method}_{stages}.txt"
                )

                t, y = simulate(
                    case, steps, method, stages, datafile
                )

                y_ref = reference_solution(case, t)

                errors = np.linalg.norm(
                    y - y_ref,
                    axis=1,
                )

                E = energy(case, y)

                energy_ratio = ""
                max_energy_error = ""

                if E is not None:

                    energy_ratio = E[-1] / E[0]

                    max_energy_error = np.max(
                        np.abs(E / E[0] - 1)
                    )

                results.append({
                    "problem": name,
                    "method": method_name,
                    "stages": stages,
                    "expected_order": (
                        2 * stages
                        if method == "gauss"
                        else 2 * stages - 1
                    ),
                    "T": T,
                    "steps": steps,
                    "tau": tau,
                    "end_error": errors[-1],
                    "max_error": np.max(errors),
                    "energy_ratio": energy_ratio,
                    "max_relative_energy_error": max_energy_error,
                })

                axes[0].plot(
                    t, y[:, 0], label=label
                )

                if case["type"] == "rc":

                    mask = t <= zoom_end + 1e-12

                    axes[1].plot(
                        t[mask],
                        y[mask, 0],
                        "o-",
                        markersize=3,
                        label=label,
                    )

                else:

                    axes[1].plot(
                        y[:, 0],
                        y[:, 1],
                        label=label,
                    )

                axes[2].semilogy(
                    t,
                    np.where(errors > 0, errors, np.nan),
                    label=label,
                )

                print(
                    f"{label:<24} "
                    f"N={steps:6d} "
                    f"end={errors[-1]:.6e} "
                    f"max={np.max(errors):.6e}"
                )

        axes[0].set_title("Time evolution")
        axes[0].set_xlabel("Time")

        if case["type"] == "rc":

            axes[0].set_ylabel("Capacitor voltage")
            axes[1].set_title("Initial transient")
            axes[1].set_xlabel("Time")
            axes[1].set_ylabel("Capacitor voltage")
            axes[1].set_xlim(0, zoom_end)

        else:

            if case["type"] == "pendulum":

                axes[0].set_ylabel("Angle")
                axes[1].set_xlabel("Angle")
                axes[1].set_ylabel("Angular velocity")

            else:

                axes[0].set_ylabel("Displacement")
                axes[1].set_xlabel("Displacement")
                axes[1].set_ylabel("Velocity")

            axes[1].set_title("Phase portrait")

        axes[2].set_title("Numerical error")
        axes[2].set_xlabel("Time")
        axes[2].set_ylabel("Absolute state error")

        for ax in axes:

            ax.grid(True, which="both")
            ax.legend(fontsize=9)

        fig.suptitle(
            f"{name} - N={steps}, tau={tau:.6e}"
        )

        fig.tight_layout(rect=(0, 0, 1, 0.97))

        fig.savefig(
            folder / f"{name}_N{steps}_comparison.png",
            dpi=200,
        )

        plt.close(fig)


# Save quantitative results
with open(
    folder / "rk_comparison.csv",
    "w",
    newline="",
) as file:

    writer = csv.DictWriter(
        file,
        fieldnames=list(results[0].keys()),
    )

    writer.writeheader()
    writer.writerows(results)


# Compare maximum errors for each problem
fig, axes = plt.subplots(3, 2, figsize=(14, 15))

for ax, case in zip(axes.flat, cases):

    for method_name in methods.values():

        for stages in [1, 2, 3]:

            subset = sorted(
                [
                    r for r in results
                    if r["problem"] == case["name"]
                    and r["method"] == method_name
                    and r["stages"] == stages
                ],
                key=lambda r: r["tau"],
            )

            ax.loglog(
                [r["tau"] for r in subset],
                [r["max_error"] for r in subset],
                "o-",
                label=f"{method_name} ({stages})",
            )

    ax.set_title(case["name"])
    ax.set_xlabel("Step size")
    ax.set_ylabel("Maximum error")
    ax.grid(True, which="both")
    ax.legend(fontsize=8)

axes.flat[-1].axis("off")

fig.tight_layout()
fig.savefig(
    folder / "rk_error_comparison.png",
    dpi=250,
)
plt.close(fig)

print(f"\nCompleted {len(results)} simulations.")
print("Results saved in:", folder)
