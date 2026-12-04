
from pathlib import Path
import subprocess
import csv
import io
import numpy as np
import matplotlib.pyplot as plt

root = Path(__file__).resolve().parents[1]

folder = root / "docs" / "exercise_21_8_2" / "stability"
folder.mkdir(parents=True, exist_ok=True)

executable = (
    root / "build" / "mechsystem"
    / "demo_verlet_stability"
)

N = 6
mass = 1.0
stiffness = 100.0

steps = 2000
growth_limit = 100.0

# Compute the exact Jacobian at equilibrium
process = subprocess.run(
    [str(executable), "jacobian"],
    capture_output=True,
    text=True,
    check=True,
)

J = np.loadtxt(
    io.StringIO(process.stdout),
    delimiter=",",
)

if J.shape != (3*N, 3*N):
    raise RuntimeError("Unexpected Jacobian dimensions")

np.testing.assert_allclose(
    J, J.T, atol=1e-12
)

# J = -M^{-1}K
eigenvalues = np.linalg.eigvalsh(-J)

lambda_max = eigenvalues[-1]

omega_max = np.sqrt(lambda_max)

critical_dt = 2.0/omega_max

# Analytical eigenvalues of the fixed-end chain
analytical_eigenvalues = (
    4.0*stiffness/mass
    * np.sin(
        np.arange(1, N+1)*np.pi/(2*(N+1))
    )**2
)

expected_eigenvalues = np.sort(
    np.concatenate((
        np.zeros(2*N),
        analytical_eigenvalues,
    ))
)

np.testing.assert_allclose(
    eigenvalues,
    expected_eigenvalues,
    rtol=1e-10,
    atol=1e-10,
)

np.savetxt(
    folder / "chain_jacobian.csv",
    J,
    delimiter=",",
)

np.savetxt(
    folder / "chain_eigenvalues.csv",
    np.column_stack((
        eigenvalues,
        expected_eigenvalues,
    )),
    delimiter=",",
    header="numerical,analytical",
    comments="",
)

print("Eigenvalues of M^{-1}K:")
print(eigenvalues)

print(f"\nLargest eigenvalue: {lambda_max:.10f}")
print(f"Maximum frequency: {omega_max:.10f}")
print(f"Theoretical critical step: {critical_dt:.10f}")

results = []
cache = {}


def simulate(dt):

    dt = float(dt)

    if dt in cache:
        return cache[dt]

    process = subprocess.run(
        [
            str(executable),
            repr(dt),
            str(steps),
        ],
        capture_output=True,
        text=True,
        check=True,
    )

    data = np.genfromtxt(
        io.StringIO(process.stdout),
        delimiter=",",
        names=True,
    )

    ratio = data["amplitude_ratio"]

    maximum = (
        float(np.max(ratio))
        if np.all(np.isfinite(ratio))
        else np.inf
    )

    stable = (
        maximum < growth_limit
        and len(data) == steps+1
    )

    row = {
        "step_size": dt,
        "relative_step_size": dt/critical_dt,
        "completed_steps": int(data["step"][-1]),
        "maximum_amplitude_ratio": maximum,
        "stable": stable,
    }

    results.append(row)

    cache[dt] = (row, data)

    status = "stable" if stable else "unstable"

    print(
        f"dt={dt:.10f} "
        f"dt/critical={dt/critical_dt:.8f} "
        f"max growth={maximum:.6e} "
        f"{status}"
    )

    return row, data


# Examine step sizes below and above the theoretical limit
factors = [
    0.5,
    0.8,
    0.9,
    0.99,
    0.999,
    1.001,
    1.01,
    1.05,
    1.1,
    1.2,
]

print("\nStability experiments:")

for factor in factors:
    simulate(factor*critical_dt)


# Refine the stable/unstable interval
lower = 0.9*critical_dt
upper = 1.1*critical_dt

assert simulate(lower)[0]["stable"]
assert not simulate(upper)[0]["stable"]

print("\nBisection:")

while upper-lower > 1e-5*critical_dt:

    midpoint = (lower+upper)/2

    row, _ = simulate(midpoint)

    if row["stable"]:
        lower = midpoint
    else:
        upper = midpoint

experimental_dt = (lower+upper)/2

relative_difference = abs(
    experimental_dt-critical_dt
)/critical_dt


# Save all stability experiments
results.sort(key=lambda row: row["step_size"])

with open(
    folder / "stability_results.csv",
    "w",
    newline="",
) as file:

    writer = csv.DictWriter(
        file,
        fieldnames=list(results[0].keys()),
    )

    writer.writeheader()
    writer.writerows(results)


summary = {
    "largest_eigenvalue": lambda_max,
    "maximum_frequency": omega_max,
    "theoretical_critical_step": critical_dt,
    "largest_observed_stable_step": lower,
    "smallest_observed_unstable_step": upper,
    "experimental_critical_step": experimental_dt,
    "relative_difference": relative_difference,
    "steps_per_experiment": steps,
    "growth_limit": growth_limit,
}

with open(
    folder / "stability_summary.csv",
    "w",
    newline="",
) as file:

    writer = csv.DictWriter(
        file,
        fieldnames=list(summary.keys()),
    )

    writer.writeheader()
    writer.writerow(summary)


# Compare the theoretical and numerical eigenvalues
fig, ax = plt.subplots(figsize=(10, 5))

indices = np.arange(1, len(eigenvalues)+1)

ax.plot(
    indices,
    eigenvalues,
    "o",
    label="Numerical",
)

ax.plot(
    indices,
    expected_eigenvalues,
    "x",
    label="Analytical",
)

ax.set_xlabel("Eigenvalue index")
ax.set_ylabel("Eigenvalue")
ax.set_title("Eigenvalues of the Linearized Chain")
ax.grid(True)
ax.legend()

fig.tight_layout()
fig.savefig(
    folder / "chain_eigenvalues.png",
    dpi=300,
)
plt.close(fig)


# Amplitude growth below and above the stability limit
fig, ax = plt.subplots(figsize=(11, 6))

for factor in [0.9, 0.99, 0.999, 1.001, 1.01]:

    _, data = simulate(factor*critical_dt)

    ax.semilogy(
        data["step"],
        np.maximum(
            data["amplitude_ratio"],
            1e-15,
        ),
        label=f"dt / critical = {factor}",
    )

    np.savetxt(
        folder / f"trajectory_factor_{factor}.csv",
        np.column_stack((
            data["step"],
            data["time"],
            data["amplitude_ratio"],
        )),
        delimiter=",",
        header="step,time,amplitude_ratio",
        comments="",
    )

ax.axhline(
    growth_limit,
    color="black",
    linestyle="--",
    label="Instability threshold",
)

ax.set_xlabel("Time step")
ax.set_ylabel("Normalized displacement")
ax.set_title("Stoermer-Verlet Stability")
ax.grid(True, which="both")
ax.legend()

fig.tight_layout()
fig.savefig(
    folder / "verlet_amplitude_growth.png",
    dpi=300,
)
plt.close(fig)


# Experimental stability boundary
fig, ax = plt.subplots(figsize=(11, 6))

for stable, label, marker in [
    (True, "Stable", "o"),
    (False, "Unstable", "x"),
]:

    rows = [
        row for row in results
        if row["stable"] == stable
    ]

    ax.semilogy(
        [row["relative_step_size"] for row in rows],
        [
            row["maximum_amplitude_ratio"]
            for row in rows
        ],
        marker,
        label=label,
    )

ax.axvline(
    1.0,
    color="black",
    linestyle="--",
    label="Theoretical stability limit",
)

ax.axhline(
    growth_limit,
    linestyle=":",
    label="Instability threshold",
)

ax.set_xlabel("Step size / theoretical critical step")
ax.set_ylabel("Maximum amplitude ratio")
ax.set_title("Experimental Stability Boundary")
ax.grid(True, which="both")
ax.legend()

fig.tight_layout()
fig.savefig(
    folder / "verlet_stability_boundary.png",
    dpi=300,
)
plt.close(fig)


print("\nFinal stability comparison:")

print(f"Theoretical limit:       {critical_dt:.10f}")
print(f"Observed stable step:    {lower:.10f}")
print(f"Observed unstable step:  {upper:.10f}")
print(f"Experimental limit:      {experimental_dt:.10f}")
print(f"Relative difference:     {relative_difference:.6e}")
print(f"Percentage difference:   {100*relative_difference:.6f}%")

print("\nResults saved in:", folder)
