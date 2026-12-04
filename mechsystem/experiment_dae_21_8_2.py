
from pathlib import Path
import sys
import csv
import numpy as np
import matplotlib.pyplot as plt

root = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(root / "build" / "mechsystem"))

from mass_spring import *

folder = root / "docs" / "exercise_21_8_2" / "dae"
folder.mkdir(parents=True, exist_ok=True)

mass = 1.0
length = 1.0
gravity = np.array([0.0, 0.0, -9.81])

T = 3.0
dt = 0.01
steps = round(T/dt)

times = np.linspace(0.0, T, steps+1)

results = {}
summary = []


def simulate(rhoinf):

    mss = MassSpringSystem3d()
    mss.gravity = tuple(gravity)

    anchor = mss.add(Fix((0, 0, 0)))

    bob = mss.add(
        Mass(mass, (length, 0, 0))
    )

    mss.add(
        DistanceConstraint(length, (anchor, bob))
    )

    positions = np.empty((steps+1, 3))
    velocities = np.empty_like(positions)

    multipliers = np.empty(steps+1)
    reference = np.empty(steps+1)

    constraints = np.empty(steps+1)
    velocity_constraints = np.empty(steps+1)
    energy = np.empty(steps+1)

    print(
        f"\nRunning generalized-alpha "
        f"with rhoinf={rhoinf}",
        flush=True,
    )

    for i in range(steps+1):

        if i > 0:
            mss.simulate(dt, 1, rhoinf)

        x = np.asarray(mss.masses[0].pos)
        v = np.asarray(mss.masses[0].vel)

        positions[i] = x
        velocities[i] = v

        multipliers[i] = (
            mss.constraints[0].lambda_value
        )

        # Position constraint
        constraints[i] = (
            np.dot(x, x) - length**2
        )

        # First derivative of the constraint
        velocity_constraints[i] = (
            2.0*np.dot(x, v)
        )

        # Physical multiplier reconstructed from the state
        reference[i] = (
            -mass/(2.0*length**2)
            * (
                np.dot(v, v)
                + np.dot(x, gravity)
            )
        )

        # Kinetic and gravitational potential energy
        energy[i] = (
            0.5*mass*np.dot(v, v)
            - mass*np.dot(gravity, x)
            + mass*9.81*length
        )

    relative_energy_error = (
        (energy-energy[0])/energy[0]
    )

    multiplier_error = multipliers-reference

    data = np.column_stack((
        times,
        positions,
        velocities,
        constraints,
        velocity_constraints,
        multipliers,
        reference,
        multiplier_error,
        energy,
        relative_energy_error,
    ))

    if not np.all(np.isfinite(data)):
        raise RuntimeError("Non-finite DAE solution")

    tag = str(rhoinf).replace(".", "_")

    np.savetxt(
        folder / f"pendulum_rho_{tag}.csv",
        data,
        delimiter=",",
        header=(
            "time,x,y,z,vx,vy,vz,"
            "constraint,velocity_constraint,"
            "lambda,lambda_reference,lambda_error,"
            "energy,relative_energy_error"
        ),
        comments="",
        fmt="%.16e",
    )

    row = {
        "rhoinf": rhoinf,
        "steps": steps,
        "step_size": dt,
        "max_constraint_residual": np.max(
            np.abs(constraints)
        ),
        "max_velocity_constraint_residual": np.max(
            np.abs(velocity_constraints)
        ),
        "max_multiplier_error": np.max(
            np.abs(multiplier_error)
        ),
        "rms_multiplier_error": np.sqrt(
            np.mean(multiplier_error**2)
        ),
        "min_lambda": multipliers.min(),
        "max_lambda": multipliers.max(),
        "initial_energy": energy[0],
        "final_energy": energy[-1],
        "max_relative_energy_error": np.max(
            np.abs(relative_energy_error)
        ),
    }

    print(
        "Maximum constraint residual:",
        row["max_constraint_residual"],
    )

    print(
        "Maximum velocity constraint residual:",
        row["max_velocity_constraint_residual"],
    )

    print(
        "Maximum multiplier error:",
        row["max_multiplier_error"],
    )

    print(
        "RMS multiplier error:",
        row["rms_multiplier_error"],
    )

    print(
        "Initial energy:",
        row["initial_energy"],
    )

    print(
        "Final energy:",
        row["final_energy"],
    )

    print(
        "Maximum relative energy error:",
        row["max_relative_energy_error"],
    )

    return {
        "positions": positions,
        "velocities": velocities,
        "constraints": constraints,
        "velocity_constraints": velocity_constraints,
        "multipliers": multipliers,
        "reference": reference,
        "multiplier_error": multiplier_error,
        "energy": energy,
        "relative_energy_error": relative_energy_error,
    }, row


for rhoinf in [1.0, 0.8]:

    data, row = simulate(rhoinf)

    results[rhoinf] = data
    summary.append(row)


# Position and velocity constraints
fig, axes = plt.subplots(
    2, 1, figsize=(12, 9), sharex=True
)

for rhoinf, data in results.items():

    label = rf"$\rho_\infty={rhoinf}$"

    axes[0].plot(
        times,
        data["constraints"],
        label=label,
        linewidth=0.8,
    )

    axes[1].plot(
        times,
        data["velocity_constraints"],
        label=label,
        linewidth=0.8,
    )

axes[0].set_title("Position Constraint")
axes[0].set_ylabel("c(x)")

axes[1].set_title("Velocity Constraint")
axes[1].set_ylabel("dc(x)/dt")
axes[1].set_xlabel("Time [s]")

for ax in axes:
    ax.grid(True)
    ax.legend()

fig.tight_layout()
fig.savefig(
    folder / "dae_constraints.png",
    dpi=300,
)
plt.close(fig)


# Absolute constraint residual
fig, ax = plt.subplots(figsize=(12, 5))

for rhoinf, data in results.items():

    ax.semilogy(
        times,
        np.maximum(
            np.abs(data["constraints"]),
            1e-16,
        ),
        label=rf"$\rho_\infty={rhoinf}$",
        linewidth=0.8,
    )

ax.set_xlabel("Time [s]")
ax.set_ylabel("Absolute constraint residual")
ax.set_title("Distance Constraint Accuracy")
ax.grid(True, which="both")
ax.legend()

fig.tight_layout()
fig.savefig(
    folder / "dae_constraint_residual.png",
    dpi=300,
)
plt.close(fig)


# Lagrange multipliers
fig, axes = plt.subplots(
    2, 1, figsize=(12, 9), sharex=True
)

for ax, (rhoinf, data) in zip(
    axes, results.items()
):

    ax.plot(
        times,
        data["multipliers"],
        label="Numerical multiplier",
        linewidth=1.0,
    )

    ax.plot(
        times,
        data["reference"],
        "--",
        label="Reconstructed multiplier",
        linewidth=1.0,
    )

    ax.set_title(
        rf"Lagrange Multiplier: $\rho_\infty={rhoinf}$"
    )

    ax.set_ylabel(r"$\lambda$")
    ax.grid(True)
    ax.legend()

axes[-1].set_xlabel("Time [s]")

fig.tight_layout()
fig.savefig(
    folder / "dae_lagrange_multipliers.png",
    dpi=300,
)
plt.close(fig)


# Multiplier deviation and initial oscillations
fig, axes = plt.subplots(
    2, 1, figsize=(12, 9)
)

for rhoinf, data in results.items():

    label = rf"$\rho_\infty={rhoinf}$"

    axes[0].plot(
        times,
        data["multiplier_error"],
        label=label,
        linewidth=0.8,
    )

    mask = times <= 1.0

    axes[1].plot(
        times[mask],
        data["multiplier_error"][mask],
        label=label,
        linewidth=1.0,
    )

axes[0].set_title("Lagrange Multiplier Deviation")
axes[1].set_title("Multiplier Deviation: First Second")

for ax in axes:
    ax.set_xlabel("Time [s]")
    ax.set_ylabel(r"$\lambda-\lambda_{\mathrm{ref}}$")
    ax.grid(True)
    ax.legend()

fig.tight_layout()
fig.savefig(
    folder / "dae_multiplier_error.png",
    dpi=300,
)
plt.close(fig)


# Relative energy error
fig, ax = plt.subplots(figsize=(12, 5))

for rhoinf, data in results.items():

    ax.plot(
        times,
        data["relative_energy_error"],
        label=rf"$\rho_\infty={rhoinf}$",
    )

ax.set_xlabel("Time [s]")
ax.set_ylabel("Relative energy error")
ax.set_title("Generalized-Alpha Energy Behaviour")
ax.grid(True)
ax.legend()

fig.tight_layout()
fig.savefig(
    folder / "dae_energy_error.png",
    dpi=300,
)
plt.close(fig)


# Cartesian pendulum trajectories
fig, ax = plt.subplots(figsize=(8, 8))

for rhoinf, data in results.items():

    x = data["positions"]

    ax.plot(
        x[:, 0],
        x[:, 2],
        label=rf"$\rho_\infty={rhoinf}$",
    )

ax.scatter(
    0, 0,
    color="black",
    marker="s",
    label="Fixed point",
)

ax.set_xlabel("x [m]")
ax.set_ylabel("z [m]")
ax.set_title("Constrained Pendulum Trajectory")
ax.set_aspect("equal", adjustable="box")
ax.grid(True)
ax.legend()

fig.tight_layout()
fig.savefig(
    folder / "dae_trajectory.png",
    dpi=300,
)
plt.close(fig)


# Save numerical summary
with open(
    folder / "dae_summary.csv",
    "w",
    newline="",
) as file:

    writer = csv.DictWriter(
        file,
        fieldnames=list(summary[0].keys()),
    )

    writer.writeheader()
    writer.writerows(summary)


print("\nFinal DAE comparison:")

print(
    f"{'rhoinf':>8} "
    f"{'Max constraint':>18} "
    f"{'Max lambda error':>18} "
    f"{'RMS lambda error':>18} "
    f"{'Max energy error':>18}"
)

for row in summary:

    print(
        f"{row['rhoinf']:8.1f} "
        f"{row['max_constraint_residual']:18.8e} "
        f"{row['max_multiplier_error']:18.8e} "
        f"{row['rms_multiplier_error']:18.8e} "
        f"{row['max_relative_energy_error']:18.8e}"
    )

print("\nBoth DAE simulations completed.")
print("Results saved in:", folder)
