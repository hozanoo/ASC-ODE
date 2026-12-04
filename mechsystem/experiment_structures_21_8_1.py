
from pathlib import Path
import sys
import csv
import numpy as np
import matplotlib.pyplot as plt

root = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(root / "build" / "mechsystem"))

from mass_spring import *

folder = root / "docs" / "exercise_21_8_1" / "structures"
folder.mkdir(parents=True, exist_ok=True)

gravity = np.array([0.0, 0.0, -9.81])


def build_system(
    fixed,
    positions,
    masses,
    springs=(),
    constraints=(),
    velocities=None,
):

    fixed = np.asarray(fixed, dtype=float)
    positions = np.asarray(positions, dtype=float)
    masses = np.asarray(masses, dtype=float)

    points = np.vstack((fixed, positions))

    mss = MassSpringSystem3d()
    mss.gravity = tuple(gravity)

    connectors = []

    for p in fixed:
        connectors.append(mss.add(Fix(tuple(p))))

    for mass, p in zip(masses, positions):
        connectors.append(
            mss.add(Mass(float(mass), tuple(p)))
        )

    for i, j, stiffness in springs:

        length = np.linalg.norm(points[i] - points[j])

        mss.add(
            Spring(
                float(length),
                float(stiffness),
                (connectors[i], connectors[j]),
            )
        )

    for i, j in constraints:

        length = np.linalg.norm(points[i] - points[j])

        mss.add(
            DistanceConstraint(
                float(length),
                (connectors[i], connectors[j]),
            )
        )

    if velocities is not None:

        for i, velocity in enumerate(velocities):
            mss.masses[i].vel = tuple(velocity)

    return {
        "system": mss,
        "fixed": fixed,
        "points": points,
        "masses": masses,
        "springs": list(springs),
        "constraints": list(constraints),
    }


# 4a: Elastic chain
chain = build_system(
    fixed=[(0, 0, 0)],
    positions=[(i, 0, 0) for i in range(1, 7)],
    masses=[1.0] * 6,
    springs=[
        (i, i+1, 2000.0)
        for i in range(6)
    ],
)


# 4b: Triangulated crane with suspended load
crane_fixed = [
    (0, 0, 2),
    (0, 0, 3),
]

crane_positions = []

for i in range(1, 5):
    crane_positions.extend([
        (i, 0, 2),
        (i, 0, 3),
    ])

crane_positions.append((4, 0, 0.8))

crane_springs = []

for i in range(4):

    lower = 2*i
    upper = 2*i+1

    next_lower = lower+2
    next_upper = upper+2

    crane_springs.extend([
        (lower, next_lower, 20000.0),
        (upper, next_upper, 20000.0),
        (lower, next_upper, 20000.0),
        (upper, next_lower, 20000.0),
        (next_lower, next_upper, 20000.0),
    ])

# Suspension spring
crane_springs.append((8, 10, 2000.0))

crane = build_system(
    fixed=crane_fixed,
    positions=crane_positions,
    masses=[1.0]*8 + [3.0],
    springs=crane_springs,
)


# 4c: Double pendulum with rigid distances
double_pendulum = build_system(
    fixed=[(0, 0, 0)],
    positions=[
        (1, 0, 0),
        (2, 0, 0),
    ],
    masses=[1.0, 2.0],
    constraints=[
        (0, 1),
        (1, 2),
    ],
)


# 4d: Spinning top with a fixed pivot
radius = 0.35
height = 0.8
omega = 12.0
tilt = np.deg2rad(15.0)

rotation = np.array([
    [np.cos(tilt), 0, np.sin(tilt)],
    [0, 1, 0],
    [-np.sin(tilt), 0, np.cos(tilt)],
])

axis = rotation @ np.array([0.0, 0.0, 1.0])

top_positions = []

for angle in np.linspace(
    0, 2*np.pi, 3, endpoint=False
):

    p = np.array([
        radius*np.cos(angle),
        radius*np.sin(angle),
        height,
    ])

    top_positions.append(rotation @ p)

top_positions = np.asarray(top_positions)

# Consistent initial rigid-body rotation
top_velocities = np.cross(
    omega*axis,
    top_positions,
)

spinning_top = build_system(
    fixed=[(0, 0, 0)],
    positions=top_positions,
    masses=[1.0, 1.0, 1.0],
    constraints=[
        (0, 1),
        (0, 2),
        (0, 3),
        (1, 2),
        (2, 3),
        (3, 1),
    ],
    velocities=top_velocities,
)


experiments = {
    "chain": (chain, 8.0, 0.005),
    "crane": (crane, 5.0, 0.002),
    "double_pendulum": (double_pendulum, 8.0, 0.005),
    "spinning_top": (spinning_top, 6.0, 0.002),
}

summary = []


def simulate(name, model, T, dt):

    mss = model["system"]
    fixed = model["fixed"]

    n = len(model["masses"])
    nf = len(fixed)

    steps = round(T/dt)
    dt = T/steps

    times = np.linspace(0.0, T, steps+1)

    positions = np.empty((steps+1, n, 3))
    velocities = np.empty_like(positions)

    constraints = model["constraints"]

    residuals = np.zeros(
        (steps+1, len(constraints))
    )

    reference_lengths = [
        np.linalg.norm(
            model["points"][i]
            - model["points"][j]
        )
        for i, j in constraints
    ]

    print(f"\nRunning {name}", flush=True)

    for k in range(steps+1):

        if k > 0:
            mss.simulate(dt, 1, 0.8)

        positions[k] = [
            m.pos for m in mss.masses
        ]

        velocities[k] = [
            m.vel for m in mss.masses
        ]

        points = np.vstack((
            fixed,
            positions[k],
        ))

        for c, (i, j) in enumerate(constraints):

            r = points[i] - points[j]

            residuals[k, c] = (
                np.dot(r, r)
                - reference_lengths[c]**2
            )

    if not np.all(np.isfinite(positions)):
        raise RuntimeError("Non-finite positions")

    if not np.all(np.isfinite(velocities)):
        raise RuntimeError("Non-finite velocities")

    max_residual = (
        np.max(np.abs(residuals))
        if constraints else 0.0
    )

    if constraints and max_residual > 1e-8:
        raise RuntimeError(
            f"{name}: constraint tolerance exceeded"
        )

    # Save the complete trajectory
    columns = ["time"]

    for i in range(n):
        columns.extend([
            f"x{i+1}",
            f"y{i+1}",
            f"z{i+1}",
        ])

    for i in range(n):
        columns.extend([
            f"vx{i+1}",
            f"vy{i+1}",
            f"vz{i+1}",
        ])

    columns.extend([
        f"constraint_{i+1}"
        for i in range(len(constraints))
    ])

    data = np.column_stack((
        times,
        positions.reshape(steps+1, -1),
        velocities.reshape(steps+1, -1),
        residuals,
    ))

    np.savetxt(
        folder / f"{name}_trajectory.csv",
        data,
        delimiter=",",
        header=",".join(columns),
        comments="",
        fmt="%.16e",
    )

    # Plot trajectories and structural snapshots
    fig = plt.figure(figsize=(11, 8))

    ax = fig.add_subplot(111, projection="3d")

    for i in range(n):

        ax.plot(
            positions[:, i, 0],
            positions[:, i, 1],
            positions[:, i, 2],
            alpha=0.35,
            linewidth=0.8,
        )

    edges = [
        (i, j) for i, j, _ in model["springs"]
    ] + constraints

    snapshots = np.linspace(
        0, steps, 6, dtype=int
    )

    colors = plt.cm.viridis(
        np.linspace(0, 1, len(snapshots))
    )

    for k, color in zip(snapshots, colors):

        points = np.vstack((
            fixed,
            positions[k],
        ))

        for e, (i, j) in enumerate(edges):

            segment = points[[i, j]]

            ax.plot(
                segment[:, 0],
                segment[:, 1],
                segment[:, 2],
                color=color,
                linewidth=1.5,
                label=(
                    f"t = {times[k]:.2f}"
                    if e == 0 else None
                ),
            )

        ax.scatter(
            positions[k, :, 0],
            positions[k, :, 1],
            positions[k, :, 2],
            color=color,
            s=25,
        )

    ax.scatter(
        fixed[:, 0],
        fixed[:, 1],
        fixed[:, 2],
        color="black",
        marker="s",
        label="Fixed points",
    )

    all_points = np.vstack((
        fixed,
        positions.reshape(-1, 3),
    ))

    center = (
        all_points.max(axis=0)
        + all_points.min(axis=0)
    ) / 2

    span = max(
        np.ptp(all_points, axis=0).max(),
        1e-6,
    ) / 2

    ax.set_xlim(center[0]-span, center[0]+span)
    ax.set_ylim(center[1]-span, center[1]+span)
    ax.set_zlim(center[2]-span, center[2]+span)

    ax.set_box_aspect((1, 1, 1))
    ax.set_xlabel("x [m]")
    ax.set_ylabel("y [m]")
    ax.set_zlabel("z [m]")
    ax.set_title(name.replace("_", " ").title())
    ax.legend()

    fig.tight_layout()

    fig.savefig(
        folder / f"{name}_structure.png",
        dpi=300,
    )

    plt.close(fig)

    # Displacement of the last mass
    displacement = np.linalg.norm(
        positions[:, -1] - positions[0, -1],
        axis=1,
    )

    fig, ax = plt.subplots(figsize=(11, 5))

    ax.plot(times, displacement)

    ax.set_xlabel("Time [s]")
    ax.set_ylabel("Displacement [m]")
    ax.set_title("Displacement of the Last Mass")
    ax.grid(True)

    fig.tight_layout()

    fig.savefig(
        folder / f"{name}_displacement.png",
        dpi=300,
    )

    plt.close(fig)

    # Constraint residuals
    if constraints:

        fig, ax = plt.subplots(figsize=(11, 5))

        for c in range(len(constraints)):

            ax.semilogy(
                times,
                np.maximum(
                    np.abs(residuals[:, c]),
                    1e-16,
                ),
                label=f"Constraint {c+1}",
            )

        ax.set_xlabel("Time [s]")
        ax.set_ylabel("Absolute constraint residual")
        ax.set_title("Distance Constraint Errors")
        ax.grid(True, which="both")
        ax.legend()

        fig.tight_layout()

        fig.savefig(
            folder / f"{name}_constraints.png",
            dpi=300,
        )

        plt.close(fig)

    # Angular momentum of the spinning top
    if name == "spinning_top":

        momentum = np.sum(
            model["masses"][None, :, None]
            * np.cross(positions, velocities),
            axis=1,
        )

        momentum_norm = np.linalg.norm(
            momentum, axis=1
        )

        fig, ax = plt.subplots(figsize=(11, 5))

        for i, label in enumerate(["Lx", "Ly", "Lz"]):
            ax.plot(
                times,
                momentum[:, i],
                label=label,
            )

        ax.plot(
            times,
            momentum_norm,
            "--",
            label="Magnitude",
        )

        ax.set_xlabel("Time [s]")
        ax.set_ylabel("Angular momentum")
        ax.set_title("Spinning Top: Angular Momentum")
        ax.grid(True)
        ax.legend()

        fig.tight_layout()

        fig.savefig(
            folder / "spinning_top_angular_momentum.png",
            dpi=300,
        )

        plt.close(fig)

    print("Masses:", n)
    print("Springs:", len(model["springs"]))
    print("Constraints:", len(constraints))
    print("Time steps:", steps)
    print("Maximum displacement:", displacement.max())
    print("Maximum constraint residual:", max_residual)

    return {
        "experiment": name,
        "masses": n,
        "springs": len(model["springs"]),
        "constraints": len(constraints),
        "end_time": T,
        "step_size": dt,
        "steps": steps,
        "max_displacement": displacement.max(),
        "max_constraint_residual": (
            max_residual if constraints else ""
        ),
    }


for name, (model, T, dt) in experiments.items():

    summary.append(
        simulate(name, model, T, dt)
    )


with open(
    folder / "structures_summary.csv",
    "w",
    newline="",
) as file:

    writer = csv.DictWriter(
        file,
        fieldnames=list(summary[0].keys()),
    )

    writer.writeheader()
    writer.writerows(summary)


print("\nAll mechanical simulations completed.")
print("Results saved in:", folder)
