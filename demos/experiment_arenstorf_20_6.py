
from pathlib import Path
import subprocess
import csv
import numpy as np
import matplotlib.pyplot as plt

root = Path(__file__).resolve().parents[1]
folder = root / "docs" / "exercise_20_6" / "arenstorf"
folder.mkdir(parents=True, exist_ok=True)

T = 17.0652166
distance_km = 384000.0
target_km = 1.0

initial_position = np.array([0.994, 0.0])

results = []
cache = {}


def simulate(method, parameter, output="-"):

    key = (method, parameter)

    if output == "-" and key in cache:
        return cache[key]

    process = subprocess.run(
        [
            str(root / "build" / "demo_arenstorf_20_6"),
            method,
            str(parameter),
            str(output),
        ],
        capture_output=True,
        text=True,
        check=True,
    )

    data = np.fromstring(process.stdout.strip(), sep=",")

    if data.size != 7 or not np.all(np.isfinite(data)):
        raise RuntimeError("Invalid simulation result")

    position = data[3:5]

    row = {
        "method": method,
        "parameter": parameter,
        "accepted": int(data[0]),
        "rejected": int(data[1]),
        "newton_failures": int(data[2]),
        "rhs_evaluations": 4 * int(data[0] + data[1]),
        "final_x1": position[0],
        "final_x2": position[1],
        "final_v1": data[5],
        "final_v2": data[6],
        "closure_error_km": (
            np.linalg.norm(position - initial_position)
            * distance_km
        ),
    }

    if output == "-":
        results.append(row)
        cache[key] = row

    return row


def position(row):
    return np.array([
        row["final_x1"],
        row["final_x2"],
    ])


# Refine RK4 until the endpoint is numerically resolved
print("Computing reference solution")

previous = None
reference = None

for k in range(10, 21):

    steps = 2**k

    row = simulate("rk4", steps)

    if previous is not None:

        difference = (
            np.linalg.norm(position(row) - position(previous))
            * distance_km
        )

        print(
            f"N={steps:8d} "
            f"closure={row['closure_error_km']:.8e} km "
            f"refinement difference={difference:.8e} km"
        )

        if (
            difference <= 0.005
            and row["closure_error_km"] <= 0.1
        ):
            reference = row
            break

    previous = row

if reference is None:
    raise RuntimeError("Reference solution not resolved")

reference_position = position(reference)


def endpoint_error(row):

    return (
        np.linalg.norm(position(row) - reference_position)
        * distance_km
    )


def meets_target(row):

    return (
        endpoint_error(row) <= target_km
        and row["closure_error_km"] <= target_km
    )


print("\nReference solution:")
print("RK4 steps:", reference["accepted"])
print("Position:", reference_position)


# Search adaptive tolerances
print("\nAdaptive Bogacki-Shampine")

adaptive = None

for tol in [
    1e-5, 1e-6, 1e-7, 1e-8,
    1e-9, 1e-10, 1e-11, 1e-12,
]:

    row = simulate("adaptive", tol)

    print(
        f"tol={tol:.1e} "
        f"accepted={row['accepted']:8d} "
        f"rejected={row['rejected']:6d} "
        f"error={endpoint_error(row):.8e} km"
    )

    if meets_target(row):
        adaptive = row
        break

if adaptive is None:
    raise RuntimeError("Adaptive accuracy target not reached")


# Search for a fixed RK4 grid meeting the same target
rk4_rows = sorted(
    [r for r in results if r["method"] == "rk4"],
    key=lambda r: r["accepted"],
)

rk4 = next(r for r in rk4_rows if meets_target(r))

upper = rk4["accepted"]
lower = max(
    [
        r["accepted"]
        for r in rk4_rows
        if r["accepted"] < upper and not meets_target(r)
    ],
    default=0,
)

print("\nRefining fixed RK4 step count")

# Refine the bracket to approximately one percent
while upper - lower > max(1, upper // 100):

    steps = (lower + upper) // 2

    row = simulate("rk4", steps)

    print(
        f"N={steps:8d} "
        f"error={endpoint_error(row):.8e} km"
    )

    if meets_target(row):
        upper = steps
        rk4 = row
    else:
        lower = steps


# Store the selected trajectories
selected = [
    (
        adaptive,
        "Adaptive Bogacki-Shampine",
        "adaptive_trajectory.txt",
    ),
    (
        rk4,
        "Fixed-step RK4",
        "rk4_trajectory.txt",
    ),
]

trajectories = []

for row, label, filename in selected:

    output = folder / filename

    checked = simulate(
        row["method"],
        row["parameter"],
        output,
    )

    if not meets_target(checked):
        raise RuntimeError("Selected simulation failed accuracy check")

    data = np.loadtxt(output)

    if (
        data.shape != (checked["accepted"] + 1, 6)
        or not np.all(np.isfinite(data))
        or not np.all(np.diff(data[:, 0]) > 0)
        or data[-1, 0] != T
    ):
        raise RuntimeError("Invalid trajectory data")

    trajectories.append((label, data))


# Save all measured errors
for row in results:
    row["end_error_km"] = endpoint_error(row)
    row["meets_target"] = meets_target(row)


def save_csv(filename, rows):

    with open(folder / filename, "w", newline="") as file:

        writer = csv.DictWriter(
            file,
            fieldnames=list(rows[0].keys()),
        )

        writer.writeheader()
        writer.writerows(rows)


save_csv("arenstorf_results.csv", results)
save_csv("arenstorf_summary.csv", [adaptive, rk4])
save_csv("arenstorf_reference.csv", [reference])


# Orbit plot
fig, ax = plt.subplots(figsize=(10, 8))

for label, data in trajectories:
    ax.plot(
        data[:, 1],
        data[:, 2],
        label=label,
    )

mu = 0.012277471

ax.scatter(-mu, 0, label="Earth", s=60)
ax.scatter(1-mu, 0, label="Moon", s=30)

ax.scatter(
    initial_position[0],
    initial_position[1],
    marker="x",
    label="Initial position",
)

ax.set_title("Arenstorf Orbit")
ax.set_xlabel("x1")
ax.set_ylabel("x2")
ax.set_aspect("equal", adjustable="box")
ax.grid(True)
ax.legend()

fig.tight_layout()
fig.savefig(folder / "arenstorf_orbit.png", dpi=300)
plt.close(fig)


# Accepted step sizes over time
fig, ax = plt.subplots(figsize=(11, 6))

for label, data in trajectories:

    ax.semilogy(
        data[1:, 0],
        data[1:, 5],
        label=label,
    )

ax.set_title("Time-Step Size Along the Orbit")
ax.set_xlabel("Time")
ax.set_ylabel("Step size")
ax.grid(True, which="both")
ax.legend()

fig.tight_layout()
fig.savefig(folder / "arenstorf_step_sizes.png", dpi=300)
plt.close(fig)


# Accuracy versus number of accepted steps
fig, ax = plt.subplots(figsize=(10, 6))

for method, label in [
    ("adaptive", "Adaptive Bogacki-Shampine"),
    ("rk4", "Fixed-step RK4"),
]:

    rows = sorted(
        [
            r for r in results
            if r["method"] == method
            and r is not reference
            and r["end_error_km"] > 0
        ],
        key=lambda r: r["accepted"],
    )

    ax.loglog(
        [r["accepted"] for r in rows],
        [r["end_error_km"] for r in rows],
        "o-",
        label=label,
    )

ax.axhline(
    target_km,
    color="black",
    linestyle="--",
    label="Target: 1 km",
)

ax.set_title("Accuracy and Computational Cost")
ax.set_xlabel("Accepted steps")
ax.set_ylabel("Final position error [km]")
ax.grid(True, which="both")
ax.legend()

fig.tight_layout()
fig.savefig(folder / "arenstorf_accuracy.png", dpi=300)
plt.close(fig)


print("\nFinal comparison:")

print(
    f"{'Method':<26} "
    f"{'Accepted':>10} "
    f"{'Rejected':>10} "
    f"{'RHS eval.':>10} "
    f"{'Error [km]':>14} "
    f"{'Closure [km]':>14}"
)

for row, label, _ in selected:

    print(
        f"{label:<26} "
        f"{row['accepted']:10d} "
        f"{row['rejected']:10d} "
        f"{row['rhs_evaluations']:10d} "
        f"{row['end_error_km']:14.8e} "
        f"{row['closure_error_km']:14.8e}"
    )

print("\nAdaptive tolerance:", adaptive["parameter"])
print("Fixed RK4 steps:", rk4["accepted"])

print(
    "Accepted-step ratio (RK4 / adaptive):",
    rk4["accepted"] / adaptive["accepted"],
)

print(
    "RHS evaluation ratio (RK4 / adaptive):",
    rk4["rhs_evaluations"] / adaptive["rhs_evaluations"],
)

print("\nBoth methods meet the 1 km accuracy target.")
print("Results saved in:", folder)
