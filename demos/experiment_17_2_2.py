from pathlib import Path
import subprocess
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

for end_time, steps in experiments:
    name = f"explicit_euler_T{end_time}pi_N{steps}"
    datafile = folder / f"{name}.txt"

    subprocess.run(
        [str(root / "build/test_ode"),
         str(steps), str(end_time), str(datafile)],
        check=True,
        stdout=subprocess.DEVNULL
    )

    t, u, v = np.loadtxt(datafile).T

    # Time evolution
    plt.figure()
    plt.plot(t, u, label="Position")
    plt.plot(t, v, label="Velocity")
    plt.plot(t, np.cos(t), "--", label="Exact position")
    plt.xlabel("Time")
    plt.ylabel("Value")
    plt.title(f"Explicit Euler - N = {steps}")
    plt.legend()
    plt.grid()
    plt.savefig(folder / f"{name}_time.png", dpi=300)
    plt.close()

    # Phase portrait
    plt.figure()
    plt.plot(u, v, label="Explicit Euler")
    theta = np.linspace(0, 2*np.pi, 1000)
    plt.plot(np.cos(theta), -np.sin(theta),
             "--", label="Exact solution")
    plt.xlabel("Position")
    plt.ylabel("Velocity")
    plt.title(f"Phase portrait - N = {steps}")
    plt.axis("equal")
    plt.legend()
    plt.grid()
    plt.savefig(folder / f"{name}_phase.png", dpi=300)
    plt.close()


print("\nNumerical results:")
print(f"{'T':>6} {'N':>8} {'tau':>12} {'End error':>12} {'Energy ratio':>14}")

for end_time, steps in experiments:
    name = f"explicit_euler_T{end_time}pi_N{steps}"
    t, u, v = np.loadtxt(folder / f"{name}.txt").T

    tau = end_time * np.pi / steps

    error = np.hypot(
        u[-1] - np.cos(t[-1]),
        v[-1] + np.sin(t[-1])
    )

    energy = 0.5 * (u**2 + v**2)
    ratio = energy[-1] / energy[0]

    print(f"{end_time:>4}pi {steps:8d} {tau:12.6f} "
          f"{error:12.6f} {ratio:14.6f}")