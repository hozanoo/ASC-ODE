
from pathlib import Path
import sys
import numpy as np

root = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(root / "build" / "mechsystem"))

from mass_spring import *


# Stationary pendulum
mss = MassSpringSystem3d()
mss.gravity = (0, 0, -9.81)

anchor = mss.add(Fix((0, 0, 0)))
bob = mss.add(Mass(2, (0, 0, -1)))

mss.add(DistanceConstraint(1, (anchor, bob)))

mss.simulate(1.0, 100)

position = np.array(mss[bob].pos)
multiplier = mss.constraints[0].lambda_value

print("Stationary pendulum")
print("Position:", position)
print("Lagrange multiplier:", multiplier)
print("Expected multiplier:", -9.81)

assert np.allclose(position, [0, 0, -1], atol=1e-8, rtol=0)
assert abs(multiplier + 9.81) < 1e-6


# Moving pendulum
mss = MassSpringSystem3d()
mss.gravity = (0, 0, -9.81)

anchor = mss.add(Fix((0, 0, 0)))
bob = mss.add(Mass(1, (1, 0, 0)))

mss.add(DistanceConstraint(1, (anchor, bob)))

errors = []

for i in range(500):

    mss.simulate(0.01, 1)

    position = np.array(mss[bob].pos)

    error = abs(np.dot(position, position) - 1.0)

    errors.append(error)

print("\nMoving pendulum")
print("Maximum constraint residual:", max(errors))

assert np.all(np.isfinite(errors))
assert max(errors) < 1e-8


# Two connected masses
mss = MassSpringSystem3d()
mss.gravity = (0, 0, -9.81)

anchor = mss.add(Fix((0, 0, 0)))
mA = mss.add(Mass(1, (1, 0, 0)))
mB = mss.add(Mass(2, (2, 0, 0)))

mss.add(DistanceConstraint(1, (anchor, mA)))
mss.add(DistanceConstraint(1, (mA, mB)))

errors = []

for i in range(500):

    mss.simulate(0.01, 1)

    pA = np.array(mss[mA].pos)
    pB = np.array(mss[mB].pos)

    error1 = abs(np.dot(pA, pA) - 1.0)
    error2 = abs(np.dot(pB-pA, pB-pA) - 1.0)

    errors.append([error1, error2])

errors = np.array(errors)

print("\nConnected masses")
print("Maximum first constraint residual:", errors[:, 0].max())
print("Maximum second constraint residual:", errors[:, 1].max())

assert np.all(np.isfinite(errors))
assert errors.max() < 1e-8

print("\nAll distance constraint tests passed.")
