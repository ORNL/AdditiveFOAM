"""Compare the ray-traced absorption on a sphere resting on a plate with the
exact answer.

    python3 check.py

A vertical ray at a distance r < R from the axis hits the sphere at the polar
angle t = asin(r/R) and leaves at 2t from the vertical: up for t < 45 degrees,
down onto the plate at incidence 180 - 2t degrees for t > 45 degrees, and then
up and away. Rays at r > R hit the plate once. Rays that reach the plate
beyond the side of the domain leave it, so the total is exact between a
cut-off at the side and two cells beyond it; the part absorbed by the sphere
does not depend on the cut-off.

Both reflections of a ray lie in one plane of incidence, the plane through the
ray and the axis, so the s and p parts of an unpolarized ray reflect
separately and it absorbs 1 - (Rs1 Rs2 + Rp1 Rp2)/2.
"""

import re
from pathlib import Path

import numpy as np

R, Rb, W, dx = 8e-5, 1.04e-4, 2.8e-4, 5e-6
n, k = 2.96, 4.01
nCells = (112, 112, 48)
zPlate = 8


def reflectivities(cosI):
    """Fresnel reflectivities of the s and p polarizations."""
    n2 = complex(n, k)
    cosT = np.sqrt(1 - (1 - cosI**2)/n2**2 + 0j)
    rs = (cosI - n2*cosT)/(cosI + n2*cosT)
    rp = (n2*cosI - cosT)/(n2*cosI + cosT)
    return abs(rs)**2, abs(rp)**2


def exact(cutOff, h=2.5e-7):
    """Absorbed part of the beam on the sphere and in total."""
    x = (np.arange(int(2*W/h)) + 0.5)*h - W
    X, Y = np.meshgrid(x, x)
    r = np.hypot(X, Y)
    w = np.exp(-2*(r/Rb)**20)

    Rs0, Rp0 = reflectivities(1.0)
    A = np.full(r.shape, 1 - 0.5*(Rs0 + Rp0))
    S = np.zeros(r.shape)

    s = r < R
    t = np.arcsin(r[s]/R)
    Rs1, Rp1 = reflectivities(np.cos(t))
    S[s] = 1 - 0.5*(Rs1 + Rp1)

    # Plate hit of the rays reflected downward
    rp = r[s] + R*(1 + np.cos(t))*np.tan(np.pi - 2*t)
    side = np.maximum(abs(X[s]), abs(Y[s]))/np.maximum(r[s], 1e-30)*rp
    down = (t > np.pi/4) & (side <= cutOff)

    Rs2, Rp2 = reflectivities(-np.cos(2*t))
    A[s] = np.where(down, 1 - 0.5*(Rs1*Rs2 + Rp1*Rp2), S[s])

    return (w*S).sum()/w.sum(), (w*A).sum()/w.sum()


def absorbed(log):
    m = re.search(r'Beam beam: absorbed ([-\d.e+]+) W', Path(log).read_text())
    return m.group(1)


def qDot(case):
    time = max(
        (d for d in Path(case).iterdir() if re.fullmatch(r'[\d.e+-]+', d.name)),
        key=lambda d: float(d.name)
    )
    text = (time/'qDot').read_text()
    m = re.search(r'internalField\s+nonuniform\s+List<scalar>\s+(\d+)\s*\(', text)
    q = np.array(text[m.end():].split(')')[0].split(), float)
    return q.reshape(nCells[::-1])


serial = absorbed('log.additiveVoFFoam.serial')
parallel = absorbed('log.additiveVoFFoam.parallel')

q = qDot('.')
sphere = q[zPlate:].sum()*dx**3
deposited = q.sum()*dx**3
total = float(serial)

exactSphere, exactLow = exact(W)
_, exactHigh = exact(W + 2*dx)

print('Absorbed part of a 1 W beam, sphere of 16 cells on a plate')
print(f'    sphere: {sphere:.5f}, exact {exactSphere:.5f}, '
      f'error {100*(sphere/exactSphere - 1):+.2f}%')
print(f'    total:  {total:.5f}, exact {exactLow:.5f} to {exactHigh:.5f}')
print(f'    deposited in the cells: {deposited:.5f}')
print(f'    serial and parallel equal: {serial == parallel}')
