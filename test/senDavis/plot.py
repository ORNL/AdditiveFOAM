"""Compare a thermocapillary slot case with its reference and write a plot.

    python3 plot.py <case> <output.png>

An additiveFoam case (test/marangoni) is compared with the Stokes flow under
the Marangoni shear, an additiveVoFFoam case (test/senDavis) with
the surface deflection of the same slot with its gas layer.
"""

import re
import sys
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.interpolate import RegularGridInterpolator

import reference as ref

L, h, H = 1e-3, 2e-4, 3e-4
mu1, mu2 = 5e-3, 2.83e-5
sigma, dSigmadT = 0.01, -1e-4
Thot, Tcold = 302.0, 298.0
tau = dSigmadT*(Tcold - Thot)/L


def entry(path, key):
    m = re.search(rf'^\s*{key}\s+([^;\s]+)\s*;', Path(path).read_text(), re.M)
    return m.group(1)


def read(path, comps=1):
    t = Path(path).read_bytes()
    m = re.search(rb'internalField\s+nonuniform\s+List<\w+>\s*\n?(\d+)\s*\n?\(', t)
    n, s = int(m.group(1)), m.end()
    if re.search(rb'format\s+binary', t):
        a = np.frombuffer(t[s:s + 8*comps*n], dtype='<f8').copy()
    else:
        a = np.array(t[s:t.index(b'\n)', s)].decode().replace('(', ' ').replace(')', ' ').split(), float)
    return a.reshape(n, comps) if comps > 1 else a


def times(case):
    return sorted((d for d in case.iterdir() if re.fullmatch(r'[0-9.e+-]+', d.name) and float(d.name) > 0),
                  key=lambda d: float(d.name))


def sigma_of_x(x):
    return sigma + dSigmadT*(Tcold - Thot)*(x/L - 0.5)


def flat(case, nx, ny, ax):
    r = ref.flat_surface(L, h, tau, mu1, 400, 80)
    u = np.vstack([np.zeros(r['u'].shape[1]), r['u'], r['u'][-1] + tau*(r['y'][1] - r['y'][0])/(2*mu1)])
    uref = RegularGridInterpolator((np.concatenate([[0], r['y'], [h]]), r['xf']), u)
    x, y = (np.arange(nx) + 0.5)*L/nx, (np.arange(ny) + 0.5)*h/ny
    t = times(case)[-1]
    U = read(t/'U', 3).reshape(ny, nx, 3)[..., 0]
    X, Y = np.meshgrid(x, y)
    Ur = uref(np.c_[Y.ravel(), X.ravel()]).reshape(Y.shape)
    mid = 0.5*(U[:, nx//2 - 1] + U[:, nx//2])
    yy = np.linspace(0, h, 200)
    ax[0].plot(uref(np.c_[yy, np.full_like(yy, L/2)])*1e3, yy*1e6, 'k-', label='reference')
    ax[0].plot(mid*1e3, y*1e6, 'o', ms=3, label='additiveFoam')
    ax[0].set(xlabel='u at mid-slot (mm/s)', ylabel='y (um)')
    ax[1].plot(x*1e3, Ur[-1]*1e3, 'k-')
    ax[1].plot(x*1e3, U[-1]*1e3, 'o', ms=3)
    ax[1].set(xlabel='x (mm)', ylabel='u, top cell row (mm/s)')
    print(f'{t.name} s: mid-slot max error {np.abs(mid - Ur[:, nx//2]).max()/np.abs(Ur).max():.4f}, '
          f'field L2 error {np.sqrt(np.mean((U - Ur)**2)/np.mean(Ur**2)):.4f}')


def deflection(case, nx, ny, ax):
    rs = [ref.stokes(L, h, tau, mu1, int(320*f), int(64*f), H=H, mu2=mu2, sigma=sigma_of_x) for f in (0.5, 1)]
    k = 2**1.15 - 1
    xr = rs[1]['x']
    er = rs[1]['eta'] + (rs[1]['eta'] - np.interp(xr, rs[0]['x'], rs[0]['eta']))/k
    ends = rs[1]['endpoints'] + (rs[1]['endpoints'] - rs[0]['endpoints'])/k
    x, dy = (np.arange(nx) + 0.5)*L/nx, (h + H)/ny
    hist = [(float(t.name), read(t/'alpha.metal').reshape(ny, nx).sum(axis=0)*dy - h) for t in times(case)]
    t, eta = hist[-1]
    ax[0].plot(xr*1e3, er*1e6, 'k-', label='reference')
    ax[0].plot(x*1e3, eta*1e6, 'o', ms=3, label='additiveVoFFoam')
    ax[0].set(xlabel='x (mm)', ylabel='deflection (um)')
    ax[1].plot([q[0]*1e3 for q in hist], [(q[1][-1] - q[1][0])/(ends[1] - ends[0]) for q in hist], 'o-', ms=3)
    ax[1].axhline(1, color='k', lw=0.8)
    ax[1].set(xlabel='time (ms)', ylabel='end-to-end rise / reference')
    yl, yr = (h + (9*eta[0] - eta[1])/8)/L, (h + (9*eta[-1] - eta[-2])/8)/L
    l2 = np.sqrt(np.mean((eta - np.interp(x, xr, er))**2)/np.mean(er**2))
    print(f'{t} s: wall heights Y/w {yl:.4f} / {yr:.4f} (reference {(h + ends[0])/L:.4f} / {(h + ends[1])/L:.4f}), '
          f'profile L2 error {l2:.3f}')


def main(case, png):
    case = Path(case)
    bm = case/'system/blockMeshDict'
    nx, ny = int(entry(bm, 'nx')), int(entry(bm, 'ny'))
    fig, ax = plt.subplots(1, 2, figsize=(10, 3.6), constrained_layout=True)
    if entry(case/'system/controlDict', 'application') == 'additiveFoam':
        flat(case, nx, ny, ax)
    else:
        deflection(case, nx, ny, ax)
    ax[0].legend()
    fig.savefig(png, dpi=120)


if __name__ == '__main__':
    main(*sys.argv[1:3])
