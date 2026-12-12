"""Independent reference solver for the README's MBB half-beam benchmark (MIT OR Apache-2.0, like this repo).

Written from the textbook method, not from any published code: SIMP stiffness E(x) = Emin + x^p (E0 - Emin),
bilinear plane-stress quad elements (stiffness by 2x2 Gauss quadrature), a linear cone density filter of
radius rmin with the chain rule applied to the sensitivities, and an optimality-criteria update with a
bisection on the volume multiplier. The textbook settings (move limit 0.2, Emin = 1e-9, nu = 0.3) make it
land on the published 88-line results, so the plugin can be checked against it.

Usage: mbb_reference.py NX NY VOLUME PENALTY RMIN ITERATIONS OUT.txt
ITERATIONS = 0 runs until no density moves by more than 0.01. OUT.txt gets the filtered density as NY rows
of NX numbers, top row first. Needs numpy and scipy.
"""
import sys

import numpy as np
from scipy.ndimage import correlate
from scipy.sparse import csc_matrix
from scipy.sparse.linalg import spsolve


def quad_stiffness(nu):
    """Unit-square bilinear quad, E = 1, plane stress, DOFs (u, v) per corner in order
    (0,0) (1,0) (1,1) (0,1), counter-clockwise."""
    d = np.array([[1, nu, 0], [nu, 1, 0], [0, 0, (1 - nu) / 2]]) / (1 - nu**2)
    corners = np.array([[0, 0], [1, 0], [1, 1], [0, 1]], float)
    k = np.zeros((8, 8))
    g = 0.5 / np.sqrt(3)
    for s in (0.5 - g, 0.5 + g):
        for t in (0.5 - g, 0.5 + g):
            # derivatives of N_a = (1 - |s - s_a|)(1 - |t - t_a|) on the unit square
            dns = np.array([(2 * a - 1) * (1 - abs(t - b)) for a, b in corners])
            dnt = np.array([(2 * b - 1) * (1 - abs(s - a)) for a, b in corners])
            bm = np.zeros((3, 8))
            bm[0, 0::2], bm[1, 1::2] = dns, dnt
            bm[2, 0::2], bm[2, 1::2] = dnt, dns
            k += 0.25 * bm.T @ d @ bm
    return k


def solve(nx, ny, volume, penalty, rmin, iterations):
    e0, emin, move = 1.0, 1e-9, 0.2
    ke = quad_stiffness(0.3)
    # node (i, j) with i along x, j along y (j = 0 at the bottom) -> number j * (nx + 1) + i
    node = np.arange((nx + 1) * (ny + 1)).reshape(ny + 1, nx + 1)
    corners = np.stack([node[:-1, :-1], node[:-1, 1:], node[1:, 1:], node[1:, :-1]], -1).reshape(-1, 4)
    dofs = np.repeat(2 * corners, 2, axis=1) + np.tile([0, 1], 4)  # element (j, i) -> row j * nx + i
    rows, cols = np.repeat(dofs, 8, axis=1).ravel(), np.tile(dofs, (1, 8)).ravel()
    n = 2 * node.size

    # half beam: symmetry line on the left edge (u = 0), roller at the bottom right corner (v = 0),
    # unit load straight down at the top left corner
    held = np.concatenate([2 * node[:, 0], [2 * node[0, -1] + 1]])
    free = np.setdiff1d(np.arange(n), held)
    load = np.zeros(n)
    load[2 * node[-1, 0] + 1] = -1.0

    reach = int(np.ceil(rmin)) - 1
    off = np.arange(-reach, reach + 1)
    cone = np.maximum(0.0, rmin - np.hypot(*np.meshgrid(off, off)))
    blur = lambda f: correlate(f, cone, mode="constant", cval=0.0)
    weight = blur(np.ones((ny, nx)))

    x = np.full((ny, nx), volume)
    rho = x.copy()
    it, change, c = 0, 1.0, 0.0
    while (it < iterations) if iterations > 0 else (change > 0.01):
        it += 1
        stiff = emin + rho.ravel() ** penalty * (e0 - emin)
        k = csc_matrix(((stiff[:, None] * ke.ravel()).ravel(), (rows, cols)), shape=(n, n))
        u = np.zeros(n)
        u[free] = spsolve(k[free][:, free], load[free])
        ue = u[dofs]
        energy = np.sum((ue @ ke) * ue, axis=1)
        c = float(stiff @ energy)
        dc_rho = (-penalty * (e0 - emin) * rho.ravel() ** (penalty - 1) * energy).reshape(ny, nx)
        dc = blur(dc_rho / weight)  # chain rule through rho = blur(x) / weight; the cone is symmetric
        dv = blur(1.0 / weight)

        lo, hi = 0.0, 1e9
        while (hi - lo) / (hi + lo) > 1e-3:
            lam = 0.5 * (lo + hi)
            step = x * np.sqrt(-dc / (dv * lam))
            new = np.clip(step, np.maximum(0.0, x - move), np.minimum(1.0, x + move))
            rho = blur(new) / weight
            if rho.mean() > volume:
                lo = lam
            else:
                hi = lam
        change = float(np.abs(new - x).max())
        x = new
    return it, c, rho, change


if __name__ == "__main__":
    nx, ny = int(sys.argv[1]), int(sys.argv[2])
    vol, pen, rmin, its = float(sys.argv[3]), float(sys.argv[4]), float(sys.argv[5]), int(sys.argv[6])
    it, c, rho, change = solve(nx, ny, vol, pen, rmin, its)
    print(f"mbb {nx}x{ny}: {it} its, compliance {c:.4f}, volume {rho.mean():.4f}, change {change:.4f}")
    np.savetxt(sys.argv[7], rho[::-1], fmt="%.6f")
