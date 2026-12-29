"""Independent check of the bundle model: full 2-D conduction on a Cartesian grid.

Everything inside the envelope of the bundle (copper, insulation and the air in the voids) is resolved on a uniform
grid and solved as one conduction problem, div(k grad T) + q = 0. No assumption about gaps, contacts or
Voronoi cells is made. To compare like with like the physics is reduced to constant properties: constant heat per wire,
constant k, no radiation, constant coefficient h on the envelope.

The staircase boundary would exaggerate the perimeter; every boundary face is weighted with the component of the
envelope's normal, which restores the exact perimeter.
"""
from __future__ import annotations

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
from scipy.spatial import ConvexHull


def solve_grid(P, r_c, r_s, q, k_ins, k_air, h, cells_per_radius=24, k_cu=400.0):
    """Equal wires at P (n x 2) with heat q [W/m] each (array): mean conductor temperature rise above ambient [K].
    Wires pressed together: use a pitch below 2 r_s; circles that overlap form a flat solid strip of half-width
    sqrt(r_s^2 - pitch^2/4)."""
    P, n = np.asarray(P, dtype=float), len(P)
    dx = r_s / cells_per_radius
    lo, hi = P.min(axis=0) - r_s - 1.5 * dx, P.max(axis=0) + r_s + 1.5 * dx
    x, y = np.arange(lo[0], hi[0], dx), np.arange(lo[1], hi[1], dx)
    X, Y = np.meshgrid(x, y, indexing="ij")
    # distance outside the hull of the centres (envelope = that hull inflated by r_s)
    if n == 1:
        dx_, dy_ = X - P[0, 0], Y - P[0, 1]
        D = np.hypot(dx_, dy_)
        inside_hull = np.zeros_like(D, dtype=bool)
    elif n == 2:
        inside_hull = np.zeros_like(X, dtype=bool)
        edges = [(P[0], P[1])]
        D = np.full(X.shape, np.inf)
    else:
        hull = ConvexHull(P)
        V = P[hull.vertices]
        edges = [(V[i], V[(i + 1) % len(V)]) for i in range(len(V))]
        inside_hull = np.all([e[0] * X + e[1] * Y + e[2] <= 1e-12 for e in hull.equations], axis=0)
        D = np.full(X.shape, np.inf)
    if n > 1:
        dx_, dy_ = np.zeros_like(X), np.zeros_like(X)
        for a, b in edges:
            v = b - a
            t = np.clip(((X - a[0]) * v[0] + (Y - a[1]) * v[1]) / (v @ v), 0, 1)
            ex, ey = X - a[0] - t * v[0], Y - a[1] - t * v[1]
            d = np.hypot(ex, ey)
            s = d < D
            D, dx_, dy_ = np.where(s, d, D), np.where(s, ex, dx_), np.where(s, ey, dy_)
    mask = inside_hull | (D <= r_s)
    nx, ny = np.abs(dx_) / np.maximum(D, 1e-30), np.abs(dy_) / np.maximum(D, 1e-30)
    # material map by sub-sampling (harmonic faces need only the cell value; mixed cells: arithmetic mean)
    k = np.zeros(X.shape)
    Q = np.zeros(X.shape)
    sub = (np.arange(4) + 0.5) / 4 - 0.5
    own = np.full(X.shape, -1)
    for sx in sub:
        for sy in sub:
            ks = np.full(X.shape, k_air)
            for w in range(n):
                d = np.hypot(X + sx * dx - P[w, 0], Y + sy * dx - P[w, 1])
                ks[d <= r_s] = k_ins
            for w in range(n):
                d = np.hypot(X + sx * dx - P[w, 0], Y + sy * dx - P[w, 1])
                ks[d <= r_c] = k_cu
            k += ks / 16
    idx = np.full(X.shape, -1)
    idx[mask] = np.arange(mask.sum())
    for w in range(n):
        c = np.hypot(X - P[w, 0], Y - P[w, 1]) <= r_c
        own[c] = w
        Q[c] = q[w] / c.sum()
    I, J, V = [], [], []
    diag, rhs = np.zeros(mask.sum()), Q[mask].copy()

    def faces(A, B, kA, kB, normal):
        both = (A >= 0) & (B >= 0)
        g = 2 * kA * kB / (kA + kB)
        a, b, g = A[both], B[both], g[both]
        I.extend([a, b]); J.extend([b, a]); V.extend([-g, -g])
        np.add.at(diag, a, g)
        np.add.at(diag, b, g)
        for U, W, nn in ((A, B, normal[0]), (B, A, normal[1])):       # U inside, W outside the envelope
            e = (U >= 0) & (W < 0)
            np.add.at(diag, U[e], nn[e] * dx * h)
    faces(idx[:-1], idx[1:], k[:-1], k[1:], (nx[:-1], nx[1:]))
    faces(idx[:, :-1], idx[:, 1:], k[:, :-1], k[:, 1:], (ny[:, :-1], ny[:, 1:]))
    m = np.arange(len(diag))
    A = coo_matrix((np.concatenate(V + [diag]), (np.concatenate(I + [m]), np.concatenate(J + [m]))),
                   shape=(len(diag),) * 2).tocsc()
    T = spsolve(A, rhs)
    full = np.full(X.shape, np.nan)
    full[mask] = T
    return np.array([full[own == w].mean() for w in range(n)]), (x, y, full)


def solve_bundle_model(P, r_c, r_s, q, k_ins, k_air, h, **options):
    """The same reduced problem solved by the bundle model (constant heat, k and h, no radiation)."""
    from .bundle import WireBundle
    from .cables import CableSpec
    from .properties import constant_material

    class Constant(WireBundle):
        def _k_air(self, T):
            return k_air + 0.0 * np.asarray(T)

        def _h(self, Tenv, Ta):
            return h

    m = constant_material("insulation", 1000.0, 1000.0, k_ins)
    t = (r_s - r_c) / 2
    wires = [CableSpec("w", "w", 2 * r_c, t, t, 1.0, max(float(x), 1e-30), 0.0, insulation_material=m, jacket_material=m,
                       emissivity=1e-9, max_continuous_temperature=1e9) for x in q]
    return Constant(wires, P, radiation_scale=0.0, **options).steady_state(1.0, 0.0).T_conductor


def compare(n, heat="equal", cells=(60, 90), contact_ratio=0.002):
    """Bundle model against the grid (extrapolated to zero cell size, first order) for n wires of 20 AWG size.
    Returns (hottest rise, spread between the conductors) of the grid and of the model [K]."""
    from .bundle import hexagonal_positions

    r_c, r_s, k_ins, k_air, h = 0.470e-3, 0.639e-3, 0.238, 0.032, 40.0
    P = hexagonal_positions(n, 2 * r_s)
    q = np.ones(n) if heat == "equal" else n * np.eye(n)[np.argmin(np.hypot(P[:, 0], P[:, 1]))]
    pressed = np.sqrt(1 - contact_ratio**2)
    a, b = (solve_grid(P * pressed, r_c, r_s, q, k_ins, k_air, h, c)[0] for c in cells)
    g = b + (b - a) * (1 / cells[1]) / (1 / cells[0] - 1 / cells[1])
    m = solve_bundle_model(P, r_c, r_s, q, k_ins, k_air, h, contact_ratio=contact_ratio)
    return (float(g.max()), float(np.ptp(g))), (float(m.max()), float(np.ptp(m)))
