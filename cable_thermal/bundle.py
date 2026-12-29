"""Thermal model of a bundle of insulated wires (steady state, ampacity, transients).

NOT part of the paper: it extends the paper's radial finite-difference model of one cable to N parallel
wires that touch each other. Heat then leaves a wire through a few contact spots and thin air wedges, so the
insulation temperature depends on the angle as well as on the radius.

Every wire (any ``CableSpec``; sizes, materials and currents may differ)
    * isothermal conductor with Joule heat I^2 r(T), r(T) = r20 [1 + alpha (T - 20)], and heat capacity;
    * insulation + jacket: finite volumes on an (r, theta) mesh, k(T), rho c_p(T). The angular mesh is
      refined around every contact.

Between two neighbouring wires (gap between the facing surfaces, integrated over the lateral coordinate y)
    * |y| < b: solid contact. b = ``contact_ratio`` x r (r = harmonic mean radius) is the half-width of the
      flattened strip. It is the ONLY fitted parameter: calibrated on five vacuum tests, see docs/BUNDLES.md;
    * elsewhere: conduction through the air of local thickness g(y) in parallel with radiation between the
      facing surfaces, h = 1/(g/k_air + 1/h_jump) + 4 sigma T^3/(1/eps_i + 1/eps_j - 1).
      No convection inside the bundle: the Rayleigh number of the voids is far below its onset (about 1700).
    The limits of y are the edges of the power-diagram (Voronoi) cell shared by the two wires.

To the surroundings (through the convex envelope of the bundle, like a string around it)
    * convection: h of a horizontal cylinder with the same perimeter, D_eq = P_envelope/pi (default: Morgan 1975,
      which fits NASA's single-wire tests best), in series with the still air in the grooves between the wires;
    * radiation from the envelope with the effective emissivity of the grooves (cavity effect)
      eps_eff = 1/[1 + (P_envelope/P_exposed)(1/eps - 1)].

With one wire the model reduces to the single-cable model.

Assumptions: long, straight, parallel wires (no heat along the wire, no twisting, fixed positions), horizontal
bundle in free air, no overall jacket, sleeve, tray or conduit.
"""
from __future__ import annotations

import warnings
from dataclasses import dataclass, field
from typing import List, Optional, Sequence, Tuple

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu

from .cables import CableSpec
from .heat_transfer import KELVIN, SIGMA, air_conductivity_ieee738, h_surface
from .model import PROPERTY_RANGE_MARGIN, TemperatureRangeWarning
from .properties import Tabulated

CONTACT_RATIO = 0.002       # b/r, calibrated on five vacuum tests of NASA's 20 AWG bundle (docs/BUNDLES.md)
H_CONTACT = 1.0e5           # W/(m2 K), solid contact and air at zero gap (equivalent to 0.3 um of air)


# ---------------------------------------------------------------------------
# Geometry
# ---------------------------------------------------------------------------
def hexagonal_positions(n: int, pitch: float) -> np.ndarray:
    """n points of a hexagonal lattice closest to a common centre (n x 2 array, centred on the centroid).
    The centre is a lattice site, the middle of a triangle or of a bond, whichever is most compact."""
    if n < 1:
        raise ValueError("a bundle needs at least one wire")
    m = int(np.ceil(np.sqrt(n))) + 2
    a, b = np.meshgrid(np.arange(-m, m + 1), np.arange(-m, m + 1), indexing="ij")
    X = np.column_stack([(a + 0.5 * b).ravel(), (np.sqrt(3) / 2 * b).ravel()])
    best = None
    for c in ((0.0, 0.0), (0.5, np.sqrt(3) / 6), (0.5, 0.0)):
        d = np.hypot(X[:, 0] - c[0], X[:, 1] - c[1])
        ang = np.mod(np.arctan2(X[:, 1] - c[1], X[:, 0] - c[0]) + 1e-6, 2 * np.pi)
        idx = np.lexsort((np.round(ang, 6), np.round(d, 6)))[:n]
        P = X[idx]
        size = np.round(np.sum((P - P.mean(axis=0)) ** 2), 6)
        if best is None or size < best[0]:
            best = (size, P)
    P = best[1]
    return pitch * (P - P.mean(axis=0))


def pack_positions(radii: Sequence[float]) -> np.ndarray:
    """Positions of touching wires. Equal wires: hexagonal. Different sizes: the first group of equal wires is
    the hexagonal core; the others follow in the given order, each at the free place closest to the middle of the
    core that touches two placed wires."""
    r = np.asarray(radii, dtype=float)
    n = len(r)
    if np.ptp(r) <= 1e-9 * r.max():
        return hexagonal_positions(n, 2 * r[0])
    P = np.zeros((n, 2))
    core = int(np.argmax(np.abs(r - r[0]) > 1e-9 * r.max()))
    P[:core] = hexagonal_positions(core, 2 * r[0])
    if core == 1:
        P[1] = (r[0] + r[1], 0.0)
    for k in range(max(core, 2), n):
        best = None
        for i in range(k - 1):
            for j in range(i + 1, k):
                Ri, Rj, v = r[i] + r[k], r[j] + r[k], P[j] - P[i]
                d = np.hypot(*v)
                if d >= Ri + Rj or d <= abs(Ri - Rj):
                    continue
                a = (Ri**2 - Rj**2 + d**2) / (2 * d)
                h = np.sqrt(max(Ri**2 - a**2, 0.0))
                for s in (1.0, -1.0):
                    p = P[i] + a * v / d + s * h * np.array([-v[1], v[0]]) / d
                    if np.all(np.hypot(*(P[:k] - p).T) >= (r[:k] + r[k]) * (1 - 1e-9)):
                        key = (round(np.hypot(*p) / r.max(), 6), round(np.mod(np.arctan2(p[1], p[0]) + 1e-6, 2 * np.pi), 6))
                        if best is None or key < best[0]:
                            best = (key, p)
        P[k] = best[1]
    c = np.sum(P * r[:, None] ** 2, axis=0) / np.sum(r**2)
    return P - c


def _neighbours(P, r):
    """Pairs that share an edge of the power diagram: list of (i, j, d, angle i->j, y0, y1); y is measured
    from the line of centres, to its left when looking from i to j."""
    out = []
    n = len(r)
    for i in range(n):
        for j in range(i + 1, n):
            v = P[j] - P[i]
            d = np.hypot(*v)
            e, t = v / d, np.array([-v[1], v[0]]) / d
            a = (d**2 + r[i] ** 2 - r[j] ** 2) / (2 * d)
            lim = min(r[i], r[j])
            lo, hi = -lim, lim
            q = P[i] + a * e                                    # power(q + y t, k) >= power(q + y t, i)
            for k in range(n):
                if k in (i, j):
                    continue
                w = P[k] - P[i]
                s = 2 * np.dot(t, w)
                c = np.dot(q - P[k], q - P[k]) - r[k] ** 2 - (a**2 - r[i] ** 2)
                if abs(s) < 1e-12 * d:
                    if c < 0:
                        lo, hi = 1.0, -1.0
                elif s > 0:
                    hi = min(hi, c / s)
                else:
                    lo = max(lo, c / s)
                if hi - lo < 1e-3 * lim:
                    break
            if hi - lo >= 1e-3 * lim:
                out.append((i, j, d, np.arctan2(v[1], v[0]), lo, hi))
    return out


def _envelope(P, r, ds):
    """Convex envelope of the circles, walked once around: arrays (length dl, wire hit by the inward normal,
    angle on that wire, still-air depth s, exposed arc length)."""
    n = len(r)
    out = []
    phi, end = 0.0, 2 * np.pi
    i = int(np.argmax(np.round((P[:, 0] + r) / r.max(), 9)))
    while phi < end - 1e-12:
        best, jn = end, -1
        for j in range(n):                                      # next wire that sticks out further than wire i
            v = P[j] - P[i]
            d = np.hypot(*v)
            if j == i or d <= abs(r[j] - r[i]):
                continue
            # d cos(p - beta) + r_j - r_i becomes positive at p = beta - acos((r_i - r_j)/d)
            p = np.arctan2(v[1], v[0]) - np.arccos((r[i] - r[j]) / d)
            p = phi + np.mod(p - phi + 1e-9, 2 * np.pi) - 1e-9
            if p < best - 1e-9 or (p < best + 1e-9 and jn >= 0 and d > np.hypot(*(P[jn] - P[i]))):
                best, jn = p, j
        best = max(best, phi)
        m = max(1, int(np.ceil(r[i] * (best - phi) / ds - 1e-6)))      # arc on wire i
        if best - phi > 1e-9:
            dph = (best - phi) / m
            for k in range(m):
                out.append((r[i] * dph, i, phi + (k + 0.5) * dph, 0.0, r[i] * dph))
        phi = best
        if jn < 0:
            break
        u, t = np.array([np.cos(phi), np.sin(phi)]), np.array([-np.sin(phi), np.cos(phi)])
        p0 = P[i] + r[i] * u
        L = np.dot(P[jn] + r[jn] * u - p0, t)                   # straight part to the next wire
        m = 2 * max(1, int(np.ceil(L / (2 * ds) - 1e-6)))       # even: no piece centred on the cusp between two wires
        dl = L / m
        for k in range(m):
            p = p0 + (k + 0.5) * dl * t
            x, z = (P - p) @ t, (p - P) @ u                     # lateral offset and height above each centre
            inside = np.abs(x) < r
            s = np.where(inside, z - np.sqrt(np.maximum(r**2 - x**2, 0.0)), np.inf)
            q = int(np.argmin(s))
            if not np.isfinite(s[q]):
                continue
            lo, hi = np.clip((-x[q] + np.array([-0.5, 0.5]) * dl) / r[q], -1, 1)
            out.append((dl, q, phi + np.arcsin(-x[q] / r[q]), max(s[q], 0.0), r[q] * (np.arcsin(hi) - np.arcsin(lo))))
        i = jn
    a = np.array(out)
    return a[:, 0], a[:, 1].astype(int), a[:, 2], a[:, 3], a[:, 4]


def _angular_faces(angles, widths, step, growth):
    """Cell faces on a circle, refined around the given contact angles (half-widths ``widths`` [rad])."""
    if len(angles) == 0:
        return np.linspace(0, 2 * np.pi, int(np.ceil(2 * np.pi / step)) + 1)[:-1]
    o = np.argsort(angles)
    a, w = np.asarray(angles)[o], np.asarray(widths)[o]
    m = len(a)
    faces = []

    def half(L, w):
        f = [x for x in (w / 3, w) if x < 0.9 * L]
        x, h = (f[-1] if f else 0.0), 2 * w / 3
        while True:
            h = min(h * growth, step)
            if x + 1.5 * h > L:
                return f
            x += h
            f.append(x)

    for k in range(m):
        gap = (a[(k + 1) % m] - a[k]) if k < m - 1 else a[0] + 2 * np.pi - a[k]
        if gap < 1e-9:
            continue
        right, left = half(gap / 2, w[k]), half(gap / 2, w[(k + 1) % m])
        faces += [a[k] + x for x in right] + [a[k] + gap / 2] + [a[k] + gap - x for x in reversed(left)]
    return np.unique(np.round(np.mod(faces, 2 * np.pi), 12))


# ---------------------------------------------------------------------------
# Model
# ---------------------------------------------------------------------------
@dataclass
class BundleOptions:
    contact_ratio: float = CONTACT_RATIO   # half-width of the contact strip / wire radius
    convection_model: str = "morgan"       # best agreement with NASA's single-wire tests; others as ModelOptions
    elevation: Optional[float] = None      # None -> elevation of the first wire's CableSpec
    air_speed: float = 0.0
    air_flow_angle: float = 90.0
    vacuum: bool = False                   # no convection and no gas conduction in the gaps
    dt: float = 10.0                       # default time step of simulate() [s]
    radial_cells: Tuple[int, int] = (2, 5)   # cells in the insulation and in the jacket (outer layer)
    radial_growth: float = 1.9             # jacket cells become finer towards the surface by this factor
    angular_step: float = 10.0             # largest angular cell [deg]
    angular_growth: float = 1.7            # growth of the cells away from a contact
    gap_points: int = 12                   # integration points on each side of a contact
    convection_scale: float = 1.0          # sensitivity multipliers
    radiation_scale: float = 1.0
    gap_gas_scale: float = 1.0

    def __post_init__(self):
        if self.convection_model not in ("ieee738", "paper", "churchill_chu", "morgan"):
            raise ValueError(f"unknown convection_model {self.convection_model!r}")
        if not 0 <= self.contact_ratio < 0.5:
            raise ValueError("contact_ratio must be between 0 and 0.5")


@dataclass
class BundleSolution:
    currents: np.ndarray            # [A] per wire
    ambient: float
    T: np.ndarray = field(repr=False)      # all nodes [°C]
    T_conductor: np.ndarray         # per wire [°C]
    T_surface: np.ndarray           # per wire, mean over the circumference [°C]
    T_envelope: float               # mean temperature of the envelope [°C]
    h_conv: float                   # [W/(m² K)]
    joule: float                    # whole bundle [W/m]
    p_conv: float
    p_rad: float
    iterations: int = 0

    @property
    def hottest(self) -> int:
        return int(np.argmax(self.T_conductor))


@dataclass
class BundleTransient:
    t: np.ndarray
    T_conductor: np.ndarray         # (n_t, N)
    T_surface: np.ndarray           # (n_t, N)
    currents: np.ndarray            # (n_t, N), applied in the step ending at t
    joule: np.ndarray
    p_conv: np.ndarray
    p_rad: np.ndarray
    stored: np.ndarray
    T_end: np.ndarray = field(repr=False)

    def energy_balance_error(self) -> float:
        return float(np.max(np.abs(self.stored[1:] - (self.joule[1:] - self.p_conv[1:] - self.p_rad[1:]))))


class WireBundle:
    """Bundle of parallel wires. ``wires``: list of CableSpec (one per wire); ``positions``: N x 2 array [m]
    (default: closest packing, first wires in the centre)."""

    def __init__(self, wires: Sequence[CableSpec], positions=None, options: Optional[BundleOptions] = None, **kw):
        self.wires: List[CableSpec] = list(wires)
        self.n = len(self.wires)
        if self.n == 0:
            raise ValueError("a bundle needs at least one wire")
        self.opt = options or BundleOptions()
        for k, v in kw.items():
            if not hasattr(self.opt, k):
                raise TypeError(f"unknown option {k!r}")
        if kw:
            self.opt = BundleOptions(**{**self.opt.__dict__, **kw})
        self.r = np.array([w.R_C for w in self.wires])
        self.P = pack_positions(self.r) if positions is None else np.array(positions, dtype=float).reshape(self.n, 2)
        self.elevation = self.wires[0].elevation if self.opt.elevation is None else self.opt.elevation
        self._build()

    @classmethod
    def of(cls, wire: CableSpec, n: int, **kw) -> "WireBundle":
        """n equal wires, closest hexagonal packing."""
        return cls([wire] * n, **kw)

    # --- mesh and links -------------------------------------------------------
    def _build(self):
        P, r, o = self.P, self.r, self.opt
        self.pairs = _neighbours(P, r)
        for i, j, d, *_ in self.pairs:
            if d < (r[i] + r[j]) * (1 - 1e-6):
                raise ValueError(f"wires {i + 1} and {j + 1} overlap")
        near = [[] for _ in range(self.n)]
        width = [[] for _ in range(self.n)]
        wmin = max(o.contact_ratio, 0.003)
        for i, j, d, ang, y0, y1 in self.pairs:
            rh = 2 * r[i] * r[j] / (r[i] + r[j])
            if d - r[i] - r[j] < 0.3 * rh and y0 < 0 < y1:
                for a, b, th in ((i, j, ang), (j, i, ang + np.pi)):
                    near[a].append(np.mod(th, 2 * np.pi))
                    width[a].append(wmin * rh / r[a])
        self.theta, self.dtheta, self.base, rows, cols, kind = [], [], [], [], [], []
        nr = sum(o.radial_cells)
        self.nr = nr
        N = 0
        rad_a, rad_b, rad_ga, rad_gb, rad_ca, rad_cb = [], [], [], [], [], []    # radial links
        az_a, az_b, az_g, az_c = [], [], [], []                                  # azimuthal links
        self.cell_node, self.cell_vol, self.cell_mat = [], [], []
        self.mats = []
        cells = 0
        for w, c in enumerate(self.wires):
            f = _angular_faces(near[w], width[w], np.radians(o.angular_step), o.angular_growth)
            nt = len(f)
            dth = np.diff(np.concatenate([f, [f[0] + 2 * np.pi]]))
            th = f + 0.5 * dth
            self.theta.append(th)
            self.dtheta.append(dth)
            self.base.append(N)
            rf = self.radial_faces(c)
            rm = 0.5 * (rf[1:] + rf[:-1])
            mb, mc = self._material(c.insulation_material), self._material(c.jacket_material)
            node = lambda ir, it: N + 1 + ir * nt + it                          # ir = nr: surface nodes
            cell = lambda ir, it: cells + ir * nt + it
            it = np.arange(nt)
            for ir in range(nr):
                self.cell_node.append(node(ir, it))
                self.cell_vol.append(0.5 * (rf[ir + 1] ** 2 - rf[ir] ** 2) * dth)
                self.cell_mat.append(np.full(nt, mb if ir < o.radial_cells[0] else mc))
                # conductor / previous cell -> this cell
                rad_a.append(np.full(nt, N) if ir == 0 else node(ir - 1, it))
                rad_b.append(node(ir, it))
                rad_ga.append(np.zeros(nt) if ir == 0 else np.log(rf[ir] / rm[ir - 1]) / dth)
                rad_gb.append(np.log(rm[ir] / rf[ir]) / dth)
                rad_ca.append(cell(ir if ir == 0 else ir - 1, it))
                rad_cb.append(cell(ir, it))
                jt = (it + 1) % nt
                az_a.append(node(ir, it))
                az_b.append(node(ir, jt))
                az_g.append(np.log(rf[ir + 1] / rf[ir]) / (0.5 * (dth + dth[jt])))
                az_c.append(np.column_stack([cell(ir, it), cell(ir, jt)]))
            rad_a.append(node(nr - 1, it))                                      # last cell -> surface node
            rad_b.append(node(nr, it))
            rad_ga.append(np.log(rf[-1] / rm[-1]) / dth)
            rad_gb.append(np.zeros(nt))
            rad_ca.append(cell(nr - 1, it))
            rad_cb.append(cell(nr - 1, it))
            N += 1 + (nr + 1) * nt
            cells += nr * nt
        cat = np.concatenate
        self.N = N
        self.base = np.array(self.base)
        self.cell_node, self.cell_vol, self.cell_mat = cat(self.cell_node), cat(self.cell_vol), cat(self.cell_mat)
        self.rad = (cat(rad_a), cat(rad_b), cat(rad_ga), cat(rad_gb), cat(rad_ca), cat(rad_cb))
        self.az = (cat(az_a), cat(az_b), cat(az_g), np.vstack(az_c))
        self._gap_links()
        self._ambient_links()

    def radial_faces(self, c: CableSpec) -> np.ndarray:
        nb, nc = self.opt.radial_cells
        s = np.cumsum(self.opt.radial_growth ** -np.arange(nc, dtype=float))
        return np.concatenate([np.linspace(c.R_A, c.R_B, nb + 1), c.R_B + (c.R_C - c.R_B) * s / s[-1]])

    def _material(self, m):
        for i, q in enumerate(self.mats):
            if q is m or (q.name == m.name and q.density == m.density and q.k == m.k and q.cp == m.cp):
                return i
        self.mats.append(m)
        return len(self.mats) - 1

    def _surface(self, w, ang):
        """Linear interpolation of the surface temperature of wires w at angles ang: nodes (m x 2), weights."""
        nodes, wt = np.zeros((len(ang), 2), dtype=int), np.zeros((len(ang), 2))
        for q in np.unique(w):
            s = np.flatnonzero(w == q)
            th, nt = self.theta[q], len(self.theta[q])
            a = np.mod(ang[s] - th[0], 2 * np.pi)
            rel = np.mod(th - th[0], 2 * np.pi)
            k = np.searchsorted(rel, a, side="right") - 1
            k2 = (k + 1) % nt
            span = np.where(k2 == 0, 2 * np.pi, rel[k2]) - rel[k]
            f = (a - rel[k]) / span
            b = self.base[q] + 1 + self.nr * nt
            nodes[s] = np.column_stack([b + k, b + k2])
            wt[s] = np.column_stack([1 - f, f])
        return nodes, wt

    def _gap_links(self):
        o, r = self.opt, self.r
        rec = []                                                # i, j, angle on i, angle on j, dy, gap, contact?
        for i, j, d, ang, y0, y1 in self.pairs:
            rh = 2 * r[i] * r[j] / (r[i] + r[j])
            touching = d - r[i] - r[j] < 1e-6 * rh
            b = o.contact_ratio * rh if touching else 0.0
            g = lambda y: d - np.sqrt(np.maximum(r[i] ** 2 - y**2, 0)) - np.sqrt(np.maximum(r[j] ** 2 - y**2, 0))
            gb = g(b) if touching else 0.0
            segs = []
            lo, hi = max(y0, -b), min(y1, b)
            if hi > lo:
                e = np.linspace(lo, hi, 5)
                segs.append((e, True))
            x = (np.arange(o.gap_points + 1) / o.gap_points) ** 1.7      # points crowd towards the contact
            for s, end in ((1.0, y1), (-1.0, -y0)):
                start = b
                if s * (y0 if s > 0 else y1) > b:                # interval that does not contain the contact
                    start = s * (y0 if s > 0 else y1)
                if end > start:
                    segs.append((s * (start + (end - start) * x), False))
            for e, contact in segs:
                ym, dy = 0.5 * (e[1:] + e[:-1]), np.abs(np.diff(e))
                for y, h in zip(ym, dy):
                    rec.append((i, j, ang + np.arcsin(y / r[i]), ang + np.pi - np.arcsin(y / r[j]), h,
                                max(g(y) - gb, 0.0), contact))
        self.n_gap = len(rec)
        if not rec:
            return
        a = np.array(rec, dtype=float)
        ni, wi = self._surface(a[:, 0].astype(int), a[:, 2])
        nj, wj = self._surface(a[:, 1].astype(int), a[:, 3])
        self.gap_nodes, self.gap_wt = np.hstack([ni, nj]), np.hstack([wi, -wj])
        self.gap_dy, self.gap_g, self.gap_contact = a[:, 4], a[:, 5], a[:, 6] > 0
        e = np.array([c.emissivity for c in self.wires])
        self.gap_eps = 1.0 / (1 / e[a[:, 0].astype(int)] + 1 / e[a[:, 1].astype(int)] - 1)

    def _ambient_links(self):
        dl, w, ang, s, arc = _envelope(self.P, self.r, self.r.min() / 8)
        self.env_dl, self.env_depth, self.env_wire, self.env_angle = dl, s, w, ang
        self.env_nodes, self.env_wt = self._surface(w, np.mod(ang, 2 * np.pi))
        self.perimeter = float(np.sum(dl))                      # envelope
        self.exposed = float(np.sum(arc))                       # wire surface that faces the surroundings
        self.equivalent_diameter = self.perimeter / np.pi
        eps = np.array([c.emissivity for c in self.wires])[w]
        self.env_eps = 1.0 / (1.0 + self.perimeter / self.exposed * (1.0 / eps - 1.0))

    @property
    def fill_factor(self) -> float:
        """Wire area / area of the circle with the envelope's perimeter."""
        return float(np.sum(self.r**2) / (self.equivalent_diameter / 2) ** 2)

    # --- coefficients -----------------------------------------------------------
    def _k_cells(self, T):
        Tc, k = T[self.cell_node], np.empty(len(self.cell_node))
        for i, m in enumerate(self.mats):
            s = self.cell_mat == i
            k[s] = m.k(Tc[s])
        return k

    def _k_air(self, T):
        return 0.0 * T if self.opt.vacuum else self.opt.gap_gas_scale * air_conductivity_ieee738(T)

    def _h(self, Tenv, Ta):
        o = self.opt
        return o.convection_scale * float(h_surface(Tenv, Ta, self.equivalent_diameter, self.elevation, o.convection_model,
                                                    o.air_speed, o.air_flow_angle))

    def _outside(self, T, Ta):
        """(convective conductance, radiative flux, its slope, h) of the envelope elements."""
        Ts = np.sum(self.env_wt * T[self.env_nodes], axis=1)
        o = self.opt
        if o.vacuum:
            U, h, Tenv = np.zeros_like(Ts), 0.0, float(np.sum(self.env_dl * Ts) / self.perimeter)
        else:
            film = self._k_air(0.5 * (Ts + Ta))
            Tenv = float(np.sum(self.env_dl * Ts) / self.perimeter)
            for _ in range(30):                                 # h depends on the mean envelope temperature
                h = self._h(Tenv, Ta)
                U = 1.0 / (self.env_depth / film + 1.0 / max(h, 1e-6))
                new = Ta + float(np.sum(self.env_dl * U * (Ts - Ta))) / max(h, 1e-6) / self.perimeter
                if abs(new - Tenv) < 1e-10:
                    break
                Tenv = new
        K = Ts + KELVIN
        c = o.radiation_scale * self.env_eps * SIGMA * self.env_dl
        return U * self.env_dl, c * (K**4 - (Ta + KELVIN) ** 4), 4 * c * K**3, h, Tenv, Ts

    def _system(self, T, Ta):
        """Conduction matrix K and right-hand side of K T = heat input, linearised at T (radiation: Newton)."""
        k = self._k_cells(T)
        a, b, ga, gb, ca, cb = self.rad
        G1 = 1.0 / (ga / k[ca] + gb / k[cb])
        a2, b2, g2, c2 = self.az
        G2 = g2 * 0.5 * (k[c2[:, 0]] + k[c2[:, 1]])
        A, B, G = np.concatenate([a, a2]), np.concatenate([b, b2]), np.concatenate([G1, G2])
        I, J, V = [A, B, A, B], [A, B, B, A], [G, G, -G, -G]
        if self.n_gap:
            n, w = self.gap_nodes, self.gap_wt
            Tg = 0.5 * np.sum(np.abs(w) * T[n], axis=1)
            ka = self._k_air(Tg)
            gas = np.where(ka > 0, 1.0 / (self.gap_g / np.maximum(ka, 1e-12) + 1.0 / H_CONTACT), 0.0)
            h = np.where(self.gap_contact, H_CONTACT, gas + 4 * SIGMA * self.gap_eps * (Tg + KELVIN) ** 3)
            Gg = h * self.gap_dy
            for p in range(4):
                for q in range(4):
                    I.append(n[:, p]); J.append(n[:, q]); V.append(Gg * w[:, p] * w[:, q])
        U, qr, sr, h, Tenv, Ts = self._outside(T, Ta)
        rhs = np.zeros(self.N)
        src = U * Ta - qr + sr * Ts
        for p in range(2):
            np.add.at(rhs, self.env_nodes[:, p], self.env_wt[:, p] * src)
            for q in range(2):
                I.append(self.env_nodes[:, p]); J.append(self.env_nodes[:, q])
                V.append((U + sr) * self.env_wt[:, p] * self.env_wt[:, q])
        K = coo_matrix((np.concatenate(V), (np.concatenate(I), np.concatenate(J))), shape=(self.N, self.N)).tocsc()
        return K, rhs

    def _add_diagonal(self, K, d):
        i = np.arange(self.N)
        return (K + coo_matrix((d, (i, i)), shape=K.shape)).tocsc()

    def _resistance(self):
        r0 = np.array([float(c.resistance_per_length(0.0)) for c in self.wires])           # r(T) = r0 + r1 T
        return r0, np.array([float(c.resistance_per_length(1.0)) for c in self.wires]) - r0

    def heat_capacity(self, T):
        """[J/(m K)] per node (surface nodes: 0)."""
        C = np.zeros(self.N)
        for w, c in enumerate(self.wires):
            C[self.base[w]] = c.conductor_mass * float(c.conductor_material.cp(T[self.base[w]]))
        for i, m in enumerate(self.mats):
            s = self.cell_mat == i
            C[self.cell_node[s]] = self.cell_vol[s] * m.rho_cp(T[self.cell_node[s]])
        return C

    def _solution(self, I, Ta, T, it=0) -> BundleSolution:
        r0, r1 = self._resistance()
        Tc = T[self.base]
        U, qr, _, h, Tenv, Ts = self._outside(T, Ta)
        surf = [np.sum(self.dtheta[w] * T[self.base[w] + 1 + self.nr * len(self.theta[w]):][:len(self.theta[w])]) / (2 * np.pi)
                for w in range(self.n)]
        return BundleSolution(np.array(I, dtype=float), float(Ta), T, Tc, np.array(surf), Tenv, h,
                              float(np.sum(I**2 * (r0 + r1 * Tc))), float(np.sum(U * (Ts - Ta))), float(np.sum(qr)), it)

    # --- solutions ---------------------------------------------------------------
    def _currents(self, I):
        I = np.asarray(I, dtype=float)
        if I.ndim == 0:
            return np.full(self.n, float(I))
        if I.shape != (self.n,):
            raise ValueError(f"{self.n} currents expected (one per wire), got {I.size}")
        return I

    def _ambient(self, Ta):
        return float(self.wires[0].ambient_temperature if Ta is None else Ta)

    def steady_state(self, currents, ambient: Optional[float] = None, tol: float = 1e-8, max_iter: int = 200) -> BundleSolution:
        """Steady temperatures for the given current per wire [A] (scalar = the same in all wires)."""
        I, Ta = self._currents(currents), self._ambient(ambient)
        r0, r1 = self._resistance()
        T = np.full(self.N, Ta + 1.0 if np.any(I) else Ta)
        for it in range(1, max_iter + 1):
            K, rhs = self._system(T, Ta)
            d = np.zeros(self.N)
            q = rhs.copy()
            if it > 2:                                          # Joule heat implicit in T
                d[self.base] = -I**2 * r1
                q[self.base] += I**2 * r0
                new = splu(self._add_diagonal(K, d)).solve(q)
            if it <= 2 or not np.all(np.isfinite(new)) or new.min() < Ta - 1.0:      # lagged (always stable)
                q = rhs.copy()
                q[self.base] += I**2 * (r0 + r1 * T[self.base])
                new = splu(K).solve(q)
            err = np.max(np.abs(new - T))
            T = new
            if not np.isfinite(err) or T.max() > 3000:
                break
            if err < tol:
                self._check(T, T[self.base])
                return self._solution(I, Ta, T, it)
        raise ValueError("no steady state found below 3000 °C: the current is far too high")

    def _limits(self, T_max):
        if T_max is None:
            return np.array([c.max_continuous_temperature for c in self.wires])
        return np.broadcast_to(np.asarray(T_max, dtype=float), (self.n,)).copy()

    def ampacity(self, T_max=None, pattern=1.0, ambient: Optional[float] = None, tol: float = 1e-8,
                 max_iter: int = 200) -> BundleSolution:
        """Largest currents pattern x factor for which no conductor exceeds T_max (default: rating of each wire).
        ``pattern``: relative current of each wire (scalar = equal currents; 0 = wire without current)."""
        p, Ta, lim = self._currents(pattern), self._ambient(ambient), self._limits(T_max)
        if np.any(lim <= Ta):
            raise ValueError(f"T_max = {lim.min():g} °C must be above the ambient temperature of {Ta:g} °C: "
                             "no current is permissible")
        if not np.any(p):
            raise ValueError("pattern: at least one wire must carry current")
        r0, r1 = self._resistance()
        T, x2 = np.full(self.N, 0.5 * (Ta + lim.min())), 0.0
        for it in range(1, max_iter + 1):
            K, rhs = self._system(T, Ta)
            q = np.zeros(self.N)
            q[self.base] = p**2 * (r0 + r1 * T[self.base])
            sol = splu(K).solve(np.column_stack([rhs, q]))
            x2 = np.min((lim - sol[self.base, 0]) / sol[self.base, 1])
            new = sol[:, 0] + x2 * sol[:, 1]
            err = np.max(np.abs(new - T))
            T = new
            if err < tol:
                self._check(T, T[self.base])
                return self._solution(np.sqrt(x2) * p, Ta, T, it)
        raise ValueError("ampacity iteration did not converge")

    def simulate(self, steps, ambient: Optional[float] = None, currents=1.0, dt: Optional[float] = None,
                 T_init=None, tol: float = 1e-6) -> BundleTransient:
        """Transient with implicit Euler (as the paper). ``steps``: ((I, duration [s]), ...), where I is a number or one
        value per wire; it is multiplied by ``currents`` (relative current of each wire).
        ``T_init``: None = ambient, a number, or the node temperatures ``.T`` of a steady solution."""
        Ta, dt = self._ambient(ambient), self.opt.dt if dt is None else dt
        p = self._currents(currents)
        r0, r1 = self._resistance()
        T = np.full(self.N, Ta) if T_init is None else np.broadcast_to(np.asarray(T_init, dtype=float), (self.N,)).copy()
        t, rec = 0.0, [(0.0, np.zeros(self.n), self._solution(np.zeros(self.n), Ta, T), 0.0)]
        T_low, T_high = T.min(), T[self.base].copy()
        for I, duration in steps:
            I = self._currents(I) * p
            m = max(1, int(np.ceil(duration / dt - 1e-9)))
            h = duration / m
            for _ in range(m):
                old = T
                for it in range(100):
                    K, rhs = self._system(T, Ta)
                    C = self.heat_capacity(T) / h
                    d = C.copy()
                    d[self.base] -= I**2 * r1
                    q = rhs + C * old
                    q[self.base] += I**2 * r0
                    new = splu(self._add_diagonal(K, d)).solve(q)
                    err = np.max(np.abs(new - T))
                    T = new
                    if err < tol:
                        break
                    if not np.isfinite(err) or T.max() > 3000:
                        raise ValueError("temperature above 3000 °C: the current is far too high")
                t += h
                s = self._solution(I, Ta, T)
                rec.append((t, I, s, float(np.sum(C * (T - old)))))
                T_high = np.maximum(T_high, T[self.base])
        self._check(T, T_high)
        S = [q[2] for q in rec]
        return BundleTransient(np.array([q[0] for q in rec]), np.array([s.T_conductor for s in S]),
                               np.array([s.T_surface for s in S]), np.array([q[1] for q in rec]),
                               np.array([s.joule for s in S]), np.array([s.p_conv for s in S]),
                               np.array([s.p_rad for s in S]), np.array([q[3] for q in rec]), T)

    def _check(self, T, Tc):
        """Warn like the single-cable model: outside the property data, or above the rating of a wire."""
        out = []
        for i, m in enumerate(self.mats):
            if isinstance(m.k, Tabulated) and len(m.k.T) > 1:
                x = T[self.cell_node[self.cell_mat == i]]
                a, b = m.k.T_range
                if x.min() < a - PROPERTY_RANGE_MARGIN or x.max() > b + PROPERTY_RANGE_MARGIN:
                    out.append(f"{m.name} {a:g}-{b:g} °C, calculated {x.min():.0f} to {x.max():.0f} °C")
        if out:
            warnings.warn("temperatures leave the range of the material data (properties are held constant outside it): "
                          + ", ".join(out), TemperatureRangeWarning, stacklevel=3)
        lim = self._limits(None)
        over = np.flatnonzero(Tc > lim + 0.05)
        if len(over):
            w = over[np.argmax(Tc[over] - lim[over])]
            warnings.warn(f"{len(over)} of {self.n} conductors above their continuous rating; wire {w + 1} reaches "
                          f"{Tc[w]:.0f} °C (rating {lim[w]:g} °C)", TemperatureRangeWarning, stacklevel=3)


def cables_from_parts(items, ambient: float = 30.0, elevation: float = 0.0):
    """[(part number, count), ...] -> list of CableSpec from the wire database (first = centre of the bundle)."""
    from .wires import find_part

    out = []
    for part, count in items:
        out += [find_part(part).to_cable(ambient, elevation=elevation)] * int(count)
    return out


def plot_bundle(bundle: WireBundle, solution: BundleSolution, ax, cmap="YlOrRd", vmin=None, vmax=None, label=True,
                fontsize=8):
    """Draw the cross-section with the temperature field; returns the mappable for a colour bar. Lengths in mm."""
    import matplotlib.pyplot as plt
    from matplotlib.patches import Circle

    T = solution.T
    vmin = solution.ambient if vmin is None else vmin
    vmax = T.max() if vmax is None else vmax
    norm = plt.Normalize(vmin, vmax)
    cm = plt.get_cmap(cmap)
    im = None
    for w, c in enumerate(bundle.wires):
        th, nt, b = bundle.theta[w], len(bundle.theta[w]), bundle.base[w]
        rf = bundle.radial_faces(c)
        R = np.concatenate([[c.R_A], 0.5 * (rf[1:] + rf[:-1]), [c.R_C]])
        F = np.vstack([np.full(nt, T[b]), T[b + 1:b + 1 + (bundle.nr + 1) * nt].reshape(bundle.nr + 1, nt)])
        t2 = np.append(th, th[0] + 2 * np.pi)
        TH, RR = np.meshgrid(t2, R)
        x, y = bundle.P[w]
        im = ax.pcolormesh((x + RR * np.cos(TH)) * 1e3, (y + RR * np.sin(TH)) * 1e3, np.column_stack([F, F[:, 0]]),
                           shading="gouraud", cmap=cm, norm=norm, rasterized=True)
        ax.add_patch(Circle((x * 1e3, y * 1e3), c.R_A * 1e3, facecolor=cm(norm(T[b])), edgecolor="#6b6a65", lw=0.6))
        ax.add_patch(Circle((x * 1e3, y * 1e3), c.R_C * 1e3, fill=False, edgecolor="#6b6a65", lw=0.6))
        if label:
            dark = norm(T[b]) > 0.6
            ax.text(x * 1e3, y * 1e3, f"{T[b]:.0f}", ha="center", va="center", fontsize=fontsize,
                    color="white" if dark else "#1f1e1c")
    ax.set_aspect("equal")
    ax.autoscale_view()
    ax.grid(False)
    return im
