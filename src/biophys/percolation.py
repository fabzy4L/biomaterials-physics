"""Percolation of slender conducting rods: excluded-volume theory and a Monte Carlo check.

Sources
- Balberg, Anderson, Alexander & Wagner (1984), Phys. Rev. B 30:3933, doi:10.1103/PhysRevB.30.3933:
  the critical number density of randomly oriented rods satisfies N_c <V_ex> = const, with the
  constant of order 1 to 3 depending on orientation randomness and aspect ratio. The value
  1.4 used as the default here is the commonly quoted slender-rod estimate named in the plan;
  I did not read it off the paper, so it is carried as a range (lo, hi) by the callers.
- Excluded volume of two spherocylinders, Onsager (1949), Ann. N.Y. Acad. Sci. 51:627:
  V_ex(gamma) = 2 l^2 D sin(gamma) + 2 pi D^2 l + (4/3) pi D^3, l = cylinder length,
  D = diameter, gamma = angle between axes. Isotropic average <sin gamma> = pi/4.

Validity: three dimensions, hard-core contact distance D, aspect ratio L/D >> 1, rods placed
uniformly (Poisson) with no interaction other than the contact criterion.
"""
from __future__ import annotations

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree

NC_VEX_SLENDER = 1.4  # N_c <V_ex>, slender-rod estimate named in the plan (see module docstring)


def vex_isotropic(l: float, D: float) -> float:
    """<V_ex> for isotropic spherocylinders, cylinder length l, diameter D (Onsager 1949)."""
    return 0.5 * np.pi * l**2 * D + 2 * np.pi * D**2 * l + 4 / 3 * np.pi * D**3


def rod_volume(l: float, D: float) -> float:
    """Volume of a spherocylinder, cylinder length l and diameter D."""
    return np.pi / 4 * D**2 * l + np.pi / 6 * D**3


def phi_c_slender(aspect: float, nc_vex: float = NC_VEX_SLENDER) -> float:
    """Slender-rod critical volume fraction phi_c = nc_vex * (pi/4 D^2 L) / ((pi/2) L^2 D)
    = nc_vex * D / (2 L). With nc_vex = 1.4 this is 0.7 D/L. Valid for L/D >> 1."""
    return nc_vex / (2.0 * aspect)


def phi_c_exact(aspect: float, nc_vex: float) -> float:
    """phi_c = nc_vex * v / <V_ex> using the full spherocylinder v and V_ex; total length L = l + D."""
    l = aspect - 1.0
    return nc_vex * rod_volume(l, 1.0) / vex_isotropic(l, 1.0)


def segment_distance(p1, q1, p2, q2):
    """Minimum distance between segments p1-q1 and p2-q2 (arrays of shape (n, 3)).

    Closest-point algorithm for two segments (Ericson, Real-Time Collision Detection, 2005, 5.1.9),
    vectorised, including parallel and degenerate cases.
    """
    p1, q1, p2, q2 = (np.atleast_2d(np.asarray(x, float)) for x in (p1, q1, p2, q2))
    d1, d2, r = q1 - p1, q2 - p2, p1 - p2
    a, e = (d1 * d1).sum(1), (d2 * d2).sum(1)
    b, c, f = (d1 * d2).sum(1), (d1 * r).sum(1), (d2 * r).sum(1)
    den = a * e - b * b
    eps = 1e-12
    with np.errstate(divide="ignore", invalid="ignore"):
        s = np.where(den > eps, np.clip((b * f - c * e) / den, 0, 1), 0.0)
        t = np.where(e > eps, (b * s + f) / e, 0.0)
        # t outside [0,1]: clamp t, recompute s
        s = np.where(t < 0, np.clip(-c / a, 0, 1), np.where(t > 1, np.clip((b - c) / a, 0, 1), s))
    t = np.clip(t, 0, 1)
    s = np.where(a > eps, s, 0.0)
    diff = (p1 + s[:, None] * d1) - (p2 + t[:, None] * d2)
    return np.sqrt((diff * diff).sum(1))


def _random_rods(n: int, l: float, box: float, rng):
    c = rng.random((n, 3)) * box
    v = rng.normal(size=(n, 3))
    v /= np.linalg.norm(v, axis=1)[:, None]
    return c - 0.5 * l * v, c + 0.5 * l * v, c


def spans(n: int, l: float, D: float, box: float, rng) -> bool:
    """One trial: n rods (cylinder length l, contact distance D) in a cube of side box, periodic in
    x and y. True if a contact cluster joins a rod touching z = 0 with one touching z = box.
    Rod ends may protrude beyond the z faces (no clipping), which biases phi_c slightly low."""
    if n < 2:
        return False
    p, q, c = _random_rods(n, l, box, rng)
    pairs = cKDTree(c, boxsize=[box, box, 10 * box]).query_pairs(l + D, output_type="ndarray")
    i, j = pairs[:, 0], pairs[:, 1]
    shift = np.zeros((len(i), 3))
    dc = c[j] - c[i]
    shift[:, :2] = -box * np.round(dc[:, :2] / box)
    dist = segment_distance(p[i], q[i], p[j] + shift, q[j] + shift)
    keep = dist < D
    i, j = i[keep], j[keep]
    zmin, zmax = np.minimum(p[:, 2], q[:, 2]), np.maximum(p[:, 2], q[:, 2])
    bottom, top = n, n + 1                      # electrode nodes
    ib, it = np.where(zmin <= D / 2)[0], np.where(zmax >= box - D / 2)[0]
    rows = np.concatenate([i, ib, it])
    cols = np.concatenate([j, np.full(len(ib), bottom), np.full(len(it), top)])
    g = coo_matrix((np.ones(len(rows)), (rows, cols)), shape=(n + 2, n + 2))
    _, lab = connected_components(g, directed=False)
    return bool(lab[bottom] == lab[top])


def percolation_curve(aspect: float, box_over_D: float, nv_values, trials: int, seed: int = 1):
    """Spanning probability vs n = N <V_ex> for rods of total aspect ratio `aspect` (D = 1).

    Returns (nv_values, probability array, number of rods per n). Box side is box_over_D (in D).
    """
    rng = np.random.default_rng(seed)
    l = aspect - 1.0
    vex = vex_isotropic(l, 1.0)
    probs, counts = [], []
    for nv in nv_values:
        n = round(nv / vex * box_over_D**3)
        counts.append(n)
        probs.append(np.mean([spans(n, l, 1.0, box_over_D, rng) for _ in range(trials)]))
    return np.asarray(nv_values, float), np.asarray(probs), np.asarray(counts)


def crossing(nv, p, level: float = 0.5) -> float:
    """n at which the spanning probability first crosses `level` (linear interpolation); nan if never."""
    for k in range(1, len(nv)):
        if p[k - 1] < level <= p[k]:
            return float(nv[k - 1] + (level - p[k - 1]) * (nv[k] - nv[k - 1]) / (p[k] - p[k - 1]))
    return float("nan")
