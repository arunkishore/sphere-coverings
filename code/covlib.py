"""Verifier 1: covering radius of a point set on S^2 from its spherical Delaunay
triangulation, i.e. the facets of the convex hull.

covering radius = max over hull facets (a,b,c) of the angular circumradius R,
where cos R = det(a,b,c) / |a x b + b x c + c x a|.
Valid only when the origin is strictly inside the hull (checked).
"""
import sys
import numpy as np
from scipy.spatial import ConvexHull


def load(path):
    rows = []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if line and not line.startswith("#"):
                rows.append([float(t) for t in line.replace(",", " ").split()])
    P = np.array(rows, float)
    if P.ndim != 2 or P.shape[1] != 3:
        raise ValueError(f"{path}: expected 3 columns")
    return normalize(P)


def normalize(P):
    return P / np.linalg.norm(P, axis=1, keepdims=True)


def faces(P):
    """Outward-oriented hull facets. Raises if origin is not strictly inside."""
    h = ConvexHull(P)
    if len(h.vertices) != len(P):
        raise ValueError("a point is not a hull vertex (duplicate point?)")
    if h.equations[:, 3].max() >= -1e-9:
        raise ValueError("origin not inside hull: covering radius >= 90 deg")
    F = h.simplices.copy()
    a, b, c = P[F[:, 0]], P[F[:, 1]], P[F[:, 2]]
    flip = np.einsum("ij,ij->i", np.cross(b - a, c - a), h.equations[:, :3]) < 0
    F[flip] = F[flip][:, [0, 2, 1]]
    return F


def cosR(P, F):
    a, b, c = P[F[:, 0]], P[F[:, 1]], P[F[:, 2]]
    n = np.cross(a, b) + np.cross(b, c) + np.cross(c, a)
    det = np.einsum("ij,ij->i", a, np.cross(b, c))
    return det / np.linalg.norm(n, axis=1)


def circumcenters(P, F):
    a, b, c = P[F[:, 0]], P[F[:, 1]], P[F[:, 2]]
    n = np.cross(a, b) + np.cross(b, c) + np.cross(c, a)
    return normalize(n)


def covering_radius_deg(P):
    F = faces(P)
    return float(np.degrees(np.arccos(cosR(P, F).min())))


if __name__ == "__main__":
    for f in sys.argv[1:]:
        P = load(f)
        print(f"{f}\tN={len(P)}\tR={covering_radius_deg(P):.10f}")
