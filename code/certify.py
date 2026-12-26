"""Rigorous upper bound on the covering radius.
Checks 1 and 2 below make the triangles cover the sphere, and a triangle with
circumradius R < 90 degrees is covered by the caps of radius R at its corners.
So the largest circumradius bounds the covering radius.
Points are the exact decimals in the file, each divided by its exact norm.
Everything numerical is outward-rounded interval arithmetic (mpmath.iv).
The list of triangles comes from an untrusted hull program and is re-checked:
 1. every triangle is positively oriented: det(a,b,c) > 0
 2. every directed edge occurs once and its reverse once
 3. total spherical area is in (2pi, 6pi), so the triangles tile S^2 once
 4. cos R_T >= cos(BOUND) for every triangle
 5. every point is a corner of some triangle (so the list is not empty)
usage: certify.py file bound_degrees   -> exit 0 and 'CERTIFIED' or exit 1
       certify.py file                 -> prints the smallest 10-decimal bound"""
import re
import sys
from decimal import Decimal, ROUND_CEILING
import numpy as np
from mpmath import iv, mp
from scipy.spatial import ConvexHull
iv.dps = 50
mp.dps = 50


def cross(a, b):
    return (a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0])


def dot(a, b):
    return a[0]*b[0]+a[1]*b[1]+a[2]*b[2]


NUMBER = re.compile(r"-?[0-9]+(\.[0-9]+)?([eE][-+]?[0-9]{1,3})?")   # plain decimals only


def number(t):
    t = t.strip()
    if not NUMBER.fullmatch(t):
        raise ValueError(f"not a plain decimal number: {t!r}")
    return iv.mpf(t)


def read(path):
    pts = []
    for line in open(path):
        if line.strip() and not line.strip().startswith("#"):
            v = [number(t) for t in line.split(",")]
            if len(v) != 3:
                raise ValueError(f"{path}: every line needs 3 coordinates")
            r = iv.sqrt(dot(v, v))
            pts.append(tuple(t/r for t in v))
    return pts


def triangles(pts):
    Q = np.array([[float(t.mid) for t in p] for p in pts])
    out = []
    for s in ConvexHull(Q).simplices:
        a, b, c = (int(i) for i in s)
        if np.linalg.det(Q[[a, b, c]]) < 0:
            b, c = c, b
        out.append((a, b, c))
    return out


def certify(path, bound=None, tri=None):
    """tri: triangle list to check instead of the hull program's (for controls)."""
    P = read(path)
    named = re.search(r"cov3-(\d+)\.txt$", str(path))
    if named and int(named.group(1)) != len(P):
        return False, f"file name says {named.group(1)} points, file has {len(P)}"
    if bound is not None and not (NUMBER.fullmatch(str(bound)) and 0 < Decimal(str(bound)) < 90):
        return False, "bound must lie between 0 and 90 degrees"   # cos is even
    F = triangles(P) if tri is None else tri
    edges, area, worst = set(), iv.mpf(0), None
    for i, j, k in F:
        a, b, c = P[i], P[j], P[k]
        bc = cross(b, c)
        det = dot(a, bc)
        if not det.a > 0:
            return False, "triangle not positively oriented"
        for e in ((i, j), (j, k), (k, i)):
            if e in edges:
                return False, "edge used twice in one direction (is the centre outside the hull?)"
            edges.add(e)
        # van Oosterom-Strackee solid angle
        area += 2*iv.atan2(det, 1+dot(a, b)+dot(b, c)+dot(c, a))
        n = [x+y+z for x, y, z in zip(cross(a, b), bc, cross(c, a))]
        cr = det/iv.sqrt(dot(n, n))
        if worst is None or cr.a < worst:
            worst = cr.a
    if any((v, u) not in edges for u, v in edges):
        return False, "surface not closed"
    if {i for f in F for i in f} != set(range(len(P))):
        return False, "unused point"
    if not (area.a > (2*iv.pi).b and area.b < (6*iv.pi).a):
        return False, f"area {area}: not a single cover"
    if bound is None:
        d = mp.degrees(mp.acos(worst))
        bound = str(Decimal(mp.nstr(d, 30)).quantize(Decimal("1e-10"), ROUND_CEILING))
    lim = iv.cos(iv.mpf(str(bound))*iv.pi/180)
    ok = bool(worst >= lim.b)
    return ok, f"N={len(P)} {'covering' if ok else 'not shown: covering'} radius <= {bound} deg"


if __name__ == "__main__":
    try:
        ok, msg = certify(*sys.argv[1:3])
    except (ValueError, ZeroDivisionError) as e:
        ok, msg = False, f"unusable input: {e}"
    print(sys.argv[1], "CERTIFIED" if ok else "REJECTED", msg)
    sys.exit(0 if ok else 1)
