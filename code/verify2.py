"""Verifier 2 (independent of any hull or triangulation, shares no code with
verifier 1). Finds the point of the sphere farthest from its nearest centre by
(1) a dense Fibonacci grid plus random points, (2) local maximisation of
f(x) = min_i angle(x, p_i) from every grid point that is a rough local maximum.
The result is a true lower bound on the covering radius, attained at a printed
witness; agreement with verifier 1 shows both are right.
usage: verify2.py file [file ...]"""
import itertools
import math
import sys
import numpy as np


TRIPLES = np.array(list(itertools.combinations(range(7), 3)))
COS = np.cos(np.arange(12)*math.pi/6)[:, None]
SIN = np.sin(np.arange(12)*math.pi/6)[:, None]


def read(path):
    out = []
    for line in open(path):
        if line.strip() and not line.startswith("#"):
            x, y, z = (float(t) for t in line.split(","))
            r = math.sqrt(x*x + y*y + z*z)
            out.append((x/r, y/r, z/r))
    return np.array(out)


def climb(P, x):
    """Maximise min angle = minimise max_i p_i.x by moving to the point
    equidistant from the 3 nearest centres, else by shrinking pattern steps."""
    def g(y):
        return (P @ y).max()
    v = g(x)
    step = 0.05
    while step > 1e-13:
        near = np.argsort(-(P @ x))[:7]
        A, B, D = P[near[TRIPLES[:, 0]]], P[near[TRIPLES[:, 1]]], P[near[TRIPLES[:, 2]]]
        n = np.cross(B-A, D-A)
        L = np.linalg.norm(n, axis=1)
        n = n[L > 1e-12]/L[L > 1e-12, None]
        n = n*np.where(n @ x > 0, 1, -1)[:, None]
        n = n[n @ x > 0.9]
        h = np.cross(x, [1, 0, 0] if abs(x[0]) < .6 else [0, 1, 0])
        h /= np.linalg.norm(h)
        w = np.cross(x, h)
        y = x + step*(COS*h + SIN*w)
        C = np.r_[n, y/np.linalg.norm(y, axis=1, keepdims=True)]
        vals = (C @ P.T).max(axis=1)
        b = int(vals.argmin())
        if vals[b] < v - 1e-16:
            x, v = C[b], vals[b]
        else:
            step *= 0.2
    return x, v


def radius(P, grid=60000, seed=0):
    rng = np.random.default_rng(seed)
    k = np.arange(grid) + .5
    z = 1 - 2*k/grid
    ph = math.pi*(1 + 5**.5)*k
    s = np.sqrt(1-z*z)
    X = np.c_[s*np.cos(ph), s*np.sin(ph), z]
    R = rng.normal(size=(grid, 3))
    X = np.r_[X, R/np.linalg.norm(R, axis=1, keepdims=True)]
    m = (X @ P.T).max(axis=1)
    order = np.argsort(m)
    # one start per hole: greedily take worst samples, skip those near a start
    sep = math.cos(0.35*math.acos(max(-1, m[order[0]])))
    starts = []
    left = X[order[:grid]]
    while len(left) and len(starts) < 3*len(P):
        starts.append(left[0])
        left = left[left @ left[0] < sep]
    best = min((climb(P, x) for x in starts), key=lambda t: t[1])
    x = best[0]
    return math.degrees(2*math.asin(min(np.linalg.norm(P - x, axis=1))/2)), x


if __name__ == "__main__":
    for f in sys.argv[1:]:
        P = read(f)
        r, x = radius(P)
        print(f"{f}\tN={len(P)}\tR>={r:.10f}\twitness={x.tolist()}")
