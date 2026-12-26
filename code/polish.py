"""Polish a covering to the exact local minimax point by sequential linear
programming: minimise t with (linearised) q_T <= t for every Delaunay triangle,
inside a shrinking trust region, re-triangulating after every step."""
import sys
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix
from covlib import load, faces, normalize


def model(P, F):
    a, b, c = P[F[:, 0]], P[F[:, 1]], P[F[:, 2]]
    n = np.cross(a, b) + np.cross(b, c) + np.cross(c, a)
    L = np.linalg.norm(n, axis=1, keepdims=True)
    nh = n / L
    cR = np.einsum("ij,ij->i", nh, a)[:, None]
    V = (a, b, c)
    g = [(np.cross(V[(j+1) % 3], V[(j+2) % 3])
          - cR*np.cross(V[(j+1) % 3]-V[(j+2) % 3], nh))/L for j in range(3)]
    return cR[:, 0], g


def polish(P, delta=None, iters=200, tol=1e-15):
    P = normalize(P)
    N = len(P)
    F = faces(P)
    cR, g = model(P, F)
    best = cR.min()
    delta = delta or 0.004*np.sqrt(4*np.pi/N)
    for _ in range(iters):
        h = np.where(np.abs(P[:, [0]]) < .6, [[1., 0, 0]], [[0, 1., 0]])
        e1 = normalize(np.cross(P, h))
        e2 = np.cross(P, e1)
        keep = np.where(cR < best + 8*delta)[0]
        r, cc, v = [], [], []
        for j in range(3):
            i = F[keep, j]
            for k, e in ((0, e1), (1, e2)):
                r.append(np.arange(len(keep)))
                cc.append(2*i+k)
                v.append(-np.einsum("ij,ij->i", g[j][keep], e[i]))
        r.append(np.arange(len(keep)))
        cc.append(np.full(len(keep), 2*N))
        v.append(np.full(len(keep), 1.0))
        # unknowns scaled by delta for conditioning
        A = coo_matrix((np.concatenate(v), (np.concatenate(r), np.concatenate(cc))),
                       shape=(len(keep), 2*N+1)).tocsr()
        res = linprog(np.r_[np.zeros(2*N), -1.0], A_ub=A, b_ub=(cR[keep]-best)/delta,
                      bounds=[(-1, 1)]*(2*N)+[(None, None)], method="highs")
        if res.status != 0:
            delta *= .3
            continue
        pred = res.x[-1]*delta
        u = res.x[:-1].reshape(-1, 2)*delta
        Q = normalize(P + u[:, [0]]*e1 + u[:, [1]]*e2)
        try:
            FQ = faces(Q)
            cQ, gQ = model(Q, FQ)
            gain = cQ.min()-best
        except ValueError:
            gain = -1
        if gain > 0:
            P, F, cR, g, best = Q, FQ, cQ, gQ, cQ.min()
        if gain < .25*pred:
            delta *= .3
        elif gain > .75*pred:
            delta = min(2*delta, .1)
        if pred < tol or delta < 1e-13:
            break
    return P, float(np.degrees(np.arccos(best)))


if __name__ == "__main__":
    # polish.py OUT IN [IN ...]: polish every IN, keep the best in OUT
    out, res = sys.argv[1], []
    for f in sys.argv[2:]:
        try:
            P, r = polish(load(f), tol=1e-10)      # quick pass to rank
            res.append((r, f, P))
        except Exception as e:
            print(f"# {f}: {e}", file=sys.stderr)
    r, f, P = min(res, key=lambda t: t[0])
    P, r = polish(P, delta=1e-4)                 # full precision
    print(f"{len(P)} {r:.10f} {f}")
    np.savetxt(out, P, fmt="%.17g", delimiter=",")
