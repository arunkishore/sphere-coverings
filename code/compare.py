"""How different are two point sets? Try many rotations (and mirror images)
that lay an edge of A on an edge of B, refine the best ones with one-to-one
matching + least-squares rotation, and compare the neighbour graphs.
usage: compare.py A B     (sizes may differ; the smaller set is matched)"""
import sys
import numpy as np
from collections import Counter
from scipy.optimize import linear_sum_assignment
from covlib import load, faces


def edges(P):
    return {tuple(sorted((int(f[i]), int(f[(i+1) % 3])))) for f in faces(P) for i in range(3)}


def frame(a, b):
    n = np.cross(a, b); n /= np.linalg.norm(n)
    m = a+b; m = m/np.linalg.norm(m)
    return np.array([m, n, np.cross(m, n)])


def kabsch(X, Y):                                   # rotation R with X @ R ~ Y
    U, _, Vt = np.linalg.svd(X.T @ Y)
    return U @ np.diag([1, 1, np.sign(np.linalg.det(U @ Vt))]) @ Vt


def ang(X, Y):
    return np.degrees(2*np.arcsin(np.minimum(1, np.linalg.norm(X-Y, axis=-1)/2)))


def same_graph(A, B):
    """Exact test: is there a relabelling (allowing mirror image) that turns the
    Delaunay triangulation of A into that of B? No alignment involved."""
    def nxt(P):                                     # directed edge -> third corner
        return {(int(f[i]), int(f[(i+1) % 3])): int(f[(i+2) % 3]) for f in faces(P) for i in range(3)}
    if len(A) != len(B):
        return False
    a, b = nxt(A), nxt(B)
    bm = {(v, u): w for (u, v), w in b.items()}     # mirror image of B
    e0 = next(iter(a))
    for t in (b, bm):
        for e in t:
            m, stack, seen, ok = {e0[0]: e[0], e0[1]: e[1]}, [e0], set(), True
            while stack and ok:
                u, v = stack.pop()
                if (u, v) in seen:
                    continue
                seen.add((u, v))
                w, x = a[u, v], t.get((m[u], m[v]))
                if x is None or m.setdefault(w, x) != x:
                    ok = False
                stack += [(v, w), (w, u), (v, u)]
            if ok and len(set(m.values())) == len(A):
                return True
    return False


def compare(A, B, seeds=40):
    if len(A) > len(B):
        A, B = B, A
    rng = np.random.default_rng(0)
    eA, eB = sorted(edges(A)), sorted(edges(B))
    pick = [eA[i] for i in rng.permutation(len(eA))[:seeds]]
    best = []
    for mir in (1, -1):
        M = A*[1, 1, mir]
        for i, j in pick:
            Fa = frame(M[i], M[j])
            for k, l in eB:
                for u, v in ((k, l), (l, k)):
                    R = Fa.T @ frame(B[u], B[v])
                    c = (M @ R @ B.T).max(axis=1)
                    best.append((-np.sort(c)[len(c)//4:].sum(), mir, R))   # ignore worst quarter
    best.sort(key=lambda t: t[0])
    res = None
    for _, mir, R in best[:60]:
        M = A*[1, 1, mir]
        for _ in range(30):
            r, c = linear_sum_assignment(-np.minimum((M @ R) @ B.T, 1))
            R2 = kabsch(M[r], B[c])
            if np.allclose(R, R2, atol=1e-12):
                break
            R = R2
        d = ang(M[r] @ R, B[c])
        if res is None or np.sqrt((d**2).mean()) < res[0]:
            res = (np.sqrt((d**2).mean()), d, dict(zip(r.tolist(), c.tolist())), mir)
    rms, d, m, mir = res
    common = sum(tuple(sorted((m[i], m[j]))) in set(eB) for i, j in eA)
    sp = np.median([ang(B[i], B[j]) for i, j in eB])
    deg = lambda e: dict(sorted(Counter(Counter(x for p in e for x in p).values()).items()))
    return dict(rms=rms, median=np.median(d), max=d.max(), moved=int((d > sp/10).sum()), n=len(A), spacing=sp,
                edges=len(eA), common=common, mirror=mir < 0, degA=deg(eA), degB=deg(eB))


if __name__ == "__main__":
    A, B = load(sys.argv[1]), load(sys.argv[2])
    r = compare(A, B)
    print(f"{sys.argv[1]} vs {sys.argv[2]}\n  point shift after best alignment{' (mirrored)' if r['mirror'] else ''}: "
          f"rms {r['rms']:.4f}, median {r['median']:.4f}, max {r['max']:.4f} deg (typical neighbour spacing {r['spacing']:.2f} deg)\n"
          f"  {r['moved']} of {r['n']} points moved more than a tenth of the spacing\n"
          f"  neighbour pairs in common: {r['common']} of {r['edges']}\n"
          f"  points by number of neighbours: smaller/first {r['degA']}, larger/second {r['degB']}")
    print(f"  same neighbour structure (exact test, mirror image allowed): {'YES' if same_graph(A, B) else 'NO'}")
