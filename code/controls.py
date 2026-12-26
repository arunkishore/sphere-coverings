"""Controls for all three checkers on the published table sets.
usage: controls.py DIR_WITH_cov3-N.txt TABLE.json [N ...]"""
import json, os, sys, tempfile
import numpy as np
import covlib, verify2, certify
D, T = sys.argv[1], {r[0]: r[1] for r in json.load(open(sys.argv[2]))}
bad = 0
def chk(ok, what):
    global bad
    bad += not ok
    print("  ok  " if ok else "  FAIL", what)
def up(x, n=7):                                    # next 7-decimal value up
    return f"{x+10**-n:.{n}f}"
for n in [int(a) for a in sys.argv[3:]] or [12, 32, 50, 61, 71, 76, 86, 100, 109, 119, 124, 130]:
    f = f"{D}/cov3-{n}.txt"; P = covlib.load(f); r = T[n]
    r1, r2 = covlib.covering_radius_deg(P), verify2.radius(verify2.read(f))[0]
    print(f"N={n} table={r} v1={r1:.10f} v2={r2:.10f}")
    chk(-1.01e-7 < r1-r < 1e-9, "positive: verifier 1 = table"); chk(abs(r1-r2) < 1e-9, "positive: verifier 2 = verifier 1")
    chk(certify.certify(f, f"{r:.7f}")[0], "positive: certificate accepts the table radius itself")
    chk(not certify.certify(f, f"{r-2e-7:.7f}")[0], "negative: certificate rejects table radius - 2e-7")
    chk(not certify.certify(f, f"-{r:.7f}")[0], "negative: certificate rejects a negative bound")
    F = certify.triangles(certify.read(f)); a, b, c = F[0]
    k = next(i for i in range(len(P)) if i not in F[0])
    corrupt = {"triangle missing": F[1:], "triangle reversed": [(a, c, b)]+F[1:], "triangle repeated": F+[F[0]],
               "all reversed": [(x, z, y) for x, y, z in F], "wrong corner": [(a, b, k)]+F[1:], "empty list": []}
    chk(certify.certify(f, f"{r:.7f}", F)[0], "positive: intact triangle list accepted")
    took = [w for w, G in corrupt.items() if certify.certify(f, "89", G)[0]]
    chk(not took, f"negative: {len(corrupt)} corrupted triangle lists rejected even at 89 deg {took or ''}")
    lines = open(f).read().splitlines(); got = []
    for tok in ("nan", "inf", "1/3", "1_0", "0x1"):
        with tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False) as t:
            t.write("\n".join([",".join([tok]+lines[0].split(",")[1:])]+lines[1:]))
        try:
            if certify.certify(t.name, "89")[0]: got.append(tok)
        except ValueError:
            pass
        os.unlink(t.name)
    chk(not got, f"negative: malformed numbers rejected {got or ''}")
    rng = np.random.default_rng(n)
    for name, Q in (("perturbed", covlib.normalize(P+1e-3*rng.normal(size=P.shape))), ("truncated", P[1:])):
        with tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False) as t:
            np.savetxt(t, Q, fmt="%.17g", delimiter=",")
        q1, q2 = covlib.covering_radius_deg(Q), verify2.radius(verify2.read(t.name))[0]
        chk(q1 > r+1e-4 and q2 > r+1e-4 and not certify.certify(t.name, up(r))[0], f"negative: {name} set is worse for all ({q1:.5f})")
        os.unlink(t.name)
print("ALL CONTROLS PASS" if not bad else f"{bad} FAILURES"); sys.exit(bool(bad))
