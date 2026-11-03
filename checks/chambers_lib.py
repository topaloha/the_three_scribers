"""Chamber library (BOD.33): half Ford domains of Gamma0(N)+ x <conj> for squarefree N. Used by the n1_/bod25_ checks."""
import numpy as np, math, sys, json, time
from mpmath import mp, mpf, sqrt as msqrt, acos, acosh, pi, sinh
mp.dps = 40
def squarefree(n): return all(n % (p*p) for p in range(2, int(n**0.5) + 1))
def hall(N): return [e for e in range(1, N + 1) if N % e == 0 and math.gcd(e, N // e) == 1]
def circles(N, rmin):
    X, R, meta = [], [], []
    for e in hall(N):
        m = N // e
        cmax = int(math.sqrt(e) / (N * rmin)) + 1
        for c in range(1, cmax + 1):
            r = math.sqrt(e) / (N * c)
            if r < rmin: break
            lo, hi = int(math.floor(-r * m * c)) - 1, int(math.ceil((0.5 + r) * m * c)) + 1
            for d in range(lo, hi + 1):
                if math.gcd(e * d, m * c) != 1: continue
                x0 = -d / (m * c)
                if x0 + r < -0.5 or x0 - r > 0: continue
                X.append(x0); R.append(r); meta.append((e, c, d))
    return np.array(X), np.array(R), meta
def heights(X, R, x):
    t = R**2 - (x - X)**2
    return np.where(t > 0, np.sqrt(np.maximum(t, 0)), -1.0)
def exact(meta, N):
    e, c, d = meta; m = N // e
    return mpf(-d) / (m * c), msqrt(e) / (N * c)
def inter(a, b):
    (x0, r0), (x1, r1) = a, b
    x = (r0*r0 - r1*r1 + x1*x1 - x0*x0) / (2 * (x1 - x0)); y2 = r0*r0 - (x - x0)**2
    return x, (msqrt(y2) if y2 > 0 else mpf(0))
def dedup(arcs, meta, N):
    from fractions import Fraction as Fr
    def key(i):
        e, c, d = meta[i]; return Fr(-d, (N // e) * c), Fr(e, (N * c) ** 2)
    changed = True
    while changed:
        changed = False
        for k in range(len(arcs) - 1):
            (xa, ra2), (xb, rb2) = key(arcs[k]), key(arcs[k + 1])
            if xa == xb:
                del arcs[k + 1 if ra2 >= rb2 else k]; changed = True; break
        out = [a for k, a in enumerate(arcs) if k == 0 or a != arcs[k - 1]]
        if out != arcs: arcs[:] = out; changed = True
    return arcs
def envelope(N, rmin, M=4000):
    X, R, meta = circles(N, rmin)
    xs = np.linspace(-0.5, 0.0, M + 1)
    H = np.stack([heights(X, R, x) for x in xs])
    if H.max(axis=1).min() <= 0: return None
    best = H.argmax(axis=1)
    arcs = [int(best[0])]
    for j in best[1:]:
        if int(j) != arcs[-1]: arcs.append(int(j))
    # exact refinement
    while True:
        changed = False
        dedup(arcs, meta, N)
        ex = [exact(meta[a], N) for a in arcs]
        # remove zero-length arcs
        def endpoints():
            pts = []
            for k in range(len(arcs) + 1):
                if k == 0: pts.append((mpf(-0.5), msqrt(max(ex[0][1]**2 - (mpf(-0.5) - ex[0][0])**2, 0))))
                elif k == len(arcs): pts.append((mpf(0), msqrt(max(ex[-1][1]**2 - ex[-1][0]**2, 0))))
                else: pts.append(inter(ex[k - 1], ex[k]))
            return pts
        pts = endpoints()
        for k in range(len(arcs)):
            if pts[k + 1][0] - pts[k][0] < mpf(10)**-25 and len(arcs) > 1:
                del arcs[k]; changed = True; break
        if changed: continue
        # any circle above a vertex?
        for (xv, yv) in pts:
            h = heights(X, R, float(xv))
            cand = np.where(h > float(yv) * (1 + 1e-12))[0]
            for i in cand:
                xi, ri = exact(meta[i], N)
                t = ri*ri - (xv - xi)**2
                if t > 0 and msqrt(t) > yv * (1 + mpf(10)**-25):
                    # insert by recomputing the sampled envelope restricted to arcs + i
                    sub = sorted(set(arcs + [int(i)]))
                    Hs = H[:, sub]; bb = Hs.argmax(axis=1)
                    arcs = [sub[int(bb[0])]]
                    for j in bb[1:]:
                        if sub[int(j)] != arcs[-1]: arcs.append(sub[int(j)])
                    if int(i) not in arcs:      # too thin to be sampled: place it by its vertex position
                        k = max(kk for kk, p in enumerate(pts) if p[0] <= xv) if xv > -0.5 else 0
                        arcs.insert(min(k, len(arcs)), int(i))
                    changed = True; break
            if changed: break
        if not changed: break
    return X, R, meta, arcs
def report(N):
    rmin = 0.5 / math.sqrt(N)
    while True:
        env = envelope(N, rmin)
        if env is None:
            rmin /= 2; continue
        X, R, meta, arcs = env
        ex = [exact(meta[a], N) for a in arcs]
        pts = [(mpf(-0.5), msqrt(ex[0][1]**2 - (mpf(-0.5) - ex[0][0])**2))] + [inter(ex[k], ex[k + 1]) for k in range(len(ex) - 1)] + [(mpf(0), msqrt(ex[-1][1]**2 - ex[-1][0]**2))]
        if min(p[1] for p in pts) > rmin * 1.001: break
        rmin /= 2
    ang = [acos((ex[0][0] + mpf(0.5)) / ex[0][1])]
    for k in range(len(ex) - 1):
        a, b = ex[k], ex[k + 1]
        ang.append(acos(((a[0] - b[0])**2 - a[1]**2 - b[1]**2) / (2 * a[1] * b[1])))
    ang.append(acos(-ex[-1][0] / ex[-1][1]))
    sides = [acosh(1 + ((pts[k][0] - pts[k + 1][0])**2 + (pts[k][1] - pts[k + 1][1])**2) / (2 * pts[k][1] * pts[k + 1][1])) for k in range(len(ex))]
    M = [meta[a] for a in arcs]
    mirrors = [(e * d * d - 1) % ((N // e) * c) == 0 for (e, c, d) in M]
    ks = [pi / a for a in ang]
    refl = all(abs(k - round(float(k))) < 1e-15 for k in ks) and all(mirrors)
    return dict(N=N, arcs=M, angles=[float(a * 180 / pi) for a in ang], k=[float(k) for k in ks], mirrors=mirrors, reflective=refl,
                sides=[float(s) for s in sides], sinh2=[float(sinh(s)**2) for s in sides],
                pts=[(str(p[0]), str(p[1])) for p in pts])

