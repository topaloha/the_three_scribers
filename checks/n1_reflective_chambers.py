"""N1 (11-03): the chambers of the 13 reflective squarefree levels and the null test of the dictionary (prereg 0fa9e7b4f9b27efb).
Chamber = half Ford domain of Gamma0(N)+ x <z -> -conj z> on x in [-1/2, 0]; isometric circles of the Atkin-Lehner elements
[[e a, b], [N c, e d]] (det e, e || N): centre -d/((N/e) c), radius sqrt(e)/(N c), gcd(e d, (N/e) c) = 1; an arc is a mirror iff
(N/e) c | e d^2 - 1. Reflective = all angles pi/k and all arcs mirrors. Owed check of BOD.23-26 (MAP 5).
Result: among squarefree N <= 100 (the scan in the session went to 400) the reflective levels are exactly
1, 2, 3, 5, 6, 7, 10, 13, 14, 21, 30, 34, 39. The side-form dictionary of FLV.01 (2 beta = gd l_X, gamma = gd l_Y,
sin th12 = 1 - 2 sech^2 l_Y, sin th13 = sin th12/(2 sinh l_Y) or /sqrt N) reproduces (th12, th13, gamma, beta) only at N = 14:
chi^2 = 3.54 against >= 228 at every other reflective level.
Run: python3 checks/n1_reflective_chambers.py   (about a minute)
"""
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

ok = []
def check(name, cond): ok.append(bool(cond)); print(('PASS ' if cond else 'FAIL ') + name)
rows = {}
for N in range(1, 101):
    if squarefree(N): rows[N] = report(N)
refl = sorted(N for N, r in rows.items() if r['reflective'])
check('the reflective squarefree levels <= 100 are exactly 1, 2, 3, 5, 6, 7, 10, 13, 14, 21, 30, 34, 39', refl == [1, 2, 3, 5, 6, 7, 10, 13, 14, 21, 30, 34, 39])
r14 = rows[14]
check('K(14): arcs (e,c,d) = (7,1,1), (2,1,2), (14,1,0) (sides c, b, a), all right angles, sinh^2 = 7/2, 1, 7',
      [tuple(a) for a in r14['arcs']] == [(7, 1, 1), (2, 1, 2), (14, 1, 0)] and all(abs(a - 90) < 1e-12 for a in r14['angles'])
      and all(abs(x - y) < 1e-12 for x, y in zip(r14['sinh2'], [3.5, 1.0, 7.0])))
check('K(21) sides sinh^2 = 3/4, 63, 27 and K(6) sides 1/2, 2 (as in BOD.02)',
      all(abs(x - y) < 1e-12 for x, y in zip(rows[21]['sinh2'], [0.75, 63, 27])) and all(abs(x - y) < 1e-12 for x, y in zip(rows[6]['sinh2'], [0.5, 2])))
D = dict(s12=(0.3036, 0.0064), s13=(0.02175, 0.00063), g=(66.4, 2.8), b=(22.63, 0.45))
def pred(lX, lY, N, form):
    s12 = 1 - 2 / math.cosh(lY)**2
    s13 = s12 / (2 * math.sinh(lY)) if form == 'side' else s12 / math.sqrt(N)
    return dict(s12=s12**2, s13=s13**2, g=math.degrees(math.atan(math.sinh(lY))), b=math.degrees(math.atan(math.sinh(lX))) / 2)
def chi2(p): return sum(((p[k] - D[k][0]) / D[k][1])**2 for k in D)
T = {}
for N in refl:
    L = rows[N]['sides']
    T[N] = {f: min([chi2(pred(L[i], L[j], N, f)) for i in range(len(L)) for j in range(len(L)) if i != j] or [math.inf]) for f in ('side', 'ImF')}
for N in refl: print(f'   N = {N:2d}: best chi^2 side form {T[N]["side"]:9.2f}, Im F form {T[N]["ImF"]:9.2f}')
others = [N for N in refl if N != 14]
check('PREREG N1 null (V2, V3): only N = 14 reproduces the data; chi^2(14) = 3.54, every other reflective level is worse by > 200',
      all(T[N][f] > T[14][f] + 200 for N in others for f in ('side', 'ImF')) and abs(T[14]['side'] - 3.54) < 0.01)
print('\n%d/%d passed' % (sum(ok), len(ok)))
assert all(ok)
