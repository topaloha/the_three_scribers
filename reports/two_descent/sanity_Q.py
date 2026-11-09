"""Sanity test over Q: our full 2-descent (two_descent_lib, run with K = Q as the degree-1 field y) against PARI's
independent ellrank, which returns [r1, r2, s, pts] with dim Sel_2 = C = r2 + T + s (T = dim E(Q)[2] = 2 here).
Curves: y^2 = x^3 - n^2 x (congruent-number curves, n squarefree <= 130) and random y^2 = x(x - a)(x - b).
Run: OMP_NUM_THREADS=1 python3 reports/two_descent/sanity_Q.py"""
import random
import sys
import os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import two_descent_lib as L
from collections import Counter

pari = L.pari
F = L.Field('y')
curves = []
for n in range(1, 131):
    if pari.issquarefree(n):
        curves.append(('x^3-%d^2x' % n, [0, n, -n]))
random.seed(2026)
seen = set()
while len(curves) < 200:
    a, b = random.randint(-80, 80), random.randint(-80, 80)
    if a == 0 or b == 0 or a == b:
        continue
    g = abs(pari.gcd(a, b))
    key = (min(a, b), max(a, b))
    if key in seen:
        continue
    seen.add(key)
    curves.append(('x(x-%d)(x-%d)' % (a, b), [0, a, b]))
# one larger example: Sha (Z/4)^2 (PARI manual) and two with bigger coefficients
curves += [('x^3-113^2x', [0, 113, -113]), ('x(x-1155)(x+1312)', [0, 1155, -1312]), ('x(x-3920)(x+4802)', [0, 3920, -4802])]

agree, dims, rows = 0, Counter(), []
for name, roots in curves:
    D = L.TwoDescent(F, roots, seed=1, verbose=False)
    e1, e2, e3 = roots
    a2, a4, a6 = -(e1 + e2 + e3), e1 * e2 + e1 * e3 + e2 * e3, -e1 * e2 * e3
    E = pari.ellinit([0, a2, 0, a4, a6])
    r = pari.ellrank(E)
    C = int(r[1]) + 2 + int(r[2])
    ok = (C == D.dim)
    agree += ok
    dims[D.dim] += 1
    # images of the points ellrank found must lie in our Selmer group
    pts_ok = True
    for Pt in r[3]:
        inS, _ = D.in_selmer(L.kummer(Pt[0], D.roots))
        pts_ok &= inS
    rows.append((name, D.dim, list(r[:3]), C, ok, len(r[3]), pts_ok))
    if not ok or not pts_ok:
        print('MISMATCH', name, D.dim, r[:3], pts_ok, flush=True)
print('curves: %d ; dim Sel_2 agrees with ellrank: %d ; images of ellrank points in Sel_2: %s' % (
    len(curves), agree, all(r[-1] for r in rows)))
print('distribution of dim Sel_2:', dict(sorted(dims.items())))
print('cases with Sha[2] != 0 (ellrank r1 < r2 or s > 0, i.e. C > 2 + r1):',
      sum(1 for r in rows if r[3] > 2 + r[2][0]))
for r in rows:
    if r[1] >= 5 or r[3] > 2 + r[2][0] + 0 and r[2][0] == 0 and r[1] >= 4:
        print('  ', r[0], 'dim', r[1], 'ellrank', r[2])
assert agree == len(curves)

# ---- higher Selmer ranks: random y^2 = x(x-a)(x-b) with |a|,|b| <= 3000, keep those with C >= 5
random.seed(7)
hi, tried = [], 0
while len(hi) < 15 and tried < 4000:
    tried += 1
    a, b = random.randint(-3000, 3000), random.randint(-3000, 3000)
    if a == 0 or b == 0 or a == b:
        continue
    E = pari.ellinit([0, -(a + b), 0, a * b, 0])
    r = pari.ellrank(E)
    C = int(r[1]) + 2 + int(r[2])
    if C < 5:
        continue
    D = L.TwoDescent(F, [0, a, b], seed=1, verbose=False)
    pts_ok = all(D.in_selmer(L.kummer(Pt[0], D.roots))[0] for Pt in r[3])
    hi.append((a, b, D.dim, C, list(r[:3]), pts_ok))
    print('  x(x%+d)(x%+d): ours %d, ellrank C = %d %s, ellrank points in Sel: %s' % (-a, -b, D.dim, C, list(r[:3]), pts_ok), flush=True)
print('higher-rank batch: %d curves with C >= 5, all agree: %s' % (len(hi), all(h[2] == h[3] and h[5] for h in hi)))
assert all(h[2] == h[3] and h[5] for h in hi)
