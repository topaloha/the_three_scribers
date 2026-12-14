#!/usr/bin/env python3
"""BOD.40: the periodic table of reflective rooms, and whether 14 is unique.
Prediction frozen before computing (hash dd65e9706feedfeb, text in the block).
(1) The 13 reflective rooms of BOD.33 (data from checks/n1_reflective_chambers.py): shape, area, and for every wall whose
    two neighbours are perpendicular to it, the coset of its translation: determinant p (squarefree) and integer trace t,
    with t^2 = 4p cosh^2(wall).
(2) All right-angled pentagons with one cusp whose walls a, c have integer traces t_a, t_c in a det-p coset
    (p squarefree <= 60, t <= 300): the closure cosh b sinh a sinh c = 1 + cosh a cosh c fixes cosh^2 b; keep those
    whose wall b also has an integer trace in some coset.
(3) The same for right-angled quadrilaterals with one cusp (sinh a sinh b = 1).
"""
import math
from fractions import Fraction as Fr
import sympy as sp
ok = []
def check(name, c): ok.append(bool(c)); print(('PASS ' if c else 'FAIL ') + name)
def kern(n): return math.prod(q for q, e in sp.factorint(n).items() if e % 2)
def kq(x): return kern(x.numerator * x.denominator)
def isq(n): r = math.isqrt(n); return r if r * r == n else None
def coset(c2):                       # (p, t) with t^2 = 4 p cosh^2, or None
    p = kq(c2); t2 = 4 * p * c2
    return (p, isq(int(t2))) if t2.denominator == 1 and isq(int(t2)) else None
rooms = {1: ([Fr(1, 3)], [60, 90]), 2: ([Fr(1)], [45, 90]), 3: ([Fr(3)], [30, 90]),
         5: ([Fr(1, 4), Fr(4)], [90, 90, 90]), 6: ([Fr(1, 2), Fr(2)], [90, 90, 90]),
         7: ([Fr(4, 3), Fr(25, 3)], [90, 60, 90]), 10: ([Fr(4), Fr(9)], [90, 45, 90]),
         13: ([Fr(9, 4), Fr(13, 3), Fr(49, 3)], [90, 90, 60, 90]), 14: ([Fr(7, 2), Fr(1), Fr(7)], [90] * 4),
         21: ([Fr(3, 4), Fr(63), Fr(27)], [90, 90, 30, 90]), 30: ([Fr(3, 2), Fr(9), Fr(2), Fr(5)], [90] * 5),
         34: ([Fr(16), Fr(17), Fr(16), Fr(1), Fr(17)], [90, 45, 90, 90, 90, 90]),
         39: ([Fr(12), Fr(324), Fr(3), Fr(9, 4), Fr(12)], [90, 30, 90, 90, 90, 90])}
print('(1) N | sides | area/pi | right-angled | wall cosets (p, t) for walls with two right neighbours')
gb = True; right_pent = []
for N, (s2, ang) in rooms.items():
    k = len(s2) + 2
    psi = N * math.prod(1 + Fr(1, q) for q in sp.primefactors(N)); om = len(sp.primefactors(N))
    area = Fr(1, 6) * psi / 2**om
    gb &= area == (k - 2) - sum(Fr(1, 180 // a) for a in ang)            # Gauss-Bonnet, area/pi
    walls = [coset(1 + x) if ang[i] == 90 and ang[i + 1] == 90 else '·' for i, x in enumerate(s2)]
    ra = all(a == 90 for a in ang)
    if ra and k == 5: right_pent.append(N)
    print('   %2d | %d | %-4s | %-5s | %s' % (N, k, area, ra, walls))
check('Gauss-Bonnet: area = (pi/6) psi(N)/2^omega(N) = (k - 2) pi - sum of angles for all 13 rooms', gb)
check('among the 13 reflective rooms, the right-angled ones are N = 5, 6 (k = 4), 14 (k = 5), 30 (k = 6): 14 is the only pentagon',
      right_pent == [14])

# (2) integral right-angled pentagons with one cusp (integer arithmetic; kernels by sieve)
M = 4 * 60 + 300**2 + 1
K = list(range(M))                               # K[n] = squarefree kernel of n
for q in range(2, math.isqrt(M) + 1):
    for n in range(q * q, M, q * q):
        while K[n] % (q * q) == 0: K[n] //= q * q
sols = []
for p in [q for q in range(1, 61) if kern(q) == q]:
    lo = math.isqrt(4 * p) + 1
    for ta in range(lo, 301):
        da = ta * ta - 4 * p; ka = K[da]
        for tc in range(ta, 301):
            dc = tc * tc - 4 * p; kc = K[dc]; g = math.gcd(ka, kc); pb = ka * kc // (g * g)
            r = math.isqrt(pb * da * dc); num = 2 * (4 * p + ta * tc) * r
            if r * r == pb * da * dc and num % (da * dc) == 0: sols.append((p, ta, num // (da * dc), tc, pb))
print('(2) integral right-angled pentagons with one cusp, p <= 60, t <= 300: %d found; with all walls in one coset: %d' % (len(sols), len([x for x in sols if x[4] == x[0]])))
for s in [x for x in sols if x[4] == x[0]][:60]: print('   p = %2d: t_a = %3d, t_c = %3d | wall b: p_b = %2d, t_b = %3d %s' % (s[0], s[1], s[3], s[4], s[2], '  <- one family' if s[4] == s[0] else ''))
fam = [s for s in sols if s[4] == s[0]]
check('the only integral pentagon with all three walls in one coset is p = 2, traces (8, 4, 6), i.e. level 14 (frozen prediction)',
      [(s[0], tuple(sorted((s[1], s[3]))), s[2]) for s in fam] == [(2, (6, 8), 4)])

# (3) integral right-angled quadrilaterals with one cusp: cosh^2 b = t_a^2/(t_a^2 - 4 p_a)
quads = []
for pa in [q for q in range(1, 61) if kern(q) == q]:
    for ta in range(math.isqrt(4 * pa) + 1, 301):
        da = ta * ta - 4 * pa; pb = K[da]; r = math.isqrt(pb * da); num = 2 * ta * r
        if r * r == pb * da and num % da == 0: quads.append((pa, ta, pb, num // da))
same = [q for q in quads if q[0] == q[2]]
print('(3) integral right-angled quadrilaterals with one cusp: %d (one coset: %d), first:' % (len(quads), len(same)), quads[:10])
print('   one coset:', same[:12])
print('%d/%d checks pass' % (sum(ok), len(ok)))

# (4) Vinberg's arithmeticity test for the one-coset pentagons: cyclic products of 2G must be rational integers
import itertools
def gram(p, ta, tb, tc):
    A, B, C = [sp.sqrt(sp.Rational(t * t, 4 * p)) for t in (ta, tb, tc)]       # cosh a, cosh b, cosh c
    x, y = sp.symbols('x y')                                                # g(s0, c), g(a, s4)
    G = sp.Matrix([[1, 0, -A, x, -1], [0, 1, 0, -B, y], [-A, 0, 1, 0, -C], [x, -B, 0, 1, 0], [-1, y, -C, 0, 1]])
    xs = [v for v in sp.solve(G[:4, :4].det(), x) if v.is_real and v < -1]
    ys = [v for v in sp.solve(G[1:, 1:].det(), y) if v.is_real and v < -1]
    return G.subs({x: xs[0], y: ys[0]}) if xs and ys else None
def arithmetic(G):
    n = G.shape[0]; ok_ = True
    for k in range(2, n + 1):
        for cyc in itertools.permutations(range(n), k):
            if cyc[0] != min(cyc): continue
            pr = sp.Integer(2**k)
            for i in range(k): pr *= G[cyc[i], cyc[(i + 1) % k]]
            pr = sp.nsimplify(sp.simplify(pr))
            if pr != 0 and not (pr.is_rational and pr.q == 1): return False
    return ok_
fam_u = sorted({(s[0], min(s[1], s[3]), s[2], max(s[1], s[3])) for s in fam})
ar = []
for (p, ta, tb, tc) in fam_u:
    G = gram(p, ta, tb, tc); a_ = G is not None and arithmetic(G); ar.append(((p, ta, tb, tc), a_))
print('(4) Vinberg test of the one-coset pentagons (p, t_a, t_b, t_c): arithmetic?'); print('  ', ar)
check('room 14 = (2, 6, 4, 8) passes Vinberg test; it is the only one-coset pentagon that does', [k for k, v in ar if v] == [(2, 6, 4, 8)])
print('arithmetic one-coset pentagons:', [k for k, v in ar if v])

# (5) all arithmetic right-angled pentagons with one cusp: 4cosh^2 = n integral on every wall (n_a, n_c <= 4000)
cand = []
for k in [q for q in range(1, 4001) if kern(q) == q]:
    us = [u for u in range(1, 64) if 4 < k * u * u <= 4000]
    for i, u in enumerate(us):
        for v in us[i:]:
            na, nc = k * u * u, k * v * v; num = 4 * (4 + k * u * v)**2; den = (na - 4) * (nc - 4)
            if num % den == 0 and num // den > 4: cand.append((na, num // den, nc))
def gram_n(na, nb, nc):
    A, B, C = [sp.sqrt(sp.Integer(n)) / 2 for n in (na, nb, nc)]
    x, y = sp.symbols('x y')
    G = sp.Matrix([[1, 0, -A, x, -1], [0, 1, 0, -B, y], [-A, 0, 1, 0, -C], [x, -B, 0, 1, 0], [-1, y, -C, 0, 1]])
    xs = [v for v in sp.solve(G[:4, :4].det(), x) if v.is_real and v < -1]
    ys = [v for v in sp.solve(G[1:, 1:].det(), y) if v.is_real and v < -1]
    return G.subs({x: xs[0], y: ys[0]})
arith = [c for c in cand if arithmetic(gram_n(*c))]
print('(5) right-angled pentagons with one cusp and 4cosh^2 integral on the walls: %d; arithmetic (Vinberg): %d' % (len(cand), len(arith)))
for (na, nb, nc) in arith:
    cl = [kern(n) for n in (na, nb, nc)]
    print('   4cosh^2 (a, b, c) = (%d, %d, %d)  square classes %s %s' % (na, nb, nc, cl, '<- one coset: room 14' if len(set(cl)) == 1 else ''))
check('among all arithmetic right-angled pentagons with one cusp, the only one with its walls in one coset is room 14',
      [c for c in arith if len({kern(n) for n in c}) == 1] in ([(32, 8, 18)], [(18, 8, 32)]))
print('%d/%d checks pass' % (sum(ok), len(ok)))
