#!/usr/bin/env python3
"""BOD.45: the half-angle law on every imaginary quadratic field with cyclic class group Z/4.
Class number 4 fields are finite (Watkins 2004: 54 fields, |D| <= 1555), so |D| <= 4000 is the complete list.
For each: alpha = 2cosh L'(0, chi) for an order-4 character; minimal polynomial x^2 - t x - n;
N(alpha + 2) = 4 + 2t - n, N(alpha - 2) = 4 - 2t - n, N(alpha) = -n, in the real genus field Q(sqrt d2), D = d1 d2."""
import math, cypari2
g = cypari2.Pari(); g.allocatemem(800 * 10**6); g.set_real_precision(60)
def kern(n):
    n = abs(n); return int(g('core(%d)' % n)) if n else 0
def issq(n): return n >= 0 and int(g('issquare(%d)' % n)) == 1
rows = []
for D in range(-3, -4001, -1):
    if not int(g('isfundamental(%d)' % D)): continue
    if str(g('quadclassunit(%d).cyc' % D)) != '[4]': continue
    N = -D if D % 4 else -D // 4
    g('bnr = bnrinit(bnfinit(y^2+%d,1),1); L1 = lfun(lfuncreate([bnr,[1]]),0,1); L2 = lfun(lfuncreate([bnr,[2]]),0,1); al = 2*cosh(L1);' % N)
    P = g('algdep(al, 2)'); c = [int(g('polcoef(%s,%d)' % (P, k))) for k in (2, 1, 0)]
    if c[0] < 0: c = [-x for x in c]
    assert c[0] == 1, (D, P)
    t, n = -c[1], -c[2]
    pd = [int(x) for x in g('[f | f <- factor(%d)[,1]~, 1]' % (-D))]
    # prime discriminants of D
    pdisc = []
    for p in pd:
        if p == 2: continue
        pdisc.append(p if p % 4 == 1 else -p)
    rest = D // math.prod(pdisc) if pdisc else D
    if rest != 1: pdisc.append(rest)
    d1 = [x for x in pdisc if x < 0]; d2 = [x for x in pdisc if x > 0]
    d1, d2 = (d1[0] if len(d1) == 1 else None), (d2[0] if len(d2) == 1 else None)
    q = 2 if d1 in (-4, -8) else (abs(d1) if d1 else None)
    Np2, Nm2, Na = 4 + 2 * t - n, 4 - 2 * t - n, -n
    law1 = d1 is not None and kern(Np2) == q            # N(alpha+2) = q * square
    law2 = Nm2 < 0 and issq(-Nm2)                       # N(alpha-2) = -square
    disc_ok = d2 is not None and int(g('coredisc(%d)' % (t * t + 4 * n))) == d2
    unit = abs(Na) == 1
    eps = g('quadunit(%d)' % d2) if d2 else None
    closes = bool(unit and d2 and abs(float(g('al')) - float(g('quadunit(%d) * 1.0' % d2))) < 1e-30)
    rows.append((D, N, d1, d2, t, n, Np2, Nm2, law1, law2, disc_ok, unit, closes, float(g('L2'))))
print('cyclic Z/4 fields found: %d (complete: h = 4 fields have |D| <= 1555)' % len(rows))
print(' D      N    d1   d2  | alpha: x^2-%sx-%s | N(a+2) N(a-2) | law(a+2=q.sq) law(a-2=-sq) disc=d2 | N(a)=-1  ring closes')
for r in rows:
    D, N, d1, d2, t, n, Np2, Nm2, l1, l2, dk, u, cl, L2 = r
    print('%5d %5d %4s %4s | t=%2d n=%3d | %5d %5d | %-5s %-5s %-5s | %-5s %s' % (D, N, d1, d2, t, n, Np2, Nm2, l1, l2, dk, u, cl))
print()
print('half-angle law N(alpha+2) = q*square holds in %d/%d; N(alpha-2) = -square in %d/%d; alpha in Q(sqrt d2) in %d/%d'
      % (sum(r[8] for r in rows), len(rows), sum(r[9] for r in rows), len(rows), sum(r[10] for r in rows), len(rows)))
print('unit returns (N(alpha) = -1):', [(r[0], r[1]) for r in rows if r[11]])
print('return equal to the fundamental unit of the real genus field (ring closes completely):', [(r[0], r[1]) for r in rows if r[12]])
print('N = 2q among them:', [(r[0], r[1], r[11], r[12]) for r in rows if r[1] % 2 == 0 and int(g('isprime(%d)' % (r[1] // 2)))])

# element-level form of the sinh side: (alpha - 2) * eps is +- a square (x 2 when d1 = -4) in Q(sqrt d2)
res = []
for r in rows:
    D, N, d1, d2 = r[:4]
    g('bnr = bnrinit(bnfinit(y^2+%d,1),1); al = 2*cosh(lfun(lfuncreate([bnr,[1]]),0,1)); ep = quadunit(%d) * 1.0;' % (N, d2))
    f = 2 if d1 == -4 else 1
    x = g('sqrt(abs((al - 2) * ep / %d))' % f)
    rat = abs(float(x - g('bestappr(%s, 10^12)' % x))) < 1e-40
    P = g('algdep(%s, 2)' % x)
    ok_ = rat or (int(g('poldegree(%s)' % P)) == 2 and int(g('coredisc(poldisc(%s))' % P)) == d2)
    if not ok_:
        for k in (-1, 1):                                   # try the other unit class: (alpha - 2) * eps^k
            x2 = g('sqrt(abs((al - 2) * ep^%d / %d))' % (k, f)); P2 = g('algdep(%s, 2)' % x2)
            if int(g('poldegree(%s)' % P2)) == 2 and int(g('coredisc(poldisc(%s))' % P2)) == d2: ok_ = 'eps^%d' % k
        if not ok_: print('   N = %d: (alpha-2) eps / %d = %s, algdep of sqrt: %s' % (N, f, float(g('(al-2)*ep/%d' % f)), P))
    res.append((N, ok_))
print('(alpha - 2) * eps = +-square (x 2 when d1 = -4) in Q(sqrt d2):', sum(s for _, s in res), '/', len(res), 'exceptions:', [N for N, s in res if not s])
