"""Checks added for papers/rational_flows_preprint_v2.md (2026-11-15).
(1) The algebraic steps of the proof of Theorem A (40 digits, both signs of rho).
(2) Proposition 5.1: the three shapes of the Frobenius polynomial of J by the
    splitting of l in Q(sqrt(pm)), Q(sqrt(sm)); 8 triples, l < 400.
(3) The Bolza member (1, 1, 1): S_2^new(64, chi_8) is one Galois orbit over Q(i)
    with CM by -8, and the Frobenius polynomials of y^2 = r - r^5 follow
    a_l = 2x, 2ix, 0, 0 for l = 1, 3, 5, 7 mod 8 (l = x^2 + 2y^2, x = 1 mod 4).
(4) The point P of Proposition 7.2 on (3 - sqrt2) y^2 = x(x^2 - 36x + 252).
(5) Computation 6.2: cond J = N_u^2 on the locus ps = square, with the 2-part refined
    (level exponent 3, 0, 1 for v_2(a) <= 2, = 3, >= 4).
Run: python3 checks/paper_rational_flows_extra.py   (about a minute)"""
import cypari2
from mpmath import mp, mpf, mpc, sqrt
P = cypari2.Pari(); P.allocatemem(2*10**9)
ok = []
def check(name, cond):
    ok.append(bool(cond)); print(('PASS ' if cond else 'FAIL ') + name)

# (1) steps of Theorem A at q = 1
mp.dps = 40
worst = mpf(0)
for p, s in [(2, 7), (3, 11), (4, 15), (5, 2), (3, 5), (1, 4), (6, 19)]:
    for sign in (1, -1):
        m = p + s; r = sign*sqrt(mpf(p*m))
        u1 = (-p + r)/(p*s); u2 = (-p - r)/(p*s); t = u1/u2
        F1 = lambda u: -u*(p*u - 1)*(s*u + 1)*(p*s*u*u + 1)
        X = lambda u: (u - u1)/(u - u2)
        z0 = mpc(0, 1)/sqrt(mpf(p*s))
        errs = [abs(X(mpf(-1)/s) + 1), abs(X(0) - t), abs(X(mpf(1)/p) + t),
                abs(X(z0)**2 - t), abs(X(z0) + X(-z0)),
                abs(F1(u2) - 2*r*(p + r)*(m + r)**2/(mpf(p)**2*s**3)),
                abs(F1(u1) + t**3*F1(u2))]
        al = (m + r)*(p + r)/r
        img = sorted([al - al*t, al*t*t - al*t]); tgt = sorted([2*(m + r), 2*(m - r)])
        errs += [abs(img[0] - tgt[0]), abs(img[1] - tgt[1])]
        worst = max(worst, max(errs))
check('(1) the identities in the proof of Theorem A (7 pairs, both conjugates), max error %s' % mp.nstr(worst, 3),
      worst < mpf(10)**(-30))

# (2) the three shapes
tot = bad = 0
for p, q, s in [(2, 3, 7), (3, 5, 11), (4, 7, 15), (1, 1, 3), (5, 3, 2), (1, 2, 4), (1, 1, 1), (6, 5, 19)]:
    m = p + s
    P(f'E0 = ellinit([0, -4*{m}, 0, 4*{s}*{m}, 0])')
    for l in P('primes([5, 400])'):
        l = int(l)
        if (6*p*q*s*m*(s - p if s != p else 1)) % l == 0: continue
        cp = P(f'hyperellcharpoly(Mod(1, {l})*(-x*({p}*x - {q})*({s}*x + {q})*({p*s}*x^2 + {q*q})))')
        a = int(P(f'ellap(E0, {l})'))
        c1 = int(P(f'kronecker({p*m}, {l})')); c2 = int(P(f'kronecker({s*m}, {l})'))
        if (c1, c2) == (1, 1):
            good = cp in (P(f'(x^2 - ({a})*x + {l})^2'), P(f'(x^2 + ({a})*x + {l})^2'))
        elif (c1, c2) == (-1, -1):
            good = cp == P(f'(x^2 - {l})^2 + {a*a}*x^2')
        else:
            good = cp == P(f'(x^2 + {l})^2 - {a*a}*x^2')
        tot += 1; bad += (not good)
check('(2) Proposition 5.1 on %d primes, %d failures' % (tot, bad), bad == 0 and tot == 593)

# (3) Bolza
P('mf = mfinit([64, 2, 8], 0); B = mfeigenbasis(mf); v = mfcoefs(B[1], 20)')
check('(3a) S_2^new(64, chi_8): dimension 2, one orbit over Q(i), CM by -8, a_3 = 2i, a_17 = -6',
      int(P('mfdim(mf)')) == 2 and int(P('#B')) == 1 and int(P('mfisCM(B[1])')) == -8
      and str(P('lift(v[4])')) == '2*y' and str(P('lift(v[18])')) == '-6')
tot = bad = 0
for l in P('primes([3, 3000])'):
    l = int(l); r = l % 8
    cp = P(f'hyperellcharpoly(Mod(1, {l})*(x - x^5))')
    if r in (1, 3):
        x = next(xx for xx in range(1, int(l**0.5) + 1)
                 if (l - xx*xx) % 2 == 0 and int(round(((l - xx*xx)//2)**0.5))**2 == (l - xx*xx)//2)
        if x % 4 == 3: x = -x
        good = cp == (P(f'(x^2 - ({2*x})*x + {l})^2') if r == 1 else P(f'(x^2 - {l})^2 + {4*x*x}*x^2'))
    else:
        good = cp == (P(f'(x^2 - {l})^2') if r == 5 else P(f'(x^2 + {l})^2'))
    tot += 1; bad += (not good)
check('(3b) Frobenius of y^2 = r - r^5 at %d odd primes < 3000, %d failures' % (tot, bad), bad == 0 and tot == 429)

# (4) the point P
P('default(realprecision, 30); K = bnfinit(y^2 - 2, 1); d = Mod(3 - y, y^2 - 2)')
P('x0 = Mod(9*(3 + y)/14, y^2 - 2); y0 = Mod(-45*(52 + 15*y)/196, y^2 - 2)')
on = int(P('d*y0^2 == x0*(x0^2 - 36*x0 + 252)'))
P('E1 = ellinit([0, 0, 0, -180*d^2, -432*d^3], K); E = ellminimalmodel(E1, &v)')
P('Q1 = [d*(x0 - 12), d^2*y0]; Q = ellchangepoint(Q1, v)')
h = float(P('ellheight(E, Q)')); L1 = float(P('lfun(lfuncreate(E1), 1, 1)'))
N = int(P('idealnorm(K, ellglobalred(E)[1])'))
check('(4) P on the curve; height 6.58478107; L\'(1) = 13.02750473; cond norm 2^7 3^4 7^3; x0 = 9/(2(3 - sqrt2))',
      on == 1 and abs(h - 6.5847810737) < 1e-9 and abs(L1 - 13.0275047282) < 1e-9 and N == 2**7*3**4*7**3
      and int(P('x0 == 9/(2*d)')) == 1)
# (5) the level formula on the locus ps = square (q = 1), by Tate's algorithm over K
import math
def condJ(p, q, s):
    m = p + s; c = int(P(f'core({p*m})')); f = int(round((p*m//c)**0.5))
    P(f'K = bnfinit(y^2 - {c}, 1); rho = Mod({f}*y, y^2 - {c}); mu = 2*{q}*{s}*({m} + rho)')
    P(f'E1 = ellinit([0, -4*{m}*mu, 0, 4*{s}*{m}*mu^2, 0], K)')
    return int(P('K.disc'))**2*int(P('idealnorm(K, ellglobalred(E1)[1])'))
def level(a, b):
    va = (a & -a).bit_length() - 1
    e = 6 if (a*b) % 2 else (4 if b % 2 == 0 else (3 if va <= 2 else (0 if va == 3 else 1)))
    N = 2**e; m = a*a + b*b
    for l in [int(x) for x in P(f'factor({a*b*m})[,1]')]:
        if l == 2: continue
        v = 0; mm = m
        while mm % l == 0: mm //= l; v += 1
        if (a*b) % l == 0 or v % 2: N *= l
    return N
pairs = [(a, b) for a in range(1, 13) for b in range(1, 13)]
pairs += [(x, y) for x in (16, 20, 24, 32, 40, 48, 64) for y in (1, 3, 5, 7)]
pairs += [(y, x) for x in (16, 20, 24, 32, 40, 48, 64) for y in (1, 3, 5, 7)]
tot = bad = 0
for a, b in pairs:
    m = a*a + b*b
    if math.gcd(a, b) != 1 or int(round(m**0.5))**2 == m: continue
    tot += 1; bad += (condJ(a*a, 1, b*b) != level(a, b)**2)
check('(5) cond J = N_u^2 with the refined 2-part, %d values of u = a/b, %d failures' % (tot, bad), bad == 0)
check('(5b) the levels 80, 64, 2968, 1640, 2040, 7872 at u = 1/2, 1, 2/7, 4/5, 2/9, 1/9',
      [level(1, 2), level(1, 1), level(2, 7), level(4, 5), level(2, 9), level(1, 9)] == [80, 64, 2968, 1640, 2040, 7872])
print('%d/%d passed' % (sum(ok), len(ok)))
assert all(ok)
