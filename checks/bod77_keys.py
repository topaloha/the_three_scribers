#!/usr/bin/env python3
"""BOD.77 (12-12) — the three keys: dimers, triple linking, the end of Euler's list.
K1: the hexagon pencil P_k = (1+x)(1+y)(x+y) - kxy has a real oval (is Harnack, a dimer spectral curve) only for k > 8;
    the class 14a sits at k = 7, 1, -8, -8/7; the KOS slope at zero field is pinned at (1, 1); the egg's Mahler measure.
K2: Cox's criterion, point counts mod 16 by class, the observer's halves mod p (the Redei / Borromean detector), 4-ranks.
K3: Euler's idoneal list ends at 1848 = 4*462; Weber's channel rule for g_n (15 squarefree idoneal n = 2 mod 4);
    g_462, g_1848 as products of quadratic units; the room's own g_14 (g^2 + g^-2 = 1 + sqrt2).
Frozen: 7761a4717ecb52dd, 4c7d8746d8d8adf6, 8e510fc3dd379269 (checks/data/frozen_keys_pred*.txt).
Run: python3 checks/bod77_keys.py (about four minutes)."""
import collections, itertools, math
import mpmath as mp
import cypari2
pari = cypari2.Pari(); pari.allocatemem(2*10**9)
G = lambda s: pari(s)
ok = []
def chk(name, cond, extra=''):
    ok.append(bool(cond)); print('(%d) %s: %s %s' % (len(ok), name, bool(cond), extra))

# ---------- K1: the pencil, ovals, Harnack, slopes, Mahler measures ----------
chk('P_k = (1+x+y)(x+y+xy) - (1+k)xy and x^2y^2 P_k(1/x,1/y) = P_k (palindromic)',
    G('my(P = (1+x)*(1+y)*(x+y) - k*x*y); P - ((1+x+y)*(x+y+x*y) - (1+k)*x*y) == 0 && simplify(x^2*y^2*subst(subst(P, x, 1/x), y, 1/y) - P) == 0'))
E = lambda a, b: 2 + 2*(math.cos(a) + math.cos(b) + math.cos(a - b))
grid = [E(2*math.pi*i/300, 2*math.pi*j/300) for i in range(300) for j in range(300)]
chk('on the unit torus P_k/(xy) = E - k with E = |1+x+y|^2 - 1 in [-1, 8]: gapless iff -1 <= k <= 8',
    abs(min(grid) + 1) < 1e-3 and abs(max(grid) - 8) < 1e-12, '| min %.5f, max %.5f' % (min(grid), max(grid)))
# Q = P_k/(xy) in log coordinates on the four quadrants (sx, sy) = signs of (x, y)
def Q(u, v, sx, sy, k):
    x, y = sx*math.exp(u), sy*math.exp(v)
    return x + 1/x + y + 1/y + x/y + y/x + 2 - k
def grad2(u, v, sx, sy):
    x, y = sx*math.exp(u), sy*math.exp(v)
    gu = x - 1/x + x/y - y/x; gv = y - 1/y - x/y + y/x
    return gu*gu + gv*gv
pts = [(i*0.05, j*0.05) for i in range(-120, 121) for j in range(-120, 121)]
posmin = {k: min(Q(u, v, 1, 1, k) for u, v in pts) for k in (7, 9)}
far = {q: min(grad2(u, v, *q) for u, v in pts if u*u + v*v > 0.01) for q in ((-1, -1), (1, -1), (-1, 1))}
hess = {q: (lambda h: ((Q(h, 0, *q, 0) - 2*Q(0, 0, *q, 0) + Q(-h, 0, *q, 0))*(Q(0, h, *q, 0) - 2*Q(0, 0, *q, 0) + Q(0, -h, *q, 0))
            - ((Q(h, h, *q, 0) - Q(h, -h, *q, 0) - Q(-h, h, *q, 0) + Q(-h, -h, *q, 0))/4)**2)/h**4)(1e-3) for q in far}
chk('ovals: on the positive quadrant Q is convex with minimum 8 - k at (1, 1) (7: %.6f, 9: %.6f); on the other three the only critical point is (+-1, +-1), a saddle; so P_k has a real oval (can be Harnack) only for k > 8'
    % (posmin[7], posmin[9]), abs(posmin[7] - 1) < 1e-9 and abs(posmin[9] + 1) < 1e-9 and all(v > 1e-3 for v in far.values()) and all(h < 0 for h in hess.values()),
    '| min |grad|^2 off the origin %s, Hessian determinants %s' % ({q: round(v, 4) for q, v in far.items()}, {q: round(h, 3) for q, h in hess.items()}))
G('M = ellisomat(ellinit([1,0,1,4,-6]), 0, 1)[1]')
z6 = sorted(str(G('ellminimalmodel(ellinit(M[%d])).j' % (i + 1))) for i in range(6) if G('elltors(ellminimalmodel(ellinit(M[%d])))[2]' % (i + 1)) == G('[6]'))
pk = {k: str(G('ellinit(ellfromeqn((1+x)*(1+y)*(x+y) - (%s)*x*y)).j' % k)) for k in ('7', '1', '-8', '-8/7')}
sg = {k: int(G('sign(ellinit(ellfromeqn((1+x)*(1+y)*(x+y) - (%s)*x*y)).disc)' % k)) for k in pk}
chk('class 14a in the Gamma1(6) pencil: the four curves with Z/6 torsion are the members k = 7 (14a1, Delta < 0), 1, -8, -8/7 (the egg, Delta > 0), all below the Harnack chamber k > 8',
    sorted(pk.values()) == z6 and sg['7'] < 0 and sg['-8/7'] > 0, '| disc signs %s' % sg)
mp.mp.dps = 45
def mahler(k):   # Jensen in x: m(P_k) = (2/pi) int_0^{pi/2} arccosh+(|k - 4cos^2 t|/(4 cos t)) dt
    k = mp.mpf(k); f = lambda t: mp.acosh(max(abs(k - 4*mp.cos(t)**2)/(4*mp.cos(t)), mp.mpf(1)))
    br = [0, mp.acos((-1 + mp.sqrt(1 + k))/2), mp.pi/2] if k > 0 else [0, mp.pi/2]
    return 2/mp.pi*mp.quad(f, br)
G('default(realprecision, 60)')
Lp = mp.mpf(str(G('lfun(ellinit([1,0,1,4,-6]), 0, 1)')))
m7, m8, megg = mahler(7), mahler(-8), mahler(mp.mpf(-8)/7)
rel = mp.pslq([megg, Lp, mp.log(7), mp.log(2)], maxcoeff=10**6, maxsteps=10**6)
chk("Mahler measures: m(P_7) = 6L'(14a1, 0), m(P_-8) = 10L' (controls); the egg m(P_-8/7) = %s has no integer relation with L', ln 7, ln 2 (coefficients <= 10^6)" % mp.nstr(megg, 24),
    abs(m7/Lp - 6) < mp.mpf(10)**-30 and abs(m8/Lp - 10) < mp.mpf(10)**-30 and rel is None, "| L' = %s" % mp.nstr(Lp, 24))

# ---------- K2: Cox, Redei, point counts, the observer ----------
primes = [int(p) for p in G('primes([3, 30000])') if int(p) != 7]
cls = {}
for p in primes:
    if int(G('kronecker(-56, %d)' % p)) == 1:
        cls[p] = {1: 'x2+14y2', 2: '2x2+7y2', 3: '3x2+-2xy+5y2'}[int(G('Vec(qfbred(qfbprimeform(-56, %d)))[1]' % p))]
    else:
        cls[p] = 'inert, (2/p) = %+d' % int(G('kronecker(2, %d)' % p))
split = [p for p in primes if not cls[p].startswith('inert')][:400]
nroot = lambda pol, p: int(G('#polrootsmod(%s, %d)' % (pol, p)))
cox = sum((nroot('x^4 + 2*x^2 - 7', p) > 0) == (cls[p] == 'x2+14y2') for p in split)
var = sum((nroot('x^4 - 6*x^2 + 1', p) > 0) == (cls[p] in ('x2+14y2', '2x2+7y2')) for p in split)
chk("Cox: for p split in K, (x^2+1)^2 = 8 mod p solvable <=> p = x^2 + 14y^2 (%d/400); the variant (x^2+1)^2 = 8x^2 = (x^2-2x-1)(x^2+2x-1) detects the principal genus instead (%d/400)" % (cox, var),
    cox == 400 and var == 400)
tab = collections.defaultdict(collections.Counter)
G('EE = ellinit([1,0,1,4,-6])')
for p in primes:
    tab[cls[p]][(p + 1 - int(G('ellap(EE, %d)' % p))) % 16] += 1
tab = {c: dict(sorted(v.items())) for c, v in tab.items()}
chk('#E(F_p) mod 16 by class (p < 30000; one table for the whole class 14a): x^2+14y^2 always 0 mod 8, order-4 classes always 2 mod 4, while 2x^2+7y^2 and the inert primes take 0, 4, 8, 12 alike: the count does not read the Redei symbol',
    tab['x2+14y2'] == {0: 238, 8: 159} and tab['2x2+7y2'] == {0: 100, 4: 149, 8: 99, 12: 48} and tab['3x2+-2xy+5y2'] == {2: 194, 6: 200, 10: 215, 14: 210},
    '| %s' % tab)
obs = collections.defaultdict(collections.Counter)
for p in primes:
    obs[cls[p]][nroot('x^4 - 36*x^3 - 18*x^2 - 116*x + 233', p)] += 1
obs = {c: dict(v) for c, v in obs.items()}
chk('the observer reads it: rational halves of 5P mod p (roots of the BOD.47 quartic) are 4 at x^2+14y^2, 0 at 2x^2+7y^2 and at the order-4 classes, 2 at inert p with (2/p) = 1, 0 at inert p with (2/p) = -1',
    obs == {'x2+14y2': {4: 397}, '2x2+7y2': {0: 396}, '3x2+-2xy+5y2': {0: 819}, 'inert, (2/p) = +1': {2: 819}, 'inert, (2/p) = -1': {0: 812}}, '| %s' % obs)
chk('4-ranks: Cl(-56) = Z/4 (one Borromean layer); Cl(-132), Cl(-1848), Cl(-7392) are 2-elementary (none)',
    G('[quadclassunit(-56).cyc, quadclassunit(-132).cyc, quadclassunit(-1848).cyc, quadclassunit(-7392).cyc]') == G('[[4], [2, 2], [2, 2, 2], [2, 2, 2, 2]]'))

# ---------- K3: Euler's list, Weber's channel rule, the walls in g_n ----------
G('idon(n) = my(c = quadclassunit(-4*n).cyc); #c == 0 || vecmax(c) <= 2')
idon = [n for n in range(1, 20001) if int(G('idon(%d)' % n))]
chk("Euler's list: %d idoneal n <= 20000, the largest %d = 4*462; 14 is not idoneal, 33, 462 and 1848 are; the idoneal multiples of 462 are %s" % (len(idon), idon[-1], [n for n in idon if n % 462 == 0]),
    len(idon) == 65 and idon[-1] == 1848 and 14 not in idon and {33, 462, 1848} <= set(idon) and [n for n in idon if n % 462 == 0] == [462, 1848])
G('default(realprecision, 160)')
G('gr(n) = my(q = exp(-Pi*sqrt(n))); 2^(-1/4)*exp(Pi*sqrt(n)/24)*prod(k = 1, 40, 1 - q^(2*k - 1))')
G('lu(D) = my(e = quadunit(D)*1.); log(abs(if(abs(e) < 1, 1/e, e)))')
def primedisc(D):
    out = [p if p % 4 == 1 else -p for p in (int(q) for q in G('factor(%d)[,1]' % abs(D))) if p != 2]
    odd = 1
    for d in out: odd *= d
    if D % 8 == 0: out.append(D//odd)
    return out
worst, bheard = 0, {}
for n in (2, 6, 10, 22, 30, 42, 58, 70, 78, 102, 130, 190, 210, 330, 462):
    D = -4*n; hD = int(G('quadclassunit(%d).no' % D)); pred = '0'
    for r in range(1, 4):
        for S in itertools.combinations(primedisc(D), r):
            d1 = math.prod(S); d2 = D//d1
            if d1 <= 1 or int(G('kronecker(%d, 2)' % (d1 if d1 % 2 else d2))) != -1: continue
            w2 = 6 if d2 == -3 else (4 if d2 == -4 else 2)
            pred += ' + 2/%d*%d*%d/%d*lu(%d)' % (hD, int(G('quadclassunit(%d).no' % d1)), int(G('quadclassunit(%d).no' % d2)), w2, d1)
            if d1 == 8: bheard[n] = True
    worst = max(worst, float(G('abs(log(gr(%d)) - (%s))' % (n, pred))))
chk("Weber's channel rule on 15 squarefree idoneal n = 2 (mod 4): log g_n = (2/h(D)) sum h(d1)h(d2)/w(d2) log eps_d1 over the channels whose odd member is inert at 2 (frozen 8e510fc3dd379269)",
    worst < 1e-150, '| worst residual %.1e' % worst)
chk('b = log(1 + sqrt2) is heard in g_{2m} exactly for m = 3 (mod 8): %s; silent for m = 7 (mod 8), among them the triple point m = 231' % sorted(bheard),
    sorted(bheard) == [6, 22, 70, 102] and all(((n//2) % 8 == 3) == (n in bheard) for n in (2, 6, 10, 22, 30, 42, 58, 70, 78, 102, 130, 190, 210, 330, 462)))
G('default(realprecision, 300)')
G('V = [log(gr(462)), log(2), lu(8), lu(21), lu(33), lu(168), lu(264), lu(77), lu(616)]; R = lindep(V)')
r462 = [int(x) for x in G('R')]
eq51 = float(G('abs(log(gr(462)) - (lu(21) + lu(168) + lu(77) + lu(616)/3)/4)'))
chk('the triple point: 12 log g_462 = 3 log eps_21 + 3 log eps_42 + 3 log eps_77 + log eps_154 (300 digits), one quarter of the BOD.51 quanta on four channels; b, eps_33 and eps_66 absent',
    r462 in ([-12, 0, 0, 3, 0, 3, 0, 3, 1], [12, 0, 0, -3, 0, -3, 0, -3, -1]) and eq51 < 1e-290, '| relation %s, residual vs quanta %.1e' % (r462, eq51))
ds = [8, 12, 28, 44, 24, 56, 88, 21, 33, 77, 168, 264, 616, 924, 1848]
G('V = concat([log(gr(1848)), log(2)], [%s]); R = lindep(V)' % ', '.join('lu(%d)' % d for d in ds))
r1848 = [int(x) for x in G('R')]
s = 1 if r1848[0] > 0 else -1; r1848 = [s*c for c in r1848]
want = [48, -6, 0, -12, -12, -6, -12, -6, -6, -6, 0, -6, -6, 0, -2, -6, -3]
chk('the end of the list: 48 log g_1848 = 6 ln 2 + 12 log eps_3 + 12 log eps_7 + 6 log eps_11 + 12 log eps_6 + 6 log eps_14 + 6 log eps_22 + 6 log eps_21 + 6 log eps_77 + 6 log eps_42 + 2 log eps_154 + 6 log eps_231 + 3 log eps_462: it holds c/2 and a/4, not b, eps_33, eps_66',
    r1848 == want and float(G('abs(sum(i = 1, #V, V[i]*R[i]))')) < 1e-290, '| relation %s' % r1848)
G('default(realprecision, 60)')
chk("the room's own invariant: g_14^2 + g_14^-2 = 1 + sqrt2 = e^b, g_14^2 * u(F) = 1 (u the eta quotient of OBS.30), and Q(g_14^2) = the observer's field = Cox's Q(sqrt(2sqrt2 - 1))",
    float(G('abs(gr(14)^2 + gr(14)^-2 - 1 - sqrt(2))')) < 1e-55
    and float(G('my(t = I/sqrt(14), e(z) = eta(z, 1)); abs(real(e(t)*e(14*t)/(e(2*t)*e(7*t)))*gr(14)^2 - 1)')) < 1e-55
    and G('nfisisom(x^4 - 36*x^3 - 18*x^2 - 116*x + 233, x^4 - 2*x^3 + x^2 - 2*x + 1) != 0 && nfisisom(x^4 + 2*x^2 - 7, x^4 - 2*x^3 + x^2 - 2*x + 1) != 0'))
print('%d/%d checks pass' % (sum(ok), len(ok)))
