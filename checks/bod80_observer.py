#!/usr/bin/env python3
"""BOD.80 (12-12) — the Fricke observer.
For an optimal curve E of squarefree level N with root number +1 (f|w_N = -f), phi(w_N tau) = phi(0) - phi(tau), so every
fixed point F of the Fricke involution (the CM orbit of disc -4N, and -N if N = 3 mod 4) lands on the four-point
E[2]-torsor 1/2 phi(0). The class group acts on it through a quotient Cl/S of order <= 4; the readout is the number of
F_p-rational halves. This script rebuilds the curves from the newforms (period lattices), checks 2 phi(F) = phi(0) from the
q-series, computes the kernels S on the ladder and at the inherited anomalies, the observer's coordinate on the ladder,
and the census statements read from checks/data/observer_census.jsonl (built by checks/observer_census_build.py and
checks/observer_census.py).
Frozen: d8853a7a50296f3a (checks/data/frozen_observer_pred.txt), cd74d3cf1d032d47 (checks/data/frozen_census_pred.txt),
a98a6c46fe6448c0 (checks/data/frozen_rung15_pred.txt).
Run: OMP_NUM_THREADS=1 python3 checks/bod80_observer.py (about ten seconds; the census itself takes about an hour to rebuild)."""
import collections, json, math, os
from fractions import Fraction as Fr
import cypari2
pari = cypari2.Pari(); pari.allocatemem(25*10**8)
G = lambda s: pari(s)
ok = []
def chk(name, cond, extra=''):
    ok.append(bool(cond)); print('(%d) %s: %s %s' % (len(ok), name, bool(cond), extra), flush=True)
G('default(realprecision, 60)')

# 1. curves from newforms: period lattice of 2 pi i int f -> c4, c6 -> minimal model
def lattice(N, fi):
    G('FS = mfsymbol(mf, L[%d])' % fi)
    w = [complex(G('2*Pi*I*simplify(mfsymboleval(FS, [oo, %d/%d]))' % (a, N*c))) for c in range(1, 4) for a in range(1, 2*N*c + 1) if math.gcd(a, N*c) == 1]
    w = sorted((z for z in w if abs(z) > 1e-12), key=abs); w1 = w[0]; w2 = next(z for z in w if abs((z/w1).imag) > 1e-6)
    det = w1.real*w2.imag - w1.imag*w2.real; co = []
    for z in w:
        x = (z.real*w2.imag - z.imag*w2.real)/det; y = (w1.real*z.imag - w1.imag*z.real)/det
        fx, fy = Fr(x).limit_denominator(48), Fr(y).limit_denominator(48); co.append((fx, fy))
    den = 1
    for fx, fy in co: den = den*fx.denominator//math.gcd(den, fx.denominator); den = den*fy.denominator//math.gcd(den, fy.denominator)
    H = G('mathnf([%s; %s])' % (', '.join(str(int(fx*den)) for fx, fy in co), ', '.join(str(int(fy*den)) for fx, fy in co)))
    return [complex(float(Fr(int(H[j][0]), den))*w1 + float(Fr(int(H[j][1]), den))*w2) for j in range(2)]  # basis = columns of the HNF
def curves(N):
    G('mf = mfinit([%d, 2], 0); L = mfeigenbasis(mf); F = mffields(mf)' % N); out = []
    for i in range(int(G('#L'))):
        if int(G('poldegree(F[%d])' % (i + 1))) != 1: continue
        o1, o2 = lattice(N, i + 1)
        if (o2/o1).imag < 0: o2 = -o2
        G('om = [%r + %r*I, %r + %r*I]' % (o1.real, o1.imag, o2.real, o2.imag))
        c4, c6 = int(G('round(real(12*elleisnum(om, 4, 1)))')), int(G('round(real(216*elleisnum(om, 6, 1)))'))
        E = G('ellminimalmodel(ellinit([0,0,0,-27*%d,-54*%d]))' % (c4, c6)); G('EE = ellinit(%s)' % E[:5])
        out.append((str(E[:5]), str(G('my(w = ellweilcurve(EE)); [w[1][i][1..5] | i <- [1..#w[1]], w[2][i] == [1, 1]]'))))
    return out
built = {N: curves(N) for N in (14, 33, 46, 94)}
chk('the optimal curves rebuilt from the newforms (the lattice curve is the strong Weil curve, ellweilcurve): 14 -> [1,0,1,4,-6], 33 -> [1,1,0,-11,0], 46 -> [1,-1,0,-10,-12], 94 -> [1,-1,1,0,-1]',
    {N: [c for c, w in v] for N, v in built.items()} == {14: ['[1, 0, 1, 4, -6]'], 33: ['[1, 1, 0, -11, 0]'], 46: ['[1, -1, 0, -10, -12]'], 94: ['[1, -1, 1, 0, -1]']}
    and all(w == '[%s]' % c for v in built.values() for c, w in v), '| %s' % built)

# 2. the Fricke mechanism and the kernels
G('default(realprecision, 100)')
def observer(N, co, rmax=6000):
    G('E = ellinit(%s)' % co); D = -4*N if N % 4 in (1, 2) else -N
    r = {'rootno': int(G('ellrootno(E)')), 'eps2': (-int(G('ellap(E, 2)')) if N % 2 == 0 else None)}
    G('L1 = lfun(E, 1); P0 = ellztopoint(E, L1)')
    if int(G('#P0')) == 1: G('R0 = [0]'); r['phi0'] = 'O'
    else: G('R0 = [bestappr(P0[1], 10^12), bestappr(P0[2], 10^12)]'); r['phi0'] = str(G('R0'))
    G('an = ellan(E, 3000); z = sum(n = 1, 3000, an[n]/n*exp(-2*Pi*n/sqrt(%d))); PF = ellztopoint(E, z); T = elladd(E, PF, PF)' % N)
    r['2F=phi0'] = float(G('if(R0 == [0], abs(2*PF[2] + E.a1*PF[1] + E.a3), abs(T[1] - R0[1]) + abs(T[2] - R0[2]))')) < 1e-40  # phi(0) = O: phi(F) is 2-torsion
    r['x'] = complex(G('PF[1]')).real if r['phi0'] != 'O' or int(G('#PF')) > 1 else None
    S = set(); seen = set()
    for p in [int(x) for x in G('primes([3, %d])' % rmax)]:
        if N % p == 0 or int(G('kronecker(%d, %d)' % (D, p))) != 1: continue
        if r['phi0'] == 'O':
            c = int(G('my(g = ellgroup(ellinit(E, %d))); if(#g == 2 && g[2] %% 2 == 0, 4, 0)' % p))
        else:
            if int(G('denominator(content(R0))')) % p == 0: continue
            c = int(G('my(c = 0, Ep = ellinit(E, %d), b = [E.b2, E.b4, E.b6, E.b8], Q0 = x^4 - b[2]*x^2 - 2*b[3]*x - b[4] - R0[1]*(4*x^3 + b[1]*x^2 + 2*b[2]*x + b[3])); Q0 = Q0*denominator(content(Q0)); foreach(polrootsmod(Q0, %d), rr, my(X = lift(rr)); foreach(polrootsmod(y^2 + (E.a1*X + E.a3)*y - (X^3 + E.a2*X^2 + E.a4*X + E.a6), %d), s, if(ellmul(Ep, [Mod(X, %d), s], 2) == [Mod(R0[1], %d), Mod(R0[2], %d)], c++))); c' % (p, p, p, p, p, p)))
        v = [int(t) for t in G('Vec(qfbred(qfbprimeform(%d, %d)))' % (D, p))]; key = (v[0], abs(v[1]), v[2])
        seen.add(key)
        if c == 4: S.add(key)
    r['S'] = sorted(S); r['seen'] = len(seen); return r
lv = {N: observer(N, co) for N, co in ((14, '[1,0,1,4,-6]'), (33, '[1,1,0,-11,0]'), (46, '[1,-1,0,-10,-12]'), (94, '[1,-1,1,0,-1]'), (158, '[1,1,1,1,1]'),
                                       (17, '[1,-1,1,-1,-14]'), (62, '[1,-1,1,-1,1]'), (139, '[1,1,0,-3,-4]'), (334, '[1,-1,1,-1,-1]'), (446, '[1,1,1,2,-5]'))}
chk('root number +1 at all ten levels and 2 phi(i/sqrt N) = phi(0) from the q-series (phi(0) = O at 139 and 334, so there F lands on E[2])',
    all(v['rootno'] == 1 and v['2F=phi0'] for v in lv.values()), '| phi(0): %s' % {N: v['phi0'] for N, v in lv.items()})
prin = lambda N: (1, 0, N) if N % 4 != 3 else (1, 1, (N + 1)//4)
chk('kernel S trivial (the observer reads all of Cl) at 14 (Z/4), 33 (V4), 46 (Z/4), 17 (Z/4), 139 (Z/3, through E[2])',
    all(lv[N]['S'] == [prin(N)] for N in (14, 33, 46, 17, 139)))
chk('kernel S = <[p2]> (the bit) at 94, 158 and 62 (Cl = Z/8): the observer reads Cl/<bit> = Z/4, in which the arm [m, 4, 2m] has order 2',
    all(lv[N]['S'] == sorted([prin(N), (2, 0, N//2)]) for N in (94, 158, 62)))
chk('kernel of order 4 at 334 (Cl = Z/12, phi(0) = O): the observer reads the 3-part Z/3', len(lv[334]['S']) == 3 and (2, 0, 167) in lv[334]['S'], '| S up to inversion %s' % lv[334]['S'])
chk('the AL sign at 2 decides whether the bit is heard: eps_2 = +1 at 14, 46 (S trivial), eps_2 = -1 at 94, 158, 62 (bit in S)',
    [lv[N]['eps2'] for N in (14, 46, 94, 158, 62)] == [1, 1, -1, -1, -1])
G('default(realprecision, 40)')
chk("the observer's coordinate on the ladder: x(phi(F)) = 4 + 4 sqrt2 at 46, 1 + sqrt2 at 94, sqrt2 - 1 at 158, 1 + 2 sqrt2 at 446 (frozen a98a6c46fe6448c0, R1); (11 + 3 sqrt33)/4 at 33",
    abs(lv[46]['x'] - 4*(1 + 2**0.5)) < 1e-12 and abs(lv[94]['x'] - (1 + 2**0.5)) < 1e-12 and abs(lv[158]['x'] - (2**0.5 - 1)) < 1e-12 and abs(lv[446]['x'] - (1 + 2*2**0.5)) < 1e-12 and abs(lv[33]['x'] - (11 + 3*33**0.5)/4) < 1e-12)
xb = {N: (lv[N]['x'] - float(Fr(lv[N]['phi0'].strip('[]').split(',')[0])))**2 for N in (46, 94, 158, 446)}
chk('but the unit is a coordinate: (x(phi F) - x(phi 0))^2 = b with b = 32, 2, 2, 8 = 2 x square on the four rungs, the halves of a rational 2-torsion point (x = x(P2) +- sqrt b); Q(sqrt b) = Q(sqrt 2) is forced, because q^2 - 2 is prime there (23, 47, 79, 223), so the genus field is K(sqrt 2), and x(F) is real',
    all(abs(xb[N] - v) < 1e-9 for N, v in ((46, 32), (94, 2), (158, 2), (446, 8))) and all(int(G('isprime(%d)' % (N//2))) for N in (46, 94, 158, 446)), '| %s' % {N: round(v, 9) for N, v in xb.items()})
chk('F3 (frozen cd74d3cf1d032d47, 50%): on the rung q = 15, N = 446, Cl(-1784) = Z/32, the observer kernel is the subgroup of order 8, so Cl/S = Z/4, and the arm [15, 4, 30] lies in S (the observer does not hear the arm)',
    lv[446]['S'] == sorted([(1, 0, 446), (2, 0, 223), (7, 6, 65), (14, 8, 33), (15, 4, 30)]) and G('quadclassunit(-1784).cyc') == G('[32]'), '| S up to inversion %s' % lv[446]['S'])
chk('two observers split the characters of Cl(-376) and Cl(-632) by the bit: the Fricke observer hears the four with chi([p2]) = +1 (S = <bit>), Weber\'s invariant the four with chi([p2]) = -1 (BOD.77)',
    all(lv[N]['S'] == sorted([prin(N), (2, 0, N//2)]) and G('quadclassunit(%d).cyc' % (-4*N)) == G('[8]') for N in (94, 158)))

# the kernel at a ramified class from the Atkin-Lehner sign and the cusp image: [a_d] in S iff (eps_d = +1 and phi(w_d oo) = O) or (eps_d = -1 and phi(w_d oo) = phi(0))
G('default(realprecision, 60)')
def cusp_image(N, co, d):
    G('mf = mfinit([%d, 2], 0); L = mfeigenbasis(mf); F = mffields(mf); E = ellinit(%s)' % (N, co))
    for i in range(int(G('#L'))):
        if int(G('poldegree(F[%d])' % (i + 1))) == 1 and G('my(v = mfcoefs(L[%d], 40)); vector(10, k, my(p = prime(k + 1)); if(%d %% p, ellap(E, p) == v[p + 1], 1)) == vector(10, k, 1)' % (i + 1, N)):
            G('FS = mfsymbol(mf, L[%d]); Pc = ellztopoint(E, 2*Pi*I*simplify(mfsymboleval(FS, [oo, 1/%d])))' % (i + 1, N//d))
            return str(G('if(#Pc == 1, [0], [bestappr(real(Pc[1]), 10^9), bestappr(real(Pc[2]), 10^9)])'))
al = {}
for N, co in ((14, '[1,0,1,4,-6]'), (46, '[1,-1,0,-10,-12]'), (94, '[1,-1,1,0,-1]'), (158, '[1,1,1,1,1]')):
    c2 = cusp_image(N, co, 2); e2 = lv[N]['eps2']; phi0 = lv[N]['phi0'].replace(' ', '')
    pred = (e2 == 1 and c2 == '[0]') or (e2 == -1 and c2.replace(' ', '') == phi0)
    al[N] = (e2, c2, pred, (2, 0, N//2) in lv[N]['S'])
chk('the bit in S is predicted exactly by the Atkin-Lehner sign at 2 and the cusp image phi(w_2 oo) = phi(1/(N/2)): (eps_2, phi(w_2 oo), predicted, observed) %s' % al,
    all(v[2] == v[3] for v in al.values()))
G('E33 = ellinit([1,1,0,-11,0])')
eq = [p for p in (int(x) for x in G('primes([3, 100000])')) if p not in (3, 11) and int(G('kronecker(-132, %d)' % p)) == 1 and G('qfbred(qfbprimeform(-132, %d)) == qfbred(Qfb(1, 0, 33))' % p) and not (lambda g: len(g) == 2 and int(g[1]) % 4 == 0)(G('ellgroup(E33, %d)' % p))]
chk('the lepton room: every p < 1e5 that splits completely in H(Q(sqrt-33)) has E[4] in E(F_p), and conversely (census), so Q(E[4]) = H = Q(i, sqrt-3, sqrt-11) for 33a1', eq == [], '| counterexamples %s' % eq[:3])

# 3. the census and the containment law
path = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data', 'observer_census.jsonl')
rows = [json.loads(l) for l in open(path) if l.startswith('{') and 'error' not in l]
v2 = lambda o: (o & -o).bit_length() - 1
def ssize(cl):
    n = 0
    for c in cl:
        a, b, cc = json.loads(c)
        n += 1 if (b == 0 or b == a or a == cc) else 2
    return n
pos = [r for r in rows if r['rootno'] == 1 and 'classes fixing all halves' in r]
cd = [r for r in pos if r['readout class-determined']]
col = [r for r in pos if not r['readout class-determined']]
lvls = sorted({r['N'] for r in rows})
chk('census: %d curves on %d squarefree levels %d..%d; %d with root number +1, of which %d have a class-determined readout (the principal class sees four halves)' % (len(rows), len(lvls), lvls[0], lvls[-1], len(pos), len(cd)), len(cd) > 0)
chk('capacity: for every class-determined readout the kernel S is a subgroup with |Cl/S| <= 4 (the torsor has four points)', all(r['h'] % ssize(r['classes fixing all halves']) == 0 and r['h'] // ssize(r['classes fixing all halves']) <= 4 for r in cd))
law = []
for r in cd:
    if r['h'] == 1: continue
    k = v2(r['ord_phi0'])
    if k <= 1: obs, pred, n = r['H in Q(E[4]) (local)'], r['genus in Q(E[4]) (local)'] and not r['S meets Cl^2'], 4
    else:
        t = r['E[2^(k+1)] test: n, #p, H viol, K viol']; n = t[0]
        obs, pred = (t[1] > 0 and t[2] == 0), (r['E[2^(k+1)] genus viol'] == 0 and not r['S meets Cl^2'])
    law.append((r['N'], r['E'], n, pred, obs, r['genus in Q(E[4]) (local)'] if n == 4 else r['E[2^(k+1)] genus viol'] == 0, r['S meets Cl^2']))
bad = [x for x in law if x[3] != x[4]]
nec = [x for x in law if x[5] and x[6]]
chk('the containment law: with k = v2(ord phi(0)) and a class-determined readout, H lies in Q(E[2^(k+1)]) exactly when the genus field does and S meets Cl^2 trivially: %d/%d curves (%d containments; the condition S cap Cl^2 = 1 decides alone in %d cases where the genus field is inside)' % (len(law) - len(bad), len(law), sum(1 for x in law if x[4]), len(nec)),
    bad == [] and all(not x[4] for x in nec), '| exceptions %s' % bad)
hyp = []
for r in cd:
    if r['h'] > 1 and v2(r['ord_phi0']) == 1:
        G('E = ellinit(%s)' % r['E'])
        hyp.append(any(int(p) > 2 and int(G('valuation(E.disc, %s)' % p)) % 2 == 1 for p in G('factor(%d)[,1]' % r['N'])))
chk('the proof of necessity (an odd p | N with v_p(Delta) odd: the square of a Tate inertia transvection at p is u: x -> x + lambda(2x) P2, and H/K is unramified at p) covers %d of the %d curves with k = 1' % (sum(hyp), len(hyp)), sum(hyp) > 0)
chk('collapsed readouts (the principal class does not see four halves) occur only for odd ord phi(0), where the torsor is a translate of E[2] and Q(E[2]) is not in H: %d curves; among them H lies in Q(E[4]) only when Cl is 2-elementary (%s)' % (len(col), [(r['N'], r['Cl']) for r in col if r['H in Q(E[4]) (local)']]),
    all(r['ord_phi0'] % 2 == 1 for r in col) and all(all(c == 2 for c in r['Cl']) for r in col if r['H in Q(E[4]) (local)']))

# 4. the lepton room's chamber
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import chambers_lib as cl
r33, r14 = cl.report(33), cl.report(14)
def cos2(a1, a2, N):
    (e1, c1, d1), (e2, c2, d2) = a1, a2
    x1, x2 = Fr(-d1, (N//e1)*c1), Fr(-d2, (N//e2)*c2); s1, s2 = Fr(e1, (N*c1)**2), Fr(e2, (N*c2)**2)
    num = s1 + s2 - (x1 - x2)**2
    return num*num/(4*s1*s2), num > 0
cA, cB = cos2((33, 2, 1), (11, 1, 1), 33), cos2((11, 1, 1), (33, 4, 1), 33)
chk('the lepton room is not a kaleidoscope: its chamber has five arcs %s; the w11 arc (11, 1, 1) is the one non-mirror, and it meets the Fricke arcs (33, 2, 1), (33, 4, 1) at angles with cos^2 = %s, %s exactly (54.7356 and 125.2644 degrees, tan^2 = 2); the room 14 has three mirrors and four right angles' % (r33['arcs'], cA[0], cB[0]),
    [list(a) for a in r33['arcs']] == [[33, 2, 1], [11, 1, 1], [33, 4, 1], [3, 1, 2], [33, 1, 0]] and list(r33['mirrors']) == [True, False, True, True, True] and cA[0] == Fr(1, 3) and cB[0] == Fr(1, 3) and cA[1] != cB[1]
    and not r33['reflective'] and r14['reflective'] and all(abs(float(a) - 90) < 1e-9 for a in r14['angles']) and len(r14['angles']) == 4)
print('%d/%d checks pass' % (sum(ok), len(ok)))
