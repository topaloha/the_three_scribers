#!/usr/bin/env python3
"""BOD.63 — the lattice atlas (12-11). Data: checks/data/bod63_lattice_atlas.jsonl, produced by
checks/bod63_atlas_engine.py (python3 checks/bod63_atlas_engine.py 0,1,...,15; about 15 min on 2 cores) over the 16
reflexive polygons in checks/data/bod63_reflexive_polygons.json (vertex-only Laurent polynomials L, P_k = k - L).
This script (a) re-derives the main claims from the data file and (b) recomputes the decisive points independently.
Run: python3 checks/bod63_lattice_atlas.py   (about a minute)
"""
import json, collections, os
import cypari2
from fractions import Fraction
from mpmath import mp, mpf, mpc, log, pi, quad, hyp2f1, binomial
pari = cypari2.Pari(); pari.allocatemem(2 * 10**9); pari.set_real_precision(50)
G = lambda s: pari(s)
mp.dps = 40
ok = []
def check(name, cond):
    ok.append(bool(cond)); print(('PASS ' if cond else 'FAIL ') + name)
here = os.path.dirname(os.path.abspath(__file__))
R = [json.loads(l) for l in open(os.path.join(here, 'data', 'bod63_lattice_atlas.jsonl'))]
base = {}
for r in R:
    if 'nkinks' in r: base[r['poly']] = min(base.get(r['poly'], 99), r['nkinks'])
geo = {0: 'P2', 15: 'P2', 1: 'g1', 12: 'g1', 3: 'square', 13: 'square'}
cl = collections.defaultdict(set); twins = collections.defaultdict(lambda: collections.defaultdict(set))
for r in R:
    if r.get('rational') and r.get('nkinks', 0) > base[r['poly']]:
        cl[(r['N'], r['fp'])].add(geo.get(r['poly'], 'p%d' % r['poly']))
        twins[r['poly']][(r['N'], r['fp'])].add(str(r['k']).replace('.0', ''))
multi = {k: v for k, v in cl.items() if len(v) > 1}
check('(a) integral points inside a band: %d classes; only one class in more than one geometry: N=%s in %s' % (len(cl), [k[0] for k in multi], list(multi.values())),
      len(multi) == 1 and list(multi)[0][0] == 14 and len(list(multi.values())[0]) == 3)
tw = [(p, k[0], sorted(v)) for p, d in twins.items() for k, v in d.items() if len(v) >= 2 and not (len(v) == 2 and sorted(v, key=Fraction)[0] == '-' + sorted(v, key=Fraction)[1])]
check('(a) the only class with two integral inside points in one lattice is 14a in the honeycomb (poly 9, k = -1, 5): %s' % tw,
      len(tw) == 1 and tw[0][0] == 9 and tw[0][1] == 14)
# (b) independent recomputation: square lattice x+1/x+y+1/y+k (E_r: y^2 = x(x^2+(r/4-2)x+1), r = k^2)
F6 = log(mpf(6)) - sum(binomial(2*n, n)**2/(2*n*mpf(6)**(2*n)) for n in range(1, 400))
def Fsq(k):
    path = [mpf(6), k] if k > 4 else [mpc(6, 0), mpc(6, 4), mpc(k, 4), mpc(k, mpf(10)**-40)]
    return F6 + quad(lambda z: hyp2f1(0.5, 0.5, 1, 16/z**2)/z, path)
def Lsq(k):
    a2 = k*k/4 - 2
    G('E = ellinit(ellminimalmodel(ellinit([0, %d/%d, 0, 1, 0])))' % (a2.numerator, a2.denominator))
    return int(G('ellglobalred(E)[1]')), mpf(str(G('ellglobalred(E)[1]*lfun(E,2)/(4*Pi^2)')).replace(' E', 'E'))
def israt(x):
    r = Fraction(str(G('bestappr(%s, 2000)' % mp.nstr(x, 35)))); return r if abs(x - mpf(r.numerator)/r.denominator) < mpf(10)**-28 else None
res = {}
for kq in ['1', '16', '5', '16/5', '3']:
    k = Fraction(kq); N, L = Lsq(k); res[kq] = (N, israt(Fsq(mpf(k.numerator)/k.denominator).real/L))
check('(b) square: 15a at k = 1, 16, 5 with m/L\' = 1, 11, 6 and 16/5 (inside the band) irrational; k = 3 (one below the top) is 21a with 2: %s' % res,
      [res[q] for q in ['1', '16', '5', '16/5', '3']] == [(15, 1), (15, 11), (15, 6), (15, None), (21, 2)])
# (b) the P2 and honeycomb pencils meet at t = -1, 0, 5
G('jP(u) = u^3*(u^3-24)^3/(u^3-27)')
G('jH(u) = u^3*(u^3-24*u-48)^3/((u+2)^3*(u-6)*(u+3)^2)')
G('num = numerator(jP(t) - jH(t))')
rr = sorted(int(v) for v in G('[r | r <- nfroots(, num)]'))
check('(b) rational t with j_P2(t) = j_hex(t): %s (t = -1: both 14a4, j = %s); at t = 5 the P2 curve has j = %s (14a6) and the honeycomb curve j = %s (14a1, the room): one class, two isogenous curves' % (rr, G('jP(-1)'), G('jP(5)'), G('jH(5)')),
      rr == [-1, 0] and str(G('jP(-1)')) == '-15625/28' and str(G('jP(5)')) == str(G('ellinit([1,0,1,-11,12]).j')) and str(G('jH(5)')) == str(G('ellinit([1,0,1,4,-6]).j')))
print('%d/%d checks passed' % (sum(ok), len(ok)))
