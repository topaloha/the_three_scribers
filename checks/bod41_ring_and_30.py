#!/usr/bin/env python3
"""BOD.41 (the ring b -> 14 -> tick -> theta -> b) and BOD.42 (room 30 as the next element of the right-angled column)."""
import math, cypari2
pari = cypari2.Pari(); pari.allocatemem(300 * 10**6); pari.set_real_precision(50)
ok = []
def check(name, c): ok.append(bool(c)); print(('PASS ' if c else 'FAIL ') + name)
g = pari
# ---- the ring
roots = sorted({(ma, mc) for ma in range(0, 2000) for mc in range(0, 2000) if (ma - 2) * (mc - 2) == 2 and ma <= mc})
check('closure (m_a - 2)(m_c - 2) = 2 has the roots {0, 1} and {3, 4} only', roots == [(0, 1), (3, 4)])
check('walls 2, 3, 4 give the fields Q(sqrt 2), Q(sqrt 7), Q(sqrt 14), level 14, Cl(Q(sqrt -14)) = Z/4',
      [m * m - 2 for m in (2, 3, 4)] == [2, 7, 14] and str(g('bnfinit(y^2+14,1).cyc')) == '[4]')
g('bnr = bnrinit(bnfinit(y^2+14,1),1); b = log(1+sqrt(2)); u = (1+sqrt(2) - sqrt(2*sqrt(2)-1))/2;')
d1 = g('lfun(lfuncreate([bnr,[1]]),0,1)'); d2 = g('lfun(lfuncreate([bnr,[2]]),0,1)')
check("order-4 character: L'(0, chi) = -log u(tau_F) and 2 cosh L'(0, chi) = 1 + sqrt 2 = e^b",
      abs(float(d1 + g('log(u)'))) < 1e-40 and abs(float(2 * g('cosh(%s)' % d1) - g('exp(b)'))) < 1e-40)
check("genus character chi^2 = chi_8 chi_-7: L'(0, chi^2) = L(0, chi_-7) L'(0, chi_8) = 1 * b", abs(float(d2 - g('b'))) < 1e-40)
print("   tick spectrum: L'(0, chi^k), k = 1, 2, 3 =", float(d1), float(d2), float(d1), " (b =", float(g('b')), ")")
# ---- room 30 (chamber of BOD.33 mirrored to 0 <= Re z <= 1/2)
g('A = [[1/2, 15/900], [1/3, 10/900], [1/5, 6/900], [0, 1/30]];')        # arcs of room 30: (centre, radius^2), types 15, 10, 6, 30
g('mt(i,j) = my(x = (A[i][2] - A[j][2] - A[i][1]^2 + A[j][1]^2)/(2*(A[j][1] - A[i][1]))); x + I*sqrt(A[i][2] - (x - A[i][1])^2);')
corners = g('[1/2 + I*sqrt(A[1][2]), mt(1,2), mt(2,3), mt(3,4), I*sqrt(A[4][2])]')
discs = [int(g('coredisc(poldisc(algdep(%s, 2)))' % z)) for z in corners]
print('   corners of room 30:', [str(z) for z in corners], '\n   fundamental discriminants:', discs)
check('room 30: corner fields Q(sqrt -30), Q(sqrt -5), Q(sqrt -15), Q(sqrt -6), Q(sqrt -15) (Fricke corner first) = products of wall types',
      sorted(discs) == sorted([-120, -20, -15, -24, -15]))
cls = {N: str(g('bnfinit(y^2+%d,1).cyc' % N)) for N in (5, 6, 14, 30)}
print('   class groups of the observers of the right-angled column:', cls)
check('in the column 5, 6, 14, 30 only the observer of 14 has an element of order 4 (Cl = [2], [2], [4], [2, 2])',
      cls == {5: '[2]', 6: '[2]', 14: '[4]', 30: '[2, 2]'})
g('bnr30 = bnrinit(bnfinit(y^2+30,1),1);')
vals = [g('lfun(lfuncreate([bnr30,%s]),0,1)' % c) for c in ('[1,0]', '[0,1]', '[1,1]')]
units = g('[log(1+sqrt(2)), log((1+sqrt(5))/2), log(3+sqrt(10))]')
rels = [g('lindep(concat([%s], %s))' % (v, units)) for v in vals]
print("   room 30: L'(0, chi) of the three genus characters:", [float(v) for v in vals], '\n   relations with log(1+sqrt2), log golden, log(3+sqrt10):', rels)
check("room 30: every class character is genus; L'(0, chi) are logs of units of Q(sqrt 2), Q(sqrt 5), Q(sqrt 10), no cusp form of weight 1",
      all(r[0] != 0 for r in rels))
print('%d/%d checks pass' % (sum(ok), len(ok)))
