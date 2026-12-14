"""BOD.31 (11-02): the CP tone - the weight-3 CM newforms of level 56 (character (-56/.)) in their four gauges.

Gauges psi(p3) = varpi * i^k (varpi = sqrt2 + sqrt-7, phase gamma): k = 0 quark root (a3 = +2 sqrt2), k = 2 lepton root
(a3 = -2 sqrt2) - one Galois orbit over Q(sqrt2); k = 1, 3 (a3 = -+2 sqrt7) - the orbit over Q(sqrt7).
Checks:
  - all four gauges have root number +1 and nonzero critical values (PREREGISTERED selection by vanishing: dead);
  - exact identities at s = 2: L(lepton)/L(quark) = (5 sqrt2 - 1)/7 = eps (3 - sqrt2)/(3 + sqrt2) = eps tan^2(gamma/2);
    L(k=1) L(k=3) / (L(quark) L(lepton)) = 1/(3 sqrt2);  L(k=1)/L(k=3) = sqrt2 (5 - sqrt7)/6;
  - the third orbit has CM by Q(sqrt-7) and root number (conj(tau7)/sqrt2)^6, tau7 = (1 + sqrt-7)/2 (up to conjugation);
  - PREREGISTERED family law dead: at (2,5,23), level 184, L(lepton)/L(quark) = (505 sqrt2 - 41)/713, not eps (5 - sqrt2)/(5 + sqrt2).
Run: python3 checks/bod31_cp_tone.py
"""
import cypari2

P = cypari2.Pari()
P.allocatemem(2*10**9)
P('default(realprecision, 60)')
ok = []


def check(name, cond):
    ok.append(bool(cond))
    print(('PASS ' if cond else 'FAIL ') + name)


def small(expr, tol=1e-45):
    return abs(float(P('abs(%s)' % expr))) < tol


P('mf = mfinit([56, 3, -56], 0); B = mfeigenbasis(mf); F = mffields(mf);')
check('four newform orbits; fields Q(sqrt-7), Q(sqrt2), Q(sqrt7), degree 8',
      [int(x) for x in P('apply(poldegree, F)')] == [2, 2, 2, 8] and P('polredabs(F[2])') == P('y^2 - 2') and P('polredabs(F[3])') == P('y^2 - 7'))
P('L2 = lfunmf(mf, B[2]); L3 = lfunmf(mf, B[3]); L1 = lfunmf(mf, B[1]);')
P('sg(L) = sign(real(lfunan(L, 3)[3]));')
P('Gq = if (sg(L2[1]) > 0, lfun(L2[1], 2), lfun(L2[2], 2)); Gl = if (sg(L2[1]) > 0, lfun(L2[2], 2), lfun(L2[1], 2));')
P('Gp = if (sg(L3[1]) > 0, lfun(L3[1], 2), lfun(L3[2], 2)); Gm = if (sg(L3[1]) > 0, lfun(L3[2], 2), lfun(L3[1], 2));')  # Gp: a3 = +2 sqrt7 (k=3), Gm: a3 = -2 sqrt7 (k=1)
check('root numbers +1 for all four K-gauges', all(int(P('lfunrootres(%s[%d])[3]' % (L, e))) == 1 for L in ('L2', 'L3') for e in (1, 2)))
check('all four critical values nonzero (selection by vanishing: dead)', all(float(P(g)) > 0.5 for g in ('Gq', 'Gl', 'Gp', 'Gm')))
check('L(lepton)/L(quark) = (5 sqrt2 - 1)/7 = eps (3 - sqrt2)/(3 + sqrt2) = eps tan^2(gamma/2)',
      small('Gl/Gq - (5*sqrt(2) - 1)/7') and small('Gl/Gq - (1 + sqrt(2))*tan(atan(sqrt(7/2))/2)^2'))
check('L(k=1) L(k=3)/(L(quark) L(lepton)) = 1/(3 sqrt2)', small('Gm*Gp/(Gq*Gl) - 1/(3*sqrt(2))'))
check('L(k=1)/L(k=3) = sqrt2 (5 - sqrt7)/6', small('Gm/Gp - sqrt(2)*(5 - sqrt(7))/6'))
check('the dictionary orbit (Q(sqrt2)) is the louder one: product larger by 3 sqrt2', float(P('Gq*Gl/(Gp*Gm)')) > 4.2)
w = P('lfunrootres(L1[1])[3]')
check('third orbit: root number (9 -+ 5 sqrt-7)/16 = (conj tau7/sqrt2)^6', small('abs(%s - (9 - 5*sqrt(-7))/16) * abs(%s - (9 + 5*sqrt(-7))/16)' % (w, w)))
P('mf2 = mfinit([184, 3, -184], 0); B2 = mfeigenbasis(mf2); F2 = mffields(mf2);')
i2 = [i for i in range(1, int(P('#B2')) + 1) if P('polredabs(F2[%d])' % i) == P('y^2 - 2')][0]
P('M = lfunmf(mf2, B2[%d]); r = if (sign(real(lfunan(M[1], 5)[5])) < 0, lfun(M[1], 2)/lfun(M[2], 2), lfun(M[2], 2)/lfun(M[1], 2));' % i2)
check('PREREGISTERED family law dead: level 184 gives (505 sqrt2 - 41)/713, not eps (5 - sqrt2)/(5 + sqrt2)',
      small('r - (505*sqrt(2) - 41)/713', 1e-30) and not small('r - (1 + sqrt(2))*(5 - sqrt(2))/(5 + sqrt(2))', 1e-3))
print('\n%d/%d passed' % (sum(ok), len(ok)))
assert all(ok)
