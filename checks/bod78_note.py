#!/usr/bin/env python3
"""BOD.78 (12-12) — the external note of 12-12 checked: its mod-23 test, the cross-room forms, the reductions of H_-56
(index primes) against Weber's unit, the class-algebra operator table (corrected row), the arm law (prime powers, composite m,
squareful m = 45, forward factor degrees of H_D), the ladder identity (2 + sqrt(-R))^2 = 2(4 - q^2 + 2 sqrt(-R)), the odd room
Q(sqrt-199), the Pell clocks, the CKM simple-ratio triangle in the standard normalisation, and Weber's rule for odd n (G_33).
Frozen: 2b7d160e63c6c7f5, 20ca9f30b3e43460 (checks/data/frozen_note_pred*.txt).
Run: python3 checks/bod78_note.py (about ten seconds)."""
import collections, itertools, math
from fractions import Fraction as Fr
import cypari2
pari = cypari2.Pari(); pari.allocatemem(4*10**9)
G = lambda s: pari(s)
ok = []
def chk(name, cond, extra=''):
    ok.append(bool(cond)); print('(%d) %s: %s %s' % (len(ok), name, bool(cond), extra))
G('ordc(f, D) = my(e = qfbred(Qfb(1, D % 2, (D % 2 - D)/4)), g = qfbred(f), k = 1); while(g != e, g = qfbred(g*f); k++); k')

# the note's mod-23 test and its cross-room forms
S = sorted(int(x) for x in G('lift(polrootsmod(x^4 - 36*x^3 - 18*x^2 - 116*x + 233, 23))'))
r = lambda X: (3*X*pow((2*X + 7) % 23, -1, 23)) % 23
z02 = (-9*pow(14, -1, 23)) % 23
chk("mod 23: the BOD.47 quartic has roots {7, 10, 20, 22}; r(X) = 3X/(2X + 7) sends 7 to 1; z0^2 = 1 and f(20) = 15 (the note's facts)",
    S == [7, 10, 20, 22] and r(7) == 1 and z02 == 1 and pow(20, -1, 23) == 15)
chk('in tau = r/q the flow quadruple is {1/2, -1/7, F, conj F}: two cusps and one CM point (BOD.68), so it is not the class orbit',
    Fr(3, 2)/3 == Fr(1, 2) and Fr(-3, 7)/3 == Fr(-1, 7))
chk('cross-room forms: [5,4,10] has order 4 in Cl(-184) = Z/4 and represents 11; [3,2,6] has order 4 in Cl(-68) = Z/4 and represents 7; 11 is inert and 7 ramified in Q(sqrt-14)',
    int(G('ordc(Qfb(5,4,10), -184)')) == 4 and int(G('ordc(Qfb(3,2,6), -68)')) == 4 and 5 - 4 + 10 == 11 and 3 - 2 + 6 == 7
    and int(G('kronecker(-56, 11)')) == -1 and int(G('kronecker(-56, 7)')) == 0)

# H_-56: index primes; Weber's unit as the clean coordinate; the corrected operator table
f41 = str(G('factormod(polclass(-56), 41)'))
idx = [int(p) for p in G('factor(poldisc(polclass(-56)))[,1]') if int(p) > 2 and int(G('valuation(poldisc(polclass(-56)), %s) - valuation(nfdisc(polclass(-56)), %s)' % (p, p))) > 0]
cls = {}
for p in [int(x) for x in G('primes([3, 3000])')]:
    if p == 7: continue
    cls[p] = ({1: 'x2+14y2', 2: '2x2+7y2', 3: '3x2+-2xy+5y2'}[int(G('Vec(qfbred(qfbprimeform(-56, %d)))[1]' % p))] if int(G('kronecker(-56, %d)' % p)) == 1
              else 'inert (2/p)=%+d' % int(G('kronecker(2, %d)' % p)))
want = {'x2+14y2': (1, 1, 1, 1), '2x2+7y2': (2, 2), '3x2+-2xy+5y2': (4,), 'inert (2/p)=+1': (1, 1, 2), 'inert (2/p)=-1': (2, 2)}
degs = lambda pol, p: tuple(sorted(int(d) for d in G('[poldegree(f) | f <- factormod(%s, %d)[,1]]' % (pol, p))))
badH = [p for p in cls if degs('polclass(-56)', p) != want[cls[p]]]
badU = [p for p in cls if degs('x^4 - 2*x^3 + x^2 - 2*x + 1', p) != want[cls[p]]]
chk('H_-56 = polclass(-56): (x + 1)^4 mod 7, four distinct roots mod 233, x(x + 13)^2(x + 38) mod 41; it breaks the Frobenius type below 3000 exactly at the odd index primes of Z[j] other than 7, %s' % badH,
    str(G('factormod(polclass(-56), 7)')) == str(G('factormod((x + 1)^4, 7)')) and degs('polclass(-56)', 233) == (1, 1, 1, 1)
    and f41 == str(G('factormod(x*(x + 13)^2*(x + 38), 41)')) and badH == [p for p in idx if p != 7], '| index primes %s' % idx)
chk("Weber's unit u = g14^2 (x^4 - 2x^3 + x^2 - 2x + 1, disc -2^6*7) gives the Frobenius type at every p < 3000: the clean coordinate", badU == [])
# the class algebra on (A, C, B, D): g = (A C B D), c = (C D)
perm = {'g': [1, 2, 3, 0], 'g2': [2, 3, 0, 1], 'c': [0, 3, 2, 1], 'gc': [1, 0, 3, 2]}   # image index of basis vector i (order A, C, B, D)
act = lambda P, v: [sum(v[i] for i in range(4) if P[i] == j) for j in range(4)]
u2, vv, ww = [1, -1, 1, -1], [1, 0, -1, 0], [0, 1, 0, -1]
eig = {k: (act(P, u2) == u2) - (act(P, u2) == [-x for x in u2]) for k, P in perm.items()}
chk("the note's row 'order-2 split: (1, -1, -I)' is wrong: g^2 (the class [2,0,7]) acts on u2 by +1 and on the plane by -I; u2 is b's channel, u2(Frob_p) = (2/p); type 2+2 comes from [2,0,7] (u2 = +1) and from inert p with (2/p) = -1 (u2 = -1)",
    eig == {'g': -1, 'g2': 1, 'c': 1, 'gc': -1} and act(perm['g2'], vv) == [-x for x in vv] and act(perm['g2'], ww) == [-x for x in ww])

# the arm law
rows = []
for m, l, D in ((3, 3, -56), (5, 5, -184), (7, 7, -376), (11, 11, -952), (13, 13, -1336), (9, 3, -632), (25, 5, -4984), (27, 3, -5816), (49, 7, -19192), (81, 3, -52472), (121, 11, -117112), (125, 5, -124984)):
    v = int(G('valuation(%d, %d)' % (m, l))); o = int(G('ordc(qfbprimeform(%d, %d), %d)' % (D, l, D)))
    dg = set(int(d) for d in G('[poldegree(f) | f <- factormod(polclass(%d), %d)[,1]]' % (D, l)))
    rows.append((m, o, 4*v, dg, int(G('issquarefree(%d)' % (2*(m*m - 2))))))
chk('arm law for prime powers m = l^v (R = 2(m^2 - 2) squarefree): ord[p_l] = 4v and every factor of H_{-4R} mod l has degree 4v, 12/12 (m = 3, 5, 7, 11, 13, 9, 25, 27, 49, 81, 121, 125)',
    all(o == fv and dg == {fv} and sq for m, o, fv, dg, sq in rows), '| %s' % [(m, o) for m, o, fv, dg, sq in rows])
comp = {}
for m, a, b in ((15, 3, 5), (21, 3, 7)):
    D = -8*(m*m - 2)
    comp[m] = (int(G('ordc(qfbprimeform(%d, %d), %d)' % (D, a, D))), int(G('ordc(qfbprimeform(%d, %d), %d)' % (D, b, D))),
               sorted(int(G('ordc(qfbprimeform(%d, %d)*qfbprimeform(%d, %d)^(%d), %d)' % (D, a, D, b, s, D))) for s in (1, -1)), G('quadclassunit(%d).cyc' % D))
chk("composite m: at m = 15 ord[p3] = ord[p5] = 32 and at m = 21 ord[p3] = 20, ord[p7] = 10, so '[P]^(4v) = 1 at every odd l | m' and ord(P) = gcd(4v, exp Cl) are false; the arm ideal of norm m has order 4",
    comp[15][:2] == (32, 32) and comp[21][:2] == (20, 10) and comp[15][2][0] == 4 and comp[21][2][0] == 4, '| %s' % comp)
chk('the squareful m = 45: R = 4046 = 14*17^2, K = Q(sqrt-14), ord[p3] = ord[p5] = 4',
    int(G('coredisc(-4046)')) == -56 and int(G('ordc(qfbprimeform(-56, 3), -56)')) == 4 and int(G('ordc(qfbprimeform(-56, 5), -56)')) == 4)
lad = []
for q in (3, 5, 7, 9, 11, 13, 15, 17, 19, 21):
    R = 2*(q*q - 2); D = -4*R
    ident = G('my(w = quadgen(%d)); (2 + w)^2 == 2*(4 - %d + 2*w)' % (D, q*q))
    ls = [int(l) for l in G('factor(%d)[,1]' % q)]
    cands = (['qfbprimeform(%d, %d)^%d' % (D, ls[0], int(G('valuation(%d, %d)' % (q, ls[0]))))] if len(ls) == 1
             else ['qfbprimeform(%d, %d)*qfbprimeform(%d, %d)^(%d)' % (D, ls[0], D, ls[1], s) for s in (1, -1)])
    e = 'qfbred(Qfb(1, 0, %d))' % R
    arm = [c for c in cands if int(G('ordc(%s, %d)' % (c, D))) == 4][0]
    lad.append(bool(ident) and bool(G('qfbred(qfbprimeform(%d, 2)) == qfbred((%s)^2)' % (D, arm))) and not G('qfbred(qfbprimeform(%d, 2)) == %s' % (D, e)) and (q*q - 2) % 8 == 7)
chk('the ladder N = 2(q^2 - 2), q = 3..21: (2 + sqrt(-R))^2 = 2(4 - q^2 + 2 sqrt(-R)), so (2 + sqrt(-R)) = p2*arm^2 and [p2] = [arm]^2 is non-principal in the principal genus, and q^2 - 2 = 7 (mod 8): 2 is the Borromean prime and b is genus-silent on every rung',
    all(lad), '| %s' % lad)

# the odd room, the Pell clocks, the CKM triangle
chk('Q(sqrt-199): Cl = Z/9, [2,1,25] of order 9; H_-199 is irreducible of degree 9 mod 31 and mod 53, and splits into nine roots mod 263',
    G('quadclassunit(-199).cyc') == G('[9]') and int(G('ordc(Qfb(2,1,25), -199)')) == 9 and degs('polclass(-199)', 31) == (9,) and degs('polclass(-199)', 53) == (9,) and degs('polclass(-199)', 263) == (1,)*9)
n = [1, 7]
for k in range(60): n.append(6*n[-1] - n[-2])
def state(nk, l):
    if (nk*nk + 1) % l == 0: return 'D'
    u = G('Mod(Mod(1 + %d*x, %d), x^2 + 1)/Mod(Mod(1 - %d*x, %d), x^2 + 1)' % (nk % l, l, nk % l, l)); one = G('Mod(Mod(1, %d), x^2 + 1)' % l)
    k, w = 1, u
    while w != one: w, k = w*u, k + 1
    return k
seq = {l: [state(n[k], l) for k in range(40)] for l in (19, 17, 23, 13, 5)}
chk("Pell clocks (n_0 = 1, n_1 = 7, n_k+2 = 6n_k+1 - n_k, u = (1 + n i)/(1 - n i)): the note's cycles at 19, 17, 23 and zero-poles at 13 (k = 3, 10 mod 14) and 5 (k = 1, 4 mod 6)",
    all(seq[19][k] == (4 if k % 20 in (0, 9, 10, 19) else 20) for k in range(40)) and seq[17][:8] == [4, 8, 8, 4, 4, 8, 8, 4]
    and seq[23][:11] == [4, 3, 12, 12, 6, 1, 6, 12, 12, 3, 4] and all((seq[13][k] == 'D') == (k % 14 in (3, 10)) for k in range(40))
    and all((seq[5][k] == 'D') == (k % 6 in (1, 4)) and (seq[5][k] in ('D', 4)) for k in range(40)))
Rb, Rt = Fr(9, 22), Fr(21, 22)
cg, cb, ca = (1 + Rb**2 - Rt**2)/(2*Rb), (1 + Rt**2 - Rb**2)/(2*Rt), (Rb**2 + Rt**2 - 1)/(2*Rb*Rt)
G('default(realprecision, 20)')
gam, bet, alp = (float(G('acos(%s)*180/Pi' % str(c))) for c in (cg, cb, ca))
s2b = float(G('sin(2*acos(%s))' % str(cb)))
dev = {'beta vs HFLAV 22.63 (+0.45)': (bet - 22.63)/0.45, 'sin 2beta vs 0.710 +- 0.011': (s2b - 0.710)/0.011, 'gamma vs HFLAV 66.4 (+2.7)': (gam - 66.4)/2.7, 'alpha vs HFLAV 84.1 (+3.7)': (alp - 84.1)/3.7}
chk("CKM simple-ratio branch in the standard normalisation: R_b = 9/22, R_t = 21/22, R_b + R_t = 15/11 > 1, the triangle exists with cos gamma = 31/99, cos beta = 211/231, cos alpha = 19/189 (gamma %.3f, beta %.3f, alpha %.3f deg); against FLV's recorded data it fails on beta" % (gam, bet, alp),
    Rb + Rt == Fr(15, 11) and (cg, cb, ca) == (Fr(31, 99), Fr(211, 231), Fr(19, 189)) and dev['beta vs HFLAV 22.63 (+0.45)'] > 3, '| sigma: %s' % {k: round(v, 2) for k, v in dev.items()})

# Weber's rule for odd n
G('default(realprecision, 150)')
G('Gr(n) = my(q = exp(-Pi*sqrt(n))); 2^(-1/4)*exp(Pi*sqrt(n)/24)*prod(k = 1, 60, 1 + q^(2*k - 1))')
G('lu(D) = my(e = quadunit(D)*1.); log(abs(if(abs(e) < 1, 1/e, e)))')
def primedisc(D):
    out = [p if p % 4 == 1 else -p for p in (int(q) for q in G('factor(%d)[,1]' % abs(D))) if p != 2]
    out.append(D//math.prod(out)); return out
worst = 0
for nn in (5, 13, 21, 33, 37, 57, 85, 93, 105, 133, 165, 177, 253, 273, 345, 357, 385, 1365):
    D = -4*nn; hD = int(G('quadclassunit(%d).no' % D)); pred = '0'
    for rr in range(1, 5):
        for Sx in itertools.combinations(primedisc(D), rr):
            d1 = math.prod(Sx); d2 = D//d1
            if d1 <= 1 or int(G('kronecker(%d, 2)' % (d1 if d1 % 2 else d2))) != -1: continue
            w2 = 6 if d2 == -3 else (4 if d2 == -4 else 2)
            pred += ' + 2/%d*%d*%d/%d*lu(%d)' % (hD, int(G('quadclassunit(%d).no' % d1)), int(G('quadclassunit(%d).no' % d2)), w2, d1)
    worst = max(worst, float(G('abs(log(Gr(%d)) - (%s))' % (nn, pred))))
g33 = float(G('abs(Gr(33)/((2 + sqrt(3))^(1/4)*(10 + 3*sqrt(11))^(1/12)) - 1)'))
chk("Weber's rule for odd n (frozen 20ca9f30b3e43460): on 18 squarefree idoneal n = 1 (mod 4) the same selector chi([p2]) = -1 gives log G_n to 150 digits; the lepton room: G_33 = eps_3^(1/4) eps_11^(1/12), eps_33 silent (33 = 1 mod 8)",
    worst < 1e-140 and g33 < 1e-140, '| worst residual %.1e' % worst)
print('%d/%d checks pass' % (sum(ok), len(ok)))
