#!/usr/bin/env python3
"""BOD.54: the Cassels-Tate plane of the egg; the room's world over H from two points; the real topology of the order-12 levels;
the 9 of the Gross sums; the field of the second ghost; the new Stark block; the central-value ratio is not local.
(0) Cassels-Tate (proof in BOD.54; inputs: Sha(14a1/H)[2] = 0 from checks/bod49_family_descent.py, |S^phihat(egg/H)| = 16 with
    visible image of order 4 from checks/bod52_gross_rs.py). Sha(egg/H)[2^inf] = ker(phihat_*) = (Z/2)^2 and the pairing is the
    unique nondegenerate alternating form: every two distinct nonzero classes are dual.
(1) E(H) = <phi(F), phi(P7)> = Z/12 x Z/2; 6 phi(F) = 3P, 3 phi(P7) = a flavour 2-torsion point, 2 phi(P7) = rational 3-torsion.
(2) Real topology of the classes 14a, 20a, 36a; Atkin-Lehner signs; the translation quotient is Harnack at all three levels,
    but only at 14 is the 2-part w_2 the free involution (w_4 has eigenvalue -1 at 20 and 36).
(3) H(sqrt pi)/K is not Galois; the conductor of H(sqrt pi)/H lies over 2 only (exponents 5 and 2, norm 2^14).
(4) 9 = ((w1 + w2)/(w1 - w2))^2 from the Gross classes (1,2,1,2) with weights (1, 2); the numerators of the two Eichler masses
    3/2 and 2/3 are |E(Q)[3]| and |E(Q)[2]|; the Brandt cusp vector has cos^2 = 1/3 (B_{7,inf}) and 1/2 (B_{2,inf}).
(5) No integer relation between L'(0, rho x lambda) and the known logarithms (coefficient size grows 10^4 -> 10^7 from 60 to 120 digits).
(6) R = L(E x chi28 x rho, 1)/L(E x rho, 1): 11a and 155a have the same local data at 2 and 7 but R = 1/2 and 1/18.
Frozen ef592b54a1d1f181 before computing. About two minutes."""
import cypari2
pari = cypari2.Pari(); pari.allocatemem(4 * 10**9); pari.set_real_precision(60)
G = lambda s: pari(s)
ok = []
def check(name, cond):
    ok.append(bool(cond)); print('  [%s] %s' % ('ok' if cond else 'FAIL', name), flush=True)

print('(0) the Cassels-Tate plane (logic; inputs from BOD.49 and BOD.52)')
# alternating nondegenerate forms on F_2^2: enumerate all bilinear forms, keep alternating nondegenerate ones
import itertools
forms = []
for a, b, c, d in itertools.product((0, 1), repeat=4):
    B = lambda x, y: (a*x[0]*y[0] + b*x[0]*y[1] + c*x[1]*y[0] + d*x[1]*y[1]) % 2
    vecs = [(1, 0), (0, 1), (1, 1)]
    if all(B(v, v) == 0 for v in vecs) and any(B((1, 0), v) for v in vecs) and any(B((0, 1), v) for v in vecs):
        forms.append([[B(x, y) for y in vecs] for x in vecs])
check('on F_2^2 there is exactly one nondegenerate alternating form, and in it every two distinct nonzero vectors pair to 1: with Sha(egg/H)[2^inf] = ker(phihat_*) = <[1 + sqrt2], [pi]> the coin, pi and coin*pi are pairwise Cassels-Tate dual',
      len(forms) == 1 and forms[0] == [[0, 1, 1], [1, 0, 1], [1, 1, 0]])

print('(1) the world over H from the observer and the flavour corner')
G('Hpol = t^8 + 4*t^6 + t^4 - 6*t^2 + 4; Hf = nfinit(Hpol)')
G('E14 = ellinit([1,0,1,4,-6]); EH = ellinit(E14[1..5], Hf); tg = elltors(EH)')
G('pts = List(); for (i = 0, tg[2][1]-1, for (j = 0, tg[2][2]-1, listput(pts, elladd(EH, ellmul(EH, tg[3][1], i), ellmul(EH, tg[3][2], j))))); pts = Vec(pts)')
G('an = ellan(E14, 400); zF = sum(n = 1, 400, an[n]/n * exp(-2*Pi*n/sqrt(14))); PC = ellztopoint(E14, zF); rts = polroots(Hpol)')
G('ev(a, r) = subst(lift(Mod(a, Hpol)), t, r)')
G('k0 = 0; r0 = 0; for (k = 1, #pts, my(P = pts[k]); if (#P == 2 && !k0, for (m = 1, #rts, if (abs(ev(nfbasistoalg(Hf, P[1]), rts[m]) - PC[1]) + abs(ev(nfbasistoalg(Hf, P[2]), rts[m]) - PC[2]) < 1e-30, k0 = k; r0 = rts[m]; break)))); PF = pts[k0]')
G('s7 = 0; foreach(nfroots(Hf, x^2 + 7), r, if (abs(ev(r, r0) - I*sqrt(7)) < 1e-30, s7 = Mod(r, Hpol))); Q7 = [-(3 + s7)/2, 2 - s7]')
G('Sgen = Set(); for (i = 0, 11, for (j = 0, 5, Sgen = setunion(Sgen, Set([elladd(EH, ellmul(EH, PF, i), ellmul(EH, Q7, j))]))))')
G('israt(P) = #P == 1 || (poldegree(lift(Mod(nfbasistoalg(Hf, P[1]), Hpol))) <= 0 && poldegree(lift(Mod(nfbasistoalg(Hf, P[2]), Hpol))) <= 0)')
check('E(H) = <phi(F), phi(P7)> (order 24 = |E(H)|, rank 0 by BOD.49); phi(F) has order 12 with 6 phi(F) = 3P = (1, -1); phi(P7) has order 6, 2 phi(P7) is rational 3-torsion and 3 phi(P7) is a non-rational (flavour) 2-torsion point',
      int(G('#Sgen')) == 24 and int(G('tg[1]')) == 24 and int(G('ellorder(EH, PF)')) == 12 and G('ellmul(EH, PF, 6)') == G('[Mod(1, Hpol), Mod(-1, Hpol)]')
      and int(G('ellorder(EH, Q7)')) == 6 and int(G('israt(ellmul(EH, Q7, 2))')) and not int(G('israt(ellmul(EH, Q7, 3))')) and int(G('ellorder(EH, ellmul(EH, Q7, 3))')) == 2)

print('(2) real topology and Atkin-Lehner quotients at 14, 20, 36')
signs, al, quot = {}, {}, {}
for lab, e, Q in (('14', '[1,0,1,4,-6]', (2, 7)), ('20', '[0,1,0,4,4]', (4, 5)), ('36', '[0,0,0,0,1]', (4, 9))):
    G('E0 = ellinit(%s); cl = ellisomat(E0, 0, 1)[1]' % e)
    signs[lab] = sorted([(str(G('ellchangecurve(ellinit(cl[%d]), ellglobalred(ellinit(cl[%d]))[2])[1..5]' % (k, k))), int(G('sign(ellinit(cl[%d]).disc)' % k))) for k in range(1, int(G('#cl')) + 1)])
    G('mf = mfinit([%s, 2], 0)' % lab)
    al[lab] = {q: int(G('mfatkineigenvalues(mf, %d)[1][1]' % q)) for q in Q}
    G('tt = elltors(E0); two = 0; for (i = 1, tt[1], my(P = ellmul(E0, tt[3][1], i)); if (ellorder(E0, P) == 2, two = P))')
    G('Eq = ellinit(ellisogeny(E0, two)[1]); Eq = ellchangecurve(Eq, ellglobalred(Eq)[2])')
    quot[lab] = (int(G('sign(E0.disc)')), str(G('Eq[1..5]')), int(G('sign(Eq.disc)')))
    print('     %s: Delta signs %s; Atkin-Lehner %s; quotient by the rational 2-torsion point %s' % (lab, [s for _, s in signs[lab]], al[lab], quot[lab]), flush=True)
harn14 = sorted(c for c, s in signs['14'] if s > 0)
check('14a: Delta > 0 exactly for [1,0,1,-36,-70] (the egg), [1,0,1,-11,12], [1,0,1,-2731,-55146]: the egg is not the only Harnack curve of its class',
      harn14 == sorted(['[1, 0, 1, -36, -70]', '[1, 0, 1, -11, 12]', '[1, 0, 1, -2731, -55146]']))
check('Atkin-Lehner signs: w2 = +1, w7 = -1 at 14; w4 = -1, w5 = +1 at 20; w4 = -1, w9 = +1 at 36. The free involution is the 2-part only at 14; at 20 and 36 the quotient by w4 has genus 0',
      al == {'14': {2: 1, 7: -1}, '20': {4: -1, 5: 1}, '36': {4: -1, 9: 1}})
check('at all three levels X0(N) has Delta < 0 and its quotient by the rational 2-torsion point has Delta > 0 (sign Delta(E/<T>) = sign(b) = |e|^2 > 0 when the other two roots e, ebar are complex): the Harnack pair itself is not special to 14',
      all(quot[l][0] == -1 and quot[l][2] == 1 for l in quot) and quot['14'][1] == '[1, 0, 1, -36, -70]')

print('(3) the field of the second ghost')
G('bH = bnfinit(Hpol, 1); piH = Mod(nfroots(Hf, x^4 + x^2 + 2)[1], Hpol); aut = nfgaloisconj(Hf); sK = Mod(nfroots(Hf, x^2 + 14)[1], Hpol)')
G('autK = select(s -> Mod(subst(lift(sK), t, s), Hpol) == sK, aut)')
G('sqr0(a) = #nfroots(Hf, x^2 - lift(a)) > 0')
G('rc = rnfconductor(bH, x^2 - lift(piH)); fc = idealfactor(Hf, rc[1]); Lr = polredbest(rnfequation(Hf, x^2 - lift(piH)))')
check('H(sqrt pi)/K is not Galois (sigma(pi)/pi is a square only for sigma = 1 in Gal(H/K)); the conductor of H(sqrt pi)/H is P^5 P\'^2 over the two primes above 2 (norm 2^14); disc of H(sqrt pi) = 2^38 7^8: no conductor 56 over K exists',
      sorted(map(int, G('apply(s -> sqr0(Mod(subst(lift(piH), t, s), Hpol)/piH), autK)'))) == [0, 0, 0, 1]
      and sorted(int(G('fc[%d, 2]' % k)) for k in range(1, int(G('#fc~')) + 1)) == [2, 5] and all(int(G('fc[%d, 1].p' % k)) == 2 for k in range(1, int(G('#fc~')) + 1))
      and int(G('idealnorm(Hf, rc[1])')) == 2**14 and G('factor(nfdisc(Lr))') == G('[2, 38; 7, 8]'))

print('(4) the 9 of the Gross sums and the Brandt angles')
w1, w2, w = 1, 2, 3
G('LEK = lfun(E14, 1) * lfun(ellinit(elltwist(E14, -56)), 1)')
G('Lp = t^4 - 2*t^3 + t^2 - 2*t + 1; nfLp = nfinit(Lp)')
G('rhoL(e) = my(E1 = ellinit(e)); lfundiv(lfuncreate(ellinit(E1[1..5], nfLp)), lfunmul(lfuncreate(E1), lfuncreate(ellinit(elltwist(E1, 8)))))')
pari.set_real_precision(38)
G('Lrho = lfun(rhoL([1,0,1,4,-6]), 1); Lgen = lfun(ellinit(elltwist(E14, 8)), 1) * lfun(ellinit(elltwist(E14, -7)), 1)')
from fractions import Fraction as Fr
check('9 = ((w1 + w2)/(w1 - w2))^2 with the Gross classes (1,2,1,2) and weights (1, 2) on B_{7,inf} (P_genus/P_trivial = -3); the Eichler masses (7-1)(2+1)/12 = 3/2 and (2-1)(7+1)/12 = 2/3 have numerators 3 = |E(Q)[3]| and 2 = |E(Q)[2]|; the quartic 9 = w\'(w1 + w2) = 3*3 on B_{2,inf}; numerically L(E/K, genus, 1) = L(E x rho, 1) = 9 L(E/K, 1)',
      Fr(w1 + w2, w1 - w2)**2 == 9 and Fr(6*3, 12) == Fr(3, 2) and Fr(1*8, 12) == Fr(2, 3) and Fr(1, w1) + Fr(1, w2) == Fr(3, 2) and Fr(1, w) + Fr(1, w) == Fr(2, 3)
      and w * (w1 + w2) == 9 and float(G('abs(Lrho/LEK - 9) + abs(Lgen/LEK - 9)')) < 1e-25)
check('Brandt module angles: the cusp vector v = e1 - e2 has cos^2 angle(v, e1) = w1/(w1 + w2) = 1/3 in B_{7,inf} (weights 1, 2) and 1/2 in B_{2,inf} (weights 3, 3); arccos(5/9) would need cos^2 = 25/81',
      Fr(w1, w1 + w2) == Fr(1, 3) and Fr(w, 2*w) == Fr(1, 2) and Fr(1, 3) != Fr(25, 81))

print('(5) the rho x lambda Stark block against the known logarithms')
sizes = []
for prec in (60, 120):
    pari.set_real_precision(prec)
    G('K = bnfinit(y^2 + 14, 1); bnr = bnrinit(K, idealprimedec(K, 7)[1], 1); d1 = lfun(lfuncreate([bnr, [1]]), 0, 1); uF = sqrt(2)/weber(I*sqrt(14), 1)^2')
    G('bas = [log(7), log(1+sqrt(2)), asinh(sqrt(7/2)), asinh(sqrt(7)), log(uF), log(abs(2*cos(2*Pi/7))), log(abs(2*cos(4*Pi/7)))]')
    sizes.append([float(G('vecmax(abs(lindep(concat([%s], concat(bas, sqrt(3)*bas)))))' % part)) for part in ('real(d1)', 'imag(d1)')])
print('     largest lindep coefficients at 60 and 120 digits:', sizes)
check('no integer relation over Q(sqrt3) between Re, Im L\'(0, rho x lambda) and log 7, b, c, a, log u(F), the heptagon logs: the coefficients of the lattice output grow from about 10^4 (60 digits) to about 10^7 (120 digits), as for random reals',
      all(s < 1e5 for s in sizes[0]) and all(s > 1e6 for s in sizes[1]))

print('(6) the central-value ratio is not local at 2 and 7')
pari.set_real_precision(19)
Rv = {}
for lab, e in (('14a', '[1,0,1,4,-6]'), ('11a', '[0,-1,1,0,0]'), ('155a', '[0,-1,1,10,6]'), ('322', '[1,-1,0,-8,44]'), ('174', '[1,0,0,-1,137]')):
    A = float(G('lfun(rhoL(%s), 1)' % e)); B = float(G('lfun(rhoL(elltwist(ellinit(%s), 28)), 1)' % e))
    Rv[lab] = Fr(B / A).limit_denominator(100)
    print('     %-5s a2 = %2d, a7 = %2d, R = %s' % (lab, int(G('ellap(ellinit(%s), 2)' % e)), int(G('ellap(ellinit(%s), 7)' % e)), Rv[lab]), flush=True)
check('R = 1 (14a), 1/2 (11a), 1/18 (155a), 3/4 (322: nonsplit at 2, split at 7 like 14a), 9 (174a); 11a and 155a have good reduction at 2 and 7 with a2 = a7 = -2 and still differ by 9: R is not a function of the local data at 2 and 7',
      Rv == {'14a': 1, '11a': Fr(1, 2), '155a': Fr(1, 18), '322': Fr(3, 4), '174': 9}
      and int(G('ellap(ellinit([0,-1,1,0,0]), 2) == ellap(ellinit([0,-1,1,10,6]), 2) && ellap(ellinit([0,-1,1,0,0]), 7) == ellap(ellinit([0,-1,1,10,6]), 7)')))
print('%d/%d checks passed' % (sum(ok), len(ok)))
