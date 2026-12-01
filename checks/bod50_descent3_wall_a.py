#!/usr/bin/env python3
"""BOD.50: Sha(14a1/H)[3] = 0 by two 3-isogeny descents; the Z/4 family is finite; the wall a as a CM unit in thirds; d(F, P7) = a; PSLQ for Lambda(gamma).
(1) E[3] = <T3> + mu3 for 14a1. Along psi: E -> E3 = E/<T3>: |S^psihat(E3/H)| = 27, |S^psi(E/H)| = 1 (Cassels), Sha(E3/H)[psihat] = (Z/3)^2.
    Along chi: E -> E'' = [1,0,1,-1,0] (kernel mu3): |S^chi(E/H)| = 1, |S^chihat(E''/H)| = 3, so Sha(E/H)[3] = 0.
    Local Kummer images: Tate curves at the multiplicative primes (identity component: trivial; node: everything), units mod cubes at 3.
(1b) The 3-ghosts of E3 are born in Q(sqrt2): S^psihat(E3/F) = <1 + sqrt2, 3 + sqrt2, 3 - sqrt2> for F = Q(sqrt2) and H, Sha_an 9; none over K.
(2) Orders Z[sqrt-N] with Pic = Z/4, N <= 1000: 20 levels, all <= 193; order-12 observers at 14, 20, 36, each with a closed world over the
    ring class field and Sha_an = 1; only 14 is a maximal order.
(3) Level-42 eta quotients at CM points of discriminants -56, -168, -616: the wall a only at -168, quantum a/3.
(4) d(F, P7) = a.  (5) PSLQ: no relation for Lambda(gamma) with coefficients <= 10^8 at 120 digits in five bases.\n(6) Lambda(gamma) = D(w/wbar)/2, w = 2 + sqrt-14; the {2,3,7}-part of the Bloch group of K has D = 0; the volume needs a fourth split prime.
Frozen 5be7e869d1db6a1e, 5a1c694213b3a71a, a9c982d744449223. About four minutes."""
import cypari2, os, itertools
from fractions import Fraction as Fr
pari = cypari2.Pari(); pari.allocatemem(5 * 10**9); pari.set_real_precision(50)
G = lambda s: pari(s)
here = os.path.dirname(os.path.abspath(__file__))
G('read("%s")' % os.path.join(here, 'bod49_lib.gp')); G('read("%s")' % os.path.join(here, 'bod50_lib.gp'))
ok = []
def check(name, cond):
    ok.append(bool(cond)); print('  [%s] %s' % ('ok' if cond else 'FAIL', name), flush=True)

G('Hpol = t^8 + 4*t^6 + t^4 - 6*t^2 + 4; Hb = bnfinit(Hpol, 1); Hf = nfinit(Hpol)')
def descent3(coeffs):
    """C with rational 3-torsion T: returns |S^psihat(C/<T> -> C)| (Kummer on C(H)), |S^psi(C -> C/<T>)| (Cassels), cases, quotient curve."""
    G('C = ellinit(%s); P = elltors(C)[3][1]; T = ellmul(C, P, elltors(C)[1]/3)' % coeffs)
    cases = {p: ('B' if int(G('onnode(C, T, %d)' % p)) else 'A') for p in (2, 7)}
    G('iso = ellisogeny(C, T); mm = ellminimalmodel(ellinit(iso[1]), &chg); C3 = ellinit(mm)')
    G('CH = ellinit(C[1..5], Hf); C3H = ellinit(C3[1..5], Hf)')
    SB = [p for p in (2, 7) if cases[p] == 'B']; SA = [p for p in (2, 7) if cases[p] == 'A']
    G('SB = %s; SA = %s' % ('concat([' + ', '.join('idealprimedec(Hb, %d)' % p for p in SB) + '])' if SB else '[]',
                             'concat([' + ', '.join('idealprimedec(Hb, %d)' % p for p in SA) + '])' if SA else '[]'))
    G('gens = concat(Hb.fu, if (#SB, bnfsunit(Hb, SB)[1], [])); gens = apply(g -> Mod(nfbasistoalg(Hb, g), Hpol), gens)')
    n = int(G('#gens')); nA = int(G('#SA'))
    sel = sum(1 for e in itertools.product(range(3), repeat=n)
              if all(int(G('islcube(Hb, SA[%d], prod(i = 1, %d, gens[i]^%s[i]))' % (j + 1, n, list(e)))) for j in range(nA)))
    loc = Fr(1)
    for p in (2, 7):
        for x, y in zip(G('tamat(C3H, %d)' % p), G('tamat(CH, %d)' % p)): loc *= Fr(int(x), int(y))
    u = Fr(str(G('chg[1]')))
    selpsi = Fr(sel) * 3 * Fr(1, 81) * loc
    return sel, selpsi, cases, list(map(int, G('C3[1..5]'))), u

print('(1) the 3-part of Sha(14a1/H)')
check('14a1 has two 3-isogenies (E[3] = Z/3 + mu3): to [1,0,1,-171,-874] and [1,0,1,-1,0]; T3 = 2P = (2, 2)',
      int(G('#ellisomat(ellinit([1,0,1,4,-6]), 3)[1]')) == 3 and G('ellmul(ellinit([1,0,1,4,-6]), [9, 23], 2)') == G('[2, 2]'))
s1, p1, c1, q1, u1 = descent3('[1,0,1,4,-6]')
check('along psi: T3 in the identity component at 2, on the node at 7; E/<T3> = [1,0,1,-171,-874]; |S^psihat(E3/H)| = 27, |S^psi(E/H)| = 1',
      c1 == {2: 'A', 7: 'B'} and q1 == [1, 0, 1, -171, -874] and s1 == 27 and p1 == 1 and u1 == 1)
s2, p2, c2, q2, u2 = descent3('[1,0,1,-1,0]')
check('along chi (through E\'\' = [1,0,1,-1,0], E\'\'/<(0,0)> = 14a1): |S^chi(E/H)| = 1, |S^chihat(E\'\'/H)| = 3: minimal, so Sha(E/H)[3] = 0',
      q2 == [1, 0, 1, 4, -6] and c2 == {2: 'A', 7: 'A'} and s2 == 1 and p2 == 3)
G('LH = 2.1843972920826620651304566145921542838')
check('Sha_an over H: 9 for E/<T3>, 1 for E\'\' and for 14a1; |T| over H: 8, 24, 24',
      [round(float(G('LH / ellbsd(ellinit(%s, Hf))' % c))) for c in ('[1,0,1,-171,-874]', '[1,0,1,-1,0]', '[1,0,1,4,-6]')] == [9, 1, 1]
      and [int(G('elltors(ellinit(%s, Hf))[1]' % c)) for c in ('[1,0,1,-171,-874]', '[1,0,1,-1,0]', '[1,0,1,4,-6]')] == [8, 24, 24])

print('(1b) where the 3-ghosts of E/<2P> are born')
G('E3 = ellinit([1,0,1,-171,-874])')
def sel3(pol):
    """S^psihat(E3/F) for E3 = E/<2P>, F = Q[t]/(pol): F(S_7, 3) cut by local cubes at the places over 2 (T3 is on the node at 7, in the identity component at 2)."""
    G('Fp = %s; Fb = bnfinit(Fp, 1); Ff = nfinit(Fp); SB = idealprimedec(Fb, 7); SA = idealprimedec(Fb, 2); U = bnfunits(Fb, SB)' % pol)
    G('gens = apply(g -> nfbasistoalg(Fb, nffactorback(Fb, g)), U[1][1..#U[1] - 1])')
    n = int(G('#gens'))
    sel = [e for e in itertools.product(range(3), repeat=n)
           if all(int(G('islcube(Fb, SA[%d], prod(i = 1, %d, gens[i]^%s[i]))' % (j + 1, n, list(e)))) for j in range(int(G('#SA'))))]
    G('Ls = %s; B = matimage(matrix(%d, #Ls, i, j, Mod(Ls[j][i], 3)))' % ([list(v) for v in sel], n))
    return n, len(sel)
G('cls(el) = my(e = bnfisunit(Fb, el, U)); Col(Mod(e[1..#e - 1], 3))')
nQ, sQ = sel3('t^2 - 2')
G('r2 = Mod(t, Fp); vQ = matconcat([cls(1 + r2), cls(3 + r2), cls(3 - r2)])')
check('over Q(sqrt2): S^psihat(E3) = Q(sqrt2)(S_7, 3) = <1 + sqrt2, 3 + sqrt2, 3 - sqrt2>, order 27; Sha_an(E3/Q(sqrt2)) = 9',
      nQ == 3 and sQ == 27 and int(G('matrank(vQ)')) == 3
      and round(float(G('lfun(E3, 1) * lfun(ellinit(elltwist(E3, 8)), 1) / ellbsd(ellinit(E3[1..5], nfinit(t^2 - 2)))'))) == 9)
nK, sK = sel3('t^2 + 14')
check('over K = Q(sqrt-14): S^psihat(E3) = <7>, order 3, no 3-ghosts; Sha_an(E3/K) = 1',
      sK == 3 and round(float(G('lfun(E3, 1) * lfun(ellinit(elltwist(E3, -56)), 1) / ellbsd(ellinit(E3[1..5], nfinit(t^2 + 14)))'))) == 1)
nH, sH = sel3('t^8 + 4*t^6 + t^4 - 6*t^2 + 4')
G('r2 = Mod(nfroots(Ff, x^2 - 2)[1], Fp); vH = matconcat([cls(1 + r2), cls(3 + r2), cls(3 - r2)])')
check('over H: |S^psihat(E3/H)| = 27 inside H(S_7, 3) of rank 5, spanned by the restrictions of 1 + sqrt2, 3 + sqrt2, 3 - sqrt2; the ghost plane is <[1 + sqrt2], [3 + sqrt2]> mod [7]',
      nH == 5 and sH == 27 and int(G('matrank(vH)')) == 3 and int(G('matrank(concat(B, vH)) == 3'))
      and int(G('cls(7) == vH[, 2] + vH[, 3]')) and int(G('matrank(matconcat([cls(1 + r2), cls(7)])) == 2')))
check('the coin is a local cube at the places of H over 2 and not at those over 7: the room\'s own mu3-descent (kernel in the identity component at 7) hears it',
      [int(G('islcube(Fb, SA[%d], 1 + r2)' % j)) for j in (1, 2)] == [1, 1] and [int(G('islcube(Fb, SB[%d], 1 + r2)' % j)) for j in (1, 2)] == [0, 0])

print('(2) the family is finite')
fam = [int(n) for n in G('select(N -> quadclassunit(-4*N).cyc == [4], [1..1000])')]
check('orders Z[sqrt-N] with Pic = Z/4 for N <= 1000: 20 levels, all <= 193; the maximal ones are 14, 17, 34, 46, 73, 82, 97, 142, 193',
      fam == [14, 17, 20, 32, 34, 36, 39, 46, 49, 52, 55, 63, 64, 73, 82, 97, 100, 142, 148, 193]
      and [n for n in fam if int(G('issquarefree(%d)' % n)) and n % 4 in (1, 2)] == [14, 17, 34, 46, 73, 82, 97, 142, 193])
G('tamH(EL) = my(nf = EL.nf, N = ellglobalred(EL)[1], fa = idealfactor(nf, N)); prod(j = 1, #fa~, elllocalred(EL, fa[j, 1])[4])')
orders, clocks = {}, {}
nonmax = {20: None, 32: None, 36: [[0, 0, 0, 0, 1]], 39: None, 49: None, 52: None, 55: None, 63: None, 64: None, 100: None, 148: None}
for N, fallback in nonmax.items():
    try:
        curves = [list(map(int, r[0][:5])) for r in G('ratcurves(%d)' % N)]
    except Exception:
        curves = fallback
    for c in curves:
        G('E = ellinit(%s)' % c)
        if int(G('ellanalyticrank(E)[1]')): continue
        G('an = ellan(E, 4000); zF = sum(n = 1, 4000, an[n]/n * exp(-2*Pi*n/sqrt(%d))); z0 = lfun(E, 1)' % N)
        oF = int(G('ordz(E, zF)')); orders[N] = oF
        if oF == 12:
            G('Hp = polredabs(polcompositum(y^2 + %d, subst(polclass(-4*%d), x, y))[1]); HO = nfinit(Hp); EH = ellinit(E[1..5], HO)' % (N, N))
            G('S2 = nfsubfields(HO, 2); dq = vector(#S2, j, coredisc(poldisc(S2[j][1]))); LG = lfun(E, 1) * prod(j = 1, #dq, lfun(ellinit(elltwist(E, dq[j])), 1))')
            G('S4 = nfsubfields(HO, 4); Lp = 0; for (j = 1, #S4, my(f = S4[j][1], nf = nfinit(f), s2 = nfsubfields(nf, 2)); if (#s2 == 1 && #nfgaloisconj(nf) == 2, Lp = polredabs(f); break))')
            G('dk = coredisc(poldisc(nfsubfields(nfinit(Lp), 2)[1][1])); Lr = lfun(lfundiv(lfuncreate(ellinit(E[1..5], nfinit(Lp))), lfunmul(lfuncreate(E), lfuncreate(ellinit(elltwist(E, dk))))), 1)')
            clocks[N] = (abs(float(G('LG'))) > 1e-20 and abs(float(G('Lr'))) > 1e-20, round(float(G('LG * Lr^2 / ellbsd(EH)'))), list(map(int, G('elltors(EH)[2]'))))
print('   non-maximal levels, observer orders:', orders, '; order-12 clocks:', clocks, flush=True)
check('among the 11 non-maximal levels the order-12 observers are at 20 and 36, both closed over the ring class field with Sha_an = 1 (torsion [12,2], [12,4])',
      [N for N in orders if orders[N] == 12] == [20, 36] and clocks == {20: (True, 1, [12, 2]), 36: (True, 1, [12, 4])})

print('(3) the wall a as a CM unit of level 42')
G('a = asinh(sqrt(7)); b = log(1 + sqrt(2)); lc = log(8 + 3*sqrt(7))')
pari.set_real_precision(110)
G('a = asinh(sqrt(7)); b = log(1 + sqrt(2)); lc = log(8 + 3*sqrt(7))')
pts = {'-56': ['I*sqrt(14)', 'I/sqrt(14)', 'I*sqrt(7/2)', 'I*sqrt(2/7)'],
       '-168': ['I*sqrt(42)', 'I/sqrt(42)', 'I*sqrt(7/6)', 'I*sqrt(6/7)', 'I*sqrt(14/3)', 'I*sqrt(3/14)', 'I*sqrt(21/2)', 'I*sqrt(2/21)'],
       '-616': ['I*sqrt(154)', 'I*sqrt(77/2)', 'I*sqrt(22/7)', 'I*sqrt(14/11)']}
quanta = {}
for D, ts in pts.items():
    for t in ts:
        G('L = etav(%s); u = vector(7, j, L[j + 1] - L[1]); X = concat(u, [a, b, lc, log(2), log(3), log(7)]); Rel = rels(X, 95)' % t)
        quanta[t] = str(G('aquant(Rel, 8, [9, 10])[2]'))
print('   a-quantum per point:', quanta, flush=True)
check('a never appears at discriminant -56 or at the -616 points; at -168 it appears with quantum exactly 1/3 at i sqrt(7/6), i/sqrt42, i sqrt(3/14), i sqrt(2/21) and nowhere else',
      all(quanta[t] == '0' for t in pts['-56'] + pts['-616'])
      and {t for t in pts['-168'] if quanta[t] != '0'} == {'I*sqrt(7/6)', 'I/sqrt(42)', 'I*sqrt(3/14)', 'I*sqrt(2/21)'} and all(quanta[t] == '1/3' for t in ('I*sqrt(7/6)', 'I/sqrt(42)', 'I*sqrt(3/14)', 'I*sqrt(2/21)')))
G('eq(r, tau) = my(L = etav(tau)); sum(j = 1, 8, r[j]*L[j])')
check('e^(-a/3) = |eta(t)eta(6t)/(eta(2t)eta(3t))| at i sqrt(7/6); sqrt2 e^(a/3) = |eta(t)eta(7t)/(eta(2t)eta(14t))| at i sqrt(3/14); sqrt3 e^(a/3) = |eta(t)eta(7t)/(eta(3t)eta(21t))| at i sqrt(2/21)',
      float(G('abs(eq([1,-1,-1,1,0,0,0,0], I*sqrt(7/6)) + a/3)')) < 1e-90 and float(G('abs(eq([1,-1,0,0,1,-1,0,0], I*sqrt(3/14)) - a/3 - log(2)/2)')) < 1e-90
      and float(G('abs(eq([1,0,-1,0,1,0,-1,0], I*sqrt(2/21)) - a/3 - log(3)/2)')) < 1e-90)

print('(4) the observer and the flavour corner')
check('d(F, P7) = arccosh(2 sqrt2) = ln(sqrt8 + sqrt7) = a for F = i/sqrt14, P7 = (1 + i/sqrt7)/4',
      float(G('my(F = I/sqrt(14), P = (1 + I/sqrt(7))/4); abs(acosh(1 + abs(F - P)^2/(2*imag(F)*imag(P))) - a)')) < 1e-90)

print('(5) PSLQ for Lambda(gamma)')
import mpmath as mp
mp.mp.dps = 135
from sympy import jacobi_symbol
def kron(D, n):
    r = 1
    while n % 2 == 0:
        n //= 2
        if D % 2 == 0: return 0
        r *= 1 if D % 8 in (1, 7) else -1
    return r * (jacobi_symbol(D % n, n) if n > 1 else 1)
L2 = lambda D: sum(kron(D, k) * mp.zeta(2, mp.mpf(k) / abs(D)) for k in range(1, abs(D) + 1)) / D**2
pi = mp.pi; gam = mp.atan(mp.sqrt(mp.mpf(7) / 2)); gda = mp.atan(mp.sqrt(7)); Cl2 = lambda x: mp.clsin(2, x)
zK = mp.zeta(2) * L2(-56); V = mp.mpf(56)**1.5 * zK / (4 * pi**2); V7 = mp.mpf(7)**1.5 * mp.zeta(2) * L2(-7) / (4 * pi**2)
lb, lc = mp.log(1 + mp.sqrt(2)), mp.log(8 + 3 * mp.sqrt(7)); Lg, Lg2 = Cl2(2 * gam) / 2, Cl2(pi - 2 * gam) / 2
bases = [[Lg, Lg2, Cl2(2 * gda), zK / pi**2, lb, lc], [Lg, Lg2, Cl2(2 * gda), Cl2(pi - 2 * gda), V, V7, pi**2],
         [Lg, Lg2, Cl2(2 * gda), Cl2(pi - 2 * gda), V, V7, pi**2, pi * lb, pi * lc, pi * mp.log(2), pi * mp.log(7), pi * mp.log(3), pi * mp.log(15 + 4 * mp.sqrt(14))],
         [Lg, Lg2, gam * mp.log(mp.mpf(7) / 2), V, V7, pi**2, mp.catalan, pi * mp.log(2), pi * mp.log(7)], [Lg, Lg2, V, pi**2]]
mp.mp.dps = 125
res = [mp.pslq(x, tol=mp.mpf(10)**-118, maxcoeff=10**8, maxsteps=2 * 10**6) for x in bases]
check('no integer relation with max |coefficient| <= 10^8 at 120 digits in any of the five bases (user basis, weight-2 Bloch, with pi*logs, Ising pieces, the room)', all(r is None for r in res))

print('(6) the CP free energy in the Bloch group of K')
pari.set_real_precision(110)
check('e^(2i gamma) = (2 + sqrt-14)/(2 - sqrt-14), so Lambda(gamma) = D(w/wbar)/2 with w = 2 + sqrt-14 = P2 P3^2 (Bloch-Wigner D)',
      float(G('abs(exp(2*I*atan(sqrt(7/2))) - (2 + I*sqrt(14))/(2 - I*sqrt(14)))')) < 1e-100
      and float(G('abs(BWc((2 + I*sqrt(14))/(2 - I*sqrt(14))) - clsin(2, 2*atan(sqrt(7/2))))')) < 1e-100 if False else
      float(G('abs(exp(2*I*atan(sqrt(7/2))) - (2 + I*sqrt(14))/(2 - I*sqrt(14)))')) < 1e-100
      and float(G('my(z = (2 + I*sqrt(14))/(2 - I*sqrt(14))); abs(BWc(z) - imag(polylog(2, exp(2*I*atan(sqrt(7/2))))))')) < 1e-100)
bl = {}
for pol, pl, B in (('t^2+14', [2, 3, 7], 6), ('t^2+14', [2, 3, 5], 5), ('t^2+14', [2, 3, 7, 11], 3), ('t^2+14', [2, 3, 7, 13], 3), ('t^2+t+2', [2, 3, 7], 5), ('t^2+1', [2, 3, 5], 5)):
    r = G('blochS(%s, %s, %d)' % (pol, pl, B))
    bl[(pol, tuple(pl))] = (int(r[0]), int(r[1]), int(r[2]), sorted({abs(int(G('numerator(%s)' % x[0]))) if int(G('denominator(%s)' % x[0])) == 1 else -1 for x in r[4]}), all(int(x[1]) for x in r[4]))
print('   ', bl, flush=True)
check('K with S = {2,3,7} = {p,q,s}: 19 orbit classes, 6 non-real, odd wedges of rank 3, and every relation has D = 0: the pqs-part of the Bloch group of K carries no volume',
      bl[('t^2+14', (2, 3, 7))] == (19, 6, 3, [], True))
check('the volume appears with a fourth split prime: S = {2,3,5} and {2,3,7,13} give relations with D = 6V exactly (V = 56^(3/2) zeta_K(2)/(4 pi^2)); S = {2,3,7,11} (11 inert) gives none',
      bl[('t^2+14', (2, 3, 5))][3] == [6] and bl[('t^2+14', (2, 3, 5))][4] and bl[('t^2+14', (2, 3, 7, 13))][3] == [6] and bl[('t^2+14', (2, 3, 7, 11))][3] == [])
from math import gcd
from functools import reduce
check('null models: Q(sqrt-7) with S = {2,3,7} and Q(i) with S = {2,3,5} reach their volumes; in every case the D-values of the relations generate 6V Z exactly',
      all(reduce(gcd, bl[k][3]) == 6 and bl[k][4] for k in (('t^2+t+2', (2, 3, 7)), ('t^2+1', (2, 3, 5)), ('t^2+14', (2, 3, 5)), ('t^2+14', (2, 3, 7, 13)))))

print('%d/%d checks passed' % (sum(ok), len(ok)))
