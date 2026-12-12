#!/usr/bin/env python3
"""BOD.79 (12-12) — the core rebuilt and four closures.
(1) H_-56 from the four CM values; its reductions at 7, 19, 41, 233; the index primes of Z[j].
(2) P = x^4 - 36x^3 - 18x^2 - 116x + 233 rebuilt as the halving quartic of phi(0) = ellztopoint(E, L(E,1)) on 14a1;
    2 phi(i/sqrt14) = phi(0) from the newform's q-series; P's field = Weber's = Cox's.
(3) The arm law in the arm's own order Z[sqrt(-R)], R = 2(m^2 - 2): the form [m, 4, 2m] has order 4 for all odd m <= 401;
    prime powers 4v; squareful m (Pic(O) against the maximal order); ring class polynomials at m = 45, 59.
(4) Covariance: the harmonic flow quadruple against every class-orbit coordinate (binary-quartic invariant J);
    R_gamma on Heegner representatives of disc -56.
(5) The half-angle clock: E[8], zeta16, cos(gamma/2); GL2(Z/8); the order-16 arm at m = 81.
(6) Closures: E10 and Delta(2,3,7) against D4; the CKM operator 3x^2 - 14x + 3; Q(sqrt-462); the regulator span of L'(14a1, 0).
Frozen: e6bf40b1d4b18acd (checks/data/frozen_core_pred.txt).
Run: OMP_NUM_THREADS=1 python3 checks/bod79_core.py (a few minutes)."""
import collections, math
from fractions import Fraction as Fr
import cypari2
pari = cypari2.Pari(); pari.allocatemem(2*10**9)
G = lambda s: pari(s)
ok = []
def chk(name, cond, extra=''):
    ok.append(bool(cond)); print('(%d) %s: %s %s' % (len(ok), name, bool(cond), extra), flush=True)
G('ordq(f) = my(v = Vec(f), D = v[2]^2 - 4*v[1]*v[3], e = qfbred(Qfb(1, D % 2, (D % 2 - D)/4)), g = qfbred(f), k = 1); while(g != e, g = qfbred(g*f); k++); k')
G('default(realprecision, 100)')

# (1) H_-56
G('Hn = prod(i = 1, 4, my(f = [[1,0,14],[2,0,7],[3,2,5],[3,-2,5]][i], t = (-f[2] + sqrt(-56))/(2*f[1])); x - ellj(t)); Hr = Pol(apply(c -> round(real(c)), Vec(Hn)))')
red = {p: str(G('factormod(polclass(-56), %d)' % p)) for p in (7, 19, 41, 233)}
idx = [int(p) for p in G('factor(poldisc(polclass(-56)))[,1]') if int(p) > 2 and int(G('valuation(poldisc(polclass(-56)), %s) - valuation(nfdisc(polclass(-56)), %s)' % (p, p))) > 0]
chk('H_-56 = polclass(-56) is the product over the four CM values j(tau_C); mod 7 (x+1)^4, mod 19 irreducible (19 = [3,-2,5](-1,2)), mod 41 x(x+13)^2(x+38) (41 divides the index), mod 233 four roots',
    bool(G('Hr == polclass(-56)')) and red[7] == str(G('factormod((x+1)^4, 7)')) and [int(d) for d in G('[poldegree(f) | f <- factormod(polclass(-56), 19)[,1]]')] == [4],
    '| odd index primes of Z[j]: %s' % idx)
chk('the 41 reduction is the index artifact', red[41] == str(G('factormod(x*(x+13)^2*(x+38), 41)')) and 41 in idx and [int(d) for d in G('[poldegree(f) | f <- factormod(polclass(-56), 233)[,1]]')] == [1, 1, 1, 1])

# (2) P rebuilt
G('E = ellinit([1,0,1,4,-6]); L1 = lfun(E, 1); P0 = ellztopoint(E, L1); R0 = [round(P0[1]), round(P0[2])]; b = [E.b2, E.b4, E.b6, E.b8]')
G('Q0 = x^4 - b[2]*x^2 - 2*b[3]*x - b[4] - R0[1]*(4*x^3 + b[1]*x^2 + 2*b[2]*x + b[3])')
G('an = ellan(E, 400); z = sum(n = 1, 400, an[n]/n*exp(-2*Pi*n/sqrt(14))); PF = ellztopoint(E, z)')
chk('P is the halving quartic of phi(0) = (9, -33) = ellztopoint(E, L(E,1)), L(E,1)/Omega = 1/6; x(phi(i/sqrt14)) is its root and 2 phi(F) = phi(0)',
    G('R0') == G('[9, -33]') and bool(G('Q0 == x^4 - 36*x^3 - 18*x^2 - 116*x + 233')) and G('bestappr(L1/E.omega[1], 1000)') == G('1/6')
    and float(G('abs(subst(Q0, x, PF[1]))')) < 1e-80 and float(G('my(T = elladd(E, PF, PF)); abs(T[1] - 9) + abs(T[2] + 33)')) < 1e-80)
chk("P's field is Weber's unit field and Cox's field; disc P = -2^22*7^7, field disc -2^6*7: no odd index prime but 7",
    bool(G('nfisisom(Q0, x^4 - 2*x^3 + x^2 - 2*x + 1) != 0 && nfisisom(Q0, x^4 + 2*x^2 - 7) != 0')) and G('poldisc(Q0)') == G('-2^22*7^7') and G('nfdisc(Q0)') == G('-2^6*7'))

# (3) arm law in Pic(Z[sqrt(-R)])
bad, badpp, sq = [], [], {}
for m in range(3, 402, 2):
    if int(G('ordq(Qfb(%d, 4, %d))' % (m, 2*m))) != 4: bad.append(m)
    fac = [(int(a), int(e)) for a, e in zip(G('factor(%d)[,1]' % m), G('factor(%d)[,2]' % m))]
    if len(fac) == 1 and int(G('ordq(Qfb(%d, 4, %d))' % (fac[0][0], 2*m*m//fac[0][0]))) != 4*fac[0][1]: badpp.append(m)
    if not int(G('issquarefree(%d)' % (m*m - 2))) and m in (39, 45, 59):
        D0 = int(G('coredisc(%d)' % (-8*(m*m - 2))))
        sq[m] = [(l, int(G('ordq(qfbprimeform(%d, %d))' % (D0, l))), int(G('ordq(Qfb(%d, 4, %d))' % (l, 2*m*m//l)))) for l, e in fac]
chk('arm law: the form [m, 4, 2m] (the ideal (m, 2 + sqrt(-R))) has order exactly 4 in Pic(Z[sqrt(-2(m^2-2))]) for all 200 odd m in [3, 401], and [l, 4, 2m^2/l] has order 4v for every prime power m = l^v',
    bad == [] and badpp == [])
chk('squareful m: in Pic(O) the arm has order 4 while single primes do not follow 4v (m = 45: ord[p3] = ord[p5] = 36 in Pic(O), 4 and 4 in O_K); the gcd slogan has no object',
    sq[45] == [(3, 4, 36), (5, 4, 36)] and sq[59] == [(59, 4, 4)], '| (l, ord in O_K, ord in Pic(O)): %s' % sq)
deg45 = {l: sorted(set(int(d) for d in G('[poldegree(f) | f <- factormod(polclass(-16184), %d)[,1]]' % l))) for l in (3, 5)}
deg59 = sorted(set(int(d) for d in G('[poldegree(f) | f <- factormod(polclass(-27832), 59)[,1]]')))
chk('ring class polynomials: H_-16184 (m = 45, conductor 17) has all factors of degree 36 mod 3 and mod 5; H_-27832 (m = 59, conductor 7) degree 4 mod 59', deg45 == {3: [36], 5: [36]} and deg59 == [4])

# (4) covariance
G('Jq(f) = my(v = Vec(f), a, b, c, d, e); if(#v < 5, v = concat(vector(5 - #v), v)); [a, b, c, d, e] = v; 72*a*c*e + 9*b*c*d - 27*a*d^2 - 27*e*b^2 - 2*c^3')
G('Iq(f) = my(v = Vec(f), a, b, c, d, e); if(#v < 5, v = concat(vector(5 - #v), v)); [a, b, c, d, e] = v; 12*a*e - 3*b*d + c^2')
jv = {name: G('my(f = %s, I0 = Iq(f), J0 = Jq(f)); [J0 == 0, 6912*I0^3/(4*I0^3 - J0^2)]' % pol) for name, pol in
      (('flow', '(x - 3/2)*(x + 3/7)*(x^2 + 9/14)'), ('P', 'x^4 - 36*x^3 - 18*x^2 - 116*x + 233'), ('Weber', 'x^4 - 2*x^3 + x^2 - 2*x + 1'), ('Cox', 'x^4 + 2*x^2 - 7'), ('H', 'polclass(-56)'))}
chk('the flow quadruple is harmonic (J = 0, j = 1728) and no class-orbit coordinate is (P: j = 432/7, Weber: -4/7, Cox: 8000/7, H_-56: J != 0): no Mobius map realizes the class rotation',
    int(jv['flow'][0]) == 1 and G('%s' % jv['flow'][1]) == 1728 and all(int(jv[k][0]) == 0 for k in ('P', 'Weber', 'Cox', 'H'))
    and (jv['P'][1], jv['Weber'][1], jv['Cox'][1]) == (G('432/7'), G('-4/7'), G('8000/7')))
def rg(a, b, c):
    A, B, C = 4*a + 28*b + 196*c, -4*a - 10*b + 56*c, a - 2*b + 4*c
    g = math.gcd(math.gcd(A, B), C); return (B*B - 4*A*C)//(g*g)
imgs = {'[1,0,14]': [rg(14, 0, 1), rg(14, -168, 505), rg(14, -140, 351), rg(14, -112, 225)], '[2,0,7]': [rg(126, -140, 39), rg(126, -112, 25), rg(126, 112, 25)]}
chk('R_gamma = [[2,1],[-14,2]] (det 18) fixes F but sends different representatives of one class to different discriminants: it is not a map of X0(14) and does not act on the class orbit',
    imgs['[1,0,14]'][0] == -56 and len(set(imgs['[1,0,14]'])) > 1 and len(set(imgs['[2,0,7]'])) > 1 and all(G('qfbred(Qfb(%s)) == qfbred(Qfb(1,0,14))' % f) for f in ('14,-168,505', '14,-140,351', '14,-112,225')), '| %s' % imgs)

# (5) the half-angle clock
full = [p for p in (int(x) for x in G('primes([3, 400000])')) if p != 7 and (lambda g: len(g) == 2 and int(g[1]) % 8 == 0)(G('ellgroup(E, %d)' % p))]
m16 = collections.Counter(p % 16 for p in full); hq = collections.Counter(int(G('#polrootsmod(36*x^4 - 36*x^2 + 7, %d)' % p)) for p in full)
chk('E[8]: %d primes < 4e5 with E[8] in E(F_p), residues mod 16 %s, so zeta16 is not in Q(E[8]); 36x^4 - 36x^2 + 7 (cos and sin of gamma/2, Galois D4) has %s roots there, so neither half-angle is in Q(E[8])' % (len(full), dict(m16), dict(hq)),
    len(full) == 118 and m16[9] > 0 and hq[0] > 0 and str(G('polgalois(36*x^4 - 36*x^2 + 7)[4]')) == 'D(4)')
def maxorder(n):
    best = 1
    for a in range(n):
        for b2 in range(n):
            for c in range(n):
                for d in range(n):
                    if (a*d - b2*c) % 2 == 0: continue
                    k, X = 1, (a, b2, c, d)
                    while X != (1, 0, 0, 1):
                        X = ((X[0]*a + X[1]*c) % n, (X[0]*b2 + X[1]*d) % n, (X[2]*a + X[3]*c) % n, (X[2]*b2 + X[3]*d) % n); k += 1
                    best = max(best, k)
    return best
mo = maxorder(8)
D81 = -8*(81*81 - 2)
sp = collections.Counter(p % 16 for p in (int(x) for x in G('[p | p <- primes([3, 3000000]), kronecker(%d, p) == 1 && qfbred(qfbprimeform(%d, p)) == qfbred(Qfb(1, 0, 13118))]' % (D81, D81))))
chk('GL2(Z/8) has maximal element order %d (no order 16); at m = 81 the arm prime has order 16 in Cl(-52472) = Z/48 x Z/2, yet the primes splitting completely in its class field fall in %s mod 16: zeta16 (even i) is outside; the two clocks are disjoint' % (mo, sorted(sp)),
    mo == 12 and int(G('ordq(Qfb(3, 4, 2*81^2/3))')) == 16 and G('quadclassunit(%d).cyc' % D81) == G('[48, 2]') and sp[7] > 0 and sp[9] > 0)

# (6) closures
D4 = [(r, s) for r in range(4) for s in range(2)]
mul = lambda a, b: ((a[0] + (b[0] if a[1] == 0 else -b[0])) % 4, (a[1] + b[1]) % 2)
def order(a):
    k, x = 1, a
    while x != (0, 0): x, k = mul(x, a), k + 1
    return k
inv = [a for a in D4 if order(a) <= 2]
chk('E10 and Delta(2,3,7) against the class D4: no two distinct involutions of D4 have (ab)^3 = 1, so every homomorphism W(E10) -> D4 has image of order <= 2; Delta(2,3,7) is perfect (relation matrix Smith form [1, 1]); neither carries the order-4 class rotation',
    not any(order(mul(a, b)) in (1, 3) for a in inv for b in inv if a != b) and G('matsnf([2, 0, 7; 0, 3, 7])') == G('[1, 1]'))
chk('CKM: lambda = (7 - 2 sqrt10)/3 is p3bar/p3 in Q(sqrt10) (Cl = Z/2, p3 non-principal, N(7 + 2 sqrt10) = 9); 7 is inert in Q(sqrt10), so no matrix upper-triangular mod 7 with det prime to 7 has this eigenvalue ratio; sqrt10 is ramified at 5, so it lies in no Q(E[2^k]) of 14a1 and in no genus field of -56, -132, -1848; |lambda| != 1 excludes Frobenius ratios',
    G('quadclassunit(40).cyc') == G('[2]') and int(G('kronecker(40, 3)')) == 1 and not G('qfbred(qfbprimeform(40, 3)) == qfbred(Qfb(1, 0, -10))') and int(G('kronecker(40, 7)')) == -1
    and bool(G('polisirreducible(Mod(1,7)*(x^2 + 1))')) and int(G('valuation(40, 5)')) == 1)
chk("Q(sqrt-462): [14x^2 + 33y^2] = [p2 p7] = [p3 p11], of order 2 (the ideal (sqrt-462) is principal); the b-channel (8, -231) is +1 on p2, p7 (quark primes) and -1 on p3, p11 (lepton primes)",
    G('qfbred(Qfb(14,0,33)) == qfbred(qfbprimeform(-1848, 2)*qfbprimeform(-1848, 7)) && qfbred(Qfb(14,0,33)) == qfbred(qfbprimeform(-1848, 3)*qfbprimeform(-1848, 11))')
    and [int(G(s)) for s in ('kronecker(-231, 2)', 'kronecker(8, 7)', 'kronecker(8, 3)', 'kronecker(8, 11)')] == [1, 1, -1, -1])
rel = {}
for prec in (60, 100):
    G('default(realprecision, %d)' % prec)
    G('Lp = lfun(ellinit([1,0,1,4,-6]), 0, 1); V = [Lp, log(sqrt(8) + sqrt(7)), log(1 + sqrt(2)), log((3 + sqrt(7))/sqrt(2)), log(2), log(3), log(7), Pi]')
    rel[prec] = [int(c) for c in G('lindep(V)')]
chk("regulator span: L'(14a1, 0) has no integer relation of small height with a, b, c, ln 2, ln 3, ln 7, pi (the relations lindep returns at 60 and 100 digits differ and have huge coefficients)",
    rel[60] != rel[100] and max(abs(c) for c in rel[100]) > 10**10, '| max coefficient at 100 digits %d' % max(abs(c) for c in rel[100]))
print('%d/%d checks pass' % (sum(ok), len(ok)))
