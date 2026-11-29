#!/usr/bin/env python3
"""BOD.47: the observer is a torsion point. Rechecks the 11-29 consolidation ("holographic view") with PARI at 60 digits:
(1) on E = 14a1, phi(F) for F = i/sqrt14 has order 12 and 2 phi(F) = phi(0) = 5P (P = (9, 23)); cusp images 1/7 -> 3P, 1/2 -> 2P;
(2) the quartic of x(F) (BOD.02) is the halving polynomial of the point with x = 9, its coefficients come from (b2, b4, b6, b8);
(3) torsion over Q, K, G, H and L(E/K, 1), L(E/G, 1);
(4) frozen test (hash efb4d80d7be4b773) of the attachment's general law at (2, 5, 23), N = 46: it fails, x(F) = 4 + 4 sqrt2 on 46a1;
(5) the classes of small primes in Cl(Q(sqrt-14)): 79 is not of the class of p3."""
import cypari2
pari = cypari2.Pari(); pari.allocatemem(2 * 10**9); pari.set_real_precision(60)
G = lambda s: pari(s)
ok = []
def check(name, cond):
    ok.append(bool(cond)); print('  [%s] %s' % ('ok' if cond else 'FAIL', name))
G('lat = 0; inlat(E, z) = my(l = E.omega, M = matsolve([real(l[1]), real(l[2]); imag(l[1]), imag(l[2])], [real(z); imag(z)])); vecmax(abs(M - round(M)))')
G('zof(E, an, t) = my(q = exp(2*Pi*I*t)); sum(n = 1, #an, an[n]/n * q^n)')
G('ordz(E, z) = my(o = 0); for (k = 1, 48, if (inlat(E, k*z) < 1e-40, o = k; break)); o')
G('E = ellinit([1,0,1,4,-6]); an = ellan(E, 1500); zF = zof(E, an, I/sqrt(14)); PF = ellztopoint(E, zF); z0 = lfun(E, 1)')
check('E(Q)_tors = Z/6 = <(9, 23)>, L(E, 1)/Omega = 1/6', G('elltors(E)') == G('[6, [6], [[9, 23]]]') and G('bestappr(z0/E.omega[1], 100)') == G('1/6'))
check('phi(F) has order 12 and 2 phi(F) = phi(0) = 5P = (9, -33)', int(G('ordz(E, zF)')) == 12 and G('inlat(E, 2*zF - z0) < 1e-40') == 1
      and G('round(real(ellztopoint(E, z0)))') == G('[9, -33]'))
G('W2 = [2,1;14,8]; W7 = [7,3;14,7]; mob(M, t) = (M[1,1]*t + M[1,2])/(M[2,1]*t + M[2,2])')
c17 = G('round(real(ellztopoint(E, zof(E, an, mob(W2, -4/7 + I/10)) - zof(E, an, -4/7 + I/10))))')
c12 = G('round(real(ellztopoint(E, zof(E, an, mob(W7, -1/2 + I/10)) + zof(E, an, -1/2 + I/10))))')
check('cusp images: 1/7 -> 3P = (1, -1), 1/2 -> 2P = (2, 2) (w2 = translation by 3P, eps2 = +1; w7: Q -> 2P - Q, eps7 = -1)', c17 == G('[1, -1]') and c12 == G('[2, 2]'))
q4 = G('algdep(real(PF[1]), 4)')
hq = G('my(b = [E.b2, E.b4, E.b6, E.b8], xR = 9); x^4 - 4*xR*x^3 - (b[2] + b[1]*xR)*x^2 - (2*b[3] + 2*b[2]*xR)*x - (b[4] + b[3]*xR)')
check('the quartic of x(F) is the halving polynomial of x = 9: x^4 - 36x^3 - 18x^2 - 116x + 233 from (b2, b4, b6, b8) = (1, 9, -23, -26)', q4 == hq == G('x^4 - 36*x^3 - 18*x^2 - 116*x + 233'))
check('depressed: 7w^4 = 2(9w^2 + 8w + 2) at w = (x - 9)/14; x(F) = 9 + 7 sqrt2 + (6 + 5 sqrt2) sqrt(2 sqrt2 - 1)',
      G('subst(%s, x, 14*w + 9)/5488' % q4) == G('7*w^4 - 18*w^2 - 16*w - 4') and float(G('abs(PF[1] - (9 + 7*sqrt(2) + (6 + 5*sqrt(2))*sqrt(2*sqrt(2) - 1)))')) < 1e-50)
G('K = nfinit(t^2 + 14); Gf = nfinit(polredabs(polcompositum(t^2 - 2, t^2 + 7)[1])); H14 = nfinit(polredabs(bnrclassfield(bnfinit(t^2 + 14), , 2)))')
tw = [G('elltors(ellinit([1,0,1,4,-6], %s))[2]' % f) for f in ('K', 'Gf', 'H14')]
check('torsion over K, G, H: Z/6, Z/6 x Z/2, Z/12 x Z/2', [list(map(int, v)) for v in tw] == [[6], [6, 2], [12, 2]])
LK = float(G('lfun(E,1) * lfun(ellinit(elltwist(E, -56)), 1)')); LG = float(G('lfun(E,1) * prod(j = 1, 3, lfun(ellinit(elltwist(E, [8, -7, -56][j])), 1))'))
check('L(E/K, 1) = 0.2339650707, L(E/G, 1) = 0.4926568890', abs(LK - 0.2339650707) < 1e-9 and abs(LG - 0.4926568890) < 1e-9)
# (4) the frozen test at N = 46
G('E46 = ellinit([1,-1,0,-10,-12]); a46 = ellan(E46, 900); zF46 = zof(E46, a46, I/sqrt(46)); z046 = lfun(E46, 1)')
check('46a1: conductor 46, rank 0, root number +1, torsion Z/2; Cl(Q(sqrt-46)) = Z/4', int(G('ellglobalred(E46)[1]')) == 46 and int(G('ellanalyticrank(E46)[1]')) == 0
      and int(G('ellrootno(E46)')) == 1 and G('quadclassunit(-184).cyc') == G('[4]'))
check('G2 holds at N = 46: 2 phi(F) = phi(0) = (4, -2), phi(F) of order 4', G('inlat(E46, 2*zF46 - z046) < 1e-40') == 1 and int(G('ordz(E46, zF46)')) == 4)
q46 = G('algdep(real(ellztopoint(E46, zF46)[1]), 4)')
check('G1 fails at N = 46: x(F) = 4 + 4 sqrt2 (x^2 - 8x - 16), not 23w^4 = 2(25w^2 + 8w + 2)', q46 == G('x^2 - 8*x - 16'))
# (5) classes in Cl(K)
cls = G('my(K = bnfinit(y^2 + 14), v = List()); forprime(p = 2, 100, my(d = idealprimedec(K, p)); for (j = 1, #d, my(c = bnfisprincipal(K, d[j], 0)[1]); if (c % 2 == 1, listput(v, p); break))); Vec(v)')
c79 = G('my(K = bnfinit(y^2 + 14)); bnfisprincipal(K, idealprimedec(K, 79)[1], 0)[1]')
check('primes in the classes of order 4 below 100: 3, 5, 13, 19, 59, 61, 83; 79 lies in the class of order 2', cls == G('[3, 5, 13, 19, 59, 61, 83]') and int(c79) % 4 == 2)

# (6) the channel values of BOD.31 recomputed (frozen 97fbbab2991cb802, 175bc8c5d328cc52), plus 42a1 over the same K
import tempfile, os
GPLIB = r"""cls(K, id) = bnfisprincipal(K, id, 0)[1];
chiv(K, k, id) = exp(2*Pi*I*k*cls(K, id)/4);
locpol(E, K, D, k, p) =
{
  my(kr = kronecker(D, p), a = ellap(E, p), bad = (ellglobalred(E)[1] % p == 0), d, c, cb);
  if (kr == 1,
    d = idealprimedec(K, p); c = chiv(K, k, d[1]); cb = chiv(K, k, d[2]);
    if (bad, return ((1 - a*c*'X)*(1 - a*cb*'X)), return ((1 - a*c*'X + p*c^2*'X^2)*(1 - a*cb*'X + p*cb^2*'X^2))));
  if (kr == -1, if (bad, return (1 - a^2*'X^2), return ((1 - a*'X + p*'X^2)*(1 + a*'X + p*'X^2))));
  c = chiv(K, k, idealprimedec(K, p)[1]);
  if (bad, return (1 - a*c*'X), error("good reduction at a ramified prime not handled"));
}
mkL(E, K, D, k, cond) =
{
  my(nb = lfuncost(lfuncreate([n -> 0, 0, [0,0,1,1], 2, cond, 1]), [1, 0, 0])[1] + 10, an, best = [0, 1e9], L, fe);
  an = real(direuler(p = 2, nb, 1/subst(locpol(E, K, D, k, p), 'X, X)));
  foreach([1, -1], rn, L = lfuncreate([an, 0, [0,0,1,1], 2, cond, rn]); fe = lfuncheckfeq(L); if (fe < best[2], best = [rn, fe]));
  [lfun(lfuncreate([an, 0, [0,0,1,1], 2, cond, best[1]]), 1), best, nb];
}
"""
fn = os.path.join(tempfile.mkdtemp(), 'channels.gp'); open(fn, 'w').write(GPLIB); G('read("%s")' % fn)
def channels(coeffs, D, pol, cond):
    G('Ec = ellinit(%s); Kc = bnfinit(%s, 1)' % (coeffs, pol))
    v = [G('mkL(Ec, Kc, %d, %d, %d)' % (D, k, cond)) for k in (0, 2, 1)]
    return [x[0] for x in v], [int(x[1][0]) for x in v]
for name, args, want in (('14a1 over Q(sqrt-14)', ('[1,0,1,4,-6]', -56, 'y^2 + 14', 56**2 * 14), '[1, 9, 9]'),
                         ('46a1 over Q(sqrt-46)', ('[1,-1,0,-10,-12]', -184, 'y^2 + 46', 184**2 * 46), '[9, 1, 5]'),
                         ('42a1 over Q(sqrt-14)', ('[1,1,1,-4,5]', -56, 'y^2 + 14', 56**2 * 126), '[1, 4, 1]')):
    vals, rns = channels(*args)
    m = min(vals, key=lambda t: float(t))
    ratio = G('[%s]' % ', '.join('bestappr(%s/%s, 1000)' % (x, m) for x in vals))
    check('%s: root numbers +1, chi0 : chi2 : chi4 = %s' % (name, ratio), rns == [1, 1, 1] and ratio == G(want))
print('%d/%d checks pass' % (sum(ok), len(ok)))
