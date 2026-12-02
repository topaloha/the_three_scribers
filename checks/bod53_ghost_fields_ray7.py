#!/usr/bin/env python3
"""BOD.53: where the second ghost becomes a point; the flavour corner against the ghost; Rogers-Selberg by the characters of the
ray class group of conductor p7.
(1) Over L = H(sqrt7) = H(i) = H(e^c) = H(e^a): E(L)_tors = Z/12 x Z/2, rank 2 from the wall points P_c in E(Q(sqrt7)) and
    P_a in E(Q(sqrt14)), both Kummer-trivial; after 2-saturation the Kummer image has rank 3 and contains neither ghost.
    The rho-part has analytic rank 0: L(E x chi28 x rho, 1) = L(E x rho, 1) = 2.1056856366... (equal values, different
    L-functions). Torsion over the x-fields of the halves of (e_i, 0), over the full field of such a half (degree 32) and over
    H(sqrt-3) does not see pi either; over H(sqrt pi) it does.
    Gal(H/Q) fixes both ghost classes modulo the visible image.
(2) The flavour corner: phi(P7) has order 6 in E(Q(sqrt-7)), Kummer class [(1 + sqrt-7)/2] = [-zbar] with z = pi^2 =
    (-1 + sqrt-7)/2; [z] and [-2] are not in the Kummer image of E(Q(sqrt-7)).
(3) Cl_{p7}(Q(sqrt-14)) = Z/12; the ray classes of (1), (2), (3) carry log|eta_{7,a}(F)|; L'(0, chi) = -2 sum_c chi(c) log|g(c)|
    for every primitive chi; quartic block = log u(F) (Euler factor 2), genus block (b) = 0, cubic block = heptagon units,
    genus x cubic = sextic units of conductor 56, quartic x cubic = new (rho x lambda). Q(sqrt-21) at p7: the c-block is 0.
(4) Null test of the equal central values over nine curves.
Frozen 1eced9ff7ecd846d before computing. About six minutes (most of it the degree-32 field of a flavour half)."""
import cypari2, itertools
pari = cypari2.Pari(); pari.allocatemem(5 * 10**9); pari.set_real_precision(60)
G = lambda s: pari(s)
ok = []
def check(name, cond):
    ok.append(bool(cond)); print('  [%s] %s' % ('ok' if cond else 'FAIL', name), flush=True)

print('(1) the fields of the ghosts')
G('Hpol = t^8 + 4*t^6 + t^4 - 6*t^2 + 4; Hf = nfinit(Hpol)')
G('M(a) = Mod(a, Hpol)')
G('pis = apply(M, nfroots(Hf, x^4 + x^2 + 2)); e12 = apply(M, nfroots(Hf, x^2 + 13*x + 128))')
G('hp(tv) = (x^2 - 128)^2 - 4*lift(tv)*x*(x^2 + 13*x + 128)')
G('dq(i) = my(ff = nffactor(Hf, hp(e12[i]))[1,1]); polcoef(ff,1)^2 - 4*polcoef(ff,0)*polcoef(ff,2)')
G('mkL(d) = my(rel = rnfequation(Hf, x^2 - d, 1), red = polredbest(rel[1], 1), tl = subst(lift(rel[2]), x, lift(red[2]))); [subst(red[1], x, w), subst(tl, x, w)]')
G('kumL(Lf, Lpol, R) = if (#R == 1, Mod(1, Lpol), my(xx = Mod(nfbasistoalg(Lf, R[1]), Lpol)); if (xx == 0, Mod(128, Lpol), xx))')
G('sqF(Lf, a) = #nfroots(Lf, x^2 - lift(a)) > 0')
G('allpts(EE, tt) = my(T = List()); for (i = 0, tt[2][1]-1, for (j = 0, if (#tt[2] > 1, tt[2][2]-1, 0), listput(T, elladd(EE, ellmul(EE, tt[3][1], i), if (#tt[2] > 1, ellmul(EE, tt[3][2], j), [0]))))); Vec(T)')
res = {}
for name, d in (('H(sqrt7)', '7'), ('H(sqrt d1)', 'lift(M(dq(1)))'), ('H(sqrt d2)', 'lift(M(dq(2)))'), ('H(sqrt-3)', '-3'), ('H(sqrt pi)', 'lift(pis[1])')):
    G('LL = mkL(%s); Lpol = LL[1]; Lf = nfinit(Lpol); toL(a) = Mod(subst(lift(a), t, LL[2]), Lpol)' % d)
    G('EuL = ellinit([0,13,0,128,0], Lf); tl = elltors(EuL); TL = allpts(EuL, tl); piL = toL(pis[1])')
    res[name] = (list(map(int, G('tl[2]'))), int(G('#select(R -> sqF(Lf, piL * kumL(Lf, Lpol, R)), TL)')))
    print('     %-11s E(L)_tors = %s, torsion points with pi * delta a square: %d' % (name, res[name][0], res[name][1]), flush=True)
check('the halves of (e_i, 0) need a quadratic extension of H (discriminant of norm 2^44 7^12); torsion over H(sqrt7), H(sqrt d1), H(sqrt d2) is Z/12 x Z/2, over H(sqrt-3) Z/12 x Z/6, and no torsion point has Kummer class pi there; over H(sqrt pi) six do',
      int(G('poldegree(nffactor(Hf, hp(e12[1]))[1,1]) == 2 && poldegree(nffactor(Hf, hp(e12[2]))[1,1]) == 2'))
      and G('factor(abs(nfeltnorm(Hf, dq(1))))') == G('[2, 44; 7, 12]') and G('factor(abs(nfeltnorm(Hf, dq(2))))') == G('[2, 44; 7, 12]')
      and all(res[n] == ([12, 2], 0) for n in ('H(sqrt7)', 'H(sqrt d1)', 'H(sqrt d2)')) and res['H(sqrt-3)'] == ([12, 6], 0) and res['H(sqrt pi)'] == ([12, 2], 6))
G('sqH0(a) = #nfroots(Hf, x^2 - lift(a)) > 0')
G('s7H = M(nfroots(Hf, x^2 + 7)[1]); d1 = lift(e12[1]*(e12[1] - e12[2]))')
G('LL = mkL(d1); L2pol = LL[1]; L2 = nfinit(L2pol); toL2(a) = Mod(subst(lift(a), t, LL[2]), L2pol)')
G('sq2 = Mod(nfroots(L2, x^2 - lift(toL2(M(d1))))[1], L2pol); xR = toL2(e12[1]) + sq2; fy = xR*(xR - toL2(e12[1]))*(xR - toL2(e12[2]))')
G('rel4 = rnfequation(L2, x^2 - lift(fy), 1); red4 = polredbest(rel4[1], 1); wl = subst(lift(rel4[2]), x, lift(red4[2])); L4pol = subst(red4[1], x, v); wl = subst(wl, x, v); L4 = nfinit(L4pol)')
G('toL4(a) = Mod(subst(lift(toL2(a)), w, wl), L4pol)')
G('E4 = ellinit([0,13,0,128,0], L4); t4 = elltors(E4); T4 = allpts(E4, t4); piL4 = toL4(pis[1]); coinL4 = toL4(M(1 + nfroots(Hf, x^2 - 2)[1]))')
check('the field of a half R of the flavour 2-torsion point (e1, 0): [e1] = [-1] in H, x(R) = e1 + sqrt(e1(e1 - e2)) with e1(e1 - e2) = sqrt-7 mod H*^2 (x-field H((-7)^{1/4})), y(R) needs one more square root (degree 32 over Q); E(H(R))_tors = Z/12 x Z/4 and no torsion point there has Kummer class pi or the coin',
      int(G('sqH0(-e12[1]) && !sqH0(e12[1]) && sqH0(M(d1)*s7H)')) and not int(G('#nfroots(L2, x^2 - lift(fy)) > 0'))
      and int(G('poldegree(L4pol)')) == 32 and G('t4[2]') == G('[12, 4]')
      and int(G('#select(R -> sqF(L4, piL4 * kumL(L4, L4pol, R)), T4)')) == 0 and int(G('#select(R -> sqF(L4, coinL4 * kumL(L4, L4pol, R)), T4)')) == 0)
G('LL = mkL(7); Lpol = LL[1]; Lf = nfinit(Lpol); toL(a) = Mod(subst(lift(a), t, LL[2]), Lpol)')
G('EuL = ellinit([0,13,0,128,0], Lf); tl = elltors(EuL); TL = allpts(EuL, tl)')
G('piL = toL(pis[1]); coinL = toL(M(1 + nfroots(Hf, x^2 - 2)[1]))')
G('s7 = Mod(nfroots(Lf, x^2 - 7)[1], Lpol); s14 = Mod(nfroots(Lf, x^2 - 14)[1], Lpol)')
G('Pc = [Mod(64/9, Lpol), (21952/27)/(7*s7)]; Pa = [Mod(3200/9, Lpol), (9658880/27)/(14*s14)]')
check('the wall points: E(Q(sqrt7)) and E(Q(sqrt14)) have rank 1 with generators of u = 64/9 and u = 3200/9 (u-model); as L-points both have square Kummer class (P_c, P_a in psi E\'(L))',
      G('ellheegner(ellinit([0, 91, 0, 6272, 0]))') == G('[448/9, 21952/27]') and G('ellheegner(ellinit([0, 182, 0, 25088, 0]))') == G('[44800/9, 9658880/27]')
      and int(G('ellisoncurve(EuL, Pc) && ellisoncurve(EuL, Pa) && sqF(Lf, Pc[1]) && sqF(Lf, Pa[1])')))
G('gens = [Pc, Pa]; nh = 0')
for it in range(6):
    found = G('my(f = 0); for (a = 0, 1, for (b = 0, 1, if (a + b && !f, for (k = 1, #TL, my(P = elladd(EuL, elladd(EuL, ellmul(EuL, gens[1], a), ellmul(EuL, gens[2], b)), TL[k]), R); if (ellisdivisible(EuL, P, 2, &R), f = [a, b, k, R]; break))))); f')
    if found == 0: break
    G('ff = %s; if (ff[1] == 1, gens[1] = ff[4], gens[2] = ff[4]); nh++' % found)
G('cls = [kumL(Lf, Lpol, gens[1]), kumL(Lf, Lpol, gens[2]), kumL(Lf, Lpol, tl[3][1]), kumL(Lf, Lpol, tl[3][2])]')
inimg = lambda tgt: [e for e in itertools.product((0, 1), repeat=4) if int(G('sqF(Lf, (%s) * cls[1]^%d * cls[2]^%d * cls[3]^%d * cls[4]^%d)' % ((tgt,) + e)))]
rank3 = [e for e in itertools.product((0, 1), repeat=4) if any(e) and int(G('sqF(Lf, cls[1]^%d * cls[2]^%d * cls[3]^%d * cls[4]^%d)' % e))] == [(0, 0, 0, 1)]
check('2-saturation of <P_c, P_a> + E(L)_tors takes %d halvings; the Kummer image of E(L) has rank 3 and contains neither pi, nor the coin 1 + sqrt2, nor their product: over H(sqrt7) both ghosts stay ghosts' % int(G('nh')),
      int(G('nh')) == 3 and rank3 and inimg('piL') == [] and inimg('coinL') == [] and inimg('piL*coinL') == [])
pari.set_real_precision(38)
G('E = ellinit([1,0,1,4,-6]); Lp = t^4 - 2*t^3 + t^2 - 2*t + 1; nfLp = nfinit(Lp)')
G('rhoL(e) = my(E1 = ellinit(e)); lfundiv(lfuncreate(ellinit(E1[1..5], nfLp)), lfunmul(lfuncreate(E1), lfuncreate(ellinit(elltwist(E1, 8)))))')
G('L0 = rhoL(E[1..5]); L7 = rhoL(elltwist(E, 28))')
G('v1 = [lfun(L0, 1), lfun(L7, 1)]; v2 = [lfun(L0, 2), lfun(L7, 2)]')
print('     L(E x rho, s), L(E x chi28 x rho, s) at s = 1:', G('v1'), ' at s = 2:', G('v2'), flush=True)
check('E over H(sqrt7): L(E x chi28), L(E x chi56) vanish to order 1 (the walls c, a), L(E x chi-4), L(E x chi-8) do not, and L(E x chi28 x rho, 1) = L(E x rho, 1) = 2.10568563669... != 0 although the L-functions differ (s = 2: 1.0656 vs 1.3524; conductors 43904, 351232): rank E(H(sqrt7)) = 2 analytically',
      [int(G('ellanalyticrank(ellinit(elltwist(E, %d)))[1]' % d)) for d in (28, 56, -4, -8)] == [1, 1, 0, 0]
      and float(G('abs(v1[1] - v1[2])')) < 1e-30 and abs(float(G('v1[1]')) - 2.1056856366903) < 1e-12 and float(G('abs(v2[1] - v2[2])')) > 0.2
      and G('[L0[5], L7[5]]') == G('[43904, 351232]') and int(G('lfunan(L0, 300) != lfunan(L7, 300)')))
pari.set_real_precision(60)
G('EuH = ellinit([0,13,0,128,0], Hf); th = elltors(EuH)')
G('kumH(R) = if (#R == 1, M(1), my(xx = M(nfbasistoalg(Hf, R[1]))); if (xx == 0, M(128), xx))')
G('vis = [kumH(th[3][1]), kumH(th[3][2])]; pi1 = pis[1]; coin = M(1 + nfroots(Hf, x^2 - 2)[1])')
G('sqH(a) = #nfroots(Hf, x^2 - lift(a)) > 0')
G('isvis(a) = my(f = 0); for (i = 0, 1, for (j = 0, 1, if (sqH(a * vis[1]^i * vis[2]^j), f = 1))); f')
G('aut = nfgaloisconj(Hf)')
G('img(s, a) = M(subst(lift(a), t, s))')
check('Gal(H/Q) fixes both ghost classes modulo the visible image (all 8 automorphisms); [sqrt2] and [-1] are visible; the visible image has rank 2',
      int(G('#aut == 8 && vecmin(vector(8, k, isvis(img(aut[k], coin)/coin) && isvis(img(aut[k], pi1)/pi1))) == 1'))
      and int(G('isvis(M(nfroots(Hf, x^2 - 2)[1])) && isvis(M(-1)) && !sqH(vis[1]) && !sqH(vis[2]) && !sqH(vis[1]*vis[2])')))

print('(2) the flavour corner P7 = (1 + i/sqrt7)/4')
G('Kn = nfinit(y^2 + 7); an = ellan(E, 900); tau7 = (7 + I*sqrt(7))/28; zz = sum(n = 1, 900, an[n]/n * exp(2*Pi*I*tau7*n)); P7pt = ellztopoint(E, zz)')
G('E7K = ellinit(E[1..5], Kn); tK = elltors(E7K); TK = allpts(E7K, tK)')
G('emb7(a) = subst(lift(nfbasistoalg(Kn, a)), y, I*sqrt(7))')
G('k7 = 0; for (k = 1, #TK, if (#TK[k] == 2 && abs(emb7(TK[k][1]) - P7pt[1]) + abs(emb7(TK[k][2]) - P7pt[2]) < 1e-30, k7 = k)); Q7 = TK[k7]')
G('uq(R) = if (#R == 1, Mod(1, y^2+7), my(xx = 4*(Mod(nfbasistoalg(Kn, R[1]), y^2+7) - 1)); if (xx == 0, Mod(128, y^2+7), xx))')
G('sq7(a) = #nfroots(Kn, x^2 - lift(a)) > 0')
G('inK(a) = #select(R -> sq7(a * uq(R)), TK) > 0')
check('phi(P7) = (-(3 + sqrt-7)/2, 2 - sqrt-7) in E(Q(sqrt-7)) = Z/6 x Z/2 has order 6; u(phi(P7)) = -2(5 + sqrt-7) of norm 2^7, Kummer class [(1 + sqrt-7)/2] = [-zbar], zbar = (-1 - sqrt-7)/2',
      int(G('k7 > 0')) and G('tK[2]') == G('[6, 2]') and int(G('ellorder(E7K, Q7)')) == 6
      and G('lift(Mod(nfbasistoalg(Kn, Q7[1]), y^2+7))') == G('-3/2 - y/2') and G('lift(uq(Q7))') == G('-2*y - 10')
      and int(G('sq7(uq(Q7) * (1 + y)/2)')))
check('[z] = [pi^2] = [(-1 + sqrt-7)/2] and [-2] are not in the Kummer image of E(Q(sqrt-7)), [-zbar] and [2] are: the flavour corner is not [pi^2] even modulo visible classes; it is -pi-bar^2, which becomes [-1] (visible) over H',
      not int(G('inK(Mod((-1 + y)/2, y^2+7))')) and not int(G('inK(Mod(-2, y^2+7))')) and int(G('inK(Mod((1 + y)/2, y^2+7))')) and int(G('inK(Mod(2, y^2+7))'))
      and G('lift(pis[3]^2)') == G('lift(pis[4]^2)') and int(G('isvis(M(-1))')))

print('(3) Rogers-Selberg mod 7 by the characters of the ray class group of conductor p7')
G('K = bnfinit(y^2 + 14, 1); P7 = idealprimedec(K, 7)[1]; bnr = bnrinit(K, P7, 1)')
G('embK(a) = subst(lift(nfbasistoalg(K, a)), y, I*sqrt(14))')
G('reps = vector(12); reps[1] = idealhnf(K, 1); fnd = vector(12); fnd[1] = 1')
G('forprime(p = 2, 400, if (p == 7, next); my(dec = idealprimedec(K, p)); for (j = 1, #dec, my(c = bnrisprincipal(bnr, dec[j], 0)[1] % 12); if (!fnd[c+1], reps[c+1] = idealhnf(K, dec[j]); fnd[c+1] = 1)))')
G('''logg(c) = my(L = idealdiv(K, P7, c), w1 = embK(L[,1]), w2 = embK(L[,2]), rs, om, eta, D); if (imag(w1/w2) < 0, my(tmp = w1); w1 = w2; w2 = tmp; L = matconcat([L[,2], L[,1]])); rs = matsolve(L, [1, 0]~); om = [w1, w2]; eta = elleta(om); D = elleisnum(om, 4, 1)^3 - 27*elleisnum(om, 6, 1)^2; log(abs(exp(-(rs[1]*eta[1] + rs[2]*eta[2])/2) * ellsigma(om, 1))) + log(abs(D))/12''')
G('lg = vector(12, k, logg(reps[k]))')
G('S(k) = sum(c = 0, 11, exp(2*Pi*I*k*c/12) * lg[c+1])')
G('qF = exp(-2*Pi/sqrt(14))')
G('eta7(a) = qF^((7/2)*(sqr(a/7) - a/7 + 1/6)) * prod(n = 1, 400, if (n % 7 == a || n % 7 == 7 - a, 1 - qF^n, 1))')
G('clsa(a) = bnrisprincipal(bnr, idealhnf(K, a), 0)[1] % 12')
check('Cl_{p7}(Q(sqrt-14)) = Z/12 = Cl(K) x (O/p7)^x/+-1; the ray classes of (1), (2), (3) are 0, 4, 8 and log|g_{p7}((a))| = log|eta_{7,a}(F)| (Rogers-Selberg at F = i/sqrt14 is the trivial-class row)',
      G('bnr.cyc') == G('[12]') and int(G('vecmin(fnd)')) == 1 and G('[clsa(1), clsa(2), clsa(3)]') == G('[0, 4, 8]')
      and float(G('vecmax(vector(3, a, abs(lg[clsa(a)+1] - log(eta7(a)))))')) < 1e-50)
G('Ld = vector(11, k, lfun(lfuncreate([bnr, [k]]), 0, 1)); uFv = sqrt(2)/weber(I*sqrt(14), 1)^2')
prim = [1, 2, 4, 5, 7, 8, 10, 11]
check('one constant for all twelve characters: sum of the twelve log|g| = log 7 (zeta_K(0) log 7 = -2 log 7); L\'(0, chi) = -2 S(chi) for the 8 primitive characters of conductor p7; quartic: L\'(0, psi) = -S = 0.6329743... = -log u(F) (Euler factor 1 - psi(p7) = 2); genus: S = 0 exactly while L\'(0) = log(1 + sqrt2) = b (Euler factor 0: b is silent)',
      float(G('abs(S(0) - log(7))')) < 1e-50 and all(float(G('abs(Ld[%d] + 2*S(%d))' % (k, k))) < 1e-45 for k in prim)
      and float(G('abs(Ld[3] + S(3)) + abs(Ld[9] + S(9)) + abs(S(3) - log(uFv))')) < 1e-45
      and float(G('abs(S(6))')) < 1e-45 and float(G('abs(Ld[6] - log(1 + sqrt(2)))')) < 1e-45)
G('lam(j, a) = if (a % 7 == 0, 0, exp(2*Pi*I*j*znlog(Mod(a, 7), znprimroot(7))/3))')
G('Lp0e(chi, f) = -sum(a = 1, f - 1, chi(a) * log(abs(1 - exp(2*Pi*I*a/f))))/2')
G('L0o(chi, f) = -sum(a = 1, f, chi(a) * a)/f')
G('hept = Lp0e(a -> lam(1, a), 7) * L0o(a -> lam(1, a) * kronecker(-56, a), 56)')
G('sext = L0o(a -> lam(1, a) * kronecker(-7, a), 7) * Lp0e(a -> lam(1, a) * kronecker(8, a), 56)')
G('R(j) = sum(a = 1, 3, exp(2*Pi*I*j*clsa(a)/12) * log(eta7(a)))')
check('the blocks: chi_4 = lambda o N gives L\'(0, lambda) L(0, lambda chi_-56) (heptagon units of Q(cos 2pi/7)); chi_10 = genus x lambda gives L(0, lambda chi_-7) L\'(0, lambda chi_8) (sextic units, conductor 56); S(psi lambda) = S(psi-bar lambda) (S(1) = S(7)); the Rogers-Selberg orbit sums at F: sum_a log|eta_{7,a}| = (1/4) log 7 + (1/2) log u(F), and the cubic orbit sum = -(1/8)[2 L\'(0, rho x lambda) + heptagon + sextic]',
      float(G('abs(Ld[4] - hept) + abs(Ld[10] - sext) + abs(S(1) - S(7)) + abs(S(5) - S(11))')) < 1e-45
      and float(G('abs(R(0) - log(7)/4 - log(uFv)/2)')) < 1e-45 and float(G('abs(R(1) + (2*Ld[1] + Ld[4] + Ld[10])/8)')) < 1e-45)
G('K21 = bnfinit(y^2 + 21, 1); Q7 = idealprimedec(K21, 7)[1]; bnr21 = bnrinit(K21, Q7, 1); cyc21 = bnr21.cyc')
G('e21(a) = subst(lift(nfbasistoalg(K21, a)), y, I*sqrt(21))')
G('''logg21(c) = my(L = idealdiv(K21, Q7, c), w1 = e21(L[,1]), w2 = e21(L[,2]), rs, om, eta, D); if (imag(w1/w2) < 0, my(tmp = w1); w1 = w2; w2 = tmp; L = matconcat([L[,2], L[,1]])); rs = matsolve(L, [1, 0]~); om = [w1, w2]; eta = elleta(om); D = elleisnum(om, 4, 1)^3 - 27*elleisnum(om, 6, 1)^2; log(abs(exp(-(rs[1]*eta[1] + rs[2]*eta[2])/2) * ellsigma(om, 1))) + log(abs(D))/12''')
G('rp = Map(); mapput(rp, bnrisprincipal(bnr21, 1, 0), idealhnf(K21, 1)); forprime(p = 2, 600, if (p == 7, next); my(dec = idealprimedec(K21, p)); for (j = 1, #dec, my(c = bnrisprincipal(bnr21, dec[j], 0)); if (!mapisdefined(rp, c), mapput(rp, c, idealhnf(K21, dec[j]))))); RP = Mat(rp); lg21 = vector(12, i, logg21(RP[i, 2]))')
G('chiv(chi, v) = exp(2*Pi*I*sum(j = 1, #cyc21, chi[j]*v[j]/cyc21[j]))')
G('gen21 = List(); forvec(e = vector(#cyc21, i, [0, cyc21[i] - 1]), if (charorder(cyc21, e) == 2 && idealnorm(K21, bnrconductor(bnr21, e)[1]) == 1, listput(gen21, [real(sum(i = 1, 12, chiv(e, RP[i, 1]) * lg21[i])), lfun(lfuncreate([bnr21, e]), 0, 1)]))); gen21 = Vec(gen21)')
check('Q(sqrt-21) at conductor p7 (Cl_{p7} = Z/6 x Z/2): the genus block with L\'(0) = 2c/3 (the c-wall, partner chi_-3, chi_-3(7) = +1) has character sum 0; the blocks of log((5 + sqrt21)/2)/2 and log(2 + sqrt3) survive with sum = -L\'(0)',
      G('cyc21') == G('[6, 2]') and int(G('#RP[,1]')) == 12 and int(G('#gen21')) == 3
      and sum(1 for i in range(1, 4) if float(G('abs(gen21[%d][1])' % i)) < 1e-40 and float(G('abs(gen21[%d][2] - 2*asinh(sqrt(7/2))/3)' % i)) < 1e-40) == 1
      and sum(1 for i in range(1, 4) if float(G('abs(gen21[%d][1] + gen21[%d][2])' % (i, i))) < 1e-40 and float(G('min(abs(gen21[%d][2] - log((5+sqrt(21))/2)/2), abs(gen21[%d][2] - log(2+sqrt(3))))' % (i, i))) < 1e-40) == 2)

print('(4) null test of the equal central values')
pari.set_real_precision(19)
G('rhov(e) = lfun(rhoL(e), 1)')
curves = ['[1,0,1,4,-6]', '[0,-1,0,0,12]', '[0,1,0,16,0]', '[1,-1,0,-2,-1]', '[0,-1,0,0,-4]', '[0,0,0,-19,30]', '[0,-1,0,-8,-16]', '[0,0,0,-19,-30]', '[0,1,0,0,4]']
rat = []
for c in curves:
    A, B = G('rhov(%s)' % c), G('rhov(elltwist(ellinit(%s), 28))' % c)
    r = 'both 0' if abs(float(A)) < 1e-15 and abs(float(B)) < 1e-15 else ('A = 0' if abs(float(A)) < 1e-15 else round(float(B) / float(A), 12))
    rat.append(r); print('     N = %-4s %-18s L(E x rho, 1) = %-22s L(E x chi28 x rho, 1) = %-22s ratio %s' % (G('ellglobalred(ellinit(%s))[1]' % c), c, A, B, r), flush=True)
check('null test over nine curves (N = 14, 15, 21, 49, 56, 56, 112, 112, 112): the ratio L(E x chi28 x rho, 1)/L(E x rho, 1) is 1 for 14a1, 56b and their -4 twists, 2 for 49a (CM by -7), 0 for 21a and 56a: a local type at 2 and 7, not a property of 14a1 alone',
      rat == [1.0, 'both 0', 0.0, 2.0, 0.0, 1.0, 1.0, 1.0, 'A = 0'])
print('%d/%d checks passed' % (sum(ok), len(ok)))
