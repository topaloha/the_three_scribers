#!/usr/bin/env python3
"""BOD.48: the observer census on the twelve genus-one levels, and the channel ratios as BSD bookkeeping.
(1) On X0(N) of genus 1 (N = 11, 14, 15, 17, 19, 20, 21, 24, 27, 32, 36, 49), E = the optimal curve, F_N = i/sqrt N (fixed by w_N):
    2 phi(F_N) = phi(0), ord phi(F_N) = 2 ord phi(0), and the field of phi(F_N) has degree h(-4N) (exact: the halving quartic factored over Q).
    Order 12 exactly at N = 14, 20, 36, the levels with E(Q)_tors = Z/6 (frozen a1be80e56fa16273).
(2) 14a1: Sha_an = 1 over Q, K, G, H; L(E/G,1) = 9 L(E/K,1)^2 and L(E/H,1) = 3^6 L(E/K,1)^4; the 9s as torsion and Tamagawa growth.
(3) 17a1 (the other maximal order with Cl = Z/4): chi0 : chi2 : chi4 = 1 : 0 : 2, the twists by -4 and 17 have rank 1.
(4) The observer's own field L_N: rank, Sha_an, torsion; closed at 11, 14, 15, 19, 20, 27, 32, 36 (frozen 71942daa1064bb6b, 4b159635c9a8160a).
(5) r_rho = L(E x rho,1)/L(E/K,1) = torsion factor x Tamagawa factor x period factor over L_N; at 14 the torsion factor alone (9 = (36/12)^2).
(6) 46a1: Sha_an = 9 over K, G, H; r2 = 1/9, r4 = 5/9 = Tamagawa 5 x Sha 1/9 (frozen 5998b2f67f815744).
About five minutes at 38 digits (the census at 60)."""
import cypari2
pari = cypari2.Pari(); pari.allocatemem(6 * 10**9); pari.set_real_precision(60)
G = lambda s: pari(s)
ok = []
def check(name, cond):
    ok.append(bool(cond)); print('  [%s] %s' % ('ok' if cond else 'FAIL', name), flush=True)

G('mdeg(E) = my(m = ellmoddegree(E)); if (type(m) == "t_VEC", m[1], m)')
G('inlat(E, z) = my(l = E.omega, M = matsolve([real(l[1]), real(l[2]); imag(l[1]), imag(l[2])], [real(z); imag(z)])); vecmax(abs(M - round(M)))')
G('ordz(E, z) = my(o = 0); for (k = 1, 96, if (inlat(E, k*z) < 1e-35, o = k; break)); o')
G('tam(EL) = my(nf = EL.nf, N = ellglobalred(EL)[1], fa = idealfactor(nf, N)); prod(j = 1, #fa~, elllocalred(EL, fa[j, 1])[4])')
G('tamat(EL, p) = my(nf = EL.nf); prod(j = 1, #idealprimedec(nf, p), elllocalred(EL, idealprimedec(nf, p)[j])[4])')
G('pd(EL) = ellbsd(EL) * elltors(EL)[1]^2 / tam(EL)')
G('pdq(E) = ellbsd(E) * elltors(E)[1]^2 / ellglobalred(E)[3]')

levels = {11: '[0,-1,1,-10,-20]', 14: '[1,0,1,4,-6]', 15: '[1,1,1,-10,-10]', 17: '[1,-1,1,-1,-14]', 19: '[0,1,1,-9,-15]', 20: '[0,1,0,4,4]',
          21: '[1,0,0,-4,-1]', 24: '[0,-1,0,-4,4]', 27: '[0,0,1,0,-7]', 32: '[0,0,0,4,0]', 36: '[0,0,0,0,1]', 49: '[1,-1,0,-2,-1]'}
want_ord0 = {11: 5, 14: 6, 15: 4, 17: 4, 19: 3, 20: 6, 21: 4, 24: 4, 27: 3, 32: 4, 36: 6, 49: 2}

print('(1) the census on the twelve genus-one levels')
rows = {}
for N, c in levels.items():
    G('E0 = ellinit(%s); cl = ellisomat(E0)[1]; Eo = 0' % c)
    G('for (j = 1, #cl, my(Ej = ellinit(cl[j][1])); if (mdeg(Ej) == 1, Eo = ellminimalmodel(Ej); break))')
    G('Eo = ellinit(Eo); an = ellan(Eo, 2500); zF = sum(n = 1, 2500, an[n]/n * exp(-2*Pi*n/sqrt(%d))); z0 = lfun(Eo, 1)' % N)
    G('P0 = ellztopoint(Eo, z0); PF = ellztopoint(Eo, zF); xP = round(real(P0[1]))')
    G('qq = x^4 - Eo.b4*x^2 - 2*Eo.b6*x - Eo.b8 - xP*(4*x^3 + Eo.b2*x^2 + 2*Eo.b4*x + Eo.b6); fa = factor(qq)[,1]; xF = real(PF[1])')
    G('kk = 0; for (j = 1, #fa, if (abs(subst(fa[j], x, xF)) < 1e-30, kk = j)); g = fa[kk]')
    G('ydisc(r) = 4*r^3 + Eo.b2*r^2 + 2*Eo.b4*r + Eo.b6')
    G('nfg = nfinit(subst(g, x, t))')
    G('yin = (#nffactor(nfg, x^2 - subst(ydisc(x), x, t))[,1] == 2)')
    G('polL = if (yin, polredabs(g), polredabs(rnfequation(nfg, x^2 - subst(ydisc(x), x, t))))')
    rows[N] = dict(curve=G('Eo[1..5]'), o0=int(G('ordz(Eo, z0)')), oF=int(G('ordz(Eo, zF)')), half=int(G('inlat(Eo, 2*zF - z0) < 1e-35')),
                   deg=int(G('poldegree(polL)')), h=int(G('quadclassunit(-4*%d).no' % N)), tors=G('elltors(Eo)[2]'), polL=str(G('polL')))
    r = rows[N]
    print('   N = %2d: %s, E(Q)_tors %s, ord phi(0) = %d, ord phi(F) = %d, [Q(phi(F)):Q] = %d, h(-4N) = %d, field %s'
          % (N, r['curve'], r['tors'], r['o0'], r['oF'], r['deg'], r['h'], r['polL']), flush=True)
check('2 phi(F_N) = phi(0) at all twelve levels (all rank 0, eps_N = -1)', all(r['half'] == 1 for r in rows.values()))
check('ord phi(0) = 5, 6, 4, 4, 3, 6, 4, 4, 3, 4, 6, 2 and ord phi(F_N) = 2 ord phi(0) everywhere',
      all(rows[N]['o0'] == want_ord0[N] and rows[N]['oF'] == 2 * want_ord0[N] for N in levels))
check('order 12 exactly at N = 14, 20, 36, the levels with E(Q)_tors = Z/6',
      [N for N in levels if rows[N]['oF'] == 12] == [14, 20, 36] == [N for N in levels if rows[N]['tors'] == G('[6]')])
check('the field of the observer has degree h(-4N) at all twelve levels', all(r['deg'] == r['h'] for r in rows.values()))

print('(2) 14a1 on the tower Q < K < G < H')
G('E = ellinit([1,0,1,4,-6]); Kf = nfinit(x^2 + 14); Gf = nfinit(polredabs(polcompositum(x^2 - 2, x^2 + 7)[1])); Hf = nfinit(polredabs(bnrclassfield(bnfinit(y^2 + 14), , 2)))')
G('L14 = nfinit(x^4 - 2*x^3 + x^2 - 2*x + 1); EL = ellinit([1,0,1,4,-6], L14)')
G('Lone = lfunmul(lfuncreate(E), lfuncreate(ellinit(elltwist(E, 8)))); Lrho = lfundiv(lfuncreate(EL), Lone); ferho = lfuncheckfeq(Lrho); vrho = lfun(Lrho, 1)')
G('LQ = lfun(E, 1); LK = LQ * lfun(ellinit(elltwist(E, -56)), 1); L2 = lfun(ellinit(elltwist(E, -7)), 1) * lfun(ellinit(elltwist(E, 8)), 1); LG = LK * L2; LH = LK * L2 * vrho^2')
check('L(E x rho, 1) by division over the observer field (feq < 10^-100) equals 9 L(E/K, 1) and L(chi2) = L(E^-7) L(E^8) = 9 L(E/K, 1)',
      float(G('ferho')) < -100 and float(G('abs(vrho/LK - 9)')) < 1e-50 and float(G('abs(L2/LK - 9)')) < 1e-50)
sha = [G('%s / ellbsd(%s)' % (Lv, Ev)) for Lv, Ev in (('LQ', 'E'), ('LK', 'ellinit([1,0,1,4,-6], Kf)'), ('LG', 'ellinit([1,0,1,4,-6], Gf)'), ('LH', 'ellinit([1,0,1,4,-6], Hf)'))]
check('Sha_an = 1 over Q, K, G, H (to 10^-40)', all(float(G('abs(%s - 1)' % s)) < 1e-40 for s in sha))
tc = [(int(G('elltors(ellinit([1,0,1,4,-6], %s))[1]' % f)), int(G('tam(ellinit([1,0,1,4,-6], %s))' % f))) for f in ('Kf', 'Gf', 'Hf')]
check('|T| = 6, 12, 24 and prod c = 12, 144, 5184 over K, G, H (Q: 6 and 6)', tc == [(6, 12), (12, 144), (24, 5184)] and int(G('ellglobalred(E)[3]')) == 6)
print('   L(E/G,1)/L(E/K,1)^2 - 9 =', G('LG/LK^2 - 9'), ';  L(E/H,1)/L(E/K,1)^4 - 729 =', G('LH/LK^4 - 729'))
check('L(E/G,1) = 9 L(E/K,1)^2 with 9 = (36/12)^2 * 144/12^2, and L(E/H,1) = 3^6 L(E/K,1)^4 with L(E/H)/L(E/G)^2 = 9 = (144/24)^2 * 5184/144^2',
      float(G('abs(LG/LK^2 - 9)')) < 1e-45 and float(G('abs(LH/LK^4 - 729)')) < 1e-40
      and G('(36/12)^2 * 144/12^2') == 9 and G('(144/24)^2 * 5184/144^2') == 9)

print('(3) 17a1, the other maximal order with Cl = Z/4')
G('E17 = ellinit([1,-1,1,-1,-14]); L17 = nfinit(x^4 - x^3 - 2*x^2 - x + 1); EL17 = ellinit([1,-1,1,-1,-14], L17)')
G('Lr17 = lfundiv(lfuncreate(EL17), lfunmul(lfuncreate(E17), lfuncreate(ellinit(elltwist(E17, 17))))); v17 = lfun(Lr17, 1); LK17 = lfun(E17, 1) * lfun(ellinit(elltwist(E17, -68)), 1)')
rk = [int(G('ellanalyticrank(ellinit(elltwist(E17, %d)))[1]' % d)) for d in (-4, 17, -68)]
check('twists of 17a1 by -4, 17, -68 have ranks 1, 1, 0: the genus channel chi2 = L(E^-4) L(E^17) is silent, rank E(Q(i, sqrt17)) = 2', rk == [1, 1, 0])
check('chi4/chi0 = L(E x rho, 1)/L(E/K, 1) = 2 at 17', float(G('abs(v17/LK17 - 2)')) < 1e-30)

print('(4) the observer world E(L_N) over the observer field')
closed, shas, tors_ok = [], [], []
for N, c in levels.items():
    polL = rows[N]['polL']
    G('Eo = ellinit(%s); nfL = nfinit(%s); EL = ellinit(Eo[1..5], nfL)' % (rows[N]['curve'], polL))
    G('sub2 = nfsubfields(nfL, 2); dks = vector(#sub2, j, coredisc(poldisc(sub2[j][1])))')
    G('vone = lfun(Eo, 1) * prod(j = 1, #dks, lfun(ellinit(elltwist(Eo, dks[j])), 1)); Lone = lfuncreate(Eo)')
    G('for (j = 1, #dks, Lone = lfunmul(Lone, lfuncreate(ellinit(elltwist(Eo, dks[j])))))')
    nsub = int(G('#dks')); deg = rows[N]['deg']
    if deg - 1 - nsub > 0:
        G('vL = vone * lfun(lfundiv(lfuncreate(EL), Lone), 1)')
    else:
        G('vL = vone')
    isclosed = float(G('abs(vL)')) > 1e-20
    if isclosed:
        closed.append(N); shas.append(float(G('abs(vL / ellbsd(EL) - 1)')))
    T = [int(a) for a in G('elltors(EL)[2]')]
    tors_ok.append((N, T))
    print('   N = %2d: E(L)_tors = %s, %s' % (N, T, 'closed, Sha_an = %s' % G('vL / ellbsd(EL)') if isclosed else 'open (L(E/L, 1) = 0)'), flush=True)
check('closed (L(E/L_N, 1) != 0) exactly at 11, 14, 15, 19, 20, 27, 32, 36; open at 17, 21, 24, 49', closed == [11, 14, 15, 19, 20, 27, 32, 36])
check('Sha_an(E/L_N) = 1 at every closed level', max(shas) < 1e-30)
check('E(L_N)_tors is cyclic of the observer order except at 15, 21, 24 (Z/8 x Z/2)',
      all((T == [2 * want_ord0[N]]) != (N in (15, 21, 24)) for N, T in tors_ok) and all(T == [8, 2] for N, T in tors_ok if N in (15, 21, 24)))

print('(5) r_rho = L(E x rho, 1)/L(E/K, 1) over the observer field: torsion x Tamagawa x period')
dec = {11: (0, -11, '25/8', '25/4', '1', '1/2'), 14: (8, -56, '9', '9', '1', '1'), 19: (0, -19, '9/8', '9/4', '1', '1/2'),
       20: (5, -20, '3', '9', '1/3', '1'), 27: (0, -3, '9/4', '81/4', '2/9', '1/2'), 32: (8, -8, '2', '4', '1', '1/2'), 36: (12, -4, '3/4', '9', '1/12', '1')}
allok = True
for N, (dk, dK, wr, wt, wc, wp) in dec.items():
    c = rows[N]['curve']
    G('Eq = ellinit(%s); EL = ellinit(%s, nfinit(%s)); EK = ellinit(%s, nfinit(x^2 - (%d)))' % (c, c, rows[N]['polL'], c, dK))
    if dk:
        G('Es = ellinit(%s, nfinit(x^2 - %d)); ts = elltors(Es)[1]; cs = tam(Es); ps = pd(Es); Lsub = lfunmul(lfuncreate(Eq), lfuncreate(ellinit(elltwist(Eq, %d))))' % (c, dk, dk))
    else:
        G('ts = elltors(Eq)[1]; cs = ellglobalred(Eq)[3]; ps = pdq(Eq); Lsub = lfuncreate(Eq)')
    G('r = lfun(lfundiv(lfuncreate(EL), Lsub), 1) / (lfun(Eq, 1) * lfun(ellinit(elltwist(Eq, %d)), 1))' % dK)
    G('tf = (ts * elltors(EK)[1] / elltors(EL)[1])^2; cf = tam(EL) / (cs * tam(EK)); pf = bestappr(pd(EL) / (ps * pd(EK)), 10^4)')
    good = G('bestappr(r, 10^4)') == G(wr) and G('tf') == G(wt) and G('cf') == G(wc) and G('pf') == G(wp) and float(G('abs(r - tf*cf*pf)')) < 1e-30
    allok &= good
    print('   N = %2d: r_rho = %s = %s x %s x %s' % (N, G('bestappr(r, 10^4)'), G('tf'), G('cf'), G('pf')), flush=True)
check('r_rho = 25/8, 9, 9/8, 3, 9/4, 2, 3/4 at 11, 14, 19, 20, 27, 32, 36, each the product of its three factors; only at 14 is the torsion factor all of it', allok)
G('E = ellinit([1,0,1,4,-6]); EL = ellinit(E, L14); Ek = ellinit(E, nfinit(x^2 - 2)); EK = ellinit(E, Kf)')
ex = [G('tamat(EL, %d) / (tamat(Ek, %d) * tamat(EK, %d))' % (p, p, p)) for p in (2, 7)]
check('at 14 the Tamagawa factor 1 is an exchange: 12/(2*2) = 3 at 2 (I12 split over F4) and 18/(9*6) = 1/3 at 7', ex == [G('3'), G('1/3')])

print('(6) 46a1, channels 9 : 1 : 5')
G('E46 = ellinit([1,-1,0,-10,-12]); K46 = nfinit(x^2 + 46); G46 = nfinit(polredabs(polcompositum(x^2 - 2, x^2 + 23)[1])); H46 = nfinit(polredabs(bnrclassfield(bnfinit(y^2 + 46), , 2)))')
G('L46 = nfinit(x^4 - 2*x^3 + 3*x^2 - 2*x - 1); EL46 = ellinit([1,-1,0,-10,-12], L46); Ek46 = ellinit([1,-1,0,-10,-12], nfinit(x^2 - 2)); EK46 = ellinit([1,-1,0,-10,-12], K46)')
G('LK46 = lfun(E46, 1) * lfun(ellinit(elltwist(E46, -184)), 1); LG46 = LK46 * lfun(ellinit(elltwist(E46, 8)), 1) * lfun(ellinit(elltwist(E46, -23)), 1)')
G('v46 = lfun(lfundiv(lfuncreate(EL46), lfunmul(lfuncreate(E46), lfuncreate(ellinit(elltwist(E46, 8))))), 1); LH46 = LG46 * v46^2')
s46 = [G('%s / ellbsd(ellinit([1,-1,0,-10,-12], %s))' % (Lv, f)) for Lv, f in (('LK46', 'K46'), ('LG46', 'G46'), ('LH46', 'H46'))]
check('Sha_an = 9 over K, G, H (from Sha(E^-184/Q) = 9)', all(float(G('abs(%s - 9)' % s)) < 1e-30 for s in s46) and float(G('abs(lfun(ellinit(elltwist(E46, -184)), 1)/ellbsd(ellinit(elltwist(E46, -184))) - 9)')) < 1e-30)
check('r2 = 1/9 and r4 = 5/9', G('bestappr(LG46/LK46^2, 10^4)') == G('1/9') and G('bestappr(v46/LK46, 10^4)') == G('5/9'))
check('over the observer field (Z/4): r4 = torsion 1 x Tamagawa 40/(2*4) = 5 x period 1 x Sha 1/9; the 5 is I20 split over F4, 20/(2*2)',
      G('(elltors(Ek46)[1] * elltors(EK46)[1] / elltors(EL46)[1])^2') == 1 and G('tam(EL46) / (tam(Ek46) * tam(EK46))') == 5
      and G('bestappr(pd(EL46) / (pd(Ek46) * pd(EK46)), 100)') == 1 and G('tamat(EL46, 2) / (tamat(Ek46, 2) * tamat(EK46, 2))') == 5)

print('(7) beyond genus one: N = 34 (Z[sqrt-34] maximal, Cl = Z/4), 34a1 (modular degree 2, the least in its class)')
G('E34 = ellinit([1,0,0,-3,1]); a34 = ellan(E34, 3000); zF34 = sum(n = 1, 3000, a34[n]/n * exp(-2*Pi*n/sqrt(34))); z034 = lfun(E34, 1)')
check('34a1: conductor 34, rank 0, E(Q)_tors = Z/6, modular degrees in the class [2, 6, 4, 12]; 2 phi(F) = phi(0) = (2, -3) of order 3, observer of order 6',
      int(G('ellglobalred(E34)[1]')) == 34 and int(G('ellanalyticrank(E34)[1]')) == 0 and G('elltors(E34)[2]') == G('[6]')
      and G('my(cl = ellisomat(E34)[1]); vector(#cl, j, mdeg(ellinit(cl[j][1])))') == G('[2, 6, 4, 12]')
      and int(G('inlat(E34, 2*zF34 - z034) < 1e-35')) == 1 and int(G('ordz(E34, z034)')) == 3 and int(G('ordz(E34, zF34)')) == 6)
G('H34 = nfinit(polredabs(bnrclassfield(bnfinit(y^2 + 34), , 2))); EL34 = ellinit([1,0,0,-3,1], nfinit(x^4 - 3*x^2 - 2))')
G('v34 = lfun(lfundiv(lfuncreate(EL34), lfunmul(lfuncreate(E34), lfuncreate(ellinit(elltwist(E34, 17))))), 1); LK34 = lfun(E34, 1) * lfun(ellinit(elltwist(E34, -136)), 1)')
G('L234 = lfun(ellinit(elltwist(E34, -8)), 1) * lfun(ellinit(elltwist(E34, 17)), 1)')
check('34a1 over K = Q(sqrt-34): chi0 : chi2 : chi4 = 1 : 9 : 3, all nonzero (closed over H), E(H)_tors = Z/6 x Z/2',
      G('bestappr(L234/LK34, 10^4)') == 9 and G('bestappr(v34/LK34, 10^4)') == 3 and G('elltors(ellinit([1,0,0,-3,1], H34))[2]') == G('[6, 2]'))

print('%d/%d checks passed' % (sum(ok), len(ok)))
