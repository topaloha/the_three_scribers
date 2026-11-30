#!/usr/bin/env python3
"""BOD.49: the Z/4 family up to 200 from its own newforms, and the 2-descent over H.
(1) Strong Weil curves built from the period lattices of the rational newforms (no curve database), checked on 14, 17, 34, 46.
    Family N <= 200 squarefree, Z[sqrt-N] maximal, Cl = Z/4: 14, 17, 34, 46, 73, 82, 97, 142, 193 (97, 193 without curves; 82 rank 1).
(2) Census of the 8 rank-0 optimal curves: observer orders, channels, closedness over H, Sha_an(E/H); order 12 and
    (closed, Sha_an = 1) only at 14 (frozen 1396e2db49b870ef: Z1 dead, Z3 and Z4 true).
(3) 14a1 over H: full 2-descent, dim Sel^2(E/H) = 2, so rank E(H) = 0 and Sha(E/H)[2] = 0 unconditionally (frozen 7b0a08ad20a0e85f).
(4) The 2-isogeny phi: E -> E' = E/<3P> = X0(14)/w2: |S^phi(E/H)| = 1, |S^phihat(E'/H)| = 16, Sha(E'/H)[phihat] = (Z/2)^2;
    Sha_an(E'/K) = 1, 1, 1, 4 over Q, K, G, H (frozen 533b55a072b067ff, 7b0a08ad20a0e85f).
(5) The ghost classes: 1 + sqrt2 and 2 -+ sqrt-14 represent one nonzero ghost class, and [2 - sqrt-14] = [1 + sqrt2][u(F)]
    in H*/H*^2 for the observer F (frozen 355b5c43fc843531, 2e12e2891c00c9d4).
A few minutes on two cores."""
import cypari2, os, random
pari = cypari2.Pari(); pari.allocatemem(5 * 10**9); pari.set_real_precision(50)
G = lambda s: pari(s)
G('read("%s")' % os.path.join(os.path.dirname(os.path.abspath(__file__)), 'bod49_lib.gp'))
ok = []
def check(name, cond):
    ok.append(bool(cond)); print('  [%s] %s' % ('ok' if cond else 'FAIL', name), flush=True)

print('(1) curves from newforms')
known = {14: [1, 0, 1, 4, -6], 17: [1, -1, 1, -1, -14], 34: [1, 0, 0, -3, 1], 46: [1, -1, 0, -10, -12]}
rec = {N: [list(map(int, r[0][:5])) for r in G('ratcurves(%d)' % N)] for N in known}
check('the pipeline returns 14a1, 17a1, 34a1, 46a1 at 14, 17, 34, 46', all(rec[N] == [known[N]] for N in known))
fam = [int(n) for n in G('select(N -> issquarefree(N) && (N % 4 == 1 || N % 4 == 2) && quadclassunit(-4*N).cyc == [4], [1..200])')]
check('the family up to 200 is 14, 17, 34, 46, 73, 82, 97, 142, 193', fam == [14, 17, 34, 46, 73, 82, 97, 142, 193])
curves = {}
for N in (73, 82, 97, 142, 193):
    R = G('ratcurves(%d)' % N)
    curves[N] = [(list(map(int, r[0][:5])), int(r[2]), int(pari.ellanalyticrank(r[0])[0])) for r in R]
check('97 and 193 have no rational newform; 82 has one curve, of rank 1; 73 has [1,-1,0,4,-3] of rank 0; 142 has five, rank 0 for [1,0,0,-8,8], [1,-1,0,-2626,52244], [1,-1,0,-1,-3]',
      curves[97] == [] and curves[193] == [] and [c[2] for c in curves[82]] == [1] and curves[73] == [([1, -1, 0, 4, -3], 1, 0)]
      and sorted(c[0] for c in curves[142] if c[2] == 0) == sorted([[1, 0, 0, -8, 8], [1, -1, 0, -2626, 52244], [1, -1, 0, -1, -3]]) and all(c[1] == 1 for c in curves[142]))

print('(2) census of the rank-0 curves')
rows = [(14, [1, 0, 1, 4, -6], -7, 8), (17, [1, -1, 1, -1, -14], 17, -4), (34, [1, 0, 0, -3, 1], 17, -8), (46, [1, -1, 0, -10, -12], -23, 8),
        (73, [1, -1, 0, 4, -3], 73, -4), (142, [1, 0, 0, -8, 8], -71, 8), (142, [1, -1, 0, -2626, 52244], -71, 8), (142, [1, -1, 0, -1, -3], -71, 8)]
res = []
for N, c, d1, d2 in rows:
    D = d1 * d2
    G('E = ellinit(%s); an = ellan(E, 4000); zF = sum(n = 1, 4000, an[n]/n * exp(-2*Pi*n/sqrt(%d))); z0 = lfun(E, 1)' % (c, N))
    o0, oF = int(G('ordz(E, z0)')), int(G('ordz(E, zF)'))
    G('Kb = bnfinit(y^2 + %d, 1); c0 = lfun(E, 1) * lfun(ellinit(elltwist(E, %d)), 1); c2 = lfun(ellinit(elltwist(E, %d)), 1) * lfun(ellinit(elltwist(E, %d)), 1)' % (N, D, d1, d2))
    G('c4 = mkL(E, Kb, %d, 1, %d)[1]' % (D, D * D * N))
    closed = all(abs(float(G(v))) > 1e-20 for v in ('c0', 'c2', 'c4'))
    sha = None
    if closed:
        G('Hf = nfinit(polredabs(bnrclassfield(Kb, , 2)))')
        sha = int(round(float(G('c0 * c2 * c4^2 / ellbsd(ellinit(E[1..5], Hf))'))))
    res.append((N, o0, oF, closed, sha)); print('   N = %3d %s: ord phi(0) %d, ord phi(F) %d, closed %s, Sha_an(E/H) %s' % (N, c, o0, oF, closed, sha), flush=True)
check('observer orders (ord phi(0), ord phi(F)) = (6,12), (4,8), (3,6), (2,4), (2,4), (3,3), (1,1), (2,4)', [(r[1], r[2]) for r in res] == [(6, 12), (4, 8), (3, 6), (2, 4), (2, 4), (3, 3), (1, 1), (2, 4)])
check('closed over H exactly at 14, 34, 46 and 142 [1,-1,0,-1,-3], with Sha_an(E/H) = 1, 4, 9, 9', [(r[0], r[4]) for r in res if r[3]] == [(14, 1), (34, 4), (46, 9), (142, 9)])
check('order 12 and (closed, Sha_an = 1) occur only at 14', [r[0] for r in res if r[2] == 12] == [14] == [r[0] for r in res if r[3] and r[4] == 1])

print('(3) the full 2-descent of 14a1 over H')
G('Hpol = t^8 + 4*t^6 + t^4 - 6*t^2 + 4; Hb = bnfinit(Hpol, 1); S = concat(idealprimedec(Hb, 2), idealprimedec(Hb, 7)); zb = nfbasis(Hpol)')
check('H = Q[t]/(t^8 + 4t^6 + t^4 - 6t^2 + 4): class number 1 (bnfcertify), two primes over 2 and two over 7, each with e = f = 2',
      int(G('Hb.no')) == 1 and int(G('bnfcertify(Hb)')) == 1 and G('[[pr.e, pr.f] | pr <- S]') == G('[[2,2],[2,2],[2,2],[2,2]]'))
G('ee = nfroots(Hb, x^2 + 13*x + 128); e1 = ee[1]; e2 = ee[2]')
G('hb(u, v, pr) = (1 - nfhilbert(Hb, u, v, pr))/2')
G('bmap(X) = [if (X == 0, e1*e2, X), if (X == e1, e1*(e1 - e2), X - e1)]')
G('gens = concat(concat([Hb.tu[2]], Hb.fu), bnfsunit(Hb, S)[1]); gens = apply(g -> Mod(nfbasistoalg(Hb, g), Hpol), gens)')
random.seed(7)
def rnd():
    co = [random.randint(-4, 4) for _ in range(8)]
    return 'Mod(%s, Hpol)' % ('+'.join('%d*zb[%d]' % (c, i + 1) for i, c in enumerate(co) if c) or '1')
G('R = List()')
for _ in range(80):
    G('listput(R, %s * [1, 2, 7, 14, 1/2, 1/7][%d])' % (rnd(), random.randint(1, 6)))
G('R = Vec(R); EH = ellinit([0,13,0,128,0], nfinit(Hpol))')
locdims = []
for j in range(1, 5):
    G('pr = S[%d]; PM = matrix(#R, #R, i, k, hb(R[i], R[k], pr))' % j)
    G('tsel = List(); cur = matrix(#R, 0); for (k = 1, #R, my(nc = concat(cur, PM[, k])); if (matrank(nc*Mod(1, 2)) > matrank(cur*Mod(1, 2)), cur = nc; listput(tsel, R[k]))); T = Vec(tsel)')
    G('coord(u) = vector(#T, k, hb(u, T[k], pr))~')
    G('Im = List(); addpt(X) = listput(Im, concat(coord(bmap(X)[1]), coord(bmap(X)[2])))')
    G('foreach([0, e1, e2], X, addpt(X)); foreach(elltors(EH)[3], P, my(X = Mod(nfbasistoalg(Hb, P[1]), Hpol)); if (X != 0 && X != e1 && X != e2, addpt(X)))')
    want = 6 if j <= 2 else 2
    tries = 0
    while int(G('matrank(Mat(Vec(Im))*Mod(1, 2))')) < want and tries < 4000:
        tries += 1
        X = rnd() + ' * %s' % ['1', '2', '4', '1/2', '7', '1/7', '1/4', '8'][random.randint(0, 7)]
        if int(G('my(X = %s, v = X*(X - e1)*(X - e2)); v != 0 && islsq(Hb, pr, v)' % X)):
            G('addpt(%s)' % X)
    locdims.append((int(G('#T')), int(G('matrank(Mat(Vec(Im))*Mod(1, 2))'))))
    G('W = matker(Mat(Vec(Im))~ * Mod(1, 2))~; C = Mat(vector(#gens, i, coord(gens[i]))); Z = matrix(#T, #gens); cond%d = lift(W * matconcat([C, Z; Z, C]) * Mod(1, 2))' % j)
dimsel = 16 - int(G('matrank(matconcat([cond1; cond2; cond3; cond4])*Mod(1, 2))'))
check('local square-class groups of dimension 6, 6, 2, 2 and local images of dimension 6, 6, 2, 2 (= dim E(H_p)/2E(H_p))', locdims == [(6, 6), (6, 6), (2, 2), (2, 2)])
check('dim Sel^2(E/H) = 2 = dim E(H)[2]: rank E(H) = 0 and Sha(E/H)[2] = 0', dimsel == 2)

print('(4) the 2-isogeny to the egg E\' = E/<3P> = X0(14)/w2 and its ghosts')
G('a = 13; b = 128; A1 = -26; B1 = -343; rE = nfroots(Hb, x^2 + a*x + b); rEp = nfroots(Hb, x^2 + A1*x + B1)')
random.seed(1)
G('cands = List()')
for _ in range(400):
    co = [random.randint(-3, 3) for _ in range(8)]
    e = '+'.join('%d*zb[%d]' % (cc, i + 1) for i, cc in enumerate(co) if cc) or '1'
    for m in ('1', '2', '1/2', '4', '7', '1/7', '14'):
        G('listput(cands, Mod(%s, Hpol) * %s)' % (e, m))
G('cands = Vec(cands)')
G('imgP = vector(4, j, locimage(Hb, S[j], A1, B1, concat([B1], [r | r <- rEp]), cands, [64, 64, 4, 4][j]))')
G('imgQ = vector(4, j, locimage(Hb, S[j], a, b, concat([b], [r | r <- rE]), cands, [64, 64, 4, 4][j]))')
sizes = [(2 ** int(G('#imgP[%d]' % j)), 2 ** int(G('#imgQ[%d]' % j))) for j in range(1, 5)]
G('SelP = selmer(Hb, S, gens, imgP); SelQ = selmer(Hb, S, gens, imgQ)')
check('local images |Im phi| x |Im phihat| = 1 x 64, 1 x 64, 4 x 1, 4 x 1 (products = |E(H_p)/2E(H_p)|); |S^phi(E/H)| = 1, |S^phihat(E\'/H)| = 16',
      sizes == [(1, 64), (1, 64), (4, 1), (4, 1)] and int(G('#SelP')) == 1 and int(G('#SelQ')) == 16)
G('LQ = lfun(ellinit([1,0,1,4,-6]), 1); E14 = ellinit([1,0,1,4,-6]); LK = LQ*lfun(ellinit(elltwist(E14,-56)),1); LG = LK*lfun(ellinit(elltwist(E14,-7)),1)*lfun(ellinit(elltwist(E14,8)),1)')
G('Kf = nfinit(x^2+14); Gf = nfinit(polredabs(polcompositum(x^2-2, x^2+7)[1])); Hf2 = nfinit(subst(Hpol, t, x))')
G('L4 = mkL(E14, bnfinit(y^2 + 14, 1), -56, 1, 56^2*14)[1]; LH = LG * L4^2')
tw = [(int(G('elltors(%s)[1]' % ('ellinit([0,-26,0,-343,0])' if f is None else 'ellinit([0,-26,0,-343,0], %s)' % f))),
        int(round(float(G('%s / ellbsd(%s)' % (Lv, 'ellinit([0,-26,0,-343,0])' if f is None else 'ellinit([0,-26,0,-343,0], %s)' % f)))))) for Lv, f in (('LQ', None), ('LK', 'Kf'), ('LG', 'Gf'), ('LH', 'Hf2'))]
check('E\' = X0(14)/w2: |T| = 6, 6, 12, 12 and Sha_an = 1, 1, 1, 4 over Q, K, G, H (14a1 has 6, 6, 12, 24 and 1, 1, 1, 1)', tw == [(6, 1), (6, 1), (12, 1), (12, 4)])

print('(5) the ghost classes')
G('T2 = elltors(EH); timg = List(); foreach(concat(T2[3], [[0,0]]), P, my(X = Mod(nfbasistoalg(Hb, P[1]), Hpol)); listput(timg, if (X == 0, b, X)))')
G('glsq(u) = #nfroots(Hb, x^2 - lift(u)) > 0')
G('tg = List(); foreach(Vec(timg), u, my(new = 1); forvec(e = vector(#tg, i, [0, 1]), if (glsq(u * prod(i = 1, #tg, tg[i]^e[i])), new = 0; break)); if (new, listput(tg, u)))')
G('insel(d) = my(ok = 1); for (j = 1, 4, if (!inspan(Hb, S[j], imgQ[j], d), ok = 0; break)); ok')
G('intors(d) = my(r = 0); forvec(e = vector(#tg, i, [0, 1]), if (glsq(d * prod(i = 1, #tg, tg[i]^e[i])), r = 1; break)); r')
G('isghost(d) = insel(d) && !intors(d)')
G('sq(n) = nfroots(Hb, x^2 - n)[1]')
G('r2 = sq(2)'); G('rm14 = r2 * sq(-7)'); G('wb = 1 + r2'); G('tick = 2 - rm14')
check('1 + sqrt2 (the unit of wall b) and 2 -+ sqrt-14 are ghost classes, one and the same modulo the torsion image; sqrt2, -1, 2, 7, 5 -+ 2 sqrt-14 are torsion images',
      int(G('isghost(wb)')) == 1 and int(G('isghost(tick)')) == 1 and int(G('isghost(2 + rm14)')) == 1 and int(G('intors(wb * tick)')) == 1
      and all(int(G('intors(%s)' % e)) == 1 for e in ('r2', 'Mod(-1, Hpol)', 'Mod(2, Hpol)', 'Mod(7, Hpol)', '5 + 2*rm14', '5 - 2*rm14')))
G('xs = nfroots(Hb, x^4 - 36*x^3 - 18*x^2 - 116*x + 233); us = apply(X -> 4*(X - 1), xs)')
check('[2 - sqrt-14] = [1 + sqrt2][u(F)] in H*/H*^2 for two of the four observer halves (u = 4(x - 1), x(F) a root of the halving quartic)',
      int(G('sum(k = 1, #us, glsq(tick / wb / us[k]))')) == 2 and int(G('#us')) == 4)

print('%d/%d checks passed' % (sum(ok), len(ok)))
