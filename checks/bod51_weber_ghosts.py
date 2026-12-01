#!/usr/bin/env python3
"""BOD.51: the Weber table of the walls (Kronecker limit formula), and the ghosts of the three quotients of X0(14) over H.
(1) b = log eps_8, 2c = log eps_28, 2a = log eps_56. A genus character (d1, d2) of D = d1 d2 < 0 hears the wall of d1:
    sum_A chi(A) log(y^{1/4}|eta(tau_A)|) = -h(d1) h(d2)/w(d2) log eps_{d1}. Checked for every fundamental D in [-1000, -5].
    Finest quanta: b/6 at Q(sqrt-6), c/3 at Q(sqrt-21), a/3 at Q(sqrt-42); the room Q(sqrt-14) hears b/2. No D hears two walls.
(2) Ghosts over H. E/<P> = 14a5: Sha[3] via the egg's 3-isogeny, Sha[2] via the 2-isogeny to E/<2P>; the egg's 2-ghost plane.
    Mod cubes the ghost plane is <[1 + sqrt2], [3 + sqrt2]>; mod squares these two give one and the same ghost class.
Frozen 804a6ba4b09625c5 and ba6a5b80f5687c5d. About five minutes."""
import cypari2, os, itertools, random
from fractions import Fraction as Fr
pari = cypari2.Pari(); pari.allocatemem(6 * 10**9); pari.set_real_precision(80)
G = lambda s: pari(s)
here = os.path.dirname(os.path.abspath(__file__))
for f in ('bod49_lib.gp', 'bod50_lib.gp', 'bod51_lib.gp'):
    G('read("%s")' % os.path.join(here, f))
ok = []
def check(name, cond):
    ok.append(bool(cond)); print('  [%s] %s' % ('ok' if cond else 'FAIL', name), flush=True)

print('(1) the Weber table of the walls')
G('a = asinh(sqrt(7)); b = log(1 + sqrt(2)); c = asinh(sqrt(7/2))')
check('the walls are regulators: log eps_8 = b, log eps_28 = 2c, log eps_56 = 2a (eps = 1 + sqrt2, 8 + 3 sqrt7, 15 + 4 sqrt14; class numbers 1)',
      float(G('abs(epslog(8) - b) + abs(epslog(28) - 2*c) + abs(epslog(56) - 2*a)')) < 1e-70 and [int(G('qfbclassno(%d)' % d)) for d in (8, 28, 56)] == [1, 1, 1])
walls = {8: ('b', Fr(1)), 28: ('c', Fr(2)), 56: ('a', Fr(2))}
fund = [D for D in range(-1000, -4) if int(G('isfundamental(%d)' % D))]
rows, bad, multi = [], [], []
for D in fund:
    heard = []
    for d1, (w, mult) in walls.items():
        if D % d1: continue
        d2 = D // d1
        if not int(G('isfundamental(%d)' % d2)) or int(G('gcd(%d, %d)' % (d1, d2))) != 1: continue
        pred = -Fr(int(G('qfbclassno(%d)' % d1)) * int(G('qfbclassno(%d)' % d2)), int(G('wD(%d)' % d2)))
        if float(G('abs(Sp(%d, %d) - (%s) * epslog(%d))' % (D, d1, pred, d1))) > 1e-60: bad.append((D, d1))
        heard.append((w, -pred * mult, d2))
    if len(heard) > 1: multi.append(D)
    if heard: rows.append((D, heard))
best = {}
for D, heard in rows:
    for w, q, d2 in heard:
        if w not in best or q < best[w][0]: best[w] = (q, D)
check('Kronecker limit formula for the walls at all %d fundamental D in [-1000, -5]: %d listeners, no mismatch, and no D hears two walls' % (len(fund), len(rows)),
      len(fund) == 303 and len(rows) == 36 and bad == [] and multi == [])
check('the 2-adic prime discriminant of D picks the wall: 8 -> b, -4 -> c, -8 -> a',
      all({'b': D % 8 == 0 and (D // 8) % 2 != 0, 'c': D % 4 == 0 and (D // 4) % 2 != 0, 'a': D % 8 == 0 and (D // 8) % 2 != 0}[h[0][0]] for D, h in rows)
      and all((D // 8) % 4 == 1 if h[0][0] == 'b' else ((D // 8) % 4 == 3 if h[0][0] == 'a' else True) for D, h in rows))
check('finest quanta: b/6 at D = -24 (Q(sqrt-6), n = pq), c/3 at D = -84 (Q(sqrt-21), n = qs), a/3 at D = -168 (Q(sqrt-42), n = pqs); the room D = -56 hears only b, at b/2',
      best == {'b': (Fr(1, 6), -24), 'c': (Fr(1, 3), -84), 'a': (Fr(1, 3), -168)} and dict(rows)[-56] == [('b', Fr(1, 2), -7)])
check('single-point identities: f1(sqrt-6)^6 = 4 + 2 sqrt2 = 2 sqrt2 e^b; f(sqrt-21) f(sqrt(-7/3)) = sqrt2 e^(c/3); |eta(t)eta(6t)/(eta(2t)eta(3t))| = e^(-a/3) at t = i sqrt(7/6); |eta(i sqrt14) eta(i sqrt(7/2))/eta((1 + i sqrt14)/3)^2| = 2^(1/4) e^(-b/2)/sqrt3',
      float(G('abs(weber(I*sqrt(6), 1)^6 - 4 - 2*sqrt(2))')) < 1e-70
      and float(G('abs(weber(I*sqrt(21), 0)*weber(I*sqrt(7/3), 0) - sqrt(2)*exp(c/3))')) < 1e-70
      and float(G('my(t = I*sqrt(7/6)); abs(abs(eta(t,1)*eta(6*t,1)/(eta(2*t,1)*eta(3*t,1))) - exp(-a/3))')) < 1e-70
      and float(G('abs(abs(eta(I*sqrt(14),1)*eta(I*sqrt(7/2),1)/eta((1 + I*sqrt(14))/3,1)^2) - 2^(1/4)*exp(-b/2)/sqrt(3))')) < 1e-70)

print('(2) the ghosts of the three quotients over H')
pari.set_real_precision(50)
G('Hpol = t^8 + 4*t^6 + t^4 - 6*t^2 + 4; Hb = bnfinit(Hpol, 1); Hf = nfinit(Hpol); zb = apply(z -> Mod(z, Hpol), Hb.zk)')
G('r2 = Mod(nfroots(Hf, x^2 - 2)[1], Hpol)')
# 3-part of E/<P> through the egg
G('E2 = ellinit([1,0,1,-36,-70]); T = ellmul(E2, elltors(E2)[3][1], 2); Q5 = ellinit(ellminimalmodel(ellinit(ellisogeny(E2, T)[1])))')
pos = [int(G('onnode(E2, T, %d)' % p)) for p in (2, 7)]
def sel3(pol):
    G('Fp = %s; Fb = bnfinit(Fp, 1); Ff = nfinit(Fp); SB = idealprimedec(Fb, 7); SA = idealprimedec(Fb, 2); U3 = bnfunits(Fb, SB)' % pol)
    G('g3 = apply(g -> nfbasistoalg(Fb, nffactorback(Fb, g)), U3[1][1..#U3[1] - 1])')
    n = int(G('#g3'))
    sel = [e for e in itertools.product(range(3), repeat=n)
           if all(int(G('islcube(Fb, SA[%d], prod(i = 1, %d, g3[i]^%s[i]))' % (j + 1, n, list(e)))) for j in range(int(G('#SA'))))]
    G('Ls = %s; B3 = matimage(matrix(%d, #Ls, i, j, Mod(Ls[j][i], 3)))' % ([list(v) for v in sel], n))
    G('c3(el) = my(e = bnfisunit(Fb, el, U3)); Col(Mod(e[1..#e - 1], 3))')
    return len(sel)
s_q2 = sel3('t^2 - 2'); G('rr = Mod(t, Fp)'); q2ok = int(G('matrank(concat(B3, matconcat([c3(1 + rr), c3(3 + rr), c3(3 - rr)]))) == 3 && matrank(matconcat([c3(1 + rr), c3(3 + rr), c3(3 - rr)])) == 3'))
s_k = sel3('t^2 + 14')
s_h = sel3('t^8 + 4*t^6 + t^4 - 6*t^2 + 4'); G('rr = Mod(nfroots(Ff, x^2 - 2)[1], Fp)')
hok = int(G('my(M = matconcat([c3(1 + rr), c3(3 + rr), c3(3 - rr)])); matrank(M) == 3 && matrank(concat(B3, M)) == 3 && c3(7) == M[, 2] + M[, 3] && matrank(matconcat([c3(1 + rr), c3(7)])) == 2'))
check('E/<P> = 14a5 is the quotient of the egg by its 3-torsion T = (10, -30) (identity component at 2, node at 7); S^psihat(E/<P>) = <1 + sqrt2, 3 + sqrt2, 3 - sqrt2> of order 27 over Q(sqrt2) and over H, order 3 over K: 3-ghosts <[1 + sqrt2], [3 + sqrt2]> mod [7]',
      list(map(int, G('Q5[1..5]'))) == [1, 0, 1, -2731, -55146] and pos == [0, 1] and (s_q2, s_k, s_h) == (27, 3, 27) and q2ok and hok)
# 2-isogeny descents over H with local images sampled to |E(H_v)/2E(H_v)|
G('S = concat(idealprimedec(Hb, 2), idealprimedec(Hb, 7)); U = bnfunits(Hb, S); gens = apply(g -> Mod(nfbasistoalg(Hb, nffactorback(Hb, g)), Hpol), U[1]); ng = #gens')
G('ex2(d) = my(e = bnfisunit(Hb, d, U)); Col(Mod(e, 2))')
G('inS(SM, v) = matrank(concat(SM, v)) == matrank(SM)')
def twodesc(A, B, seed):
    G('A = %d; B = %d; A1 = -2*A; B1 = A^2 - 4*B' % (A, B))
    G('rE = apply(r -> Mod(r, Hpol), nfroots(Hb, x^2 + A*x + B)); rEp = apply(r -> Mod(r, Hpol), nfroots(Hb, x^2 + A1*x + B1))')
    G('imgP = vector(4, j, locimage(Hb, S[j], A1, B1, concat([B1], [r | r <- rEp]), [], 64)); imgQ = vector(4, j, locimage(Hb, S[j], A, B, concat([B], [r | r <- rE]), [], 64))')
    random.seed(seed); target = [64, 64, 4, 4]
    size = lambda j: 2 ** (int(G('#imgP[%d]' % j)) + int(G('#imgQ[%d]' % j)))
    for _ in range(80):
        if all(size(j) >= target[j - 1] for j in range(1, 5)): break
        G('cands = List()')
        for _ in range(300):
            co = [random.randint(-5, 5) for _ in range(8)]
            e = '+'.join('%d*zb[%d]' % (cc, i + 1) for i, cc in enumerate(co) if cc) or '1'
            G('listput(cands, (%s) * 2^%d * [1, 7, 1/7, r2, 1 + r2][%d])' % (e, random.randint(-8, 8), random.randint(1, 5)))
        G('cands = Vec(cands)')
        for j in range(1, 5):
            if size(j) < target[j - 1]:
                G('imgP[%d] = locimage(Hb, S[%d], A1, B1, imgP[%d], cands, 64); imgQ[%d] = locimage(Hb, S[%d], A, B, imgQ[%d], cands, 64)' % ((j,) * 6))
    sizes = [(2 ** int(G('#imgP[%d]' % j)), 2 ** int(G('#imgQ[%d]' % j))) for j in range(1, 5)]
    G('SelP = List(); SelQ = List(); forvec(e = vector(ng, i, [0, 1]), my(d = prod(i = 1, ng, gens[i]^e[i])); if (vecmin(vector(4, j, inspan(Hb, S[j], imgP[j], d))), listput(SelP, e~)); if (vecmin(vector(4, j, inspan(Hb, S[j], imgQ[j], d))), listput(SelQ, e~)))')
    G('SP = Mat(Vec(SelP))*Mod(1, 2); SQ = Mat(Vec(SelQ))*Mod(1, 2)')
    G('EpH = ellinit([0,A1,0,B1,0], Hf); EH = ellinit([0,A,0,B,0], Hf)')
    G('gP = Mat(apply(P -> ex2(if (P[1] == 0, B1, Mod(nfbasistoalg(Hb, P[1]), Hpol))), select(P -> #P > 1, elltors(EpH)[3])))')
    G('gQ = Mat(apply(P -> ex2(if (P[1] == 0, B, Mod(nfbasistoalg(Hb, P[1]), Hpol))), select(P -> #P > 1, elltors(EH)[3])))')
    return sizes, int(G('#SelP')), int(G('#SelQ')), int(G('matrank(gP)')), int(G('matrank(gQ)'))
sz5 = twodesc(-362, -7, 5)
g5 = int(G('my(M = matconcat([ex2(1 + r2), ex2(3 + r2)])); inS(SP, M[, 1]) && inS(SP, M[, 2]) && !inS(gP, M[, 1]) && matrank(concat(gP, M)) == matrank(gP) + 1'))
check('E/<P> -> E/<2P> (y^2 = x(x^2 - 362x - 7) -> x(x^2 + 724x + 131072)): local images 64 x 1, 64 x 1, 1 x 4, 1 x 4; |S^phi| = 16 over a torsion image of order 4, so Sha(E/<P>/H)[phi] = (Z/2)^2; 1 + sqrt2 and 3 + sqrt2 are ghosts and give the same class mod squares',
      sz5 == ([(64, 1), (64, 1), (1, 4), (1, 4)], 16, 1, 2, 0) and g5)
szE = twodesc(13, 128, 3)
gE = int(G('my(M = matconcat([ex2(1 + r2), ex2(3 + r2)])); inS(SQ, M[, 1]) && inS(SQ, M[, 2]) && !inS(gQ, M[, 1]) && matrank(concat(gQ, M)) == matrank(gQ) + 1'))
check('the egg (E -> E/<3P>, y^2 = x(x^2 + 13x + 128)): |S^phi| = 1, |S^phihat| = 16 over a torsion image of order 4; 1 + sqrt2 and 3 + sqrt2 are the same ghost class mod squares (mod cubes, on E/<2P>, they are independent)',
      szE[1:] == (1, 16, 0, 2) and gE)
G('LH = 2.1843972920826620651304566145921542838; E5 = ellinit([1,0,1,-2731,-55146]); L1 = lfun(E5, 1); tw(d) = lfun(ellinit(elltwist(E5, d)), 1)')
sha = [round(float(G('%s / ellbsd(ellinit(E5[1..5], nfinit(%s)))' % (L, pol)))) for L, pol in (('L1*tw(8)', 't^2 - 2'), ('L1*tw(-56)', 't^2 + 14'), ('L1*tw(8)*tw(-7)*tw(-56)', 'polredabs(polcompositum(t^2 - 2, t^2 + 7)[1])'), ('LH', 'Hpol'))]
print('   Sha_an(E/<P>) over Q(sqrt2), K, G, H:', sha, flush=True)
check('Sha_an(E/<P>) over Q(sqrt2), K, G, H = 9, 1, 9, 36: the 3-ghosts are born in Q(sqrt2), the 2-ghosts on the top floor H', sha == [9, 1, 9, 36])
print('%d/%d checks passed' % (sum(ok), len(ok)))
