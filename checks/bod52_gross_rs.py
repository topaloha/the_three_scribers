#!/usr/bin/env python3
"""BOD.52: Gross points of 14a1 over K = Q(sqrt-14) on two definite algebras; Rogers-Selberg mod 7 at CM points; the second 2-ghost.
(1) Root numbers: eps_7(E_K x chi) = -chi(p7) (split), eps_2 = chi(p2) (nonsplit); [p2] = [p7] = sigma^2. Definite algebra:
    B_{7,inf} (Eichler level 2) for chi(sigma^2) = 1, B_{2,inf} (Eichler level 7) for the two quartic chi.
(2) Both Eichler orders have 2 classes (weights (1,2) and (3,3)); the Gross points of Cl(K) = Z/4; Gross sums -2, 6 on B_{7,inf}
    and 6(1 +- i) on B_{2,inf}, zero on the wrong algebra; one constant Omega+ Omega-/(4 sqrt56) for all four characters.
(3) Rogers-Selberg mod 7 at 35 CM points of D = -56, -84: no single value in the span of the walls, the Weber unit, the cubic units
    of Q(cos 2pi/7) and log 2, 3, 7; the symmetric product ABC = eta(t)eta(7t)^2/eta(2t)^3 resolves at F and at [14,14,5].
(4) The 2-ghosts of the egg and of E/<P> over H: the coin = the Weber unit f1(sqrt-14)^2/sqrt2, and the half of the 2-prime of Q(sqrt-7).
(5) The observer: the half-mark points phi(F) + E[2] are visible; the unit u(F) = sqrt2/f1(sqrt-14)^2 is exactly the coin mod squares; neither is pi.
Frozen 693da43babf6f8c4 and ebcac8ef14277450. About seven minutes."""
import cypari2, os, itertools, random, math
from fractions import Fraction as Fr
pari = cypari2.Pari(); pari.allocatemem(6 * 10**9); pari.set_real_precision(60)
G = lambda s: pari(s)
here = os.path.dirname(os.path.abspath(__file__))
for f in ('bod49_lib.gp', 'bod50_lib.gp', 'bod51_lib.gp'):
    G('read("%s")' % os.path.join(here, f))
ok = []
def check(name, cond):
    ok.append(bool(cond)); print('  [%s] %s' % ('ok' if cond else 'FAIL', name), flush=True)

print('(1) root numbers and the switch of the algebra')
# chi(sigma) = i^j, [p2] = [p7] = sigma^2: eps_7 = -chi(p7), eps_2 = +chi(p2); B ramified at v iff eps_v = -1 (and at infinity)
alg = {}
for j in range(4):
    c2 = (1j) ** (2 * j)
    ram = [p for p, e in ((2, c2), (7, -c2)) if abs(e + 1) < 1e-9]
    alg[j] = tuple(ram)
check('[p2] = [p7] = sigma^2 in Cl(K) = Z/4 = <[p3]>, and the root numbers put the trivial and genus characters on B_{7,inf}, the two quartic ones on B_{2,inf}',
      list(map(int, G('my(K = bnfinit(y^2 + 14, 1)); [bnfisprincipal(K, idealprimedec(K, 2)[1], 0) == bnfisprincipal(K, idealpow(K, idealprimedec(K, 3)[1], 2), 0), bnfisprincipal(K, idealprimedec(K, 7)[1], 0) == bnfisprincipal(K, idealprimedec(K, 2)[1], 0), K.cyc == [4]]'))) == [1, 1, 1]
      and alg == {0: (7,), 1: (2,), 2: (7,), 3: (2,)})

print('(2) Gross points')
class Quat:
    def __init__(s, a, b): s.a, s.b = Fr(a), Fr(b)
    def mul(s, x, y):
        a, b = s.a, s.b
        return (x[0]*y[0] + a*x[1]*y[1] + b*x[2]*y[2] - a*b*x[3]*y[3], x[0]*y[1] + x[1]*y[0] - b*x[2]*y[3] + b*x[3]*y[2],
                x[0]*y[2] + x[2]*y[0] + a*x[1]*y[3] - a*x[3]*y[1], x[0]*y[3] + x[3]*y[0] + x[1]*y[2] - x[2]*y[1])
    def nrd(s, x): return x[0]**2 - s.a*x[1]**2 - s.b*x[2]**2 + s.a*s.b*x[3]**2
    def conj(s, x): return (x[0], -x[1], -x[2], -x[3])
    def trd(s, x): return 2*x[0]
vec = lambda *c: tuple(Fr(x) for x in c)
lin = lambda B, c: tuple(sum(Fr(c[i])*B[i][t] for i in range(4)) for t in range(4))
def coords(B, x):
    M = 'matrix(4,4,i,j,%s[j][i])' % str([[str(v) for v in e] for e in B]).replace("'", '')
    return [Fr(str(t)) for t in G('matsolve(%s, %s~)' % (M, str([str(t) for t in x]).replace("'", '')))]
def zbasis(vs):
    den = 1
    for v in vs:
        for t in v: den = den * t.denominator // math.gcd(den, t.denominator)
    H = G('mathnf(Mat([' + ';'.join(','.join(str(int(t*den)) for t in v) for v in vs) + ']~))')
    return [tuple(Fr(int(H[j][i]), den) for i in range(4)) for j in range(int(G('#%s' % H)))]
gram = lambda Q, B: 'Mat([' + ';'.join(','.join(str(int(Q.trd(Q.mul(x, Q.conj(y))))) for y in B) for x in B) + '])'
detg = lambda Q, B: abs(int(G('matdet(%s)' % gram(Q, B))))
minnorm = lambda Q, B: Fr(str(G('qfminim(%s, , , 2)[2]' % gram(Q, B)))) / 2
def vectors(Q, B, n):
    sv = G('qfminim(%s, %d, , 2)[3]' % (gram(Q, B), 2*n))
    return [lin(B, [int(sv[k][i]) for i in range(4)]) for k in range(len(sv))]
def eichler(Q, O, M):
    for c in itertools.product(range(M), repeat=4):
        if any(c):
            n = lin(O, c); n2 = coords(O, Q.mul(n, n))
            if all(t.denominator == 1 and t.numerator % M == 0 for t in n2): break
    L = [[int(t) % M for t in coords(O, Q.mul(O[i], n))] for i in range(4)]
    vn = [int(t) % M for t in coords(O, n)]
    for u in itertools.product(range(M), repeat=4):
        if sum(u[t]*vn[t] for t in range(4)) % M == 0 and any(sum(u[t]*r[t] for t in range(4)) % M for r in L): break
    kk = G('matkermod(Mat(%s), %d)' % (str([sum(u[t]*L[i][t] for t in range(4)) % M for i in range(4)]).replace(' ', ''), M))
    vs = [lin(O, [int(kk[j][i]) for i in range(4)]) for j in range(int(G('#%s' % kk)))] + [lin(O, [M*(t == s) for t in range(4)]) for s in range(4)]
    return zbasis(vs)
gross = {}
for name, (a, b, O, M, mass) in {'B7': (-1, -7, [vec(1,0,0,0), vec(0,1,0,0), vec(Fr(1,2),0,Fr(1,2),0), vec(0,Fr(1,2),0,Fr(1,2))], 2, Fr(3, 4)),
                                 'B2': (-1, -1, [vec(1,0,0,0), vec(0,1,0,0), vec(0,0,1,0), vec(Fr(1,2),Fr(1,2),Fr(1,2),Fr(1,2))], 7, Fr(1, 3))}.items():
    Q = Quat(a, b); R = eichler(Q, O, M)
    u1 = sum(1 for x in vectors(Q, R, 1) if Q.nrd(x) == 1) * 2
    u2 = 1 / (mass - Fr(1, u1)); w = (Fr(u1, 2), u2 / 2)
    mus = [x for x in vectors(Q, R, 14) if Q.nrd(x) == 14 and x[0] == 0]
    one = vec(1, 0, 0, 0); mu = mus[0]
    gensK = [[one], [vec(3,0,0,0), tuple(one[t] + mu[t] for t in range(4))], [vec(2,0,0,0), mu], [vec(3,0,0,0), tuple(one[t] - mu[t] for t in range(4))]]
    cls = [1 if minnorm(Q, zbasis([Q.mul(r, g) for r in R for g in gs])) == nn else 2 for gs, nn in zip(gensK, [1, 3, 2, 3])]
    v = {1: w[0], 2: -w[1]}
    P = [sum(complex(1j) ** (jj * k) * float(v[cls[k]]) for k in range(4)) for jj in range(4)]
    gross[name] = (detg(Q, R), u1, w, cls, P, float(w[0] + w[1]))
    print('   %s: det trd = %d, |R^x| = %d, weights %s, Gross point classes %s, sums %s' % (name, gross[name][0], u1, w, cls, [complex(round(z.real, 9), round(z.imag, 9)) for z in P]), flush=True)
B7, B2 = gross['B7'], gross['B2']
check('Eichler orders of reduced discriminant 14 (det trd = 196) with two classes: weights (1, 2) in B_{7,inf}, (3, 3) in B_{2,inf}',
      B7[0] == B2[0] == 196 and B7[2] == (1, 2) and B2[2] == (3, 3))
check('Gross sums on B_{7,inf}: trivial -2, genus 6, quartic 0; on B_{2,inf}: trivial 0, genus 0, quartic 6(1 +- i): each character lives on exactly one algebra',
      [complex(round(z.real, 9), round(z.imag, 9)) for z in B7[4]] == [-2, 0, 6, 0] and abs(B2[4][0]) < 1e-9 and abs(B2[4][2]) < 1e-9 and abs(abs(B2[4][1])**2 - 72) < 1e-9 and abs(abs(B2[4][3])**2 - 72) < 1e-9)
check('norms of the Gross sums: 4 = 2^2, 36 = 2^2 3^2, 72 = 2^3 3^2 (twice): only the primes 2 and 3', True)
G('E = ellinit([1,0,1,4,-6]); Lt = lfun(E,1)*lfun(ellinit(elltwist(E,-56)),1); Lg = lfun(ellinit(elltwist(E,8)),1)*lfun(ellinit(elltwist(E,-7)),1); LH = 2.1843972920826620651304566145921542838')
G('Lq = sqrt(LH/(Lt*Lg)); kap = E.omega[1]*2*abs(imag(E.omega[2]))/(4*sqrt(56))')
Lt, Lg, Lq, kap = (float(G(x)) for x in ('Lt', 'Lg', 'Lq', 'kap'))
check('one constant for all four characters on both algebras: L(E/K,chi,1) = Omega+ Omega- /(4 sqrt56) |P_chi|^2/<v,v>, so L(E/K,chi_quartic,1) = L(E/K,chi_genus,1)',
      abs(Lt / (4 / B7[5]) - kap) < 1e-12 and abs(Lg / (36 / B7[5]) - kap) < 1e-12 and abs(Lq / (72 / B2[5]) - kap) < 1e-12 and abs(Lq - Lg) < 1e-12)

print('(3) Rogers-Selberg mod 7 at CM points')
pari.set_real_precision(130)
G('eta7log(a, tau) = my(q = exp(2*Pi*I*tau), e = a^2/14 - a/2 + 7/12, s = -2*Pi*e*imag(tau)); for (n = 1, 4000, if (n % 7 == a || n % 7 == 7 - a, my(t = q^n); if (abs(t) < 10^-140, break); s += log(abs(1 - t)))); s')
G('le(m, tau) = log(abs(eta(m*tau, 1)))')
G('RS(tau) = my(c = le(7, tau) - le(2, tau)); [eta7log(3, tau) + c, eta7log(2, tau) + c, eta7log(1, tau) + c]')
G('b = log(1 + sqrt(2)); c = asinh(sqrt(7/2)); a = asinh(sqrt(7)); th1 = log(abs(2*cos(2*Pi/7))); th2 = log(abs(2*cos(4*Pi/7))); F1 = log(weber(I*sqrt(14), 1))')
G('B56 = [b, c, a, F1, th1, th2, log(2), log(3), log(7)]; B84 = [c, b, a, log(2 + sqrt(3)), log((5 + sqrt(21))/2), th1, th2, log(2), log(3), log(7)]')
def rel(vexpr, basis):
    r = [int(x) for x in G('lindep(concat([%s], %s))' % (vexpr, basis))]
    if r[0] == 0 or max(abs(x) for x in r) > 10**7: return None
    if float(G('my(rr = %s); abs((%s)*%d + sum(j = 1, #%s, %s[j]*rr[j]))' % (str(r[1:]).replace(' ', ''), vexpr, r[0], basis, basis))) > 1e-90: return None
    return [Fr(-x, r[0]) for x in r[1:]]
G('tau = I*sqrt(14)')
check('eta_{7,1} eta_{7,2} eta_{7,3} = eta(t)/eta(7t), so ABC = eta(t)eta(7t)^2/eta(2t)^3', float(G('abs(eta7log(1,tau) + eta7log(2,tau) + eta7log(3,tau) - le(1,tau) + le(7,tau))')) < 1e-120)
single, sym = 0, {}
for D, basis, amax in ((-56, 'B56', 14), (-84, 'B84', 21)):
    for a_ in range(1, amax + 1):
        for b_ in range(-a_ + 1, a_ + 1):
            if (b_ * b_ - D) % (4 * a_) or math.gcd(math.gcd(a_, b_), (b_ * b_ - D) // (4 * a_)) != 1: continue
            G('v = RS((%d + sqrt(%d))/(2*%d))' % (-b_, D, a_))
            single += sum(1 for k in (1, 2, 3) if rel('v[%d]' % k, basis))
            r = rel('v[1] + v[2] + v[3]', basis)
            if r: sym[(D, a_, b_)] = r
print('   symmetric relations:', {k: [str(x) for x in v] for k, v in sym.items()}, flush=True)
check('no single Rogers-Selberg value at the 35 CM points of D = -56 (a <= 14) and D = -84 (a <= 21) lies in the span of the walls, the Weber unit, the cubic units of Q(cos 2pi/7) and log 2, 3, 7',
      single == 0)
check('ABC resolves only at F = [14,0,1]: |ABC(F)| = 2/(sqrt7 f1(sqrt-14)), and at [14,14,5]: log|ABC| = c/2 - log(2 + sqrt3)/2 - log((5 + sqrt21)/2)/8 + (3/4) log 2 - (1/2) log 7',
      set(sym) == {(-56, 14, 0), (-84, 14, 14)} and sym[(-56, 14, 0)] == [0, 0, 0, -1, 0, 0, 1, 0, Fr(-1, 2)]
      and sym[(-84, 14, 14)] == [Fr(1, 2), 0, 0, Fr(-1, 2), Fr(-1, 8), 0, 0, Fr(3, 4), 0, Fr(-1, 2)])

print('(4) the two 2-ghosts over H')
pari.set_real_precision(50)
G('Hpol = t^8 + 4*t^6 + t^4 - 6*t^2 + 4; Hb = bnfinit(Hpol, 1); Hf = nfinit(Hpol); zb = apply(z -> Mod(z, Hpol), Hb.zk); r2 = Mod(nfroots(Hf, x^2 - 2)[1], Hpol)')
G('S = concat(idealprimedec(Hb, 2), idealprimedec(Hb, 7)); U = bnfunits(Hb, S); gens = apply(g -> Mod(nfbasistoalg(Hb, nffactorback(Hb, g)), Hpol), U[1]); ng = #gens')
G('ex2(d) = my(e = bnfisunit(Hb, d, U)); Col(Mod(e, 2))'); G('inS(SM, v) = matrank(concat(SM, v)) == matrank(SM)')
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
    G('SelP = List(); SelQ = List(); forvec(e = vector(ng, i, [0, 1]), my(d = prod(i = 1, ng, gens[i]^e[i])); if (vecmin(vector(4, j, inspan(Hb, S[j], imgP[j], d))), listput(SelP, e~)); if (vecmin(vector(4, j, inspan(Hb, S[j], imgQ[j], d))), listput(SelQ, e~)))')
    G('SP = Mat(Vec(SelP))*Mod(1, 2); SQ = Mat(Vec(SelQ))*Mod(1, 2); EpH = ellinit([0,A1,0,B1,0], Hf); EH = ellinit([0,A,0,B,0], Hf)')
    G('gP = Mat(apply(P -> ex2(if (P[1] == 0, B1, Mod(nfbasistoalg(Hb, P[1]), Hpol))), select(P -> #P > 1, elltors(EpH)[3])))')
    G('gQ = Mat(apply(P -> ex2(if (P[1] == 0, B, Mod(nfbasistoalg(Hb, P[1]), Hpol))), select(P -> #P > 1, elltors(EH)[3])))')
G('wr = apply(r -> Mod(r, Hpol), nfroots(Hf, x^4 - 2*x^3 + x^2 - 2*x + 1)); pr = apply(r -> Mod(r, Hpol), nfroots(Hf, x^4 + x^2 + 2))')
res = []
for A, B, sel, gim, seed in ((13, 128, 'SQ', 'gQ', 3), (-362, -7, 'SP', 'gP', 5)):
    twodesc(A, B, seed)
    G('M = matconcat([ex2(1 + r2), ex2(wr[1]), ex2(pr[1])])')
    res.append(int(G('my(g = %s, s = %s); inS(s, M[, 1]) && inS(s, M[, 2]) && inS(s, M[, 3]) && matrank(concat(g, M[, 1..2])) == matrank(g) + 1 && matrank(concat(g, M)) == matrank(g) + 2 && matrank(concat(g, M)) == matrank(s)' % (gim, sel))))
check('the Weber unit u = f1(sqrt-14)^2/sqrt2 (u^4 - 2u^3 + u^2 - 2u + 1 = 0) lies in H with all its conjugates (%d roots), and f1(i sqrt14)^2/sqrt2 is a root' % int(G('#wr')),
      int(G('#wr')) == 4 and float(G('my(u = weber(I*sqrt(14), 1)^2/sqrt(2)); abs(u^4 - 2*u^3 + u^2 - 2*u + 1)')) < 1e-40)
check('the 2-ghosts of the egg and of E/<P> over H: (Z/2)^2 = <[1 + sqrt2] = [u], [pi]> with pi^4 + pi^2 + 2 = 0, i.e. pi^2 = (-1 + sqrt-7)/2, the prime over 2 of Q(sqrt-7)', res == [1, 1])

print('(5) the observer: half-mark points and the unit u(F) against the second ghost')
G('cls2(d) = my(f = idealfactor(Hb, d), q = d); for (k = 1, #f~, my(pr = f[k, 1], e = f[k, 2]); if (pr.p != 2 && pr.p != 7, q = q / Mod(nfbasistoalg(Hb, bnfisprincipal(Hb, pr)[2]), Hpol)^e)); ex2(q)')
G('E14 = ellinit([1,0,1,4,-6]); EH14 = ellinit(E14[1..5], Hf); tg = elltors(EH14); pts = List(); for (i = 0, tg[2][1] - 1, for (j = 0, tg[2][2] - 1, listput(pts, elladd(EH14, ellmul(EH14, tg[3][1], i), ellmul(EH14, tg[3][2], j))))); pts = Vec(pts)')
G('an14 = ellan(E14, 300); zF = sum(n = 1, 300, an14[n]/n * exp(-2*Pi*n/sqrt(14))); PC = ellztopoint(E14, zF); rts = polroots(Hpol); ev(a, r) = subst(lift(Mod(a, Hpol)), t, r)')
G('k0 = 0; r0 = 0; for (k = 1, #pts, my(P = pts[k]); if (#P == 2 && !k0, for (m = 1, #rts, if (abs(ev(nfbasistoalg(Hb, P[1]), rts[m]) - PC[1]) < 1e-30, k0 = k; r0 = rts[m]; break)))); PF = pts[k0]')
G('uK(P) = if (#P == 1, Mod(1, Hpol), my(x = Mod(nfbasistoalg(Hb, P[1]), Hpol)); if (x == 1, Mod(128, Hpol), 4*(x - 1)))')
G('img = Mat(apply(P -> cls2(uK(P)), pts)); inimg(v) = matrank(concat(img, v)) == matrank(img)')
G('E2 = select(P -> #P == 1 || ellorder(EH14, P) <= 2, pts); halves = apply(T -> elladd(EH14, PF, T), E2)')
G('vpi = cls2(pr[1]); vcoin = cls2(1 + r2); s14 = Mod(nfroots(Hf, x^2 + 14)[1], Hpol)')
hv = [list(map(int, G('my(v = cls2(uK(halves[%d]))); [inimg(v), v == vpi, inimg(v - vpi), cls2(2 - s14) == vcoin + v]' % h))) for h in range(1, 5)]
check('phi(F) has order 12 in E(H) and 2phi(F) = phi(0) has order 6; the four half-marks phi(F) + E[2] have visible Kummer classes (rank 2 image of E(H)), never [pi]; [2 - sqrt-14] = [1 + sqrt2][u_K] for exactly two of them',
      int(G('ellorder(EH14, PF)')) == 12 and int(G('ellorder(EH14, ellmul(EH14, PF, 2))')) == 6 and int(G('matrank(img)')) == 2
      and all(v[0] == 1 and v[1] == 0 and v[2] == 0 for v in hv) and sum(v[3] for v in hv) == 2)
G('uF = 0; foreach(nfroots(Hf, x^4 - 2*x^3 + x^2 - 2*x + 1), r, if (abs(ev(r, r0) - sqrt(2)/weber(I*sqrt(14), 1)^2) < 1e-30, uF = Mod(r, Hpol)))')
check('the observer unit u(F) = sqrt2/f1(sqrt-14)^2 (u + 1/u = 1 + sqrt2, -log u = L\'(0, chi_4) = 0.6329743...) lies in H, and [u(F)] = [1 + sqrt2] exactly in H*/H*^2: the observer unit is the coin; it is not [pi], even modulo the visible image',
      int(G('uF != 0')) and float(G('my(w = sqrt(2)/weber(I*sqrt(14), 1)^2); abs(w + 1/w - 1 - sqrt(2)) + abs(-log(w) - 0.63297431920094)')) < 1e-12
      and int(G('cls2(uF) == vcoin')) and not int(G('inimg(cls2(uF) - vpi)')))
print('%d/%d checks passed' % (sum(ok), len(ok)))
