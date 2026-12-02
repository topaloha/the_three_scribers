#!/usr/bin/env python3
"""BOD.60: the boundary at 7 and epsilon; the theta-characteristic refinement of Cassels-Tate on Sha(egg/H)[2].
(1) Components at 7 (7-adic Tate parameter of the torsion): room I3: P..5P -> 2/3, 1/3, 0, 2/3, 1/3; egg I6: 5/6, 2/3, 1/2, 1/3, 1/6;
    14a4 I1: all 0; 14a6 I2: 1/2, 0, 1/2, 0, 1/2.
(2) Boundary of a symbol with torsion divisors at a split prime of type I_N: +-(1/3N) sum_x beta_x B3(a(x)) (Schappacher-Scholl 1991,
    Prop. 3.2; non-split primes give 0). The dilogarithm coordinates in units 2 pi L'(14a, 0) split as I(x) + kappa B3(a_7(x)) eps:
    room kappa = 27 = 3 N^2, I = -1/2, -1/2; egg kappa = -108 = -3 N^2, I = -1/2, 0; on 14a4, 14a6 B3 = 0 and the coordinates are rational.
(3) Across the hexagon pencil: a single-point dilogarithm is a rational multiple of 2 pi L'(E_k, 0) iff B3 vanishes at every split prime.
(4) Boyd's identity m(P_k) = r L'(E_k, 0) holds at all tested integer k, and the boundary of the marked divisor vanishes there
    (k = 9: torsion Z/6 x Z/2, the marked point is the one on components 1/3, 2/3 of the I6 fibre at 3).
(5) eps = [D(P) - D(2P)]/(4 pi L') = 0.11898567069222914587 has no relation with L(E x chi, 1), L(E x chi, 2) (chi cubic of conductor 7),
    their products, quadratic-twist L(E x chi_d, 2), log 2, log 3, log 7.
(6) The odd theta characteristic: theta[1/2,1/2](0) = 0 and the three even theta-nulls are nonzero at tau_egg, so Mumford's parity form
    of the origin is q_O(x) = 1 on all three nonzero points of E'[2]: Arf 1.
(7) q_O is the only Sp(2, F2)-invariant refinement; its pull-back along any of the six symplectic isomorphisms (Sha[2], CT) -> (E'[2], e2)
    is the same form (q = 1 on coin, pi, coin*pi): the theta-characteristic refinement is choice-free and has Arf invariant 1 (Q8).
(8) The arithmetic breaks the symmetry: over every proper subfield (S-units for S = {2, 7} plus class-group Selmer elements, modulo squares
    of H and the visible classes), coin is born in Q(sqrt2), pi only in the quartics t^4 - t^3 + t + 1 over Q(sqrt-7), coin*pi in no proper
    subfield: degrees 2, 4, 8. The D4 refinement with Y = coin*pi (Arf 0) is also definable; no canonical refinement of CT is known.
Frozen ba8d5154d9964819 before computing. About a minute."""
import cypari2, itertools
from fractions import Fraction as Fr
from mpmath import mp, mpf, mpc, pi, exp, log, polylog, arg, im, quad, sqrt, acos, cos, nstr, pslq
pari = cypari2.Pari(); pari.allocatemem(4 * 10**9); pari.set_real_precision(45)
G = lambda s: pari(s)
mp.dps = 36
ok = []
def check(name, cond):
    ok.append(bool(cond)); print('  [%s] %s' % ('ok' if cond else 'FAIL', name), flush=True)
def M(s): return mpf(str(G(s)))
def B3(a):
    a = a - (a.numerator // a.denominator); return a**3 - Fr(3, 2)*a**2 + Fr(1, 2)*a
def Dbw(z):
    z = mpc(z); return im(polylog(2, z)) + arg(1 - z)*log(abs(z))
def DE(z, tau):
    q = exp(2j*pi*tau); x = exp(2j*pi*z); S = Dbw(x)
    for n in range(1, 3000):
        t = Dbw(x*q**n) - Dbw(q**n/x); S += t
        if abs(q**n) < mpf(10)**(-38): break
    return S
def comps(p, mults):
    G('Ep = ellinit(E, O(%d^30)); vq = valuation(Ep.tate[3], %d)' % (p, p))
    vq = int(G('vq'))
    return vq, [Fr(int(G('valuation(ellpointtoz(Ep, ellmul(E, Q, %d)), %d)' % (m, p))), vq) for m in mults]
def dcoords(mults):
    G('w1 = E.omega[1]; tt = E.omega[2]/w1; if (imag(tt) < 0, tt = -tt)')
    tau = mpc(M('real(tt)'), M('imag(tt)'))
    out = []
    for m in mults:
        G('z = ellpointtoz(E, ellmul(E, Q, %d))/w1' % m)
        out.append(DE(mpc(M('real(z)'), M('imag(z)')), tau))
    return out

print('(1)-(2) the boundary at 7 on the class 14a')
G('Lp14 = 14*lfun(ellinit([1,0,1,4,-6]), 2)/(4*Pi^2)')
u14 = 2*pi*M('Lp14')
cls = {}
for lab, ai in (('14a1', '[1,0,1,4,-6]'), ('14a2', '[1,0,1,-36,-70]'), ('14a4', '[1,0,1,-1,0]'), ('14a6', '[1,0,1,-11,12]')):
    G('E = ellinit(%s); Q = elltors(E)[3][1]' % ai)
    N7, a = comps(7, range(1, 6))
    d = [x/u14 for x in dcoords((1, 2))]
    cls[lab] = (N7, a, d)
check('components at 7: room I3 (2/3, 1/3, 0, 2/3, 1/3), egg I6 (5/6, 2/3, 1/2, 1/3, 1/6), 14a4 I1 (all 0), 14a6 I2 (1/2, 0, 1/2, 0, 1/2)',
      [str(x) for x in cls['14a1'][1]] == ['2/3', '1/3', '0', '2/3', '1/3'] and cls['14a1'][0] == 3
      and [str(x) for x in cls['14a2'][1]] == ['5/6', '2/3', '1/2', '1/3', '1/6'] and cls['14a2'][0] == 6
      and all(x == 0 for x in cls['14a4'][1]) and [str(x) for x in cls['14a6'][1]] == ['1/2', '0', '1/2', '0', '1/2'])
eps = (cls['14a1'][2][1] - cls['14a1'][2][0])/2      # room: D(P) = -1/2 - eps, D(2P) = -1/2 + eps with P = (9, 23)
def dec(lab, I, kappa):
    N7, a, d = cls[lab]
    return max(abs(d[j] - (I[j] + kappa*mpf(B3(a[j]).numerator)/B3(a[j]).denominator*eps)) for j in (0, 1))
check('D(x)/(2 pi L\') = I(x) + kappa B3(a_7(x)) eps: room kappa = 27 = 3N^2, I = (-1/2, -1/2); egg kappa = -108 = -3N^2, I = (-1/2, 0); eps = 0.11898567069222914587; '
      '14a4 (-5/18, 1/9) and 14a6 (8/9, 7/9) rational, B3 = 0 there',
      abs(eps - mpf('0.11898567069222914586872381348')) < 1e-28
      and dec('14a1', (-mpf(1)/2, -mpf(1)/2), 27) < 1e-30 and dec('14a2', (-mpf(1)/2, mpf(0)), -108) < 1e-30
      and max(abs(cls['14a4'][2][0] + mpf(5)/18), abs(cls['14a4'][2][1] - mpf(1)/9), abs(cls['14a6'][2][0] - mpf(8)/9), abs(cls['14a6'][2][1] - mpf(7)/9)) < 1e-30)

print('(3)-(4) the hexagon pencil')
def kink(k):
    us = []
    for (A, B, C) in ((4, -4, -k), (4, 4, -k)):
        D = B*B - 4*A*C
        if D >= 0:
            for r in ((-B + sqrt(D))/(2*A), (-B - sqrt(D))/(2*A)):
                if 0 < r < 1: us.append(r)
    return [mpf(0)] + sorted(set(2*acos(x) for x in us)) + [pi]
def m1(k):
    def L(al):
        x = cos(al/2); a = 4*x*x - k; b = 4*x
        return log((abs(a) + sqrt(a*a - b*b))/2) if abs(a) >= abs(b) else log(abs(b)/2)
    return quad(L, kink(k))/pi
def isrational(v, H=10**4):
    r = Fr(str(G('bestappr(%s, %d)' % (nstr(v, 32), H))))
    return abs(v - mpf(r.numerator)/r.denominator) < mpf(10)**(-26), r
single_ok, boyd_ok, nsingle, nboyd = 0, 0, 0, 0
for k in (1, 2, 3, 4, 5, 6, 7, -2, -3, -4, -5, -6, -7, -8, 9, 10, 11, 12, -9, -10, 13, 15, 16, 24):
    G('E = ellminimalmodel(ellinit(ellfromeqn((1+x)*(1+y)*(x+y) - (%d)*x*y))); N = ellglobalred(E)[1]; T = elltors(E)' % k)
    G('Lp = ellrootno(E)*N*lfun(E, 2)/(4*Pi^2)'); uk = 2*pi*M('Lp')
    split = [int(p) for p in G('factor(N)[,1]~') if int(G('elllocalred(E, %d)[2]' % int(p))) >= 5 and int(G('ellap(E, %d)' % int(p))) == 1]
    G('pts = List(); for (i = 0, T[2][1] - 1, for (j = 0, if (#T[2] > 1, T[2][2] - 1, 0), my(R = elladd(E, ellmul(E, T[3][1], i), if (#T[2] > 1, ellmul(E, T[3][2], j), [0]))); if (R != [0] && ellorder(E, R) == 6, listput(pts, R))))')
    mk = m1(mpf(k))
    rat_m, r = isrational(mk/(uk/(2*pi)))
    marked_ok = False
    for i in range(1, int(G('#pts')) + 1):
        G('Q = pts[%d]' % i)
        d = [x/uk for x in dcoords((1, 2))]
        bnd = [sum(B3(a) for a in comps(p, (1, 2))[1]) for p in split]
        single_pred = all(B3(comps(p, (1,))[1][0]) == 0 for p in split)
        nsingle += 1; single_ok += (isrational(d[0])[0] == single_pred)
        if abs(abs(3/pi*(d[0] + d[1])*uk) - mk) < 1e-25:
            marked_ok = all(b == 0 for b in bnd)
    nboyd += 1; boyd_ok += (rat_m and marked_ok)
check('single points: D(Q)/(2 pi L\') rational iff B3(a_p(Q)) = 0 at every split prime (all order-6 points of %d curves of the pencil): %d/%d' % (nboyd, single_ok, nsingle),
      single_ok == nsingle)
check('Boyd identities: m(P_k)/L\'(E_k, 0) rational and the marked divisor has zero boundary at every split prime: %d/%d (k = 9 included)' % (boyd_ok, nboyd),
      boyd_ok == nboyd)

print('(5) eps is not a twisted L-value')
mp.dps = 50
pari.set_real_precision(60)
G('E = ellinit([1,0,1,4,-6]); L2 = lfun(E, 2); Lp = 14*L2/(4*Pi^2); L1 = lfun(E, 1); Wp = E.omega[1]; g7 = znstar(7, 1); an = ellan(E, 300000)')
G('chv(a) = if (a % 7 == 0, 0, exp(2*Pi*I*chareval(g7, [2], a)))')
G('cf = vector(300000, n, chv(n)*an[n]); Lc = lfuncreate([cf, 1, [0, 1], 2, 98, 0]); w = lfunrootres(Lc)[3]; Lc = lfuncreate([cf, 1, [0, 1], 2, 98, w])')
G('A2 = lfun(Lc, 2); A1 = lfun(Lc, 1); eps = %s; X = eps*2*Pi*Lp' % nstr(eps, 34))
fe = int(G('lfuncheckfeq(Lc)'))
rels = [G('lindep(%s)' % v) for v in ('[X, L2, real(A2), imag(A2)]', '[X, 7/Pi*L2, real(98/(2*Pi)*A2), imag(98/(2*Pi)*A2)]',
                                       '[X, L2, real(A2*conj(A1))/Wp, imag(A2*conj(A1))/Wp, real(A2*A1)/Wp, imag(A2*A1)/Wp]',
                                       '[X, L2, real(A1)*L2/Wp, imag(A1)*L2/Wp]', '[eps, 1, log(2)/Lp, log(3)/Lp, log(7)/Lp]')]
quad_ok = True
for dd in (-3, -4, -7, 8, -8, 5, -24, 21):
    G('Et = ellinit(elltwist(E, %d)); Lt = lfun(Et, 2)' % dd)
    rr = G('lindep([eps*Lp, Lp, Lt, Lt/Pi, Lt*Pi])'); quad_ok &= max(abs(int(c)) for c in rr) > 10**6
check('the cubic twist (conductor 98) passes its functional equation (%d) and eps has no relation (coefficients > 1e6) with L(E x chi, 2), L(E x chi, 1), '
      'their Rankin-Selberg products, eight quadratic-twist L(E x chi_d, 2), or log 2, log 3, log 7 over L\'' % fe,
      fe < -100 and all(max(abs(int(c)) for c in r) > 10**6 for r in rels) and quad_ok)
mp.dps = 36; pari.set_real_precision(45)

print('(6)-(7) the theta-characteristic refinement')
def th(a, b, tau, z=0):
    s = mpc(0)
    for n in range(-40, 41):
        r = n + mpf(a)/2; s += exp(pi*1j*r*r*tau + 2j*pi*r*(z + mpf(b)/2))
    return s
te = mpc('0.313853314717520686', '0.0781912297724738985')
nulls = {(a, b): abs(th(a, b, te)) for a in (0, 1) for b in (0, 1)}
qO = {(0, 0): 0, (1, 0): 1, (0, 1): 1, (1, 1): 1}   # parity of theta characteristic shifted by x from the odd one
check('at tau_egg: theta[1/2,1/2](0) = 0, the three even theta-nulls are nonzero, so the origin (odd) gives q_O(x) = 1 for x != 0 on E\'[2]: Arf(q_O) = 1',
      nulls[(1, 1)] < 1e-30 and min(nulls[(0, 0)], nulls[(1, 0)], nulls[(0, 1)]) > 1e-3)
V = [(1, 0), (0, 1), (1, 1)]
om = lambda a, b: (a[0]*b[1] - a[1]*b[0]) % 2
mats = [m for m in itertools.product(range(2), repeat=4) if (m[0]*m[3] - m[1]*m[2]) % 2 == 1]
app = lambda m, v: ((m[0]*v[0] + m[1]*v[1]) % 2, (m[2]*v[0] + m[3]*v[1]) % 2)
pulls = set(tuple(qO[app(m, v)] for v in V) for m in mats)
refs = [r for r in itertools.product(range(2), repeat=3)
        if all((dict(zip(V, r))[((a[0] + b[0]) % 2, (a[1] + b[1]) % 2)] - dict(zip(V, r))[a] - dict(zip(V, r))[b]) % 2 == om(a, b) for a in V for b in V if a != b)]
orbits = {r: set(tuple(r[V.index(app(m, v))] for v in V) for m in mats) for r in refs}
check('pull-backs of q_O along the 6 symplectic isomorphisms coincide (q = 1 on coin, pi, coin*pi); q_O is the only Sp(2, F2)-fixed refinement, '
      'the three D4 refinements form one orbit',
      pulls == {(1, 1, 1)} and len(refs) == 4 and orbits[(1, 1, 1)] == {(1, 1, 1)}
      and all(len(orbits[r]) == 3 for r in refs if r != (1, 1, 1)))

print('(8) the arithmetic of the three classes')
import itertools as it
G('Hpol = polredabs(t^8 + 4*t^6 + t^4 - 6*t^2 + 4); Hn = nfinit(Hpol); s2 = nfroots(Hn, x^2 - 2)[1]; p1 = nfroots(Hn, x^4 + x^2 + 2)[1]')
G('issq(a) = #nfroots(Hn, x^2 - lift(a)) > 0')
G('subs = concat(nfsubfields(Hpol, 2), nfsubfields(Hpol, 4))')
born = {'coin': [], 'pi': [], 'coin*pi': []}
for i in range(1, int(G('#subs')) + 1):
    G('L = subs[%d]; Lpol = L[1]; emb = L[2]; bL = bnfinit(subst(Lpol, t, y), 1)' % i)
    G('S = concat(idealprimedec(bL, 2), idealprimedec(bL, 7)); su = bnfsunit(bL, S)')
    G('cyc = bL.clgp.cyc; extra = []; for (j = 1, #cyc, if (cyc[j] % 2 == 0, my(id = idealpow(bL, bL.clgp.gen[j], cyc[j])); extra = concat(extra, [bnfisprincipal(bL, id)[2]])))')
    G('gens = concat(concat(concat(bL.fu, [bL.tu[2]]), su[1]), extra)')
    G('img = vector(#gens, j, Mod(subst(lift(nfbasistoalg(bL, gens[j])), y, emb), Hpol))')
    r = int(G('#img'))
    for name, el in (('coin', '1 + s2'), ('pi', 'p1'), ('coin*pi', '(1 + s2)*p1')):
        hit = False
        for mask in it.product((0, 1), repeat=r):
            G('pv = %s' % '*'.join(['1'] + ['img[%d]' % (j + 1) for j in range(r) if mask[j]]))
            if any(int(G('issq((%s)*(%s)*pv)' % (el, v))) for v in ('1', '-1', 's2', '-s2')):
                hit = True; break
        if hit: born[name].append(str(G('polredabs(Lpol)')))
check('fields of origin (S-units and class-group Selmer elements of every proper subfield, modulo squares of H and the visible classes): '
      'coin is born in Q(sqrt2) = Q[t]/(t^2 - 2); pi only in the two conjugate quartics t^4 - t^3 + t + 1 over Q(sqrt-7); coin*pi in no proper subfield (only H). '
      'Degrees 2, 4, 8: the arithmetic singles out coin*pi, so the D4 refinement with Y = coin*pi is also definable (Arf 0)',
      't^2 - 2' in born['coin'] and set(born['pi']) == {'t^4 - t^3 + t + 1'} and born['coin*pi'] == []
      and not any(len(b) == 2 for b in [x for x in born['pi']]))

print('%d/%d checks passed' % (sum(ok), len(ok)))
