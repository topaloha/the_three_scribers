#!/usr/bin/env python3
"""BOD.76 (12-11) — the parity channel: the two vertical mirrors running into the door. The s0-twisted trace of Gamma0(14):
four cusp-to-cusp mirrors (regularized lengths ln 14, ln 28, ln 28, ln 14), eight mirror ends (each (1/8) int g tanh(|u|/4)),
two glide classes of length 2b. Frozen: 06d575ee15440d88 (failed: no end term), then 66ddbc1fbb08d06f (came true).
Run: python3 checks/bod76_parity_mirrors.py (about three minutes)."""
import json, os
import mpmath as mp
from math import gcd
import cypari2
mp.mp.dps = 18
ok = []
def chk(name, cond, extra=''):
    ok.append(bool(cond)); print('(%d) %s: %s %s' % (len(ok), name, bool(cond), extra))
pari = cypari2.Pari()
chk('X0(14) = 14a1 has negative discriminant, so its real locus is one circle through the four cusps', pari('ellinit([1,0,1,4,-6]).disc') < 0)
cls = lambda p, q: 14 if q == 0 else gcd(q, 14)   # cusp class of p/q in Gamma0(14): 14 = inf, 1 = 0, 2 = 1/2, 7 = 1/7
arcs = set()
for al in range(-60, 61):
    for ga in range(-6, 7):
        if ga == 0 or (al*al - 1) % (14*ga): continue
        for p, q in ((al + 1, 14*ga), (al - 1, 14*ga)): pass
        e1, e2 = (al + 1, 14*ga), (al - 1, 14*ga)
        g1, g2 = gcd(*e1), gcd(*e2); e1 = (e1[0]//g1, e1[1]//g1); e2 = (e2[0]//g2, e2[1]//g2)
        arcs.add(frozenset((cls(*e1), cls(*e2))))
arcs |= {frozenset((14, 1)), frozenset((14, 2))}   # the vertical mirrors Re z = n and n + 1/2 (alpha = +-1, gamma = 0)
chk('every reflection of the coset s0.Gamma0(14) has a cusp-to-cusp mirror, and the mirrors join the cusp classes inf-0, inf-1/2, 0-1/7, 1/2-1/7 only (the four arcs)',
    arcs == {frozenset((14, 1)), frozenset((14, 2)), frozenset((1, 7)), frozenset((2, 7))})
width = {14: 1, 1: 14, 2: 7, 7: 2}
reg = lambda a, b: mp.log(width[cls(*a)]*width[cls(*b)]*(a[0]*b[1] - b[0]*a[1])**2)
L = [reg((1, 0), (0, 1)), reg((1, 0), (1, 2)), reg((0, 1), (1, 7)), reg((1, 2), (4, 7))]
Y = mp.mpf(10)**6   # direct check of one arc: the semicircle 1/2 - 4/7 between horoballs of diameters 1/(w q^2 Y)
x1, x2 = mp.mpf(1)/2, mp.mpf(4)/7; D1, D2 = 1/(7*4*Y), 1/(2*49*Y)
direct = mp.log((x2 - x1)**2/(D1*D2)) - 2*mp.log(Y)
chk('regularized lengths ln(w1 w2 (p1 q2 - p2 q1)^2): inf-0 ln 14, inf-1/2 ln 28, 0-1/7 ln 28, 1/2-4/7 ln 14 (the last also from the horoball distance), total 2 ln 392',
    [mp.nstr(mp.exp(x), 8) for x in L] == ['14.0', '28.0', '28.0', '14.0'] and abs(direct - mp.log(14)) < 1e-12 and abs(sum(L) - 2*mp.log(392)) < 1e-15)
F, R = 1/mp.sqrt(14), 1/mp.sqrt(28)
chk('the two vertical mirrors in the room: s0 from F and s4 from R to the door have regularized lengths -ln Im F = (1/2) ln 14 and -ln Im R = (1/2) ln 28; their difference is (1/2) ln 2, the depth of R below F',
    abs(-mp.log(F) - mp.log(14)/2) < 1e-15 and abs(-mp.log(R) - mp.log(28)/2) < 1e-15 and abs(mp.log(F/R) - mp.log(2)/2) < 1e-15)
abel = all(abs(mp.quad(lambda w: mp.log(1 + w)/mp.sqrt(w*(a - w)), [0, a/2, a]) - 2*mp.pi*mp.log((1 + mp.sqrt(1 + a))/2)) < 1e-10 for a in (0.3, 2, 9))
def endpair(al):   # k(w) = exp(-al w): E = int_0^inf k(v^2) ln(1 + v^2) dv against (1/4) int_0^inf g(u) tanh(u/4) du, g(u) = 2 sqrt(pi/al) exp(-al sinh^2(u/2))
    lhs = mp.quad(lambda v: mp.exp(-al*v*v)*mp.log(1 + v*v), [0, 1, 10, 40])
    rhs = mp.quad(lambda u: 2*mp.sqrt(mp.pi/al)*mp.exp(-al*mp.sinh(u/2)**2)*mp.tanh(u/4), [0, 1, 10, 60])/4
    return abs(lhs - rhs)
chk('each mirror end: a horocycle bulges away from the mirror by ln cosh t at distance t, so an end adds E = int_0^inf k(v^2) ln(1 + v^2) dv = (1/4) int_0^inf g(u) tanh(u/4) du (Abel integral; test kernels exp(-alpha w))',
    abel and all(endpair(al) < 1e-10 for al in (0.7, 2, 5)))
s = mp.mpf(2); g0 = lambda u: s/mp.sqrt(2*mp.pi)*mp.exp(-s**2*u**2/2); h0 = lambda r: mp.exp(-r**2/(2*s**2))
lenform = mp.quad(lambda u: g0(u)*mp.tanh(abs(u)/4), [-15, 0, 15])
specform = 1 - (2/mp.pi)*mp.quad(lambda r: h0(r)*mp.re(mp.digamma(1 + 1j*r) - mp.digamma(0.5 + 1j*r)), mp.linspace(-28, 28, 29))
fermi = mp.quad(lambda u: 1 - mp.tanh(abs(u)/4), [-mp.inf, 0, mp.inf])
chk('spectral form: int g tanh(|u|/4) = h(0) - (2/pi) int h Re[psi(1 + ir) - psi(1/2 + ir)] dr; the bracket at r = 0 is psi(1) - psi(1/2) = 2 ln 2, and 1 - tanh(|u|/4) = 2/(e^(|u|/2) + 1) integrates to 8 ln 2',
    abs(lenform - specform) < 1e-12 and abs(mp.digamma(1) - mp.digamma(0.5) - 2*mp.log(2)) < 1e-15 and abs(fermi - 8*mp.log(2)) < 1e-12)
sols = [bb for bb in range(28) if (bb*bb - 8) % 56 == 0]
chk('glides: trace +-2 (length 2b) only below length 2 arsinh 6; their axes are the forms [14a, b, c] of discriminant 8, b in {8, 20} mod 28, one geodesic ([14, 8, 1]) and its reverse, so two glide classes',
    sols == [8, 20] and not any((a*(a + t) - 1) % 14 == 0 for t in (4, 6, 8, 10) for a in range(14)) and pari('qfbred(Qfb(14,-8,1)) == qfbred(Qfb(14,20,7))'))
T = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data', 'maass14_tones.json')))
lnpi = mp.log(mp.pi); b = mp.asinh(1)
LamL = lambda w: -lnpi/2 + mp.digamma(w/2)/2 + mp.zeta(w, 1, 1)/mp.zeta(w)
def mdl(r):
    sp = mp.mpf(0.5) + 1j*r; v = 16*mp.re(LamL(1 + 2j*r))
    for p in (2, 7):
        lp = mp.log(p); a, c = p**(1 - sp), p**sp
        v -= 2*((-lp*a/(1 + a) - lp*c/(1 + c)) + (-lp*a/(a - 1) - lp*c/(c - 1)))
    return mp.re(v)
def run(s, Tt):
    s, Tt = mp.mpf(s), mp.mpf(Tt)
    g0 = lambda u: s/mp.sqrt(2*mp.pi)*mp.exp(-s**2*u**2/2)
    h = lambda r: mp.exp(-r**2/(2*s**2))*mp.cos(r*Tt); g = lambda u: (g0(u - Tt) + g0(u + Tt))/2
    eps = mp.exp(1/(8*s**2))*mp.cosh(Tt/2) + sum((1 if x['parity'] == 'even' else -1)*h(x['r']) for x in T)
    P = eps + mp.quad(lambda r: h(r)*mdl(r), mp.linspace(-14*s, 14*s, 57))/(4*mp.pi) - h(0)
    ends = mp.quad(lambda u: g(u)*mp.tanh(abs(u)/4), [-15, -Tt, 0, Tt, 15])
    return P, g(0)*mp.log(392) + 2*mp.sqrt(2)*b*g(2*b), ends
res = {key: run(*key) for key in ((1.4, 0), (1.6, 0), (2.0, 0.25), (2.0, 1.75), (2.0, 2.0))}
bal = {key: P - geo - ends for key, (P, geo, ends) in res.items()}
chk('the parity channel balances with the mirrors, the ends and the two glides: < 1e-6 at sigma 1.4 and 1.6, < 2e-5 at sigma 2 with the windows h cos(rT), T = 0.25, 1.75, 2.0 (at T = 1.75 the glides weigh about 1)',
    abs(bal[(1.4, 0)]) < 1e-6 and abs(bal[(1.6, 0)]) < 1e-6 and all(abs(bal[k]) < 2e-5 for k in ((2.0, 0.25), (2.0, 1.75), (2.0, 2.0))),
    '| ' + ', '.join('%s: %s' % (k, mp.nstr(v, 3)) for k, v in bal.items()))
chk('without the end term the first freeze failed: the defect equals the ends, about 0.197/sigma at T = 0 (sigma 1.4: %s, 1.6: %s)' % (mp.nstr(res[(1.4, 0)][2], 6), mp.nstr(res[(1.6, 0)][2], 6)),
    abs(res[(1.4, 0)][0] - res[(1.4, 0)][1] - res[(1.4, 0)][2]) < 1e-6 and res[(1.4, 0)][2] > 0.1)
print('%d/%d checks pass' % (sum(ok), len(ok)))
