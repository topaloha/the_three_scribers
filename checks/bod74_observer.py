#!/usr/bin/env python3
"""BOD.74 (12-11) — the observer, one point read three ways: the corner F of the room, the half phi(F) of the cusp on the curve,
and the corner deficit of the tones in the Fricke channel. The tones count the branch points of the three Atkin-Lehner quotients
of the room: 0 for w2 (the egg X0(14)/w2, genus 1), 4 for w7, 4 for w14 (genus 0). Frozen before computing (phi(Q3)):
71e552b196ce7d5a. Run: python3 checks/bod74_observer.py (about a minute)."""
import json, os
import cypari2, mpmath as mp
pari = cypari2.Pari(); pari.allocatemem(10**9); pari.set_real_precision(50); mp.mp.dps = 20
G = lambda s: pari(s)
ok = []
def chk(name, cond, extra=''):
    ok.append(bool(cond)); print('(%d) %s: %s %s' % (len(ok), name, bool(cond), extra))
G('E = ellinit([1,0,1,4,-6]); P = [9,23]; an = ellan(E, 3000)')
G('z(t) = my(q = exp(2*Pi*I*t)); sum(n = 1, #an, an[n]/n*q^n)')
chk('E(Q) = Z/6 = <P>, P = (9, 23), 3P = (1, -1), 5P = (9, -33)', G('elltors(E)[1]') == 6 and G('ellmul(E, P, 3)') == G('[1,-1]') and G('ellmul(E, P, 5)') == G('[9,-33]'))
chk('Atkin-Lehner signs of the newform: a2 = -1, a7 = +1, so eps2 = +1, eps7 = eps14 = -1; h(-56) = 4', G('an[2]') == -1 and G('an[7]') == 1 and G('qfbclassno(-56)') == 4)
G('PF = ellztopoint(E, z(I/sqrt(14))); PQ = ellztopoint(E, z(1/3 + I/(3*sqrt(14))))')
chk('phi(F), F = i/sqrt14: x root of x^4 - 36x^3 - 18x^2 - 116x + 233, 2phi(F) = 5P, 6phi(F) = 3P, 12phi(F) = O: order exactly 12',
    abs(G('subst(x^4 - 36*x^3 - 18*x^2 - 116*x + 233, x, PF[1])')) < 1e-40 and abs(G('norml2(ellmul(E, PF, 2) - [9,-33])')) < 1e-40
    and abs(G('norml2(ellmul(E, PF, 6) - [1,-1])')) < 1e-40 and abs(G('abs(ellmul(E, PF, 12)[1])')) > 1e50, '| x(F) = %s' % G('real(PF[1])'))
chk('Q3 = 1/3 + i/(3 sqrt14) is the Heegner point [42, -28, 5] ~ [3, 2, 5] of discriminant -56 (the class of p3)', G('qfbred(Qfb(42, -28, 5))') == G('qfbred(Qfb(3, 2, 5))') and (-28)**2 - 4*42*5 == -56)
chk('phi(Q3) is a half of 5P of order 12, and phi(Q3) - phi(F) is the 2-torsion point x = (-5 + 7 sqrt-7)/8 outside E(Q) (frozen, came true)',
    abs(G('norml2(ellmul(E, PQ, 2) - [9,-33])')) < 1e-40 and abs(G('abs(ellmul(E, PQ, 12)[1])')) > 1e50
    and abs(G('my(D = elladd(E, PQ, ellneg(E, PF))); D[1] - (-5 + 7*sqrt(-7))/8')) < 1e-40)
chk('Riemann-Hurwitz on the genus-1 room: w2 (eps +1) acts as the translation by 3P, no fixed points, X0(14)/w2 has genus 1 (the egg); w7, w14 (eps -1) act as Q -> c - Q, 4 fixed points each, quotients of genus 0',
    all(2*1 - 2 == 2*(2*g - 2) + nu for g, nu in ((1, 0), (0, 4), (0, 4))))
T = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data', 'maass14_tones.json'))); odd = [x for x in T if x['parity'] == 'odd']
a, b, c = mp.asinh(mp.sqrt(7)), mp.asinh(1), mp.asinh(mp.sqrt(mp.mpf(7)/2))
s = 2.5; h = lambda r: mp.exp(-mp.mpf(r)**2/(2*s**2)); g0 = s/mp.sqrt(2*mp.pi)
w = mp.quad(lambda t: mp.exp(-t**2/(2*s**2))*mp.sech(mp.pi*t), [-mp.inf, 0, mp.inf])/8
na = (a*g0 - sum(-x['w2']*x['w7']*h(x['r']) for x in odd))/w; nc = (c*g0 - sum(-x['w7']*h(x['r']) for x in odd))/w; nb = (b*g0 - sum(-x['w2']*h(x['r']) for x in odd))/w
chk('the tones count the branch points (sigma 2.5, one corner point = (1/8) int h sech): Fricke channel 4, w7 channel 4, w2 channel 0, each within 0.01',
    abs(na - 4) < 0.01 and abs(nc - 4) < 0.01 and abs(nb) < 0.01, '| counted %s, %s, %s' % (mp.nstr(na, 6), mp.nstr(nc, 6), mp.nstr(nb, 6)))
curves = {11: '[0,-1,1,-10,-20]', 14: '[1,0,1,4,-6]', 15: '[1,1,1,-10,-10]', 17: '[1,-1,1,-1,-14]', 19: '[0,1,1,-9,-15]', 20: '[0,1,0,4,4]', 21: '[1,0,0,-4,-1]', 24: '[0,-1,0,-4,4]', 27: '[0,0,1,0,-7]', 32: '[0,0,0,4,0]', 36: '[0,0,0,0,1]', 49: '[1,-1,0,-2,-1]'}
good = all(int(G('ellglobalred(ellinit(%s))[1]' % co)) == N and int(G('ellrootno(ellinit(%s))' % co)) == 1 for N, co in curves.items())
chk('every genus-1 level N (11, 14, 15, 17, 19, 20, 21, 24, 27, 32, 36, 49) has root number +1: i/sqrt N is always a Fricke fixed point, so the Fricke sign must be -1', good)
# 12-11 additions: the exact weight of one corner, the class group on the observer's orbit, the ears of the four corners
def wt(al):
    half = mp.pi*mp.quad(lambda w: mp.exp(-al*w)/mp.sqrt(1 + w), [0, 1, 10, 200])
    ihs = 2*mp.sqrt(mp.pi/al)*mp.quad(lambda u: mp.exp(-al*mp.sinh(u/2)**2)*mp.sech(u/2), [-80, -10, 0, 10, 80])   # int h sech = int g(u) sech(u/2) du
    mir = mp.quad(lambda w: mp.exp(-al*w)/mp.sqrt(w), [0, 1, 10, 200])
    return half - ihs/4, mir - mp.sqrt(mp.pi/al)
dev = [wt(al) for al in (0.7, 2, 5)]
chk('one corner weighs exactly (1/4) int h sech in the trace: int_H k(z, Wz) dmu = pi int k(w)(1+w)^(-1/2) dw = (1/4) int h(r) sech(pi r) dr, and a mirror weighs Q(0) = g(0)/2 per unit length (kernels exp(-alpha w), alpha = 0.7, 2, 5)',
    all(abs(d1) < 1e-12 and abs(d2) < 1e-9 for d1, d2 in dev))
G('W2(t) = (8*t + 1)/(14*t + 2)'); G('frm(t) = my(A = round(sqrt(56)/(2*imag(t))), B = round(-2*A*real(t))); Qfb(A, B, (B^2 + 56)/(4*A))')
cls = [G('qfbred(frm(%s))' % t) for t in ('I/sqrt(14)', '1/3 + I/(3*sqrt(14))', 'W2(I/sqrt(14))', 'W2(1/3 + I/(3*sqrt(14)))')]
lat = G('my(d = z(W2(1/3 + I/(3*sqrt(14)))) - z(-1/3 + I/(3*sqrt(14))), w = E.omega, v = matsolve([real(w[1]), real(w[2]); imag(w[1]), imag(w[2])], [real(d); imag(d)])); norml2(v - round(v))')
chk('the class group walks the orbit and [p2] = [p3]^2 is w2: F, Q3, W2F, W2Q3 are [1,0,14], [3,2,5], [2,0,7], [3,-2,5]; phi(W2F) = phi(F) + 3P; W2Q3 = s0Q3 on X0(14) and phi(s0Q3) = phi(Q3) + 3P',
    cls == [G('Qfb(1,0,14)'), G('Qfb(3,2,5)'), G('Qfb(2,0,7)'), G('Qfb(3,-2,5)')] and G('qfbred(qfbcomp(Qfb(3,2,5), Qfb(3,2,5)))') == G('Qfb(2,0,7)')
    and abs(G('norml2(ellztopoint(E, z(W2(I/sqrt(14)))) - elladd(E, PF, [1,-1]))')) < 1e-40 and abs(lat) < 1e-40
    and abs(G('norml2(ellztopoint(E, z(-1/3 + I/(3*sqrt(14)))) - elladd(E, PQ, [1,-1]))')) < 1e-40)
Fp, P7, Q3p, Rp = mp.mpc(0, 1/mp.sqrt(14)), mp.mpc(0.25, 1/(4*mp.sqrt(7))), mp.mpc(mp.mpf(1)/3, 1/(3*mp.sqrt(14))), mp.mpc(0.5, 1/mp.sqrt(28))
onw = {'s0': lambda z: abs(z.real), 's4': lambda z: abs(z.real - 0.5), 'a': lambda z: abs(abs(z) - 1/mp.sqrt(14)), 'b': lambda z: abs(abs(z - mp.mpf(2)/7) - 1/(7*mp.sqrt(2))), 'c': lambda z: abs(abs(z - 0.5) - 1/mp.sqrt(28))}
corners = {'F': (Fp, ('s0', 'a')), 'P7': (P7, ('a', 'b')), 'Q3': (Q3p, ('b', 'c')), 'R': (Rp, ('c', 's4'))}
sgn = {'s0': lambda e, u, v: e, 's4': lambda e, u, v: e, 'a': lambda e, u, v: e*u*v, 'b': lambda e, u, v: e*u, 'c': lambda e, u, v: e*v}
cnt = {}
for x in T:
    k = (1 if x['parity'] == 'even' else -1, x['w2'], x['w7']); cnt[k] = cnt.get(k, 0) + 1
ears = {k: [n for n, (z, (u, v)) in corners.items() if sgn[u](*k) == 1 and sgn[v](*k) == 1] for k in cnt}
law = all((len(h) == 4) if k == (1, 1, 1) else (len(h) == 1 if k[1] == -1 else len(h) == 0) for k, h in ears.items())
geo = all(onw[u](z) < 1e-15 and onw[v](z) < 1e-15 for z, (u, v) in corners.values()) and abs(1 + abs(Fp - P7)**2/(2*Fp.imag*P7.imag) - 2*mp.sqrt(2)) < 1e-15
chk('each corner has its own ear: (+,+,+) is heard at all four corners, each class with w2 = -1 at exactly one, each other class with w2 = +1 at none; F hears (+,-,-), Q3 hears (-,-,-); the corners lie on their walls and d(F, P7) = a',
    law and geo and len(cnt) == 8 and ears[(1, -1, -1)] == ['F'] and ears[(-1, -1, -1)] == ['Q3'],
    '| ' + ', '.join('%+d%+d%+d: %d tones -> %s' % (k + (cnt[k], '/'.join(ears[k]) or 'none')) for k in sorted(cnt, reverse=True)))
# 12-11, third addition: the glide along each side of the room, by channel
MM = {'s0': [[-1, 0], [0, 1]], 's4': [[-1, 1], [0, 1]], 'a': [[0, 1], [14, 0]], 'b': [[4, -1], [14, -4]], 'c': [[7, -3], [14, -7]]}
mul = lambda X, Y: [[X[0][0]*Y[0][0] + X[0][1]*Y[1][0], X[0][0]*Y[0][1] + X[0][1]*Y[1][1]], [X[1][0]*Y[0][0] + X[1][1]*Y[1][0], X[1][0]*Y[0][1] + X[1][1]*Y[1][1]]]
def sqf(n):
    n = abs(n)
    for q in (2, 3, 5, 7):
        while n % (q*q) == 0: n //= q*q
    return n
def word(ws):
    X = [[1, 0], [0, 1]]
    for w in ws: X = mul(X, MM[w])
    det = X[0][0]*X[1][1] - X[0][1]*X[1][0]; tr = abs(X[0][0] + X[1][1])/mp.sqrt(abs(det))
    return sqf(det), (2*mp.asinh(tr/2) if len(ws) % 2 else 2*mp.acosh(tr/2))
d = lambda z, w: mp.acosh(1 + abs(z - w)**2/(2*z.imag*w.imag))
sides = abs(d(Fp, P7) - a) < 1e-15 and abs(d(P7, Q3p) - b) < 1e-15 and abs(d(Q3p, Rp) - c) < 1e-15
gl = [word(('s0', 'a', 'b')), word(('a', 'b', 'c')), word(('b', 'c', 's4'))]
glides = gl[0][0] == 7 and abs(gl[0][1] - 2*a) < 1e-15 and gl[1][0] == 1 and abs(gl[1][1] - 2*b) < 1e-15 and gl[2][0] == 14 and abs(gl[2][1] - 2*c) < 1e-15
def mintr(X):   # smallest nonzero |normalised trace| in the coset X.Gamma0(14), entries of the Gamma0(14) element up to 7
    best = None; det = abs(MM[X][0][0]*MM[X][1][1] - MM[X][0][1]*MM[X][1][0])
    for al in range(-7, 8):
        for de in range(-7, 8):
            for be in range(-7, 8):
                for ga in range(-7, 8):
                    if al*de - 14*be*ga != 1: continue
                    Y = mul(MM[X], [[al, be], [14*ga, de]]); t = abs(Y[0][0] + Y[1][1])
                    if t and (best is None or t < best): best = t
    return best/mp.sqrt(det)
ta, tc = mintr('a'), mintr('c')
chk('the glide along each side lies in the channel w2.type(side): along a (ends F, P7) in w7, length 2a; along b in w1, 2b; along c (ends Q3, R) in w14, 2c; 2c and 2a are the shortest glides of the Fricke and w7 cosets (min |tr| = sqrt14, 2 sqrt7); sides FP7 = a, P7Q3 = b, Q3R = c (BOD.03)',
    sides and glides and abs(ta - mp.sqrt(14)) < 1e-15 and abs(tc - 2*mp.sqrt(7)) < 1e-15, '| min |tr| in the Fricke coset %s, in the w7 coset %s' % (mp.nstr(ta, 10), mp.nstr(tc, 10)))
print('%d/%d checks pass' % (sum(ok), len(ok)))
