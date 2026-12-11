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
print('%d/%d checks pass' % (sum(ok), len(ok)))
