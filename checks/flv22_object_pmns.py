#!/usr/bin/env python3
"""FLV.22 (12-11) — the object's PMNS, restored: the three mixing angles are walls of room 14, the phase is room 33's.
theta23 = 45 deg - theta12/2 + arctan(sin theta13/sin theta12) (the object's relation) gives sin^2 theta23 = 7/15 exactly and
tan theta23 = tanh a, i.e. theta23 = (1/2) gd(2a) with 2a = log(15 + 4 sqrt14). delta_PMNS: tan^2 delta = 11/3 (room 33).
Run: python3 checks/flv22_object_pmns.py (seconds)."""
import sympy as sp, mpmath as mp
mp.mp.dps = 30
ok = []
def chk(name, cond, extra=''):
    ok.append(bool(cond)); print('(%d) %s: %s %s' % (len(ok), name, bool(cond), extra))
s12 = sp.Rational(5, 9); c12 = sp.sqrt(1 - s12**2)
t = 1/sp.sqrt(14)                                    # tan phi = sin theta13 / sin theta12
c2phi, s2phi = (1 - t**2)/(1 + t**2), 2*t/(1 + t**2)
cos2t23 = sp.simplify(s12*c2phi - c12*s2phi)         # cos 2theta23 = sin(theta12 - 2phi)
chk('cos 2theta23 = 1/15, so sin^2 theta23 = 7/15 and tan^2 theta23 = 7/8', cos2t23 == sp.Rational(1, 15) and sp.simplify((1 - cos2t23)/2) == sp.Rational(7, 15))
a = mp.asinh(mp.sqrt(7)); c = mp.asinh(mp.sqrt(mp.mpf(7)/2))
t23 = mp.pi/4 - mp.asin(mp.mpf(5)/9)/2 + mp.atan(1/mp.sqrt(14))
chk('tan^2 theta23 = tanh^2 a = 7/8 (sinh^2 a = 7, cosh^2 a = 8)', sp.simplify(sp.Rational(7, 8) - sp.tanh(sp.asinh(sp.sqrt(7)))**2) == 0)
chk('theta23 = arctan(tanh a) = gd(2a)/2, 2a = log(15 + 4 sqrt14)', mp.almosteq(t23, mp.atan(mp.tanh(a)), 1e-25) and mp.almosteq(t23, mp.atan(mp.sinh(2*a))/2, 1e-25) and mp.almosteq(2*a, mp.log(15 + 4*mp.sqrt(14)), 1e-25), 'theta23 = %s deg' % mp.nstr(mp.degrees(t23), 16))
chk('theta12 = 2 gd c - 90 deg with sin theta12 = 1 - 2 sech^2 c = 5/9', mp.almosteq(mp.degrees(2*mp.atan(mp.sinh(c))) - 90, mp.degrees(mp.asin(mp.mpf(5)/9)), 1e-20) and sp.simplify(1 - 2/sp.cosh(sp.asinh(sp.sqrt(sp.Rational(7, 2))))**2 - s12) == 0, 'theta12 = %s deg' % mp.nstr(mp.degrees(mp.asin(mp.mpf(5)/9)), 16))
chk('sin^2 theta13 = sin^2 theta12/(4 sinh^2 c) = 25/1134', sp.Rational(25, 81)/(4*sp.Rational(7, 2)) == sp.Rational(25, 1134))
d33 = mp.atan(mp.sqrt(mp.mpf(11)/3)); br = [mp.degrees(x) for x in (d33, mp.pi - d33, mp.pi + d33, 2*mp.pi - d33)]
chk('room 33: tan^2 delta = 11/3, sin^2 delta = 11/14 on all four branches', all(mp.almosteq(mp.sin(mp.radians(x))**2, mp.mpf(11)/14, 1e-25) for x in br), 'branches ' + ', '.join(mp.nstr(x, 10) for x in br))
x = sp.symbols('x')
e2c33 = (25 + 2*sp.sqrt(154))/3
chk('room 33 c is not a Pell wall: e^{2c33} = (25 + 2 sqrt154)/3 has minimal polynomial x^2 - (50/3)x + 1 (not integral); room 14: e^{2c} = 8 + 3 sqrt7, x^2 - 16x + 1', sp.simplify(sp.expand((sp.sqrt(sp.Rational(11, 3)) + sp.sqrt(sp.Rational(14, 3)))**2) - e2c33) == 0 and sp.minimal_polynomial(e2c33, x) == 3*x**2 - 50*x + 3 and sp.minimal_polynomial(8 + 3*sp.sqrt(7), x) == x**2 - 16*x + 1)
s13 = mp.sqrt(mp.mpf(25)/1134); c13 = mp.sqrt(1 - s13**2)
Jmax = (mp.sin(2*mp.asin(mp.mpf(5)/9))*mp.sin(2*t23)*mp.sin(2*mp.asin(s13))*c13)/8
J = Jmax*mp.sqrt(mp.mpf(11)/14)
chk('|J| = J_max sqrt(11/14), sign by branch', mp.almosteq(J, mp.mpf(5)/9*mp.sqrt(56)/9*mp.sqrt(mp.mpf(56))/15*s13*c13**2*mp.sqrt(mp.mpf(11)/14), 1e-25), '|J| = %s, J_max = %s' % (mp.nstr(J, 8), mp.nstr(Jmax, 8)))
g14 = mp.degrees(mp.atan(mp.sqrt(mp.mpf(7)/2)))
chk('the retired dictionary phase gamma + 180 = 241.8745 deg lies 0.5505 deg from the branch 242.4250 deg', mp.almosteq(br[2] - (g14 + 180), mp.mpf('0.550458'), 1e-6), 'gap %s' % mp.nstr(br[2] - g14 - 180, 8))
print('%d/%d checks pass' % (sum(ok), len(ok)))
