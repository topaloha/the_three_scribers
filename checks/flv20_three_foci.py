#!/usr/bin/env python3
"""FLV.20: the three wall foci in one room. In tau = r/q the flows (2, m, m^2 - 2) of the walls b, c, a have their foci
F_{2s} = i/sqrt(2s) (s = 2, 7, 14; the Fricke points F_4, F_14, F_28 of BOD.23) on the UV axis, and their vacuum
geodesics V_s = [-1/s, 1/2] all end at the IR cusp 1/2.
(1) the crossing angle alpha_s of V_s with the UV axis is the angle of parallelism of d_s = d(F_4, F_2s);
(2) so the solar angles phi_s = 90 - alpha_s = gd(d_s), sin phi_s = tanh d_s = (s - 2)/(s + 2) = 0, 5/9, 3/4:
    the D5b angles are aberration angles seen from the rest focus F_4 (the Schwarzschild member), velocities compose;
(3) the frames of foci on one geodesic differ by rotations about one axis, so they commute: theta13 = 0 and no phase
    at this order; the c-a pair gives 14.84 deg (frame difference) or arcsin(1/3) = 19.47 deg (aberration), not theta13."""
import sympy as sp, mpmath as mp
mp.mp.dps = 40
ok = []
def check(name, cond):
    ok.append(bool(cond)); print('  [%s] %s' % ('ok' if cond else 'FAIL', name))
S = {'b': 2, 'c': 7, 'a': 14}
def focus(s): return sp.I / sp.sqrt(2 * s)
def crossing_cos(s):                                              # angle at F between the UV axis (vertical) and V_s
    c0, R = (sp.Rational(1, 2) - sp.Rational(1, s)) / 2, (sp.Rational(1, 2) + sp.Rational(1, s)) / 2
    F = focus(s); h = sp.im(F)
    ok_on = sp.simplify(c0**2 + h**2 - R**2) == 0                 # F lies on V_s
    rad = sp.Matrix([-c0, h]); tang = sp.Matrix([h, c0])          # tangent of the circle at F, perpendicular to the radius
    cosv = sp.simplify(tang.dot(sp.Matrix([0, 1])) / tang.norm())    # against the upward vertical
    return ok_on, sp.nsimplify(sp.simplify(sp.Abs(cosv)))
print('(1)-(2) foci, crossings, distances from F_4:')
res = {}
for wall, s in S.items():
    on, cosv = crossing_cos(s)
    alpha = sp.acos(cosv) if True else None
    # alpha here is the angle between V_s and the vertical; the corpus crossing angle has cos alpha = (s - 2)/(s + 2)
    d = sp.log(sp.sqrt(2 * s) / 2)                                # d(F_4, F_2s) = ln(h_4/h_2s)
    Pi = 2 * sp.atan(sp.exp(-d))
    phi = sp.asin(sp.tanh(d))                                     # gd(d)
    res[wall] = (s, d, Pi, phi)
    print('   wall %s: F = i/sqrt(%d), on V_s: %s, sin(angle to vertical) = %s, d(F_4, F) = %s, Pi(d) = %.4f deg, gd(d) = %.4f deg'
          % (wall, 2 * s, on, sp.nsimplify(sp.sqrt(1 - cosv**2)), sp.simplify(d), float(Pi * 180 / sp.pi), float(phi * 180 / sp.pi)))
    check('wall %s: cos Pi(d_s) = (s - 2)/(s + 2) and sin gd(d_s) = tanh d_s = (s - 2)/(s + 2)' % wall,
          sp.simplify(sp.cos(Pi) - sp.Rational(s - 2, s + 2)) == 0 and sp.simplify(sp.tanh(d) - sp.Rational(s - 2, s + 2)) == 0)
    check('wall %s: the crossing of V_s with the UV axis is at Pi(d_s) (the angle between V_s and the vertical, mod 180)' % wall,
          sp.simplify(sp.cos(Pi)**2 - cosv**2) == 0)
check('rapidities add along the axis: d(F_4, F_28) = d(F_4, F_14) + d(F_14, F_28) = ln(7/2)/2 + ln(2)/2, velocities 5/9 (+) 1/3 = 3/4',
      sp.simplify(res['a'][1] - res['c'][1] - sp.log(2) / 2) == 0 and (sp.Rational(5, 9) + sp.Rational(1, 3)) / (1 + sp.Rational(5, 27)) == sp.Rational(3, 4))
print('(3) one axis, commuting frames:')
d_ca = res['a'][1] - res['c'][1]
frame_diff = float((res['a'][3] - res['c'][3]) * 180 / sp.pi); aberr = float(sp.asin(sp.tanh(d_ca)) * 180 / sp.pi)
th13 = float(sp.asin(sp.sqrt(sp.Rational(2175, 100000))) * 180 / sp.pi)
print('   c-a frame difference %.4f deg; c-a aberration gd(ln2/2) = arcsin(1/3) = %.4f deg; theta13 (FLV.05) = %.2f +- 0.12 deg' % (frame_diff, aberr, th13))
check('neither c-a reading is theta13 (both are > 10 sigma away)', abs(frame_diff - th13) > 1.2 and abs(aberr - th13) > 1.2)
# frames transported along the UV axis in H^3: rotations about the common focus direction commute
def Ry(t): return sp.Matrix([[sp.cos(t), 0, sp.sin(t)], [0, 1, 0], [-sp.sin(t), 0, sp.cos(t)]])
A, B = Ry(res['c'][3]), Ry(res['a'][3])
check('the frame rotations of the foci commute (one axis): R(phi_c) R(phi_a) = R(phi_a) R(phi_c)', sp.simplify(A * B - B * A) == sp.zeros(3, 3))
print('%d/%d checks pass' % (sum(ok), len(ok)))
