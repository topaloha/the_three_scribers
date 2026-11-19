#!/usr/bin/env python3
"""FLV.21: the Wigner rotation of triangles of viewpoints, and whether F4 is a rest frame in the body.
Frozen before computing (hash 65b471f0eeaaa497; text in FLV.21): W1 = (F, F', Q3), W2 = (F4, F, Q3); targets theta13 (exact),
gamma (exact, = delta_R3 - pi), the 1 sigma window of the theta13 data; W0 = (F4, F, H) reported, not blind. Rest-frame tests R1-R3."""
import itertools, sympy as sp, mpmath as mp
mp.mp.dps = 50
ok = []
def check(name, cond):
    ok.append(bool(cond)); print('  [%s] %s' % ('ok' if cond else 'FAIL', name))
I, sq = sp.I, sp.sqrt
P = {'F': I / sq(14), "F'": (-5 + I * sq(14)) / 39, 'Q3': (-1 + I / sq(14)) / 3, 'F4': I / 2, 'H': (5 + 9 * I) / 28,
     'P7': -sp.Rational(1, 4) + I * sq(7) / 28, 'R': -sp.Rational(1, 2) + I * sq(7) / 14, 'i': I, 'w7foot': I * sq(sp.Rational(3, 14)),
     'Rfoot': I * sq(sp.Rational(2, 7)), 'Fa': I / sq(7)}
def coshd(z, w):
    return sp.nsimplify(sp.radsimp(1 + sp.Abs(z - w)**2 / (2 * sp.im(z) * sp.im(w))))
def area(a, b, c):
    A, B, C = [mp.mpf(sp.N(x, 60)) for x in (coshd(P[b], P[c]), coshd(P[a], P[c]), coshd(P[a], P[b]))]   # cosh of the sides opposite a, b, c
    sh = lambda x: mp.sqrt(x * x - 1)
    ang = lambda opp, s1, s2: mp.acos((s1 * s2 - opp) / (sh(s1) * sh(s2)))
    return mp.pi - ang(A, B, C) - ang(B, A, C) - ang(C, A, B), (A, B, C)
gam = mp.atan(mp.sqrt(mp.mpf(7) / 2)); th13 = mp.asin(5 / (9 * mp.sqrt(14))); chi = mp.log(mp.sqrt(mp.mpf(7) / 2))
data13, sig13 = mp.mpf('8.48'), mp.mpf('0.12')
deg = lambda x: x * 180 / mp.pi
print('points:', ', '.join('%s = %s' % (k, v) for k, v in list(P.items())[:5]))
check("F' = (-5 + i sqrt14)/39 is a D = -56 point on the vacuum axis [-1/7, 1/2]; Q3 is [42, 28, 5]",
      sp.simplify(39 * P["F'"]**2 + 10 * P["F'"] + 1) == 0 and sp.simplify(sp.Abs(P["F'"] - sp.Rational(5, 28))**2 - sp.Rational(81, 784)) == 0
      and sp.simplify(42 * P['Q3']**2 + 28 * P['Q3'] + 5) == 0)
check('d(F, H) = d(F, F4) = chi = ln tan gamma (the two chi-boosts of W0)',
      abs(mp.acosh(mp.mpf(sp.N(coshd(P['F'], P['H']), 60))) - chi) < mp.mpf(10)**-40 and abs(mp.acosh(mp.mpf(sp.N(coshd(P['F'], P['F4']), 60))) - chi) < mp.mpf(10)**-40)
print('Wigner rotations (areas):')
res = {}
for name, tri in (('W1 (F, F\', Q3)', ('F', "F'", 'Q3')), ('W2 (F4, F, Q3)', ('F4', 'F', 'Q3')), ('W0 (F4, F, H), not blind', ('F4', 'F', 'H'))):
    A, sides = area(*tri); res[name] = A
    print('   %-26s area = %.6f deg = %.8f rad; cosh sides = %s' % (name, float(deg(A)), float(A), [sp.nsimplify(coshd(P[x], P[y])) for x, y in itertools.combinations(tri, 2)]))
    print('      vs theta13 %.4f deg: diff %+.4f deg (%.2f sigma of the data); vs gamma: diff %+.4f deg' %
          (float(deg(th13)), float(deg(A - th13)), float((deg(A) - data13) / sig13), float(deg(A - gam))))
hit = lambda A: abs(A - th13) < mp.mpf(10)**-30 or abs(A - gam) < mp.mpf(10)**-30 or abs(deg(A) - data13) < sig13
check('W1 misses all three targets', not hit(res['W1 (F, F\', Q3)']))
check('W2 misses all three targets', not hit(res['W2 (F4, F, Q3)']))
W0c = 2 * mp.atan(mp.tanh(chi / 2)**2 * mp.sin(mp.pi - 2 * gam) / (1 - mp.tanh(chi / 2)**2 * mp.cos(mp.pi - 2 * gam)))
W0wrong = 2 * mp.atan(mp.tanh(chi / 2)**2 * mp.sin(mp.pi - 2 * gam) / (1 + mp.tanh(chi / 2)**2 * mp.cos(mp.pi - 2 * gam)))
print('   W0 in closed form, tan(W/2) = tanh^2(chi/2) sin(alpha)/(1 - tanh^2(chi/2) cos(alpha)), alpha = pi - 2 gamma: %.6f deg' % float(deg(W0c)))
print('   (the pre-freeze estimate used + in the denominator and gave %.4f deg: a sign error)' % float(deg(W0wrong)))
check('W0 = 9.2194 deg by both routes (sides and closed form); it misses theta13 (6 sigma of the data)', abs(W0c - res['W0 (F4, F, H), not blind']) < mp.mpf(10)**-30 and not hit(W0c))
print('   near-miss, not a frozen target: W1 - arcsin(3/4) = %+.4f deg' % float(deg(res["W1 (F, F', Q3)"] - mp.asin(mp.mpf(3) / 4))))
# null model: all triangles of the room's special points
names = list(P); areas = []
for t in itertools.combinations(names, 3):
    try:
        A, _ = area(*t)
        if A > mp.mpf(10)**-20: areas.append((float(deg(A)), t))
    except Exception: pass
w1 = [a for a in areas if abs(a[0] - 8.48) < 0.12]; w13 = [a for a in areas if abs(a[0] - 8.48) < 0.156]; wg = [a for a in areas if abs(a[0] - float(deg(gam))) < 0.01]
print('   null: %d non-degenerate triangles of %d special points; within 1 sigma of theta13: %d %s; within 1.3 sigma: %d; within 0.01 deg of gamma: %d'
      % (len(areas), len(names), len(w1), [a[1] for a in w1], len(w13), len(wg)))
# ---- F4 as a rest frame in the body P (form q = AC - X^2 - 14 Y^2; F4 = (2, 7, 0, 0), F = (1, 1, 0, 0))
B2 = lambda u, v: u[0] * v[1] + u[1] * v[0] - 2 * u[2] * v[2] - 28 * u[3] * v[3]
Wl = {'K': (0, 0, 1, 0), 'R': (0, 0, 0, 1), 'Fr': (1, -1, 0, 0), "Fr'": (0, 1, -1, 0), 'Re': (0, 14, 0, -1), 'b': (7, 7, 0, -2), 'c': (2, 6, 0, -1),
      'r8': (4, 4, -2, -1), 'r9': (14, 28, -7, -5)}
v4 = (2, 7, 0, 0)
through = [k for k, n in Wl.items() if B2(v4, n) == 0]
check('R1: F4 lies only on the walls K and R (an interior point of the edge K cap R, stabilizer <r_K, r_R>)', through == ['K', 'R'])
feet = {}
for k, n in Wl.items():
    if k in ('K', 'R'): continue
    if n[0] == 0: feet[k] = 'inf'
    elif n[1] * n[0] < 0: feet[k] = 'crosses at t^2 = %s' % sp.Rational(-n[1], n[0])
    else: feet[k] = 't^2 = %s' % sp.Rational(n[1], n[0])
print('   feet of the walls on the edge K cap R (points (1, t^2, 0, 0); F4 is t^2 = 7/2):', feet)
check('R2: no wall has its foot at F4 (t^2 = 7/2)', all('7/2' not in str(v) for v in feet.values()))
# R3: the Hauptmodul T = g + 1/g at F4 (validated at P7, R, F)
def eta(tau):
    q = mp.exp(2j * mp.pi * tau); return mp.exp(2j * mp.pi * tau / 24) * mp.qp(q)
def T(tau):
    g = (eta(tau) * eta(14 * tau) / (eta(2 * tau) * eta(7 * tau)))**4; return g + 1 / g
tv = lambda z: mp.mpc(float(sp.re(z)), 0) + mp.mpc(0, 1) * mp.mpf(sp.N(sp.im(z), 60)) if False else mp.mpc(mp.mpf(sp.N(sp.re(z), 60)), mp.mpf(sp.N(sp.im(z), 60)))
vals = {k: T(tv(P[k])) for k in ('P7', 'R', 'F', 'F4', 'i')}
print('   T at P7, R, F:', [mp.nstr(vals[k], 15) for k in ('P7', 'R', 'F')], ' (BOD.05: 2, -2, 7 + 4 sqrt2 = %s)' % mp.nstr(7 + 4 * mp.sqrt(2), 15))
check('the Hauptmodul is validated at the corners: T(P7) = 2, T(R) = -2, T(F) = 7 + 4 sqrt2',
      abs(vals['P7'] - 2) < 1e-30 and abs(vals['R'] + 2) < 1e-30 and abs(vals['F'] - (7 + 4 * mp.sqrt(2))) < 1e-30)
t4 = vals['F4']; print('   T(F4) = T(i/2) =', mp.nstr(t4, 40), '  T(i) =', mp.nstr(vals['i'], 25))
pol = None
for dgr in (1, 2, 3, 4):
    pol = mp.findpoly(mp.re(t4), dgr, maxcoeff=10**6)
    if pol: break
print('   minimal polynomial of T(F4) (degree <= 4, coefficients <= 10^6):', pol)
check('R3 (frozen at 10%) fails as recorded: T(F4) has no relation of degree <= 4 with coefficients <= 10^6', pol is None)
print('%d/%d checks pass' % (sum(ok), len(ok)))
