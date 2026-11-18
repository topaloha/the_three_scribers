#!/usr/bin/env python3
"""BOD.39: the formula of the body seen from inside its sphere.

Checks (all T):
 1. H^3 kernels are elementary: heat kernel, spherical function, sharp wave (Huygens).
 2. Echo times of the room t_m = arccosh(m^2 - 1) = 2*wall_m; t_0 = i*pi, t_1 = i*pi/2; t = 0 at m^2 = 2.
 3. Echo weights 1/(2 sinh wall_m) = 1/sqrt(2(m^2 - 2)); m = 3 gives 1/sqrt(14) = Im F.
 4. Two square roots of the wall loop: step m*sqrt(2) and screw sqrt(-2(m^2-2)); complex length 2*wall + i*pi;
    for m = 3 the screw is T_{sqrt(-14)} S = [[sqrt(-14), 1], [-1, 0]] in PSL2(O_K).
 5. The tick's weight-1 form theta = (theta_[1,0,14] - theta_[2,0,7])/2: Hecke eigenform, a_p = 2cos(pi k_p/2),
    equal to the PARI L-series of the order-4 class character of K.
 6. Projective image: a_p != 0 iff chi_8(p) = chi_-7(p) = 1 (Frobenius trivial in V4 = Gal(G/Q)).
 7. zeta_H = zeta * L(chi_-56) * L(chi_8) * L(chi_-7) * L(theta)^2 (Dirichlet coefficients to N).
 8. vol(P) = vol(PSL2(O_K))/8 = 56^(3/2) zeta(2) L(2, chi_-56)/(32 pi^2) = 2.543918 (BOD.06).
 Prints the first zeros of the five L-functions (the resonances of the room, the body and the 4-cusp cover).
"""
import sympy as sp, mpmath as mp, cypari2
pari = cypari2.Pari(); pari.allocatemem(400 * 10**6); pari.set_real_precision(38)
mp.mp.dps = 30
res = []
def check(name, ok):
    res.append((name, bool(ok))); print(('PASS ' if ok else 'FAIL ') + name)

# 1. kernels on H^3 (radial Laplacian f'' + 2 coth(rho) f')
r, t, rho = sp.symbols('r t rho', positive=True)
Lap = lambda f: sp.diff(f, rho, 2) + 2 * sp.cosh(rho) / sp.sinh(rho) * sp.diff(f, rho)
heat = (4 * sp.pi * t) ** sp.Rational(-3, 2) * rho / sp.sinh(rho) * sp.exp(-t - rho**2 / (4 * t))
sph = sp.sin(r * rho) / (r * sp.sinh(rho))
f = sp.Function('f')
wave = f(t - rho) / sp.sinh(rho)
ok1 = sp.simplify((sp.diff(heat, t) - Lap(heat)).rewrite(sp.exp)) == 0
ok2 = sp.simplify((Lap(sph) + (1 + r**2) * sph).rewrite(sp.exp)) == 0
ok3 = sp.simplify((sp.diff(wave, t, 2) - Lap(wave) - wave).rewrite(sp.exp)) == 0
check('H3 kernels: heat, spherical function sin(r rho)/(r sinh rho), sharp wave f(t - rho)/sinh rho', ok1 and ok2 and ok3)

# 2-4. echo times, weights, screws
wall = lambda m: mp.acosh(mp.mpf(m) / mp.sqrt(2))
ok = all(abs(mp.acosh(m * m - 1) - 2 * wall(m)) < 1e-25 for m in range(2, 10))
ok &= abs(mp.acosh(-1) - 1j * mp.pi) < 1e-25 and abs(mp.acosh(0) - 1j * mp.pi / 2) < 1e-25
check('echo times t_m = arccosh(m^2 - 1) = 2 wall_m; t_0 = i pi, t_1 = i pi/2', ok)
ok = all(abs(1 / (2 * mp.sinh(wall(m))) - 1 / mp.sqrt(2 * (m * m - 2))) < 1e-25 for m in range(2, 10))
check('echo weights 1/(2 sinh wall_m) = 1/sqrt(2(m^2-2)); wall c: 1/sqrt(14) = Im F', ok and abs(1 / (2 * mp.sinh(wall(3))) - 1 / mp.sqrt(14)) < 1e-25)
ok = True
for m in range(2, 10):
    d = m * m - 2
    ts = mp.sqrt(2) * m; tz = 1j * mp.sqrt(2 * d)                      # step root, screw root
    Ls = 2 * mp.acosh(ts / 2); Lz = 2 * mp.acosh(tz / 2)
    ok &= abs(Ls - 2 * wall(m)) < 1e-25 and abs(Lz.real - 2 * wall(m)) < 1e-25 and abs(abs(Lz.imag) - mp.pi) < 1e-25
    ok &= (ts**2 - 2) == 2 * (m * m - 1) or abs(ts**2 - 2 - 2 * (m * m - 1)) < 1e-25
    ok &= abs(tz**2 - 2 + 2 * (m * m - 1)) < 1e-25                     # screw^2 has trace -(loop trace)
w = sp.sqrt(-14); M = sp.Matrix([[w, 1], [-1, 0]])
ok &= sp.simplify(M.det()) == 1 and sp.expand((M * M).trace()) == -16
check('wall loop has two square roots: step m sqrt2 (length 2 wall) and screw sqrt(-2d) (2 wall + i pi); m = 3: T_w S in PSL2(Z[sqrt-14])', ok)

# 5. the tick's weight-1 form
N = 3000
def rep(a, b, c):
    v = [0] * (N + 1); X = int(N**0.5) + 3
    for x in range(-X, X + 1):
        for y in range(-X, X + 1):
            n = a * x * x + b * x * y + c * y * y
            if 0 < n <= N: v[n] += 1
    return v
r0, r2, r1 = rep(1, 0, 14), rep(2, 0, 7), rep(3, 2, 5)
a = [0] + [(r0[n] - r2[n]) // 2 for n in range(1, N + 1)]
primes = [int(p) for p in pari.primes(pari.primepi(N))]
ok = all(a[m * n] == a[m] * a[n] for m in range(1, 60) for n in range(1, 60) if m * n <= N and sp.gcd(m, n) == 1)
kr = lambda D, n: int(pari.kronecker(D, n))
ok &= all(a[p * p] == a[p]**2 - kr(-56, p) for p in primes if p * p <= N and p not in (2, 7))
check('theta = (theta_[1,0,14] - theta_[2,0,7])/2 is a Hecke eigenform of weight 1, nebentypus chi_-56', ok)
def klass(p):   # position of p on the tick clock Z/4 (0: x^2+14y^2, 2: 2x^2+7y^2, 1: 3x^2+-2xy+5y^2)
    return 0 if r0[p] else 2 if r2[p] else 1 if r1[p] else None
ok = True; tally = {}
for p in primes:
    if p in (2, 7): continue
    k = klass(p)
    exp = 0 if k is None else round(2 * mp.cos(mp.pi * k / 2))
    ok &= a[p] == exp
    fr = (kr(8, p), kr(-7, p)); tally[fr] = tally.get(fr, 0) + 1
    ok &= (a[p] != 0) == (fr == (1, 1))
check('a_p = 2cos(pi k_p/2), k_p in Z/4 the tick position of p; a_p != 0 iff Frob_p trivial in V4 (chi_8 = chi_-7 = 1)', ok)
print('   Frobenius classes in V4 = {id, f, sigma, f sigma} (chi_8, chi_-7):', dict(sorted(tally.items(), reverse=True)))
bnf = pari('bnfinit(y^2+14,1)'); bnr = pari.bnrinit(bnf, 1)
Lth = pari.lfuncreate(pari('[%s,[1]]' % 'bnrinit(bnfinit(y^2+14,1),1)'))
an = pari.lfunan(Lth, 400)
check('theta equals the L-series of the order-4 class character of K (PARI, n <= 400); bnr.cyc = [4]',
      [sp.nsimplify(str(x)) for x in an] == a[1:401] and str(pari('bnrinit(bnfinit(y^2+14,1),1).cyc')) == '[4]')

# 7. zeta_H factorization
Hpol = pari('polredabs(bnrclassfield(bnfinit(y^2+14,1),,2))')
LH = pari.lfuncreate(Hpol); NN = 1500
anH = [int(x) for x in pari.lfunan(LH, NN)]
dv = lambda D: pari('vector(%d,n,kronecker(%d,n))' % (NN, D))
prod = pari.dirmul(pari.dirmul(pari('vector(%d,n,1)' % NN), dv(-56)), pari.dirmul(dv(8), dv(-7)))
th = pari('vector(%d,n,0)' % NN)
for n in range(1, NN + 1): th[n - 1] = a[n]
prod = pari.dirmul(pari.dirmul(prod, th), th)
check('zeta_H = zeta L(chi_-56) L(chi_8) L(chi_-7) L(theta)^2, H = K(sqrt(2 sqrt2 - 1)) (coefficients n <= %d)' % NN,
      [int(x) for x in prod][:NN] == anH and int(pari.poldegree(Hpol)) == 8 and
      int(pari('nfisincl(x^4+2*x^2-7, %s)' % Hpol) != 0) == 1)
print('   H =', Hpol, '; contains x^4 + 2x^2 - 7 (alpha^2 = 2 sqrt2 - 1)')

# 8. volume of the body
volB = mp.mpf(56)**1.5 * mp.zeta(2) * mp.mpf(str(pari.lfun(pari.lfuncreate(-56), 2))) / (4 * mp.pi**2)
check('vol(PSL2(O_K)) / 8 = %.6f = vol P (BOD.06)' % (volB / 8), abs(volB / 8 - 2.543918) < 1e-6)

# resonances
print('First zeros gamma (critical line), and what hears them:')
for name, L in [('zeta', pari.lfuncreate(1)), ('L(chi_-56)', pari.lfuncreate(-56)), ('L(chi_8)', pari.lfuncreate(8)),
                ('L(chi_-7)', pari.lfuncreate(-7)), ('L(theta)', Lth)]:
    z = [float(x) for x in pari.lfunzeros(L, 16)]
    print('   %-11s' % name, ' '.join('%.4f' % x for x in z[:7]))
print('   room (2D): r = gamma(zeta)/2 + i/4; body P (3D, 2 cusps): r = gamma + i/2 for zeta_G = first four;'
      ' 4-cusp cover PSL2(O_K): also L(theta) twice')
print('%d/%d checks pass' % (sum(o for _, o in res), len(res)))
