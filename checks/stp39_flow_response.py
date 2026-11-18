#!/usr/bin/env python3
"""STP.39: the response of the flow. 1/beta as the field of three charges, z0 as the neutral point,
the separatrix angle pi - 2gamma, the cross-ratio cos^2 gamma, the residue c at z0 with arg c = the Balmer angle."""
import sympy as sp, mpmath as mp
ok = []
def check(name, c): ok.append(bool(c)); print(('PASS ' if c else 'FAIL ') + name)
r, P, Q, S = sp.symbols('r p q s', positive=True)
beta = -r * (P * r - Q) * (S * r + Q) / (P * S * r**2 + Q**2)
pf = 1 / r - 1 / (r - Q / P) - 1 / (r + Q / S)
check('family: 1/beta = 1/r - 1/(r - q/p) - 1/(r + q/s) when q^2 = p + s (charges +1, -1, -1)',
      sp.simplify((1 / beta - pf).subs(S, Q**2 - P)) == 0)
z0 = sp.I * Q / sp.sqrt(P * S)
c = sp.simplify(sp.residue(beta.subs({P: 2, Q: 3, S: 7}), r, 3 * sp.I / sp.sqrt(14)))
cg = sp.simplify((Q**2 / (P * S) * (1 + sp.I * (S - P) / (2 * sp.sqrt(P * S)))).subs({P: 2, Q: 3, S: 7}))
check('residue at z0: c = q^2/(ps) (1 + i(s - p)/(2 sqrt(ps))) = 9/14 + i 45 sqrt14/392', sp.simplify(c - cg) == 0 and sp.simplify(c - (sp.Rational(9, 14) + sp.I * 45 * sp.sqrt(14) / 392)) == 0)
argc = sp.atan(sp.im(c) / sp.re(c)); phi = sp.asin(sp.Rational(5, 9))
check('arg c = arcsin((s - p)/(s + p)) = arcsin(5/9) = the Balmer angle phi_c; Re c = |z0|^2 = 9/14; |c| = q^4/(2(ps)^(3/2))',
      abs(float(argc - phi)) < 1e-15 and sp.re(c) == sp.Rational(9, 14) and sp.simplify(sp.Abs(c) - sp.Rational(81, 2) / 14**sp.Rational(3, 2)) == 0)
mp.mp.dps = 30
T = lambda x: mp.log(x) - mp.log(x - mp.mpf(3) / 2) - mp.log(x + mp.mpf(3) / 7)
zz = 3j / mp.sqrt(14); gam = mp.atan(mp.sqrt(mp.mpf(7) / 2))
check('Im T(z0) = -2 gamma (T = flow time = complex potential of the three charges)', abs(mp.im(T(zz)) + 2 * gam) < 1e-25)
check('cross-ratio (0, 3/2; -3/7, inf) = (3/7)/(27/14) = 2/9 = cos^2 gamma = p/(p + s)', sp.Rational(3, 7) / sp.Rational(27, 14) == sp.Rational(2, 9))
b = lambda x: -x * (2 * x - 3) * (7 * x + 3) / (14 * x**2 + 9)
def end(theta):                                   # follow the real-time flow from the UV source at angle theta
    x = 1e-4 * mp.exp(1j * theta)
    for _ in range(40000):
        v = b(x); x += 2e-3 * v / max(1, abs(v))
        if abs(x - 1.5) < 1e-3: return '+'
        if abs(x + 3 / 7) < 1e-3: return '-'
    return '?'
th = float(mp.pi - 2 * gam)
ends = [end(th - 0.02), end(th + 0.02)]
print('   separatrix angle at the source pi - 2gamma = %.6f rad = %.4f deg; flow just inside -> %s, just outside -> %s' % (th, th * 180 / 3.141592653589793, *ends))
check('flow lines leaving the UV point at |theta| < pi - 2gamma reach r+ = 3/2, beyond it reach r- = -3/7; flux share of r+ = 1 - 2gamma/pi',
      ends == ['+', '-'])
print('   flux share 1 - 2gamma/pi = %.10f; circulation of beta around z0 = 2 pi i c = %s' % (float(1 - 2 * gam / mp.pi), mp.nstr(2j * mp.pi * (mp.mpf(9) / 14 + 1j * 45 * mp.sqrt(14) / 392), 12)))
print('%d/%d checks pass' % (sum(ok), len(ok)))
