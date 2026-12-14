"""Checks added for papers/quadrilateral_level14_preprint_v2.md (2026-11-15).
(1) Proposition 2.3: F = i/sqrt(ps) is at distance e, sinh e = sqrt(s/p), from the geodesics (inf, 1/p) and (0, -1/s);
    cos of the crossing angle = (s - p)/(s + p); cosh e = q/sqrt(p) iff q^2 = p + s.
(2) Proposition 3.2: an ordinary Frobenius triple (Q, 2Q - a^2, 4Q - a^2) has q^2 = p + s only for Q = 2, a = +-1
    (all prime powers Q <= 10^5, all traces prime to Q inside the Hasse bound; plus the Pell scan |a| < 10^6).
(3) Proposition 4.3: the arrows of the four cusps, their norms and arguments; e^{t(F)} = 5 + 2 sqrt(-14).
(4) Theorem 4.2(iv): the bisectors [14, 4, -1], [14, -14, -1] pass through F; cos of the angle with the imaginary axis = sqrt2/3.
(5) Proposition 6.3: the families N = q^2 - 1 (q even), N = 2(q^2 - 2) (q odd) meet the reflective list in 3 and 14.
Run: python3 checks/paper_quadrilateral_extra.py"""
from mpmath import mp, mpf, mpc, sqrt, asinh, cosh, atan, arg, pi
from math import isqrt
from sympy import factorint
mp.dps = 30
ok = []
def check(name, cond): ok.append(bool(cond)); print(('PASS ' if cond else 'FAIL ') + name)

def d_pt_geo(z, a, b):
    if b is None: return asinh(abs(z.real - a)/z.imag)
    c = (a + b)/2; R = abs(b - a)/2
    return asinh(abs(abs(z - c)**2 - R*R)/(2*R*z.imag))
worst = mpf(0)
for p, q, s in [(2, 3, 7), (2, 4, 14), (2, 2, 2), (1, 3, 8), (3, 5, 11), (5, 2, 13), (1, 2, 3)]:
    F = mpc(0, 1)/sqrt(mpf(p*s)); e = asinh(sqrt(mpf(s)/p))
    c = (mpf(1)/p - mpf(1)/s)/2; R = (mpf(1)/p + mpf(1)/s)/2
    errs = [abs(d_pt_geo(F, mpf(1)/p, None) - e), abs(d_pt_geo(F, mpf(0), -mpf(1)/s) - e),
            abs(abs(F - c) - R), abs(abs(c)/R - mpf(s - p)/(s + p))]
    if q*q == p + s: errs.append(abs(cosh(e) - q/sqrt(mpf(p))))
    worst = max(worst, max(errs))
check('(1) Proposition 2.3 on 7 triples, max error %s' % mp.nstr(worst, 3), worst < mpf(10)**(-25))

hits = []
for Q in range(2, 10**5 + 1):
    f = factorint(Q)
    if len(f) != 1: continue
    l = next(iter(f))
    for a in range(0, isqrt(4*Q) + 1):
        if a % l == 0 or a*a >= 4*Q: continue
        if (2*Q - a*a)**2 == 5*Q - a*a: hits.append((Q, a))
pell = []
for a in range(0, 10**6):
    D = 24*a*a + 25; m = isqrt(D)
    if m*m != D: continue
    for sg in (1, -1):
        num = 4*a*a + 5 + sg*m
        if num > 0 and num % 8 == 0:
            Q = num//8; f = factorint(Q) if Q > 1 else {}
            if len(f) == 1 and a % next(iter(f)) != 0: pell.append((Q, a))
check('(2) Proposition 3.2: only (Q, a) = (2, 1); scan %s, Pell scan %s' % (hits, pell), hits == [(2, 1)] and pell == [(2, 1)])

g = atan(sqrt(mpf(7)/2))
arrows = {(0, 1): (1, 0), (1, 0): (14, pi/2), (1, 2): (18, g), (-1, 7): (63, g - pi/2)}
good = all(c*c + 14*a*a == n and abs(arg(mpc(c, a*sqrt(14))) - th) < mpf(10)**(-25) for (a, c), (n, th) in arrows.items())
F = mpc(0, 1)/sqrt(14); et = -81*F/((2*F - 1)*(7*F + 1))
check('(3) arrows 1, sqrt-14, 2 + sqrt-14, 7 - sqrt-14: norms 1, 14, 18, 63, arguments 0, 90, gamma, gamma - 90; e^t(F) = 5 + 2 sqrt-14',
      good and abs(et - mpc(5, 2*sqrt(14))) < mpf(10)**(-25) and (2 + 1) % 3 == 0 and (7 - 1) % 3 == 0 and (-5 + 2) % 3 == 0)
v = [abs(A*abs(F)**2 + B*F.real + C) for A, B, C in ((14, 4, -1), (14, -14, -1))]
cc = -mpf(4)/28
check('(4) the bisectors pass through F; cos(angle with the imaginary axis) = sqrt2/3',
      max(v) < mpf(10)**(-25) and abs(abs(F.real - cc)/abs(F - cc) - sqrt(2)/3) < mpf(10)**(-25))
refl = {1, 2, 3, 5, 6, 7, 10, 13, 14, 21, 30, 34, 39}
fam = {q*q - 1 for q in range(2, 200, 2)} | {2*(q*q - 2) for q in range(3, 200, 2)}
check('(5) the two families meet the reflective list exactly in {3, 14}', fam & refl == {3, 14})
print('%d/%d passed' % (sum(ok), len(ok)))
assert all(ok)
