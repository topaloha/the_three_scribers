"""BOD.25, the arithmetic half of the covering law and the closure polynomial (the disc geometry itself is not ported).
For q odd >= 5 with s = q^2 - 2 squarefree:
 (1) f0 = [A, 1, A + 1], A = (q - 1)/2, has discriminant -s, and f0^2 is equivalent to [2, +-1, (s + 1)/8]: the class of f0 is a square root
     of the class of the prime over 2 (q < 2000);
 (2) #{0 < u < sqrt s : (u^2 + s)/8 is a square} = 2^(omega(s) - 1) (q <= 20001);
 (3) the closure Fricke _|_ B _|_ L_c _|_ {Re tau = -1/2}: 2w^2 = s + 1 and (s - 2w)^2 = s + 2 eliminate to 2w(w - 2)(2w^2 - 1) = 0,
     so w = 2, s = 7, q = 3; the family N = 4w^2 - 2 gives N = 2, 14, 34 at w = 1, 2, 3.
Run: python3 checks/bod25_cover_arith.py"""
from math import isqrt
import cypari2, sympy as sp
P = cypari2.Pari()
ok = []
def check(name, cond): ok.append(bool(cond)); print(('PASS ' if cond else 'FAIL ') + name)
n1, good1 = 0, True
for q in range(5, 2000, 2):
    s = q * q - 2
    if not int(P.issquarefree(s)): continue
    A = (q - 1) // 2
    f0 = P.Qfb(A, 1, A + 1)
    g = P.qfbred(P.qfbcomp(f0, f0))
    good1 &= 1 - 4 * A * (A + 1) == -s and (g == P.qfbred(P.Qfb(2, 1, (s + 1) // 8)) or g == P.qfbred(P.Qfb(2, -1, (s + 1) // 8)))
    n1 += 1
check('(1) f0^2 ~ [2, +-1, (s + 1)/8] for all %d squarefree s = q^2 - 2, q < 2000' % n1, good1)
n2, good2 = 0, True
for q in range(3, 20002, 2):
    s = q * q - 2
    if not int(P.issquarefree(s)): continue
    cnt = 0
    for a in range(isqrt(s // 8), isqrt(s // 4) + 2):
        u2 = 8 * a * a - s
        if u2 <= 0: continue
        u = isqrt(u2)
        if u * u == u2 and 0 < u and u * u < s: cnt += 1
    good2 &= cnt == 2 ** (int(P.omega(s)) - 1)
    n2 += 1
check('(2) #{0 < u < sqrt s : (u^2 + s)/8 a square} = 2^(omega(s) - 1) on %d values of s (q = 3..20001)' % n2, good2)
w, s_ = sp.symbols('w s')
el = sp.factor(sp.expand(((s_ - 2 * w) ** 2 - (s_ + 2)).subs(s_, 2 * w ** 2 - 1)))
check('(3) closure: (s - 2w)^2 - (s + 2) at s = 2w^2 - 1 is %s, so w = 2, s = 7, q = 3; N = 4w^2 - 2 = 2, 14, 34 at w = 1, 2, 3' % el,
      sp.expand(el - 2 * w * (w - 2) * (2 * w ** 2 - 1)) == 0 and [4 * x * x - 2 for x in (1, 2, 3)] == [2, 14, 34])
print('%d/%d passed' % (sum(ok), len(ok)))
assert all(ok)
