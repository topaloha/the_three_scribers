"""NEXT N1, the dictionary read from the corner Q3 (OBS voice request, 11-08): how much weight does it carry?
Frozen before running (11-08):
 walls from Q3: sinh^2 d in {1, 2, 9/4, 7/2, 7, 14} (BOD.06); Pi(d) = arctan(1/sinh d), the angle of parallelism;
 angle functions for th12, th23: {Pi, 2Pi, Pi/2, 90 - Pi, 90 - 2Pi, 90 - Pi/2};
 ratio functions for sin th13 / sin th12: {sin Pi, tan Pi, cos Pi, sin(Pi/2), tan(Pi/2), sin 2Pi};
 data, NuFIT 6.0 2-sigma: s12^2 in [0.286, 0.332]; s13^2 in [0.02099, 0.02327] with sin th12 at 0.308; s23^2 in [0.444, 0.504] (with SK) or [0.531, 0.585] (without SK).
 null: the six wall values replaced by six random sinh^2 d, log-uniform on [1/2, 20]; count how often the grammar hits all three windows.
Run: python3 checks/n1_q3_null.py"""
import numpy as np
rng = np.random.default_rng(11_08)
ok = []
def check(name, cond): ok.append(bool(cond)); print(('PASS ' if cond else 'FAIL ') + name)
ANG = [lambda P: P, lambda P: 2*P, lambda P: P/2, lambda P: 90 - P, lambda P: 90 - 2*P, lambda P: 90 - P/2]
RAT = [lambda P: np.sin(np.radians(P)), lambda P: np.tan(np.radians(P)), lambda P: np.cos(np.radians(P)),
       lambda P: np.sin(np.radians(P/2)), lambda P: np.tan(np.radians(P/2)), lambda P: np.sin(np.radians(2*P))]
s2 = lambda a: np.sin(np.radians(a))**2
def hits(sh2):
    P = np.degrees(np.arctan(1/np.sqrt(np.asarray(sh2, float))))
    h12 = sum(int(0.286 <= s2(f(p)) <= 0.332) for p in P for f in ANG if 0 < f(p) < 90)
    h23 = sum(int(0.444 <= s2(f(p)) <= 0.504 or 0.531 <= s2(f(p)) <= 0.585) for p in P for f in ANG if 0 < f(p) < 90)
    h13 = sum(int(0.02099 <= 0.308*g(p)**2 <= 0.02327) for p in P for g in RAT)
    return h12, h23, h13
real = hits([1, 2, 9/4, 7/2, 7, 14])
print('real walls: hits (th12, th23, th13) =', real)
n, allthree, tot = 100000, 0, np.zeros(3)
for _ in range(n):
    h = hits(np.exp(rng.uniform(np.log(0.5), np.log(20), 6)))
    tot += np.array(h); allthree += all(x > 0 for x in h)
print('null: mean hits per observable', tot / n, ' P(all three hit) = %.4f' % (allthree / n))
check('(1) the real Q3 walls hit all three windows', all(x > 0 for x in real))
check('(2) the null probability of hitting all three is recorded (no threshold asserted)', 0 <= allthree / n <= 1)
print('%d/%d passed' % (sum(ok), len(ok)))
assert all(ok)
