"""N1 (11-03): the chambers of the 13 reflective squarefree levels and the null test of the dictionary (prereg 0fa9e7b4f9b27efb).
Chamber = half Ford domain of Gamma0(N)+ x <z -> -conj z> on x in [-1/2, 0]; isometric circles of the Atkin-Lehner elements
[[e a, b], [N c, e d]] (det e, e || N): centre -d/((N/e) c), radius sqrt(e)/(N c), gcd(e d, (N/e) c) = 1; an arc is a mirror iff
(N/e) c | e d^2 - 1. Reflective = all angles pi/k and all arcs mirrors. Owed check of BOD.23-26 (MAP 5).
Result: among squarefree N <= 100 (the scan in the session went to 400) the reflective levels are exactly
1, 2, 3, 5, 6, 7, 10, 13, 14, 21, 30, 34, 39. The side-form dictionary of FLV.01 (2 beta = gd l_X, gamma = gd l_Y,
sin th12 = 1 - 2 sech^2 l_Y, sin th13 = sin th12/(2 sinh l_Y) or /sqrt N) reproduces (th12, th13, gamma, beta) only at N = 14:
chi^2 = 3.54 against >= 228 at every other reflective level.
Run: python3 checks/n1_reflective_chambers.py   (about a minute)
"""
import math, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from chambers_lib import *

ok = []
def check(name, cond): ok.append(bool(cond)); print(('PASS ' if cond else 'FAIL ') + name)
rows = {}
for N in range(1, 101):
    if squarefree(N): rows[N] = report(N)
refl = sorted(N for N, r in rows.items() if r['reflective'])
check('the reflective squarefree levels <= 100 are exactly 1, 2, 3, 5, 6, 7, 10, 13, 14, 21, 30, 34, 39', refl == [1, 2, 3, 5, 6, 7, 10, 13, 14, 21, 30, 34, 39])
r14 = rows[14]
check('K(14): arcs (e,c,d) = (7,1,1), (2,1,2), (14,1,0) (sides c, b, a), all right angles, sinh^2 = 7/2, 1, 7',
      [tuple(a) for a in r14['arcs']] == [(7, 1, 1), (2, 1, 2), (14, 1, 0)] and all(abs(a - 90) < 1e-12 for a in r14['angles'])
      and all(abs(x - y) < 1e-12 for x, y in zip(r14['sinh2'], [3.5, 1.0, 7.0])))
check('K(21) sides sinh^2 = 3/4, 63, 27 and K(6) sides 1/2, 2 (as in BOD.02)',
      all(abs(x - y) < 1e-12 for x, y in zip(rows[21]['sinh2'], [0.75, 63, 27])) and all(abs(x - y) < 1e-12 for x, y in zip(rows[6]['sinh2'], [0.5, 2])))
D = dict(s12=(0.3036, 0.0064), s13=(0.02175, 0.00063), g=(66.4, 2.8), b=(22.63, 0.45))
def pred(lX, lY, N, form):
    s12 = 1 - 2 / math.cosh(lY)**2
    s13 = s12 / (2 * math.sinh(lY)) if form == 'side' else s12 / math.sqrt(N)
    return dict(s12=s12**2, s13=s13**2, g=math.degrees(math.atan(math.sinh(lY))), b=math.degrees(math.atan(math.sinh(lX))) / 2)
def chi2(p): return sum(((p[k] - D[k][0]) / D[k][1])**2 for k in D)
T = {}
for N in refl:
    L = rows[N]['sides']
    T[N] = {f: min([chi2(pred(L[i], L[j], N, f)) for i in range(len(L)) for j in range(len(L)) if i != j] or [math.inf]) for f in ('side', 'ImF')}
for N in refl: print(f'   N = {N:2d}: best chi^2 side form {T[N]["side"]:9.2f}, Im F form {T[N]["ImF"]:9.2f}')
others = [N for N in refl if N != 14]
check('PREREG N1 null (V2, V3): only N = 14 reproduces the data; chi^2(14) = 3.54, every other reflective level is worse by > 200',
      all(T[N][f] > T[14][f] + 200 for N in others for f in ('side', 'ImF')) and abs(T[14]['side'] - 3.54) < 0.01)
print('\n%d/%d passed' % (sum(ok), len(ok)))
assert all(ok)
