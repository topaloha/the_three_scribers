"""FLV.01, the gamma-free consequence of the dictionary (11-03): a test of the forms that does not use the value s/p = 7/2.
The dictionary reads sin th12 = (r - 1)/(r + 1), tan gamma = sqrt r, sin th13 = sin th12/(2 sqrt r) with r = s/p (FLV.01).
Eliminating r:
  (1) sin th13 = (1/2) tan th12 (1 - sin th12)   (and th12 = 2 gamma - 90 deg, already FLV.05's F3);
  (2) over all th12 this caps sin^2 th13 at (5 sqrt5 - 11)/8 = 0.022542, reached at sin th12 = 1/phi (golden angle);
  (3) near the measured th12 the relation is flat: from JUNO's sin^2 th12 = 0.3036 +- 0.0064 it predicts
      sin^2 th13 = 0.02197 +- 0.00010, against Daya Bay's final 0.02175 +- 0.00063 (-0.35 sigma).
So the forms predict th13 from th12 to 0.5%, while the measured th13 is known to 2.9%: the test is limited by th13.
Run: python3 checks/flv01_gamma_free.py   (seconds)
"""
import sympy as sp
ok = []
def check(name, cond): ok.append(bool(cond)); print(('PASS ' if cond else 'FAIL ') + name)
r, s = sp.symbols('r s', positive=True)
s12 = (r - 1)/(r + 1); s13 = s12/(2*sp.sqrt(r)); c12 = sp.sqrt(1 - s12**2)
check('(1) sin th13 = (1/2) tan th12 (1 - sin th12) identically in r > 1',
      sp.simplify(s13 - sp.Rational(1, 2)*(s12/c12)*(1 - s12)) == 0 and sp.simplify(s13.subs(r, sp.Rational(7, 2)) - 5/(9*sp.sqrt(14))) == 0)
g = sp.Rational(1, 4)*s**2*(1 - s)/(1 + s)            # sin^2 th13 as a function of s = sin th12
crit = sp.solve(sp.diff(g, s), s)
smax = [c for c in crit if c.is_positive and c < 1]
check('(2) the maximum over th12 is at sin th12 = 1/phi with sin^2 th13 = (5 sqrt5 - 11)/8',
      len(smax) == 1 and sp.simplify(smax[0] - (sp.sqrt(5) - 1)/2) == 0 and sp.simplify(g.subs(s, smax[0]) - (5*sp.sqrt(5) - 11)/8) == 0)
S, dS = 0.3036, 0.0064
f = lambda S: float(g.subs(s, sp.sqrt(S)))
pred, spread = f(S), (f(S + dS) - f(S - dS))/2
pull = (0.02175 - pred)/0.00063
print('prediction from JUNO th12: sin^2 th13 = %.5f +- %.5f; Daya Bay 0.02175 +- 0.00063, pull %.2f sigma' % (pred, abs(spread), pull))
check('(3) prediction 0.02197 +- 0.00010 from JUNO th12, Daya Bay at -0.35 sigma',
      abs(pred - 0.02197) < 5e-6 and abs(abs(spread) - 0.00010) < 1e-5 and abs(pull + 0.35) < 0.02)
print('\n%d/%d passed' % (sum(ok), len(ok)))
assert all(ok)
