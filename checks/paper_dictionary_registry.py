"""Numbers of papers/flavour_dictionary_registry_preprint_v1.md (2026-11-15).
(1) The dictionary values and their pulls against the data of 2026-11.
(2) The relations that do not depend on s/p: 2 gamma - theta12 = 90 deg; the gamma-free relation
    sin th13 = (1/2) tan th12 (1 - sin th12) and its cap (5 sqrt5 - 11)/8.
(3) The unitarity triangle at gamma = arctan sqrt(7/2), beta = 22.5 deg; the Jarlskog invariants.
(4) Null model with the dictionary fixed: among the 638 members p + s = q^2, 2 <= q <= 12,
    only (2, 3, 7) reproduces theta12, theta13 and gamma together (1, 2 and 3 sigma windows).
Run: python3 checks/paper_dictionary_registry.py"""
from fractions import Fraction as Fr
from math import atan, sqrt, degrees, radians, sin, cos, tan, asin, pi
ok = []
def check(name, cond): ok.append(bool(cond)); print(('PASS ' if cond else 'FAIL ') + name)

p, q, s = 2, 3, 7
g = degrees(atan(sqrt(s/p))); s12sq = Fr(s - p, s + p)**2; s13sq = s12sq/(p*s)
th12 = degrees(asin(float(s12sq)**0.5)); beta = 22.5; alpha = 180 - beta - g
DATA = {  # value, sigma_plus, sigma_minus
    'sin2 th12 (JUNO 207.2 d)': (float(s12sq), 0.3036, 0.0064, 0.0064),
    'sin2 th13 (Daya Bay)':     (float(s13sq), 0.02175, 0.00063, 0.00063),
    'gamma (LHCb)':             (g, 62.8, 2.6, 2.6),
    'gamma (HFLAV 2025)':       (g, 66.4, 2.7, 2.8),
    'beta (HFLAV 2025)':        (beta, 22.63, 0.45, 0.44),
    'alpha (HFLAV 2025)':       (alpha, 84.1, 3.7, 3.0),
}
pull = {}
for k, (v, c, sp, sm) in DATA.items():
    pull[k] = (v - c)/(sp if v > c else sm)
    print('  %-26s prediction %.6g   data %.6g   pull %+.2f' % (k, v, c, pull[k]))
check('(1) values: gamma = 61.8745, sin2 th12 = 25/81, sin2 th13 = 25/1134, alpha = 95.6255',
      abs(g - 61.874494) < 1e-5 and s12sq == Fr(25, 81) and s13sq == Fr(25, 1134) and abs(alpha - 95.625506) < 1e-5)
want = {'sin2 th12 (JUNO 207.2 d)': 0.79, 'sin2 th13 (Daya Bay)': 0.47, 'gamma (LHCb)': -0.36,
        'gamma (HFLAV 2025)': -1.62, 'beta (HFLAV 2025)': -0.30, 'alpha (HFLAV 2025)': 3.12}
check('(1) pulls +0.79, +0.47, -0.36, -1.62, -0.30, +3.12', all(abs(pull[k] - want[k]) < 0.02 for k in want))

check('(2) 2 gamma - theta12 = 90 deg', abs(2*g - th12 - 90) < 1e-9)
x = 5/9; lhs = sqrt(float(s13sq)); rhs = 0.5*tan(asin(x))*(1 - x)
check('(2) sin th13 = (1/2) tan th12 (1 - sin th12) at 5/9', abs(lhs - rhs) < 1e-12)
cap = max((0.5*tan(asin(t/10**5))*(1 - t/10**5))**2 for t in range(1, 10**5))
check('(2) cap of sin2 th13 over all th12: (5 sqrt5 - 11)/8 = 0.022542, at sin th12 = 1/phi',
      abs(cap - (5*sqrt(5) - 11)/8) < 1e-9)
xj = sqrt(0.3036); pred = (0.5*tan(asin(xj))*(1 - xj))**2
print('  from JUNO th12: sin2 th13 = %.5f  (Daya Bay 0.02175 +- 0.00063: %+.2f sigma)' % (pred, (pred - 0.02175)/0.00063))
check('(2) from the measured th12: sin2 th13 = 0.02197', abs(pred - 0.02197) < 2e-5)

Ru = sin(radians(beta))/sin(radians(alpha)); Rt = sin(radians(g))/sin(radians(alpha))
rho, eta = Ru*cos(radians(g)), Ru*sin(radians(g))
print('  R_u = %.6f  R_t = %.6f  (rho, eta) = (%.4f, %.4f)' % (Ru, Rt, rho, eta))
check('(3) R_u = 3/(sqrt2 + sqrt7 + sqrt14) = 0.384535', abs(Ru - 3/(sqrt(2) + sqrt(7) + sqrt(14))) < 1e-12 and abs(Ru - 0.384535) < 1e-6)
def J(s12sq, s13sq, s23sq, delta):
    s12, s13, s23 = sqrt(s12sq), sqrt(s13sq), sqrt(s23sq)
    return s12*sqrt(1 - s12sq)*s23*sqrt(1 - s23sq)*s13*(1 - s13sq)*sin(radians(delta))
Jreg = J(25/81, 25/1134, 0.5, g + 180); Jreal = J(25/81, 25/1134, 0.5, 270)
print('  J_PMNS: registered %.4f, real package %.4f' % (Jreg, Jreal))
check('(3) J_PMNS = -0.0296 (delta = gamma + 180), -0.0335 (delta = 270)', abs(Jreg + 0.0296) < 1e-4 and abs(Jreal + 0.0335) < 1e-4)

members = [(pp, qq, qq*qq - pp) for qq in range(2, 13) for pp in range(1, qq*qq)]
def passes(pp, ss, n, gamma_data):
    a = ((ss - pp)/(ss + pp))**2; b = a/(pp*ss); gg = degrees(atan(sqrt(ss/pp)))
    gc, gs = gamma_data
    return abs(a - 0.3036) <= n*0.0064 and abs(b - 0.02175) <= n*0.00063 and abs(gg - gc) <= n*gs
res = {}
for label, gd in (('LHCb', (62.8, 2.6)), ('HFLAV', (66.4, 2.8))):
    for n in (1, 2, 3):
        res[(label, n)] = [(pp, qq, ss) for pp, qq, ss in members if passes(pp, ss, n, gd)]
        print('  gamma %s, %d sigma: %s' % (label, n, res[(label, n)]))
check('(4) 638 members; with the dictionary fixed only (2, 3, 7) passes (LHCb gamma at 1, 2, 3 sigma; HFLAV gamma at 2, 3 sigma)',
      len(members) == 638 and all(res[('LHCb', n)] == [(2, 3, 7)] for n in (1, 2, 3))
      and all(res[('HFLAV', n)] == [(2, 3, 7)] for n in (2, 3)) and res[('HFLAV', 1)] == [])
two = [(pp, qq, ss) for pp, qq, ss in members if abs(((ss - pp)/(ss + pp))**2 - 0.3036) <= 3*0.0064
       and abs(((ss - pp)/(ss + pp))**2/(pp*ss) - 0.02175) <= 3*0.00063]
print('  theta12, theta13 alone at 3 sigma:', two)
check('(4) theta12 and theta13 alone (3 sigma) leave (2, 3, 7) and its mirror (7, 3, 2); gamma removes the mirror', sorted(two) == [(2, 3, 7), (7, 3, 2)])
print('%d/%d passed' % (sum(ok), len(ok)))
assert all(ok)
