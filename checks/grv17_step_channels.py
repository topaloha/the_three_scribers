"""GRV.17 (11-02): the channel of the step (GRV.10-11) read in both definite avatars of 14a.

Channel = mean of Ad(alpha) on pure quaternions over the norm-2 elements alpha of an order. Checks:
  - flavour B_{7,inf} maximal order: -(1/6) P_i (GRV.11's G = -1/6, control);
  - flavour level-2 Eichler order O cap (1+i)^-1 O (1+i) (the i-class): the step is the +-90 deg rotation about i, mean P_i;
  - gravity B_{2,inf} Hurwitz order: the 24 norm-2 elements average to 0 (no spin-1 tone at level 2: S4(Gamma0(2)) = 0);
  - gravity level-7 Eichler orders H cap x H x^-1: none of the 24 norm-2 elements of H lies in them (exhaustive), i.e. the
    step exchanges the two gravity classes (the W2 / UV-IR swap of BOD.31); the tick (norm 3) averages to the projection
    onto the class's Z/3 axis.
Run: python3 checks/grv17_step_channels.py
"""
from fractions import Fraction as Fr
from itertools import product
import sympy as sp

def mul(x, y, a, b):
    x0, x1, x2, x3 = x; y0, y1, y2, y3 = y
    return (x0*y0 + a*x1*y1 + b*x2*y2 - a*b*x3*y3, x0*y1 + x1*y0 - b*x2*y3 + b*x3*y2,
            x0*y2 + x2*y0 + a*x1*y3 - a*x3*y1, x0*y3 + x3*y0 + x1*y2 - x2*y1)
def nrd(x, a, b): return x[0]**2 - a*x[1]**2 - b*x[2]**2 + a*b*x[3]**2
def inv(x, a, b): n = nrd(x, a, b); return (x[0]/n, -x[1]/n, -x[2]/n, -x[3]/n)

class Lattice:
    def __init__(self, gens):
        from sympy.matrices.normalforms import hermite_normal_form
        M = sp.Matrix([[sp.Rational(c.numerator, c.denominator) for c in g] for g in gens])
        den = sp.ilcm(*[sp.fraction(e)[1] for e in M])
        self.B = hermite_normal_form((M*den).applyfunc(int).T).T/den
        self.Binv = self.B.inv()
    def __contains__(self, v):
        c = sp.Matrix([[sp.Rational(e.numerator, e.denominator) for e in v]])*self.Binv
        return all(e.is_integer for e in c)

def elements(basis, a, b, n, box=4):
    out = set()
    for c in product(range(-box, box + 1), repeat=4):
        v = tuple(sum(c[t]*basis[t][s] for t in range(4)) for s in range(4))
        if nrd(v, a, b) == n: out.add(v)
    return sorted(out)

def mean_ad(els, a, b):
    M = sp.zeros(3, 3)
    for al in els:
        ai = inv(al, a, b)
        for j, e in enumerate(((0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1))):
            y = mul(mul(al, e, a, b), ai, a, b)
            for i in range(3): M[i, j] += sp.Rational(y[i + 1].numerator, y[i + 1].denominator)
    return M/len(els)

ok = []
def check(name, cond): ok.append(bool(cond)); print(('PASS ' if cond else 'FAIL ') + name)
h = Fr(1, 2)
Of = [(1, 0, 0, 0), (0, 1, 0, 0), (h, 0, h, 0), (0, h, 0, h)]
Pi = sp.diag(1, 0, 0)
el = elements(Of, -1, -7, 2)
check('flavour maximal order: 12 norm-2 elements, mean Ad = -(1/6) P_i (GRV.11)', len(el) == 12 and mean_ad(el, -1, -7) == -Pi/6)
al = (Fr(1), Fr(1), Fr(0), Fr(0))
Op = Lattice([mul(mul(inv(al, -1, -7), o, -1, -7), al, -1, -7) for o in Of])
elE = [x for x in el if x in Op]
check('flavour level-2 Eichler order (i-class): 4 norm-2 elements (+-(1 +- i)), mean Ad = P_i', len(elE) == 4 and mean_ad(elE, -1, -7) == Pi)
H = [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (h, h, h, h)]
elH = elements(H, -1, -1, 2)
check('gravity Hurwitz order: 24 norm-2 elements, mean Ad = 0', len(elH) == 24 and mean_ad(elH, -1, -1) == sp.zeros(3, 3))
for x in ((Fr(0), Fr(3), Fr(2), Fr(1)), (Fr(0), Fr(3), Fr(1), Fr(2))):
    Hx = Lattice([mul(mul(x, o, -1, -1), inv(x, -1, -1), -1, -1) for o in H])
    check('gravity Eichler order of x = %s: no norm-2 element of H lies in it (the step swaps the classes)' % str(tuple(int(c) for c in x)),
          not any(b in Hx for b in elH))
    t3 = [b for b in elements(H, -1, -1, 3) if b in Hx]
    M3 = mean_ad(t3, -1, -1)
    check('   its tick (norm 3): %d elements, mean Ad is a rank-1 projection (onto the Z/3 axis)' % len(t3), M3*M3 == M3 and M3.rank() == 1 and M3.trace() == 1)
print('\n%d/%d passed' % (sum(ok), len(ok)))
assert all(ok)
