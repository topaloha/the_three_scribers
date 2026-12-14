"""BOD.31 (11-02): the Gross points of D = -56 on the two definite avatars of 14a.

For each optimal embedding x of Z[sqrt -14] into the maximal order O (four classes up to units, a torsor under
Cl(K) = Z/4), the inverted edge is (O, x O x^-1); its Eichler class is the unit-orbit of the neighbour x O x^-1.
The p3-action is x -> beta x beta^-1 with O*3 + O*(x - 1) = O*beta.  PREREGISTERED (from the 1 : 9 : 9 of
bod31_tone_channels.py): flavour B_{7,inf} - the class alternates along the p3-cycle (genus split, unit indices 2, 1);
gravity B_{2,inf} (Hurwitz) - the class is constant on consecutive pairs (tick-adjacent split, unit indices 3, 3).
Run: python3 checks/bod31_gross_points.py  (about 1 minute)
"""
from fractions import Fraction as Fr
from itertools import product
import sympy as sp

def mul(x, y, a, b):
    x0, x1, x2, x3 = x; y0, y1, y2, y3 = y
    return (x0*y0 + a*x1*y1 + b*x2*y2 - a*b*x3*y3,
            x0*y1 + x1*y0 - b*x2*y3 + b*x3*y2,
            x0*y2 + x2*y0 + a*x1*y3 - a*x3*y1,
            x0*y3 + x3*y0 + x1*y2 - x2*y1)
def conj(x): return (x[0], -x[1], -x[2], -x[3])
def nrd(x, a, b): return x[0]**2 - a*x[1]**2 - b*x[2]**2 + a*b*x[3]**2
def inv(x, a, b): n = nrd(x, a, b); return tuple(c/n for c in conj(x))

class Lattice:
    def __init__(self, gens):
        M = sp.Matrix([[sp.Rational(c.numerator, c.denominator) for c in g] for g in gens])
        # Z-basis via HNF of the integer matrix scaled by the lcm of denominators
        den = sp.ilcm(*[sp.fraction(e)[1] for e in M])
        Mi = (M*den).applyfunc(int)
        H = sp.Matrix(Mi).T  # columns = generators
        from sympy.matrices.normalforms import hermite_normal_form
        Hn = hermite_normal_form(H)
        self.B = (Hn.T / den)  # rows = basis
        assert self.B.rows == 4, self.B.shape
        self.Binv = self.B.inv()
    def __contains__(self, v):
        c = sp.Matrix([[sp.Rational(e.numerator, e.denominator) for e in v]]) * self.Binv
        return all(e.is_integer for e in c)
    def key(self):
        return tuple(self.B)
    def basis(self):
        return [tuple(Fr(int(sp.fraction(e)[0]), int(sp.fraction(e)[1])) for e in self.B.row(r)) for r in range(4)]

def elements(basis, a, b, n, box=4):
    out = []
    for c in product(range(-box, box + 1), repeat=4):
        v = tuple(sum(c[t]*basis[t][s] for t in range(4)) for s in range(4))
        if nrd(v, a, b) == n: out.append(v)
    return sorted(set(out))

def study(name, a, b, Obasis, p_edge):
    print('====', name)
    O = Lattice(Obasis)
    U = elements(Obasis, a, b, 1)
    print('units:', len(U))
    X = [x for x in elements(Obasis, a, b, 14) if x[0] == 0]
    print('pure elements of norm 14 (embeddings of sqrt-14):', len(X))
    # embedding classes under unit conjugation
    def conjby(u, x): return mul(mul(u, x, a, b), inv(u, a, b), a, b)
    classes = []
    for x in X:
        if not any(x in c for c in classes):
            classes.append(sorted(set(conjby(u, x) for u in U)))
    print('embedding classes:', len(classes), [len(c) for c in classes])
    cls_of = lambda x: next(i for i, c in enumerate(classes) if x in c)
    # p3 action: I = O*3 + O*(x - 1); beta in I with nrd 3; x' = beta x beta^-1
    def tick(x):
        xm1 = (x[0] - 1, x[1], x[2], x[3])
        gens = [tuple(3*c for c in o) for o in Obasis] + [mul(o, xm1, a, b) for o in Obasis]
        I = Lattice(gens)
        betas = elements(I.basis(), a, b, 3, box=3)
        assert betas, 'no beta of norm 3'
        beta = betas[0]
        y = mul(mul(beta, x, a, b), inv(beta, a, b), a, b)
        return cls_of(y)
    cyc = {i: tick(classes[i][0]) for i in range(len(classes))}
    print('p3 acts on classes as', cyc)
    # Eichler class at p_edge: neighbour N(x) = x O x^-1, orbit under unit conjugation
    def nb(x):
        return Lattice([conjby(x, o) for o in Obasis])
    nbs = {}
    for i, c in enumerate(classes):
        nbs[i] = nb(c[0])
    # orbit of each neighbour under units
    def orbit_key(L):
        keys = set()
        for u in U:
            keys.add(Lattice([conjby(u, v) for v in L.basis()]).key())
        return min(keys), len(keys)
    ok = {i: orbit_key(nbs[i]) for i in nbs}
    labels = {}
    for i in ok:
        labels.setdefault(ok[i][0], len(labels))
    # walk the cycle
    start = 0; walk = [start]
    while len(walk) < len(classes):
        walk.append(cyc[walk[-1]])
    print('cycle order:', walk, ' Eichler class along the cycle:', [labels[ok[i][0]] for i in walk], ' orbit sizes:', [ok[i][1] for i in walk])
    return len(U), len(classes), [labels[ok[i][0]] for i in walk], [ok[i][1] for i in walk]


h = Fr(1, 2)
res = []
def check(name, cond):
    res.append(bool(cond)); print(('PASS ' if cond else 'FAIL ') + name)
u, n, lab, orb = study('flavour B_{7,inf} = (-1,-7), maximal order, edges at 2', -1, -7, [(1,0,0,0), (0,1,0,0), (h,0,h,0), (0,h,0,h)], 2)
check('flavour: 4 units, 4 embedding classes', u == 4 and n == 4)
check('flavour: Eichler class alternates along the p3-cycle (genus split)', lab[0] == lab[2] != lab[1] == lab[3])
check('flavour: edge-orbit sizes 1 and 2 (unit indices 2 and 1; the size-1 edge is i-stable)', sorted(set(orb)) == [1, 2])
u, n, lab, orb = study('gravity B_{2,inf} = (-1,-1), Hurwitz order, edges at 7', -1, -1, [(1,0,0,0), (0,1,0,0), (0,0,1,0), (h,h,h,h)], 7)
check('gravity: 24 units, 4 embedding classes', u == 24 and n == 4)
check('gravity: Eichler class constant on consecutive pairs of the p3-cycle (tick-adjacent split)', lab[0] == lab[1] != lab[2] == lab[3])
check('gravity: edge-orbit sizes 4 and 4 (unit indices 3 and 3)', orb == [4, 4, 4, 4])
print('\n%d/%d passed' % (sum(res), len(res)))
assert all(res)
