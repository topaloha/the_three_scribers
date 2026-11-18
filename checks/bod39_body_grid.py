#!/usr/bin/env python3
"""BOD.39 (grid of the body): the tessellation of H^3 by the body P, the 3D analogue of BOD.38.
Walls of P from BOD.06 / checks/n3b_body_frames.py, form q = AC - X^2 - 14Y^2 on Z^4.
Checks: (1) reflections are integral; (2) the Coxeter matrix (angles pi/2, pi/3, pi/4, or no edge);
(3) the spherical subsets (vertices) and their groups; (4) the growth series by Steinberg's formula agrees with
a breadth-first count of the group; prints the growth rate of the 3D grid.
"""
import itertools, math
from fractions import Fraction as Fr
import numpy as np, sympy as sp
ok = []
def check(name, cond): ok.append(bool(cond)); print(('PASS ' if cond else 'FAIL ') + name)
B2 = lambda u, v: u[0]*v[1] + u[1]*v[0] - 2*u[2]*v[2] - 28*u[3]*v[3]
W = {'K': (0, 0, 1, 0), 'R': (0, 0, 0, 1), 'Fr': (1, -1, 0, 0), "Fr'": (0, 1, -1, 0), 'Re': (0, 14, 0, -1),
     'b': (7, 7, 0, -2), 'c': (2, 6, 0, -1), 'r8': (4, 4, -2, -1), 'r9': (14, 28, -7, -5)}
names = list(W); n = len(names)
E = [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)]
def refl(e):   # matrix of v -> v - 2 B(v,e)/B(e,e) e, columns = images of basis vectors
    cols = [[Fr(v[i]) - Fr(2 * B2(v, e), B2(e, e)) * e[i] for i in range(4)] for v in E]
    return [[cols[j][i] for j in range(4)] for i in range(4)]
R = [refl(W[x]) for x in names]
check('the nine reflections are integral matrices', all(x.denominator == 1 for M in R for row in M for x in row))
R = [np.array([[int(x) for x in row] for row in M], dtype=np.int64) for M in R]
# Coxeter matrix
def m_of(a, b):
    g = -B2(W[a], W[b]) / math.sqrt(B2(W[a], W[a]) * B2(W[b], W[b]))   # = -cos(angle) or <= -1
    if g <= -1 + 1e-12: return 0                                           # no edge (parallel / ultraparallel)
    ang = math.acos(-g); m = round(math.pi / ang); assert abs(ang - math.pi / m) < 1e-9; return m
Mx = {(a, b): m_of(a, b) for a, b in itertools.combinations(names, 2)}
nonright = {k: v for k, v in Mx.items() if v not in (2,)}
print('   pairs that do not meet at a right angle:', {k: ('inf' if v == 0 else 'pi/%d' % v) for k, v in nonright.items()})
check('Coxeter matrix: right angles, one pi/3 (Fr, Fr\'), one pi/4 (Fr\', c), the rest disjoint',
      sorted(k for k, v in Mx.items() if v in (3, 4)) == sorted([('Fr', "Fr'"), ("Fr'", 'c')]))
# spherical subsets via positive definiteness of the cosine matrix
def mm(a, b):
    if a == b: return 1
    return Mx.get((a, b), Mx.get((b, a)))
def spherical(T):
    if any(mm(a, b) == 0 for a, b in itertools.combinations(T, 2)): return False
    C = np.array([[1.0 if a == b else -math.cos(math.pi / mm(a, b)) for b in T] for a in T])
    return np.all(np.linalg.eigvalsh(C) > 1e-9)
t = sp.symbols('t')
def poin(T):   # Poincare polynomial of the finite Coxeter group W_T (rank <= 3), from its degrees
    ms = sorted(mm(a, b) for a, b in itertools.combinations(T, 2))
    q = lambda d: sum(t**i for i in range(d))
    k = len(T)
    if k == 0: return sp.Integer(1)
    if k == 1: return q(2)
    if k == 2: return q(2) * q(ms[0])
    big = [x for x in ms if x > 2]
    if not big: return q(2)**3
    if len(big) == 1: return q(2) * q(2) * q(big[0])
    if sorted(big) == [3, 3]: return q(2) * q(3) * q(4)          # A3
    if sorted(big) == [3, 4]: return q(2) * q(4) * q(6)          # B3
    raise ValueError(T)
S = [T for k in range(0, 4) for T in itertools.combinations(names, k) if k < 2 or spherical(T)]
verts = [T for T in S if len(T) == 3]
print('   finite vertices of P (spherical triples) and the orders of their reflection groups:',
      [(T, int(poin(T).subs(t, 1))) for T in verts])
check('no spherical subset of rank 4 (P is a 3-dimensional polyhedron with ideal vertices)',
      not any(spherical(T) for T in itertools.combinations(names, 4)))
inv = sp.together(sum((-1)**len(T) / poin(T).subs(t, 1 / t) for T in S))
Wt = sp.factor(sp.simplify(1 / inv))
num, den = sp.fraction(sp.together(Wt))
print('   growth series W(t) =', Wt)
ser = sp.series(Wt, t, 0, 9).removeO(); coeffs = [int(ser.coeff(t, k)) for k in range(9)]
# breadth-first count of group elements by word length
key = lambda M: M.tobytes()
seen = {key(np.eye(4, dtype=np.int64))}; layer = [np.eye(4, dtype=np.int64)]; counts = [1]
for L in range(1, 7):
    new = []
    for M in layer:
        for g in R:
            P = M @ g; kk = key(P)
            if kk not in seen: seen.add(kk); new.append(P)
    layer = new; counts.append(len(new))
print('   tiles at distance n (BFS):', counts, ' series:', coeffs)
check('Steinberg growth series = breadth-first count of the reflection group of P (n <= 6)', counts == coeffs[:7])
roots = [complex(r) for r in sp.Poly(sp.expand(den), t).nroots()]
rho = min(abs(r) for r in roots)
print('   growth rate of the 3D grid 1/rho = %.10f (2D grid: 3)' % (1 / rho), ' denominator:', sp.factor(den))
print('%d/%d passed' % (sum(ok), len(ok)))
