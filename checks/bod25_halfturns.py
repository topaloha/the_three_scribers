"""BOD.25 (v12, 2026-11-02): the half-turn structure of Gamma_0(14)^+ at the vertices of the pentagon K_14.
Vertices (tail theorem at q = 3): F = i/sqrt14, P7 = -1/4 + i/(4 sqrt7), Q3 = -1/3 + i/(3 sqrt14), R = -1/2 + i/(2 sqrt7).
Half-turns: Atkin-Lehner involutions of type w14 (F, Q3) and w7 (P7, R). Checks: each fixes its vertex; the product
H_F H_P7 H_Q3 H_R is the translation tau -> tau + 1 (up to scalar); the pairwise products have
(det, |half-trace|, disc/4) after removing scalars = the triples of BOD.25, and only Q3.R is native (p s = 14).
Run: python3 checks/bod25_halfturns.py
"""
from fractions import Fraction as Fr
from math import gcd, sqrt
import cmath
H = {'F': ((0, -1), (14, 0)), 'P7': ((-7, -2), (28, 7)), 'Q3': ((-14, -5), (42, 14)), 'R': ((-7, -4), (14, 7))}
V = {'F': 1j/sqrt(14), 'P7': -0.25 + 1j/(4*sqrt(7)), 'Q3': -1/3 + 1j/(3*sqrt(14)), 'R': -0.5 + 1j/(2*sqrt(7))}
def mul(A, B): return tuple(tuple(sum(A[i][k]*B[k][j] for k in range(2)) for j in range(2)) for i in range(2))
def det(A): return A[0][0]*A[1][1] - A[0][1]*A[1][0]
def act(A, z): return (A[0][0]*z + A[0][1])/(A[1][0]*z + A[1][1])
ok = 0
for k, M in H.items():
    assert abs(act(M, V[k]) - V[k]) < 1e-12 and M[0][0] + M[1][1] == 0, k; ok += 1
    print('ok   H_%s fixes %s (trace 0, det %d)' % (k, k, det(M)))
P = mul(mul(mul(H['F'], H['P7']), H['Q3']), H['R'])
g = gcd(gcd(abs(P[0][0]), abs(P[0][1])), gcd(abs(P[1][0]), abs(P[1][1])))
Pn = tuple(tuple(x//g for x in row) for row in P)
assert Pn in (((1, 1), (0, 1)), ((-1, -1), (0, -1))), Pn; ok += 1
print('ok   H_F H_P7 H_Q3 H_R = %s ~ (tau -> tau + 1)' % (P,))
expected = {('F', 'P7'): (2, 4, 14), ('P7', 'Q3'): (2, 2, 2), ('Q3', 'R'): (2, 3, 7), ('F', 'Q3'): (1, 4, 15), ('P7', 'R'): (1, 3, 8), ('F', 'R'): (2, 5, 23)}
native = []
for (a, b), trip in expected.items():
    M = mul(H[a], H[b]); d = det(M); t = M[0][0] + M[1][1]
    # remove the largest scalar c with c^2 | det and c | entries
    c = gcd(gcd(abs(M[0][0]), abs(M[0][1])), gcd(abs(M[1][0]), abs(M[1][1])))
    while c > 1 and (d % (c*c) or any(x % c for row in M for x in row)): c -= 1
    dd, tt = d//(c*c), t//c
    got = (dd, abs(tt)//2, (tt*tt - 4*dd)//4)
    assert got == trip, ((a, b), got, trip); ok += 1
    if got[0]*got[2] == 14: native.append((a, b))
    print('ok   H_%s H_%s -> (det, half-trace, disc/4) = %s%s' % (a, b, got, '   <- native (p s = 14)' if got[0]*got[2] == 14 else ''))
assert native == [('Q3', 'R')]; ok += 1
print('ok   only Q3.R is native: the flow (2, 3, 7)')
print('%d checks, 0 failed' % ok)
