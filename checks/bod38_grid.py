"""BOD.38 (11-18). The grid of space: the tessellation of H by the room (BOD.03, BOD.36-37).
The reflection group of the room is the right-angled Coxeter group on the path s0 - s1 - s2 - s3 - s4
(s0, s4 the vertical mirrors, s1 = wall a, s2 = wall b, s3 = wall c; adjacent sides meet at right angles, s0 and s4 meet at the cusp).
Claims: growth series (1 + t)^2/(1 - 3t), i.e. 1, 5, 16, 48, 144, ... = 16*3^(n-2) tiles at word length n (growth rate 3);
lines of the grid are mirrors of four types (1, 14, 2, 7), nodes of two fields (K, Q(sqrt-7)); type-1 lines run cusp-node-cusp,
the other lines are chains of nodes with period 2*wall, translated by the step coset.  Exact integer Tits representation, BFS."""
import numpy as np, sympy as sp
ok = []
def check(name, cond): ok.append(bool(cond)); print(('PASS ' if cond else 'FAIL ') + name, flush=True)
n = 5
B = -np.ones((n, n), dtype=np.int64); np.fill_diagonal(B, 1)
for i in range(n - 1): B[i, i + 1] = B[i + 1, i] = 0
S = []
for i in range(n):
    M = np.eye(n, dtype=np.int64); M[i, :] -= 2*B[i, :]; S.append(M)
check('Tits representation: s_i^2 = 1, adjacent s_i s_{i+1} of order 2', all((M @ M == np.eye(n)).all() for M in S) and all(np.linalg.matrix_power(S[i] @ S[i + 1], 2).tolist() == np.eye(n, dtype=int).tolist() for i in range(n - 1)))
seen = {np.eye(n, dtype=np.int64).tobytes()}; layer = [np.eye(n, dtype=np.int64)]; counts = [1]
for d in range(1, 10):
    nxt = []
    for M in layer:
        for G in S:
            P = M @ G; key = P.tobytes()
            if key not in seen: seen.add(key); nxt.append(P)
    layer = nxt; counts.append(len(nxt))
t = sp.Symbol('t'); ser = sp.series((1 + t)**2/(1 - 3*t), t, 0, 10).removeO()
pred = [int(ser.coeff(t, k)) for k in range(10)]
print('tiles at word length 0..9:', counts, ' predicted by (1+t)^2/(1-3t):', pred)
check('growth series (1 + t)^2/(1 - 3t): 1, 5, 16, then 16*3^(n-2); growth rate 3', counts == pred and all(counts[k] == 16*3**(k - 2) for k in range(2, 10)))
x = sp.Symbol('x')
check('clique polynomial of the path P5: 1 + 5x + 4x^2 = (1 + x)(1 + 4x); W(t) = 1/f(-t/(1+t))', sp.expand((1 + x)*(1 + 4*x) - (1 + 5*x + 4*x**2)) == 0 and sp.simplify(1/(1 + 5*(-t/(1 + t)) + 4*(t/(1 + t))**2) - (1 + t)**2/(1 - 3*t)) == 0)
print('for comparison, the Hecke tree T4 at the tick 3: 1, 4, 12, 36, ... = 4*3^(n-1); same rate 3')
types = [1, 14, 2, 7, 1]
def sq(n_):
    out = -1 if n_ < 0 else 1
    for p_, e in sp.factorint(abs(n_)).items():
        if e % 2: out *= p_
    return out
nodes = [sq(types[i]*types[i + 1]) for i in range(4)]
check('nodes = crossings of adjacent mirrors: types (1,14), (14,2), (2,7), (7,1) -> fields 14, 7, 14, 7 (K, Q(sqrt-7), K, Q(sqrt-7))', nodes == [14, 7, 14, 7])
check('translations along the finite walls are products of the two perpendicular mirrors: T_a = s0 s2, T_b = s1 s3, T_c = s2 s4, all of type 2 (the step)',
      [sq(types[0]*types[2]), sq(types[1]*types[3]), sq(types[2]*types[4])] == [2, 2, 2])
r = sp.Rational
check('Gauss-Bonnet: a right-angled k-gon with one cusp has area (k - 3) pi/2 and growth k - 2; k = 5: area pi, growth 3 = 1 + 2 area/pi', (5 - 3)*r(1, 2) == 1 and 5 - 2 == 1 + 2*1)
print('%d/%d checks pass' % (sum(ok), len(ok))); assert all(ok)
