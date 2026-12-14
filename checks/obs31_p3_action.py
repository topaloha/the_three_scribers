"""OBS.31: the action of Cl(K), K = Q(sqrt -14), on the optimal embeddings of Z[sqrt -14] into the maximal order
O = <1, i, (1 + j)/2, (i + k)/2> of B_{7,oo} = (-1, -7).
For an embedding u = iota(sqrt -14) in O and an ideal a = (n, t + sqrt -14), the left ideal I = O n + O (t + u) is principal (h(O) = 1),
I = O beta with nrd(beta) = n, and the new embedding is beta u beta^{-1}.
Checks: (1) the u in O with u^2 = -14 are +-j +-k (type I, v = 2u = 2(+-j +-k)) and (+-7i +-k)/2 (type II), 8 in 4 classes under O^x = {+-1, +-i};
(2) p3 = (3, 1 + sqrt -14) permutes the 4 classes by a 4-cycle that alternates the type;
(3) p2 = (2, sqrt -14) and p7 = (7, sqrt -14) (class p3^2) act as the square of that cycle: type kept, sign flipped;
(4) the type is the genus character: a split prime ideal of norm l < 60 switches the type iff (l/7) = -1.
Run: python3 checks/obs31_p3_action.py"""
from fractions import Fraction as Fr
from itertools import product
import cypari2
P = cypari2.Pari()
ok = []
def check(name, cond): ok.append(bool(cond)); print(('PASS ' if cond else 'FAIL ') + name)
A, B = -1, -7
def qm(x, y):
    x0, x1, x2, x3 = x; y0, y1, y2, y3 = y
    return (x0*y0 + A*x1*y1 + B*x2*y2 - A*B*x3*y3, x0*y1 + x1*y0 - B*x2*y3 + B*x3*y2,
            x0*y2 + x2*y0 + A*x1*y3 - A*x3*y1, x0*y3 + x3*y0 + x1*y2 - x2*y1)
nrd = lambda x: x[0]**2 - A*x[1]**2 - B*x[2]**2 + A*B*x[3]**2
conj = lambda x: (x[0], -x[1], -x[2], -x[3])
h = Fr(1, 2)
E = [(1, 0, 0, 0), (0, 1, 0, 0), (h, 0, h, 0), (0, h, 0, h)]
def elem(c): return tuple(sum(Fr(c[a]) * E[a][t] for a in range(4)) for t in range(4))
def coords(x):                         # inverse of elem: x = c0 + c1 i + c2 (1 + j)/2 + c3 (i + k)/2
    c2, c3 = 2 * x[2], 2 * x[3]
    return [x[0] - c2 / 2, x[1] - c3 / 2, c2, c3]
U = sorted({u for u in (elem(c) for c in product(range(-8, 9), repeat=4)) if u[0] == 0 and nrd(u) == 14})
def label(u):
    if u[1] == 0: return 'I' + ('+' if u[2] * u[3] > 0 else '-')            # eps j + delta k; conjugation by i flips both signs
    return 'II' + ('+' if u[1] > 0 else '-')                                  # (7 eps i + delta k)/2; conjugation by i flips k only
orbits = {frozenset(tuple(c / nrd(g) for c in qm(qm(g, u), conj(g))) for g in [(1, 0, 0, 0), (0, 1, 0, 0)]) for u in U}
check('(1) 8 embeddings u (u^2 = -14): +-j +-k and (+-7i +-k)/2, in 4 classes of 2 under O^x',
      len(U) == 8 and len(orbits) == 4 and all(len(o) == 2 and len({label(u) for u in o}) == 1 for o in orbits)
      and sorted(label(u) for u in U) == ['I+', 'I+', 'I-', 'I-', 'II+', 'II+', 'II-', 'II-'])
from math import isqrt
_cache = {}
def of_norm(n):                        # all beta in O with nrd(beta) = n
    if n in _cache: return _cache[n]
    out, R = [], 2 * isqrt(n) + 2
    for c2 in range(-R, R + 1):
        for c3 in range(-R, R + 1):
            rem = Fr(n) - 7 * (Fr(c2, 2)**2 + Fr(c3, 2)**2)
            if rem < 0: continue
            for k in range(-R, R + 1):
                x0 = k + Fr(c2, 2)
                r1 = rem - x0 * x0
                if r1 < 0: continue
                for sgn in (1, -1):
                    x1 = sgn * Fr(isqrt(int(4 * r1)), 2)
                    if x1 * x1 == r1 and (x1 - Fr(c3, 2)).denominator == 1:
                        out.append((x0, x1, Fr(c2, 2), Fr(c3, 2)))
    _cache[n] = sorted(set(out)); return _cache[n]
def act(u, n, t):
    gens = [tuple(n * e for e in Ea) for Ea in E] + [qm(Ea, (t + u[0], u[1], u[2], u[3])) for Ea in E]
    assert all(Fr(x).denominator == 1 for g in gens for x in coords(g))
    G = P.matrix(4, 8, [int(coords(g)[r]) for r in range(4) for g in gens])
    H = P.mathnf(G)
    Hi = H ** -1
    assert abs(int(P.matdet(H))) == n * n
    for beta in of_norm(n):
        y = Hi * P.matrix(4, 1, [int(t_) for t_ in coords(beta)])
        if all(P.denominator(y[r, 0]) == 1 for r in range(4)):
            return tuple(x / n for x in qm(qm(beta, u), conj(beta)))
    raise ValueError('no generator found')
def perm(n, t): return {label(u): label(act(u, n, t)) for u in U}
p3, p2, p7 = perm(3, 1), perm(2, 0), perm(7, 0)
cyc = ['II-']
while len(cyc) < 5: cyc.append(p3[cyc[-1]])
ty = [c.rstrip('+-') for c in cyc]
check('(2) p3 acts by a 4-cycle alternating the type: ' + ' -> '.join(cyc),
      cyc[4] == cyc[0] and len(set(cyc[:4])) == 4 and all(ty[i] != ty[i + 1] for i in range(4)))
sq = {c: p3[p3[c]] for c in p3}
check('(3) p2 and p7 act as p3^2: type kept, sign flipped', p2 == sq == p7 and all(sq[c].rstrip('+-') == c.rstrip('+-') != '' and sq[c] != c for c in sq))
ok4, n4 = True, 0
for l in [int(x) for x in P.primes(17)][1:]:
    if l == 7: continue
    t = next((t for t in range(l) if (t * t + 14) % l == 0), None)
    if t is None: continue
    pm, n4 = perm(l, t), n4 + 1
    sw = [pm[c].rstrip('+-') != c.rstrip('+-') for c in pm]
    ok4 &= (all(sw) and int(P.kronecker(l, 7)) == -1) or (not any(sw) and int(P.kronecker(l, 7)) == 1)
check('(4) %d split primes l < 60: the prime over l switches the type iff (l/7) = -1' % n4, ok4 and n4 > 3)
print('p3:', p3)
print('%d/%d passed' % (sum(ok), len(ok)))
assert all(ok)
