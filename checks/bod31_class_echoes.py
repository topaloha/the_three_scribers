"""BOD.31 (11-03): the tone is what distinguishes the echoes of the two rooms in each definite avatar (Eichler basis problem).
Flavour B_{7,oo}: the two level-2 Eichler classes are different rooms (units of order 4 and 2); their theta series differ by
exactly 2 f(14a). Gravity B_{2,oo}: the eight level-7 Eichler orders of the Hurwitz order have one theta series; the two
H^x-orbits are exchanged by conjugation by 1 + i (one room in two orientations), and for (n, 14) = 1 the self-echo is
r(n) = 3(sigma(n) + a_n), so the tone sits inside each room's echo (against the cross-echo 3(sigma(n) - a_n), by the Brandt row sums).
Run: python3 checks/bod31_class_echoes.py   (seconds)
"""
from fractions import Fraction as Fr
import cypari2, itertools
P = cypari2.Pari(); P.allocatemem(10**9)
def mul(x, y, a, b):
    x0,x1,x2,x3 = x; y0,y1,y2,y3 = y
    return (x0*y0 + a*x1*y1 + b*x2*y2 - a*b*x3*y3, x0*y1 + x1*y0 - b*x2*y3 + b*x3*y2,
            x0*y2 + x2*y0 + a*x1*y3 - a*x3*y1, x0*y3 + x3*y0 + x1*y2 - x2*y1)
def nrd(x, a, b): return x[0]**2 - a*x[1]**2 - b*x[2]**2 + a*b*x[3]**2
def inv(x, a, b):
    n = nrd(x, a, b); return (Fr(x[0])/n, Fr(-x[1])/n, Fr(-x[2])/n, Fr(-x[3])/n)
def lattice_basis(vecs):
    D = 1
    for v in vecs:
        for c in v: D = D*Fr(c).denominator // __import__('math').gcd(D, Fr(c).denominator)
    M = P.matrix(4, len(vecs), [int(Fr(v[r])*D) for r in range(4) for v in vecs])
    H = P.mathnf(M)
    return [tuple(Fr(int(H[r, c]), D) for r in range(4)) for c in range(int(P.matsize(H)[1]))]
def intersect(B1, B2):
    D = 1
    for v in B1 + B2:
        for c in v: D = D*Fr(c).denominator // __import__('math').gcd(D, Fr(c).denominator)
    A = [[int(Fr(v[r])*D) for v in B1] + [-int(Fr(v[r])*D) for v in B2] for r in range(4)]
    K = P.matkerint(P.matrix(4, 8, [A[r][c] for r in range(4) for c in range(8)]))
    vecs = []
    for c in range(int(P.matsize(K)[1])):
        u = [int(K[r, c]) for r in range(4)]
        vecs.append(tuple(sum(Fr(u[t])*B1[t][r] for t in range(4)) for r in range(4)))
    return lattice_basis(vecs)
def conj_order(B, al, a, b):
    ai = inv(al, a, b)
    return lattice_basis([mul(mul(ai, v, a, b), al, a, b) for v in B])
def gram(B, a, b):
    n = len(B); G = [[0]*n for _ in range(n)]
    for r in range(n):
        for s in range(n):
            if r == s: G[r][s] = 2*nrd(B[r], a, b)
            else:
                v = tuple(B[r][t] + B[s][t] for t in range(4))
                G[r][s] = nrd(v, a, b) - nrd(B[r], a, b) - nrd(B[s], a, b)
    assert all(Fr(g).denominator == 1 for row in G for g in row)
    return P.matrix(n, n, [int(G[r][s]) for r in range(n) for s in range(n)])
def theta(B, a, b, N):
    q = P.qfrep(gram(B, a, b), N, 1)
    return [1] + [2*int(q[n]) for n in range(N)]   # r(0..N), full counts
N = 40
ok = []
def check(name, cond): ok.append(bool(cond)); print(('PASS ' if cond else 'FAIL ') + name)
E = P('ellinit([1,0,1,4,-6])'); an = [0] + [int(c) for c in P.ellan(E, N)]
sig = lambda n: int(P.sigma(n))
h = lambda x: Fr(x)
# flavour B_{7,oo} = (-1,-7): maximal order <1, i, (1+j)/2, (i+k)/2>; level-2 Eichler orders of the two edge orbits
a, b = -1, -7
O = [(1,0,0,0), (0,1,0,0), (h(1)/2,0,h(1)/2,0), (0,h(1)/2,0,h(1)/2)]
E1 = intersect(O, conj_order(O, (1,1,0,0), a, b)); E2 = intersect(O, conj_order(O, (h(1)/2,0,h(1)/2,0), a, b))
t1, t2 = theta(E1, a, b, N), theta(E2, a, b, N)
check('flavour: the two rooms are different (unit groups of order 4 = <i> and 2 = <-1>)', t1[1] == 4 and t2[1] == 2)
check('flavour: theta(E1) - theta(E2) = 2 f(14a) for n <= 40 (the tone is the difference of the two echoes)',
      all(t1[n] - t2[n] == 2*an[n] for n in range(1, N + 1)))
check('flavour, (n,14) = 1: r1 = (4 sigma + 8 a_n)/3, r2 = (4 sigma + 2 a_n)/3',
      all(3*t1[n] == 4*sig(n) + 8*an[n] and 3*t2[n] == 4*sig(n) + 2*an[n] for n in range(1, N + 1) if n % 2 and n % 7))
# gravity B_{2,oo} = (-1,-1): Hurwitz order; the 8 level-7 Eichler orders
a, b = -1, -1
Hb = [(1,0,0,0), (0,1,0,0), (0,0,1,0), (h(1)/2,)*4]
G = gram(Hb, a, b)
def elems(B, bound):
    vs = P.qfminim(G, 2*bound)[2]; out = []
    for c in range(int(P.matsize(vs)[1])):
        co = [int(vs[r, c]) for r in range(4)]
        x = tuple(sum(Fr(co[t])*Hb[t][r] for t in range(4)) for r in range(4))
        if nrd(x, a, b) == bound: out += [x, tuple(-y for y in x)]
    return out
els, units = elems(Hb, 7), elems(Hb, 1)
reps = []
for x in els:
    if not any(mul(x, inv(r, a, b), a, b) in set(units) for r in reps): reps.append(x)
check('gravity: 192 elements of norm 7, 24 units, 8 edges at the Hurwitz order', len(els) == 192 and len(units) == 24 and len(reps) == 8)
orders = [intersect(Hb, conj_order(Hb, al, a, b)) for al in reps]
ths = [tuple(theta(Bo, a, b, N)) for Bo in orders]
check('gravity: all 8 level-7 Eichler orders have one theta series (isospectral rooms)', len(set(ths)) == 1)
def label(Bq):
    for t, Bo in enumerate(orders):
        if lattice_basis(list(Bq)) == lattice_basis(list(Bo)): return t
orb = {t: frozenset(label(conj_order(Bo, u, a, b)) for u in units) for t, Bo in enumerate(orders)}
sw = [label(conj_order(Bo, (1, 1, 0, 0), a, b)) for Bo in orders]
A = orb[0]
check('gravity: two H^x-orbits of size 4, exchanged by conjugation by 1 + i (the two-sided ideal at 2: one room, two orientations)',
      len(set(orb.values())) == 2 and len(A) == 4 and all((t in A) != (sw[t] in A) for t in range(8)))
tg = ths[0]
check('gravity: no element of norm 2 (r(2) = 0) and, for (n,14) = 1, r(n) = 3(sigma(n) + a_n): the tone is inside each self-echo',
      tg[2] == 0 and all(tg[n] == 3*(sig(n) + an[n]) for n in range(1, N + 1) if n % 2 and n % 7))
print('\n%d/%d passed' % (sum(ok), len(ok)))
assert all(ok)
