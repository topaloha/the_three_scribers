"""N3b / Q14 (11-03; PREREGISTERED in the session queue before any frame or distance was computed): a genuine 3D rotation at Q3.
Body P = Vinberg chamber of O+(L), L = U + <-1> + <-14>, q = AC - X^2 - 14Y^2; a point (z, t) of H^3 is
v = (1/t)(1, |z|^2 + t^2, Re z, Im z/sqrt14), the interior is B(v, r) >= 0 (BOD.06, Prop. 27 of the kaleidoscope note).
Frozen rule: flavour frame = unit normals of b, c, K at Q3 = b n c n K; mass frame = the unit directions at Q3 toward the THREE
NEAREST walls of P not through Q3, Lowdin-orthonormalised; PASS iff for some of the 36 row/column assignments all nine |O_ij| lie
in the NuFIT 6.0 (NO) 3-sigma ranges of |U|.
Found: (1) Vinberg from F = (0, 1) reproduces the nine walls of BOD.06 (Coxeter: angles pi/2, one pi/3 at Fr n Fr', one pi/4
at Fr' n c); (2) from Q3 the walls not through it are at sinh^2 d = 1 (Fr), 2 (r8), 9/4 (Fr'), 7/2 (Re), 7 (r9), 14 (R);
(3) the frozen rule FAILS: the best assignment puts 2 of 9 entries inside 3 sigma (worst excess 0.47). DEAD 11-03.
(4) the H^3 lift of BOD.13's "Koide x Klein Q3 = TBM" (axes carried along the common perpendicular) gives theta13 = 0 exactly
at Q3 (|a|^2 = 7/11, 4/11, 0 along K, b, c) and no (axis, Klein vertex) pair gives a valid e-row. DEAD 11-03.
(The queue gave Q3 in face coordinates, tau = -1/3 + i sqrt14/42; in H^3 it is (z, t) = (-i sqrt14/3, 1/3), v = (3, 5, 0, -1).)
Run: python3 checks/n3b_body_frames.py   (about a minute)
"""
import itertools, math
import numpy as np
ok = []
def check(name, cond): ok.append(bool(cond)); print(('PASS ' if cond else 'FAIL ') + name)
def B2(u, v): return u[0]*v[1] + u[1]*v[0] - 2*u[2]*v[2] - 28*u[3]*v[3]          # 2B, integral
W = {'K': (0, 0, 1, 0), 'R': (0, 0, 0, 1), 'Fr': (1, -1, 0, 0), "Fr'": (0, 1, -1, 0), 'Re': (0, 14, 0, -1),
     'b': (7, 7, 0, -2), 'c': (2, 6, 0, -1), 'r8': (4, 4, -2, -1), 'r9': (14, 28, -7, -5)}
F, Q3 = (1, 1, 0, 0), (3, 5, 0, -1)
# (1) Vinberg from F in the box |A|, |C| <= 30, |X| <= 20, |Y| <= 6
roots = []
for A in range(-30, 31):
    for C in range(-30, 31):
        for X in range(-20, 21):
            for Y in range(-6, 7):
                q2 = 2*A*C - 2*X*X - 28*Y*Y
                if q2 >= 0: continue
                k = -q2 // 2
                if math.gcd(math.gcd(A, C), math.gcd(2*X, 28*Y)) % k or math.gcd(math.gcd(A, C), math.gcd(X, Y)) != 1: continue
                r = (A, C, X, Y)
                if B2(F, r) >= 0: roots.append(r)
pt = (1/0.95, (0.03**2 + 0.6**2 + 0.95**2)/0.95, -0.03, -0.6/math.sqrt(14))   # (z, t) = (-0.03 - 0.6i, 0.95): inside P near F
fB = lambda u, v: u[0]*v[1] + u[1]*v[0] - 2*u[2]*v[2] - 28*u[3]*v[3]
acc = []
for r in sorted([r for r in roots if B2(F, r) == 0 and fB(pt, r) > 0], key=lambda r: -fB(pt, r)):
    if all(B2(r, s) >= 0 for s in acc): acc.append(r)
for r in sorted([r for r in roots if B2(F, r) > 0], key=lambda r: B2(F, r)**2 / (-2*B2(r, r))):
    if all(B2(r, s) >= 0 for s in acc): acc.append(r)
check('Vinberg from F accepts exactly the nine walls of BOD.06 in the box', sorted(acc) == sorted(W.values()))
def cosang(a, b): return -B2(W[a], W[b]) / math.sqrt(B2(W[a], W[a]) * B2(W[b], W[b]))     # = -cos(dihedral angle)
offd = {(a, b): cosang(a, b) for a, b in itertools.combinations(W, 2)}
coxeter = all(abs(g) < 1e-12 or abs(g + 0.5) < 1e-12 or abs(g + math.sqrt(0.5)) < 1e-12 or g <= -1 + 1e-12 for g in offd.values())
angles = sorted((a, b) for (a, b), g in offd.items() if -1 + 1e-9 < g < -1e-9)
check('the Gram matrix is Coxeter: right angles except pi/3 at Fr n Fr\' and pi/4 at Fr\' n c',
      coxeter and angles == sorted([('Fr', "Fr'"), ("Fr'", 'c')]) and abs(offd[('Fr', "Fr'")] + 0.5) < 1e-12)
# (2) the corner Q3
on = [w for w in W if B2(Q3, W[w]) == 0]
far = {w: (B2(Q3, r) / 2)**2 / (-B2(r, r) / 2) for w, r in W.items() if w not in on}
check('Q3 = b n c n K, the three walls pairwise orthogonal, and sinh^2 d(Q3, wall) = Fr 1, r8 2, Fr\' 9/4, Re 7/2, r9 7, R 14',
      sorted(on) == ['K', 'b', 'c'] and all(B2(W[a], W[b]) == 0 for a, b in itertools.combinations(on, 2))
      and far == {'Fr': 1, 'r8': 2, "Fr'": 2.25, 'Re': 3.5, 'r9': 7, 'R': 14})
# (3) the frozen rule
G4 = np.array([[0, .5, 0, 0], [.5, 0, 0, 0], [0, 0, -1, 0], [0, 0, 0, -14]])
g = lambda u, w: -(np.array(u, float) @ G4 @ np.array(w, float))        # positive on the tangent space at Q3
near = sorted(far, key=far.get)[:3]
flav = [np.array(W[w], float) / math.sqrt(g(W[w], W[w])) for w in ('b', 'c', 'K')]
dirs = []
for w in near:
    r = np.array(W[w], float); d = r - (B2(Q3, W[w]) / 2) * np.array(Q3, float)
    dirs.append(d / math.sqrt(g(d, d)))
Gm = np.array([[g(a, b) for b in dirs] for a in dirs]); ev, U = np.linalg.eigh(Gm)
Mt = np.array(dirs).T @ (U @ np.diag(ev**-0.5) @ U.T)
O = np.array([[g(f, Mt[:, j]) for j in range(3)] for f in flav])
lo = np.array([[.801, .519, .142], [.248, .473, .649], [.270, .483, .628]])
hi = np.array([[.842, .580, .155], [.505, .682, .764], [.521, .690, .746]])
best = max((((np.abs(O)[np.ix_(pr, pc)] >= lo) & (np.abs(O)[np.ix_(pr, pc)] <= hi)).sum(), pr, pc)
           for pr in itertools.permutations(range(3)) for pc in itertools.permutations(range(3)))
print('three nearest walls:', near, ' |O| =\n', np.round(np.abs(O), 4), '\n best assignment: %d of 9 inside 3 sigma' % best[0])
check('the frozen rule FAILS as recorded (DEAD 11-03): non-degenerate frames, best assignment 2 of 9 entries inside 3 sigma',
      abs(np.linalg.det(Gm)) > 1e-6 and best[0] == 2)
# (4) the H^3 lift of BOD.13's TBM (Koide Z3 x Klein): carry each finite rotation axis to each Klein vertex along the common
# perpendicular; the carried axis is the unit vector of (axis walls, vertex)^perp, and the e-row is |a| in the vertex frame
import sympy as sp
from fractions import Fraction as Fq
Gs = sp.Matrix([[0, sp.Rational(1, 2), 0, 0], [sp.Rational(1, 2), 0, 0, 0], [0, 0, -1, 0], [0, 0, 0, -14]])
cosq = {(a, b): Fq(B2(W[a], W[b])**2, B2(W[a], W[a]) * B2(W[b], W[b])) for a in W for b in W}      # cos^2 of the angle
klein, rot = [], []
for t in itertools.combinations(W, 3):
    if all(B2(W[a], W[b]) == 0 for a, b in itertools.combinations(t, 2)):
        ns = sp.Matrix([list(sp.Matrix(W[w]).T * Gs) for w in t]).nullspace()[0]
        if (ns.T * Gs * ns)[0] > 0:
            v = ns if (ns.T * Gs * sp.Matrix(W['K']))[0] >= 0 else -ns
            if all((v.T * Gs * sp.Matrix(W[w]))[0] >= 0 for w in W) or all((v.T * Gs * sp.Matrix(W[w]))[0] <= 0 for w in W):
                klein.append((t, v))
rot = [(a, b) for a, b in itertools.combinations(W, 2) if B2(W[a], W[b]) != 0 and cosq[(a, b)] in (Fq(1, 4), Fq(1, 2))]
rows = {}
for a1, a2 in rot:
    for t, v in klein:
        x = sp.Matrix([list(sp.Matrix(W[a1]).T * Gs), list(sp.Matrix(W[a2]).T * Gs), list(v.T * Gs)]).nullspace()[0]
        qx = (x.T * Gs * x)[0]
        rows[(a1, a2, t)] = [sp.nsimplify((x.T * Gs * sp.Matrix(W[w]))[0]**2 / (qx * (sp.Matrix(W[w]).T * Gs * sp.Matrix(W[w]))[0])) for w in t]
elo, ehi = np.array([.801, .519, .142]), np.array([.842, .580, .155])
hits = [k for k, r in rows.items() if any(all(elo[i] <= float(sp.sqrt(r[p[i]])) <= ehi[i] for i in range(3)) for p in itertools.permutations(range(3)))]
check('H^3 lift of the S4 TBM: Koide axis at Q3 gives |a|^2 = (7/11, 4/11, 0) in (K, b, c) (theta13 = 0 since c = Q3 - Fr); '
      'none of the 2 x 6 (axis, Klein vertex) pairs gives an e-row inside 3 sigma (DEAD 11-03)',
      len(rot) == 2 and len(klein) == 6 and rows[('Fr', "Fr'", ('K', 'b', 'c'))] == [sp.Rational(7, 11), sp.Rational(4, 11), 0]
      and [a - b for a, b in zip((2, 6, 0, -1), Q3)] == [-x for x in W['Fr']] and not hits)
print('\n%d/%d passed' % (sum(ok), len(ok)))
assert all(ok)
