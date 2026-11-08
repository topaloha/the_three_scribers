"""beast_checks_v1.py - self-contained checks for the BST block series (2026-10-20).
Run: python3 -I beast_checks_v1.py   (needs numpy, sympy, cypari; ~10 min)
 1. Sectors as cyclic algebras (K, b), K = Q(sqrt-14): Hilbert symbols; 2 and 7 are norms of the bridge elements.
 2. Gravity sector B_{2,inf} (Hurwitz order) on lenses P^1(F_7): oriented colour axes, quartets, shared-lens element.
 3. Rigid tick at l = 3: block structure for spin L and nebentypus psi^s (s = 0, +-1, 3).
 4. Legendre transport formula a_l = (-1)^j l^j sum_k eps_k P_j(a_k/3l), j <= 2, vs PARI.
 5. Ollivier/Lin-Lu-Yau curvature of a (q+1)-regular tree: linear response coefficient (q-3)/(2(q+1)^2).
 6. Flavour sector B_{7,inf} = (-1,-7): units, action on generations P^1(F_2), CP = mu-tau reflection; TBM eigenvectors.
 7. Flavour spin-j tick vs PARI (level 14 + 2 x level 7); the two images of the e-pole at mu and their angle 2 gamma.
"""
import itertools, math, cmath
from fractions import Fraction as Fr
from collections import Counter
import numpy as np
import sympy as sp
from sympy.physics.quantum.spin import Rotation
try:
    from cypari import pari
except ImportError:                      # the pip package is cypari2
    from cypari2 import Pari
    pari = Pari()
pari.allocatemem(10**9)
 
class QA:
    """quaternion algebra i^2 = a, j^2 = b, k = ij over Q; elements are 4-tuples (1, i, j, k)."""
    def __init__(s, a, b): s.a, s.b = a, b
    def mul(s, x, y):
        a, b = s.a, s.b; a1, b1, c1, d1 = x; a2, b2, c2, d2 = y
        return (a1*a2 + a*b1*b2 + b*c1*c2 - a*b*d1*d2, a1*b2 + b1*a2 - b*(c1*d2 - d1*c2),
                a1*c2 + c1*a2 + a*(b1*d2 - d1*b2), a1*d2 + d1*a2 + (b1*c2 - c1*b2))
    def conj(s, x): return (x[0], -x[1], -x[2], -x[3])
    def norm(s, x): return x[0]**2 - s.a*x[1]**2 - s.b*x[2]**2 + s.a*s.b*x[3]**2
def elements(alg, basis, n, R):
    out = []
    for cs in itertools.product(range(-R, R + 1), repeat=4):
        e = tuple(sum(c * bv[t] for c, bv in zip(cs, basis)) for t in range(4))
        if alg.norm(e) == n: out.append(e)
    return out
F = lambda *t: tuple(Fr(v) for v in t)
 
# ---------------------------------------------------------------- 1. sectors
print("1. Sectors B_b = K + K j, j^2 = b, jw = -wj (ramified places from Hilbert symbols (-14, b)_v)")
SECT = {(): 'body M2(Q)', (2, 0): 'gravity B_{2,inf}', (7, 0): 'flavour B_{7,inf}', (2, 7): 'X14 B_{2,7}'}
for b in (1, -1, -3, 3, -7, 21, 2, 7, 14):
    ram = tuple(q for q in (2, 3, 7, 0) if int(pari.hilbert(-14, b, q)) == -1)
    print(f"   b = {b:3d}: {SECT.get(ram, ram)}")
print("   N((2+sqrt-14)/3) =", Fr(4 + 14, 9), "; N((7+sqrt-14)/3) =", Fr(49 + 14, 9), "  => classes <-1, 3>")
 
# ---------------------------------------------------------------- 2. gravity sector
A = QA(-1, -1); HB = [F(1,0,0,0), F(0,1,0,0), F(0,0,1,0), (Fr(1,2),)*4]; P7 = 7
def inv_mod(x, p): return pow(x % p, -1, p)
def matmul(X, Y, p): return tuple(tuple(sum(X[r][t]*Y[t][c] for t in range(2)) % p for c in range(2)) for r in range(2))
def find_ij(p):
    for a in range(p):
        for b in range(p):
            if (a*a + b*b + 1) % p == 0: return ((0, p - 1), (1, 0)), ((a, b), (b, (-a) % p))
Mi, Mj = find_ij(P7)
def to_mod(e, p=P7):
    Mk = matmul(Mi, Mj, p); res = [[0, 0], [0, 0]]
    for c, M in zip(e, (((1, 0), (0, 1)), Mi, Mj, Mk)):
        c = Fr(c); cc = (c.numerator * inv_mod(c.denominator, p)) % p
        for r in range(2):
            for s in range(2): res[r][s] = (res[r][s] + cc * M[r][s]) % p
    return tuple(tuple(r) for r in res)
def act(M, pt, p=P7):
    a, b, c, d = M[0][0], M[0][1], M[1][0], M[1][1]
    num, den = (a, c) if pt == p else ((a*pt + b) % p, (c*pt + d) % p)
    return p if den % p == 0 else (num * inv_mod(den, p)) % p
units = elements(A, HB, 1, R=2)
Umod = {u: to_mod(u) for u in units}
def vecP(P): return (1, 0) if P == 7 else (P, 1)
def apply(M, v): return ((M[0][0]*v[0] + M[0][1]*v[1]) % 7, (M[1][0]*v[0] + M[1][1]*v[1]) % 7)
def axis(P):
    """oriented colour axis: pure Hurwitz quaternion n, N(n) = 3, n v_P = 2 v_P mod 7 (2 = sqrt(-3) mod 7)."""
    for u in units:
        if abs(abs(u[0]) - Fr(1, 2)) == 0 and act(Umod[u], P) == P:
            n = (Fr(0), 2*u[1], 2*u[2], 2*u[3])
            for sg in (1, -1):
                ns = tuple(sg*c for c in n); v = vecP(P)
                if apply(to_mod(ns), v) == ((2*v[0]) % 7, (2*v[1]) % 7): return ns
nax = {P: axis(P) for P in range(8)}
Q0 = sorted({act(Umod[u], 0) for u in units}); quart = {P: int(P not in Q0) for P in range(8)}
print("\n2. quartets:", Q0, [P for P in range(8) if P not in Q0], "(7 = inf)")
S3 = elements(A, HB, 3, R=4)
cnt = Counter()
for x in S3:
    Q = act(to_mod(x), 7); y = A.mul(nax[Q], A.mul(A.mul(x, nax[7]), A.conj(x)))
    cnt[(int(y[0]), tuple(int(c) for c in y[1:]) == (0, 0, 0), 'cross' if quart[Q] != quart[7] else 'same')] += 1
print("   shared-lens element from lens inf at l = 3 (Re y, Im y = 0?, type): count", dict(cnt),
      " -> y = 5 + 2w', N(w') = 14 on every cross tick")
 
# ---------------------------------------------------------------- 3. rigid tick
def su2(q):
    a, b, c, d = (float(t) for t in q); n = math.sqrt(a*a + b*b + c*c + d*d)
    return np.array([[a + 1j*b, c + 1j*d], [-c + 1j*d, a - 1j*b]]) / n
def spinrep(U, n):
    D = np.zeros((n + 1, n + 1), dtype=complex); u11, u12, u21, u22 = U[0, 0], U[0, 1], U[1, 0], U[1, 1]
    for m in range(n + 1):
        poly = np.zeros(n + 1, dtype=complex)
        A1 = [math.comb(n - m, s) * u11**(n - m - s) * u21**s for s in range(n - m + 1)]
        A2 = [math.comb(m, t) * u12**(m - t) * u22**t for t in range(m + 1)]
        for s, ca in enumerate(A1):
            for t, cb in enumerate(A2): poly[s + t] += ca * cb
        for r in range(n + 1): D[r, m] = poly[r] * math.sqrt(math.comb(n, m) / math.comb(n, r))
    return D
def lam(M, P):
    v = vecP(P); w = apply(M, v); Q = act(M, P); vq = vecP(Q); t = 0 if vq[0] % 7 else 1
    return (w[t] * inv_mod(vq[t], 7)) % 7, Q
IND = {1: 0, 3: 1, 2: 2, 6: 3, 4: 4, 5: 5}
def make_psi(s): return lambda a: cmath.exp(2j * cmath.pi * s * IND[a % 7] / 6)
reps = []; seen = set()
for P in range(8):
    if P in seen: continue
    o = sorted({act(Umod[u], P) for u in units}); reps.append(o[0]); seen |= set(o)
def rigid_blocks(n, s):
    psi = make_psi(s); uto = {}
    for i, r in enumerate(reps):
        for u in units:
            l_, Q = lam(Umod[u], r)
            if Q not in uto: uto[Q] = (i, u, l_)
    bases, ml = [], []
    for r in reps:
        stab = [u for u in units if act(Umod[u], r) == r]
        Pavg = sum(psi(lam(Umod[u], r)[0]) * spinrep(su2(u), n) for u in stab) / len(stab)
        w, V = np.linalg.eig(Pavg); B = V[:, np.abs(w - 1) < 1e-8]
        if B.shape[1] == 0: return None
        B, _ = np.linalg.qr(B)
        v = np.array([float(c) for c in nax[r][1:]]); v /= np.linalg.norm(v); eps = 1e-6
        X = 1j * (spinrep(su2((math.cos(eps/2), *(math.sin(eps/2) * v))), n) - np.eye(n + 1)) / eps
        Hn = B.conj().T @ X @ B; mv, W = np.linalg.eigh((Hn + Hn.conj().T) / 2)
        bases.append(B @ W); ml.append([round(2 * x) / 2 for x in mv])
    sizes = [b.shape[1] for b in bases]; tot = sum(sizes)
    def F_at(c, Q):
        i, u, l_ = uto[Q]; off = sum(sizes[:i])
        return psi(l_) * spinrep(su2(u), n) @ (bases[i] @ c[off:off + sizes[i]])
    T = np.zeros((tot, tot), dtype=complex)
    for col in range(tot):
        c = np.zeros(tot, dtype=complex); c[col] = 1
        for i, r in enumerate(reps):
            acc = np.zeros(n + 1, dtype=complex)
            for x in S3:
                l_, Q = lam(to_mod(x), r)
                acc += np.conj(psi(l_)) * np.linalg.inv(spinrep(su2(x), n)) @ F_at(c, Q)
            off = sum(sizes[:i]); T[off:off + sizes[i], col] = bases[i].conj().T @ acc / 24
    return T / 4, sizes, ml
beta = sp.acos(sp.Rational(-5, 9))
print("\n3. rigid tick (G = eig(T)/4): self-loop = (1/4) e^{-5 pi i m/3} delta_{mm'}, cross |C_{mm'}| = (3/4)|d^L_{mm'}(2gamma)|")
for n, s in ((0, 0), (2, 0), (4, 0), (6, 0), (1, 1), (1, -1), (3, 1), (3, 3), (5, 3)):
    out = rigid_blocks(n, s)
    if out is None: print(f"   L={n}/2 s={s}: empty"); continue
    G, sizes, ml = out; a = sizes[0]; L = sp.Rational(n, 2)
    selfpred = np.diag([0.25 * cmath.exp(-5j * math.pi * m / 3) for m in ml[0]])
    crosspred = np.array([[0.75 * abs(float(sp.N(Rotation.d(L, sp.Rational(int(2*m), 2), sp.Rational(int(2*mp), 2), beta).doit())))
                           for mp in ml[1]] for m in ml[0]])
    ok_s = np.allclose(G[:a, :a], selfpred, atol=1e-8); ok_c = np.allclose(np.abs(G[:a, a:]), crosspred, atol=1e-8)
    ev = sorted(np.round(np.linalg.eigvals(G) * 4 * 3 ** (n / 2), 4), key=lambda z: (z.real, z.imag))
    print(f"   L={n}/2 s={s:2d}: m={ml[0]}  self ok {ok_s}, cross ok {ok_c};  a_3 = {[complex(z) for z in ev]}")
 
# ---------------------------------------------------------------- 4. Legendre transport
print("\n4. a_l(f_j^eps) = (-1)^j l^j sum_k eps_k P_j(a_k/(3l)) over the l+1 neighbours (j = 0, 1, 2) vs PARI (2-new forms)")
def P_leg(j, c): return [Fr(1), c, (3*c*c - 1) / 2][j]
def pari_al(k, l):
    mf = pari(f'mfinit([14,{k},1],0)'); out = []
    for f in pari.mfeigenbasis(mf):
        co = pari.mfcoefs(f, l)
        if abs(abs(int(co[2])) - 2 ** ((k - 2) // 2)) == 0: out.append(int(co[l]))
    return sorted(out)
for l in (3, 5, 11, 13):
    h = Counter()
    for x in elements(A, HB, l, R=int(2 * l ** 0.5) + 3):
        Q = act(to_mod(x), 7); y = A.mul(nax[Q], A.mul(A.mul(x, nax[7]), A.conj(x)))
        h[(int(y[0]), int(quart[Q] != quart[7]))] += Fr(1, 24)
    pred = []
    for j in (0, 1, 2):
        ev = sum(m * P_leg(j, Fr(a, 3*l)) for (a, c), m in h.items())
        od = sum(m * (1 if c == 0 else -1) * P_leg(j, Fr(a, 3*l)) for (a, c), m in h.items())
        pred.append(sorted([int(l**j * ev * (-1)**j), int(l**j * od * (-1)**j)]))
    print(f"   l={l}: neighbours {dict(h)}; predicted {pred}; PARI {[pari_al(k, l) for k in (2, 4, 6)]} (wt 2 adds Eisenstein l+1)")
 
# ---------------------------------------------------------------- 5. Ollivier curvature
print("\n5. Ollivier/LLY curvature on a (q+1)-regular tree, J = 1 + eps j")
eps = sp.symbols('eps')
def kappa_dir(Jxy, others):
    allJ = [Jxy] + others; d = sum(allJ); c = sum(sp.sqrt(J) for J in allJ)
    return sp.sqrt(Jxy) / d * (2 * sp.sqrt(Jxy) - c)
for q in (2, 3, 7):
    j0 = sp.symbols('j0'); jx = sp.symbols(f'a0:{q}'); jy = sp.symbols(f'b0:{q}')
    k = kappa_dir(1 + eps*j0, [1 + eps*a for a in jx]) + kappa_dir(1 + eps*j0, [1 + eps*b for b in jy])
    ser = sp.series(k, eps, 0, 2).removeO(); k1 = sp.expand(sp.diff(ser, eps))
    box = sum(jx) + sum(jy) - 2*q*j0
    print(f"   q={q}: kappa_0 = {sp.nsimplify(ser.subs(eps, 0))}, d kappa / box j = {sp.simplify(k1 / box)}")
 
# ---------------------------------------------------------------- 6. flavour sector
print("\n6. Flavour B_{7,inf} = (-1,-7), maximal order <1, i, (1+j)/2, (i+k)/2>")
Af = QA(-1, -7); FB = [F(1,0,0,0), F(0,1,0,0), (Fr(1,2),0,Fr(1,2),0), (0,Fr(1,2),0,Fr(1,2))]
U_f = elements(Af, FB, 1, R=3); print("   units:", [tuple(str(c) for c in u) for u in U_f])
Bm = sp.Matrix([[float(t) for t in bv] for bv in FB]).T
def coords(x): return [int(round(float(c))) for c in Bm.solve(sp.Matrix([float(t) for t in x]))]
mats = list(itertools.product(range(2), repeat=4))
def m2(a): return ((a[0], a[1]), (a[2], a[3]))
def mm(X, Y): return tuple(tuple(sum(X[r][t]*Y[t][c] for t in range(2)) % 2 for c in range(2)) for r in range(2))
def madd(X, Y): return tuple(tuple((X[r][c] + Y[r][c]) % 2 for c in range(2)) for r in range(2))
struct = {(a, b): coords(Af.mul(FB[a], FB[b])) for a in range(4) for b in range(4)}
phi = None
for imgs in itertools.product(mats, repeat=3):
    im = [((1, 0), (0, 1))] + [m2(t) for t in imgs]
    ok = True
    for (a, b), cs in struct.items():
        lhs = mm(im[a], im[b]); rhs = ((0, 0), (0, 0))
        for c, M in zip(cs, im):
            if c % 2: rhs = madd(rhs, M)
        if lhs != rhs: ok = False; break
    if ok and len({tuple(map(tuple, M)) for M in im}) == 4:
        span = set()
        for cs in itertools.product(range(2), repeat=4):
            Z = ((0, 0), (0, 0))
            for c, M in zip(cs, im):
                if c: Z = madd(Z, M)
            span.add(Z)
        if len(span) == 16: phi = im; break
def mod2(x):
    Z = ((0, 0), (0, 0))
    for c, M in zip(coords(x), phi):
        if c % 2: Z = madd(Z, M)
    return Z
P1F2 = [(1, 0), (0, 1), (1, 1)]
def ract(v, M):  # right action on row vectors
    w = ((v[0]*M[0][0] + v[1]*M[1][0]) % 2, (v[0]*M[0][1] + v[1]*M[1][1]) % 2)
    return P1F2.index(w)
i_el = F(0, 1, 0, 0)
print("   right action of i on P^1(F2):", [ract(v, mod2(i_el)) for v in P1F2])
S14 = [x for x in elements(Af, FB, 14, R=8) if x[0] == 0]
minus_i = F(0, -1, 0, 0)
anti = [x for x in S14 if Af.mul(Af.mul(i_el, x), minus_i) == tuple(-c for c in x)]
print(f"   pure norm-14 elements: {len(S14)}, anticommuting with i: {[tuple(str(c) for c in x) for x in anti]}")
S3f = elements(Af, FB, 3, R=4)
fixed = [P for P in range(3) if ract(P1F2[P], mod2(i_el)) == P][0]
Bmat = np.zeros((2, 2))
for x in S3f:
    Q = ract(P1F2[fixed], mod2(x)); Bmat[0, 0 if Q == fixed else 1] += 1 / len(U_f)
other = [P for P in range(3) if P != fixed][0]
for x in S3f:
    Q = ract(P1F2[other], mod2(x)); Bmat[1, 0 if Q == fixed else 1] += 1 / len(U_f)
w, V = np.linalg.eig(Bmat)
print("   flavour Brandt matrix at 3 (classes e, mu-tau):", Bmat.tolist(), " eigenvalues", np.round(w, 6))
for val, vec in zip(w, V.T):
    f = np.array([vec[1].real] * 3); f[fixed] = vec[0].real; f = f / np.linalg.norm(f)
    order = [fixed] + [P for P in range(3) if P != fixed]
    print(f"      eigenvalue {val.real:+.0f}: on (e, mu, tau) {np.round(f[order] * np.sign(f[order][1]), 6)}")
 
# ---------------------------------------------------------------- 7. flavour tick: spectra and the angle 2 gamma
print("\n7. Flavour spin-j tick on generations: F(d u) = D(u)^{-1} F(d), T F(d) = (1/4) sum D(x/sqrt3) F(d x)")
E_ = fixed; MU_ = [P for P in range(3) if P != fixed][0]; TAU_ = ract(P1F2[MU_], mod2(i_el))
def hamf(x):
    a, b, c, d = (float(t) for t in x); return (a, b, c * math.sqrt(7), d * math.sqrt(7))
def Dq(x, n): return spinrep(su2(hamf(x)), n)
def flav_tick(n):
    Di = Dq(i_el, n); w, V = np.linalg.eig(np.linalg.inv(Di)); Be = V[:, np.abs(w - 1) < 1e-8]
    if Be.shape[1]: Be, _ = np.linalg.qr(Be)
    sizes = [Be.shape[1], n + 1]; tot = sum(sizes)
    def Fval(c, d):
        if d == E_: return Be @ c[:sizes[0]]
        if d == MU_: return c[sizes[0]:]
        return np.linalg.inv(Di) @ c[sizes[0]:]
    T = np.zeros((tot, tot), dtype=complex)
    for col in range(tot):
        c = np.zeros(tot, dtype=complex); c[col] = 1
        for blk, d in enumerate((E_, MU_)):
            acc = sum(Dq(x, n) @ Fval(c, ract(P1F2[d], mod2(x))) for x in S3f) / 4
            if blk == 0: T[:sizes[0], col] = Be.conj().T @ acc
            else: T[sizes[0]:, col] = acc
    return T
def pari_a3_flav(k):
    out = []
    for lev, mult in ((14, 1), (7, 2)):
        mf = pari(f'mfinit([{lev},{k},1],0)')
        for f in pari.mfeigenbasis(mf):
            e = pari.mfembed(f, pari.mfcoefs(f, 3)[3])
            for z in ([e[i] for i in range(len(e))] if str(pari.type(e)) in ('t_VEC', 't_COL') else [e]):
                out += [round(float(pari.real(z)), 4)] * mult
    return sorted(out)
for j in (1, 2, 3):
    ev = sorted(np.round(np.linalg.eigvals(flav_tick(2 * j)).real * 3 ** j, 4))
    print(f"   j={j}: 3^j eig = {ev}; PARI level 14 + 2 x level 7 = {pari_a3_flav(2 * j + 2)}")
def ipf(x, y): return x[1]*y[1] + 7*x[2]*y[2] + 7*x[3]*y[3]
imgs = Counter()
for x in S3f:
    t = ract(P1F2[E_], mod2(x)); g = x if t != TAU_ else Af.mul(x, minus_i)
    v = tuple(c / Af.norm(g) for c in Af.mul(Af.mul(Af.conj(g), i_el), g)); imgs[v] += 1
vs = list(imgs)
print("   images of the e-pole i at mu:", [tuple(str(c) for c in v) for v in vs], "counts", list(imgs.values()))
print("   <v+, v-> =", ipf(vs[0], vs[1]), "(cos 2 gamma = -5/9);  <v, i> =", ipf(vs[0], i_el),
      "; (k - i) j =", Af.mul((Fr(0), Fr(-1), Fr(0), Fr(1)), F(0, 0, 1, 0)), "~ CP-odd focus (7i + k)/2")
 
# ---------------------------------------------------------------- 8. flavour spin-1 closed form and the JL condition
print("\n8. Flavour spin-1 blocks (norm-form frame): G_mu,mu = (1/2) b b^T - (1/6)(1 - b b^T); JL with gravity at spin 1")
s7 = sp.sqrt(7)
def Ad_f(g):
    N = Af.norm(g); M = sp.zeros(3, 3)
    for col, (e, sc) in enumerate(zip([F(0, 1, 0, 0), F(0, 0, 1, 0), F(0, 0, 0, 1)], [1, s7, s7])):
        r = Af.mul(Af.mul(g, e), Af.conj(g))
        M[:, col] = sp.Matrix([sp.Rational(r[1].numerator, r[1].denominator) / N,
                               sp.Rational(r[2].numerator, r[2].denominator) * s7 / N,
                               sp.Rational(r[3].numerator, r[3].denominator) * s7 / N]) / sc
    return M
Gmm = sp.zeros(3, 3)
for x in S3f:
    t = ract(P1F2[MU_], mod2(x))
    if t == E_: continue
    Gmm += Ad_f(x if t != TAU_ else Af.mul(x, minus_i))
Gmm = sp.simplify(Gmm / 16)
bv = sp.Matrix([-1, 0, s7]) / sp.sqrt(8); Pb = bv * bv.T
print("   G_mu,mu - [(1/2) b b^T - (1/6)(1 - b b^T)] = 0:", sp.simplify(Gmm - (Pb / 2 - (sp.eye(3) - Pb) / 6)) == sp.zeros(3, 3))
cc = sp.symbols('c')
print("   1/16 - (9/16) cos^2 2g + (1/2) cos^2 g = 0  <=>", sp.factor(16 * (sp.Rational(1, 16) - sp.Rational(9, 16) * (2*cc - 1)**2 + cc / 2)), "= 0")
 
