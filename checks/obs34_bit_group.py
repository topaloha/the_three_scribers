"""OBS.34 / GRV.14: the bits of the circuit. (a) The sign of the scribes' oriented volume V under the flow's involutions; (b) the bit group
Gal(H/Q) = D4 of the Hilbert class field H = K(u(F)), K = Q(sqrt -14), with the commutator of the tick and the orientation.
(a) The scribe space of the body is sl2(R) with V(X, Y, Z) = tr(X[Y, Z]); a point z of H is J_z (J^2 = -1, upper sheet). A real Moebius
map M acts as Ad(M) or -Ad(M). For det M < 0 the two extensions are: Ad (holomorphic; keeps V, swaps the sheet, i.e. H with its conjugate)
and -Ad (the reflection of H; flips V, keeps the sheet). So for every M, sign(V) * sign(sheet) = sign(det M).
(b) In D4 = <t, sigma> (t = Frob of a prime over 3, sigma = complex conjugation): [t, sigma] = t^2 = the class of p2 and of p7. On the
CP phase e^{i gamma} = (sqrt2 + sqrt-7)/3 and the UV/IR contrast u(F) = eta(t)eta(14t)/(eta(2t)eta(7t)) at F = i/sqrt14:
sigma: e^{ig} -> e^{-ig}, u fixed;  t: e^{ig} -> -e^{ig}, |t(u)| = 1;  t^2 = [t, sigma]: e^{ig} fixed, u -> 1/u.
Run: python3 checks/obs34_bit_group.py   (a few seconds)
"""
import sympy as sp
import cypari2

ok = []
def check(name, cond): ok.append(bool(cond)); print(('PASS ' if cond else 'FAIL ') + name)

# (a) scribe space
basis = [sp.Matrix([[1, 0], [0, -1]]), sp.Matrix([[0, 1], [0, 0]]), sp.Matrix([[0, 0], [1, 0]])]
def J(z):
    a, b = sp.re(z), sp.im(z)
    return sp.Matrix([[a, -(a**2 + b**2)], [1, -a]])/b
def coords(X): return sp.Matrix([X[0, 0], X[0, 1], X[1, 0]])
def Ad(M): return sp.Matrix.hstack(*[coords(M*B*M.inv()) for B in basis])
def mat(v): return sum((v[i]*basis[i] for i in range(3)), sp.zeros(2))
def V(X, Y, Z): return sp.simplify((X*(Y*Z - Z*Y)).trace())
JF = J(sp.I/sp.sqrt(14)); V0 = V(*basis)
f = sp.Matrix([[0, -1], [14, 0]]); g = sp.Matrix([[-2, 1], [14, 2]]); d = sp.Matrix([[15, 6], [84, -15]])
mats = {'f': f, 'g': g, 'd': d, 'fg': f*g, 'R_gamma = dg': d*g}
rows = {}
for name, M in mats.items():
    for ext, A in (('Ad', Ad(M)), ('-Ad', -Ad(M))):
        Vs = sp.sign(V(*[mat(A[:, j]) for j in range(3)])/V0)
        img = mat(A*coords(JF)); sh = sp.sign(sp.nsimplify(coords(img)[2]))
        rows[(name, ext)] = (Vs, sh, sp.simplify(img - JF) == sp.zeros(2))
        print('%-13s det %6s  %-3s  V -> %+d V  sheet %+d  fixes F: %s' % (name, M.det(), ext, Vs, sh, rows[(name, ext)][2]))
check('(a1) sign(V) * sign(sheet) = sign(det M) for both extensions of all five maps',
      all(rows[(n, e)][0]*rows[(n, e)][1] == sp.sign(mats[n].det()) for n in mats for e in ('Ad', '-Ad')))
check('(a2) the time reversal g, the deck d and fg: the extension that fixes F (the reflection of the sky) flips V; the holomorphic one keeps V',
      all(rows[(n, '-Ad')] == (-1, 1, True) and rows[(n, 'Ad')][:2] == (1, -1) for n in ('g', 'd', 'fg')))
check('(a3) Fricke f and the CP tick R_gamma fix F and keep both V and the sheet', all(rows[(n, 'Ad')] == (1, 1, True) for n in ('f', 'R_gamma = dg')))
check('(a4) complex conjugation is -1 on the two-sheeted hyperboloid (flips V and the sheet)',
      sp.simplify(J(sp.Rational(1, 3) - sp.I*sp.Rational(2, 5)) + J(sp.Rational(1, 3) + sp.I*sp.Rational(2, 5))) == sp.zeros(2))

# (b) the bit group
pari = cypari2.Pari()
P = pari.subst(pari.polredabs(pari.polcompositum(pari('x^4-2*x^3+x^2-2*x+1'), pari('x^2+14'))[0]), 'x', pari('y'))
nf = pari.nfinit(P); G = pari.galoisinit(nf)
check('(b1) H = K(u(F)) has degree 8 and Gal(H/Q) = D4 = SmallGroup(8, 3)', pari.poldegree(P) == 8 and list(pari.galoisidentify(G)) == [8, 3])
autos = [pari.Mod(pari.galoispermtopol(G, gg), P) for gg in G[5]]
r1 = pari.polroots(P)[0]
ev = lambda a: pari.subst(pari.lift(a), 'y', r1)
def comp(a, b): return pari.Mod(pari.subst(pari.lift(a), 'y', pari.lift(b)), P)
def act(phi, e): return comp(e, phi)
s = [a for a in autos if abs(ev(a) - pari.conj(r1)) < 1e-15][0]
t = pari.Mod(pari.galoispermtopol(G, pari.idealfrobenius(nf, G, pari.idealprimedec(nf, 3)[0])), P)
one = pari.Mod(pari('y'), P); t2 = comp(t, t); t3 = comp(t2, t)
check('(b2) t = Frob_3 has order 4, sigma t sigma = t^-1, and [t, sigma] = t^2',
      comp(t3, t) == one and t2 != one and comp(comp(s, t), s) == t3 and comp(comp(comp(t, s), t3), s) == t2)
roots = lambda q: [pari.Mod(pari.lift(v), P) for v in pari.nfroots(nf, pari(q))]
uF = [v for v in roots('x^4-2*x^3+x^2-2*x+1') if abs(ev(v) - pari('0.53101005645956918463')) < 1e-15][0]
eg = [(a + b)/3 for a in roots('x^2-2') for b in roots('x^2+7')
      if abs(pari.real(ev((a + b)/3)) - pari('sqrt(2)/3')) < 1e-12 and pari.imag(ev((a + b)/3)) > 0][0]
check('(b3) sigma (orientation): e^{ig} -> e^{-ig}, u(F) fixed', act(s, eg) == 1/eg and act(s, uF) == uF)
check('(b4) t (gauge tick): e^{ig} -> -e^{ig}, and u(F) goes to the unit circle (the amplitude listener F to the phase listener Q3)',
      act(t, eg) == -eg and abs(abs(ev(act(t, uF))) - 1) < 1e-15)
check('(b5) t^2 = [t, sigma] (top of the tower, Gal(H/G)): e^{ig} fixed, u(F) -> 1/u(F) (UV <-> IR)', act(t2, eg) == eg and act(t2, uF) == 1/uF)
check('(b6) sigma t: e^{ig} -> -e^{-ig} (A -> pi - A)', act(comp(s, t), eg) == -1/eg)
K = pari.bnfinit(pari('z^2+14')); cl = lambda q: int(pari.bnfisprincipal(K, pari.idealprimedec(K, q)[0])[0][0])
check('(b7) Cl(K) = Z/4 = <p3>, and [p2] = [p7] = p3^2 (so t^2 is the Frobenius class of the level primes)',
      cl(3) % 2 == 1 and cl(2) == 2 and cl(7) == 2)
print('%d/%d passed' % (sum(ok), len(ok)))
assert all(ok)
