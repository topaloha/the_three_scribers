"""Full 2-descent for the two STP.36 curves (frozen predictions: quark dim Sel_2 = 3, lepton dim Sel_2 = 4).
  quark : E1 = E0^(3 - sqrt2) over K = Q(sqrt 2), minimal model y^2 = x^3 + (270 sqrt2 - 495) x + (1566 sqrt2 - 2430),
          known point Q = ((-63 + 24 sqrt2)/4, (135 - 180 sqrt2)/8).
  lepton: E = E0^(alpha), alpha = 110 (14 + sqrt42), over K = Q(sqrt 42): y^2 = x (x^2 - 56 alpha x + 616 alpha^2).
Each curve is descended on several K-isomorphic models (the dimension must not depend on the model).
Run: OMP_NUM_THREADS=1 python3 reports/two_descent/quark_lepton_selmer.py"""
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import two_descent_lib as L

pari = L.pari
results = {}


def roots_of(F, a2, a4, a6):
    rts = pari.nfroots(F.nf, pari('x^3') + pari.lift(a2) * pari('x^2') + pari.lift(a4) * pari('x') + pari.lift(a6))
    assert len(rts) == 3, 'no full 2-torsion over K'
    return [F.elt(str(r)) for r in rts]


def describe(D, F, name):
    print('  K(S,2) basis (%d elements):' % D.n)
    for j, b in enumerate(D.basis):
        print('    b%d = %s   (norm %s)' % (j, pari.lift(b), F.norm(b)))
    print('  local dimensions: ' + ', '.join('%s: dim K_v*/K_v*^2 = %d, dim W_v = %d' % (pl.name, pl.n, len(D.W[pl.name]))
                                          for pl in D.places))


def selmer_report(D, F, known, label):
    """known: list of (name, x-coordinate or None for torsion handled by kummer)."""
    zs = []
    for nm, x in known:
        inS, z = D.in_selmer(L.kummer(x, D.roots))
        print('    image of %-4s in Sel_2: %s   exponent vector %s' % (nm, inS, format(z, '0%db' % (2 * D.n))[::-1]))
        assert inS
        zs.append(z)
    span = L.f2_rank(zs)
    return span


def certify(F):
    c = int(pari.bnfcertify(F.bnf))
    print('bnfcertify(%s) = %d (class group and units unconditional)' % (F.polstr, c))
    assert c == 1


# ------------------------------------------------------------------------------------------------------------ quark
print('=' * 100)
print('QUARK: (p,q,s) = (2,3,7), K = Q(sqrt 2), E1 = E0^(3 - sqrt 2)')
F = L.Field('y^2 - 2')
certify(F)
A, B = F.elt('270*y - 495'), F.elt('1566*y - 2430')
Emin = pari.ellinit([0, 0, 0, A, B], F.nf)
Qpt = [F.elt('-63/4 + 6*y'), F.elt('135/8 - 45/2*y')]
assert pari.ellisoncurve(Emin, Qpt)
d = F.elt('3 - y')
E1 = pari.ellinit([0, 0, 0, -180 * d**2, -432 * d**3], F.nf)
Em = pari.ellminimalmodel(E1)
print('ellminimalmodel(E0^(3-sqrt2)) coefficients:', [pari.lift(c) for c in Em[:5]])
print('given minimal model [0,0,0,A,B]: same j as E0^(3-sqrt2): %s ; same discriminant as ellminimalmodel: %s' % (
    pari.ellj(Emin) == pari.ellj(E1), L.member(Emin, 'disc') == L.member(Em, 'disc')))
gr = pari.ellglobalred(Emin)
print('conductor norm %s = %s' % (pari.idealnorm(F.nf, gr[0]), pari.factor(pari.idealnorm(F.nf, gr[0]))))
print('conductor primes (p, e, f, exponent):', [(int(L.member(p, 'p')), int(L.member(p, 'e')), int(L.member(p, 'f')), int(e)) for p, e in zip(gr[3][0], gr[3][1])])
print('Tamagawa product %s ; torsion %s ; root number %s' % (gr[2], pari.elltors(Emin)[1], pari.ellrootno(Emin)))
rts = roots_of(F, 0, A, B)
print('2-torsion x-coordinates on the minimal model:', [pari.lift(r) for r in rts])

dims = []
print('\n-- model 1: minimal model y^2 = x^3 + A x + B')
D = L.TwoDescent(F, rts, seed=11)
describe(D, F, 'quark')
span = selmer_report(D, F, [('T1', rts[0]), ('T2', rts[1]), ('T3', rts[2]), ('Q', Qpt[0])], 'quark')
print('  span of the images of E(K)[2] and Q: dim %d' % span)
dims.append(D.dim)
results['quark'] = dict(dim=D.dim, span_known=span, basis=D.basis, sel=D.selmer_pairs())
print('  Selmer group basis (d1, d2) = (x - e1, x - e2) classes:')
for (d1, d2) in D.selmer_pairs():
    print('    (%s, %s)' % (pari.lift(d1), pari.lift(d2)))

print('\n-- model 2: y^2 = x^3 - 180 d^2 x - 432 d^3, d = 3 - sqrt2 (roots d*(-12), d*(6 +- 6 sqrt2)), roots permuted')
r2 = [d * F.elt('6 - 6*y'), d * F.elt('-12'), d * F.elt('6 + 6*y')]
D2 = L.TwoDescent(F, r2, seed=12, verbose=False)
print('  dim Sel_2 = %d' % D2.dim)
dims.append(D2.dim)

print('\n-- model 3: E0^(alpha), alpha = 42 (9 + 3 sqrt2): y^2 = x (x^2 - 36 alpha x + 252 alpha^2), roots 0, 2 alpha (9 +- 3 sqrt2)')
al = F.elt('42*(9 + 3*y)')
print('  alpha / (3 - sqrt2) is a square in K:', F.is_square(al / d))
r3 = [F.elt('0'), 2 * al * F.elt('9 + 3*y'), 2 * al * F.elt('9 - 3*y')]
D3 = L.TwoDescent(F, r3, seed=13, verbose=False)
print('  dim Sel_2 = %d   (S has %d primes here: the model is far from minimal)' % (D3.dim, len(D3.S)))
dims.append(D3.dim)
assert len(set(dims)) == 1, dims
w = int(pari.ellrootno(Emin))
print('\nQUARK RESULT: dim_F2 Sel_2(E1/K) = %d on all three models; 2-torsion contributes 2, the point Q contributes 1' % D.dim)
print('  => rank E1(K) >= 1 and rank + dim Sha[2] = %d - 2 = %d' % (D.dim, D.dim - 2))
print('  2-parity: (-1)^(dim - 2) = %+d, root number %+d : %s' % ((-1) ** (D.dim - 2), w, 'consistent' if (-1) ** (D.dim - 2) == w else 'INCONSISTENT'))
results['quark']['w'] = w

# ------------------------------------------------------------------------------------------------------------ lepton
print('\n' + '=' * 100)
print('LEPTON: (p,q,s) = (3,5,11), m = 14, K = Q(sqrt 42), alpha = 110 (14 + sqrt 42)')
F = L.Field('y^2 - 42')
certify(F)
print('class group of K:', F.cyc)
a = F.elt('110*(14 + y)')
E = pari.ellinit([0, -56 * a, 0, 616 * a**2, 0], F.nf)
gr = pari.ellglobalred(E)
print('conductor norm %s = %s' % (pari.idealnorm(F.nf, gr[0]), pari.factor(pari.idealnorm(F.nf, gr[0]))))
print('conductor primes (p, e, f, exponent):', [(int(L.member(p, 'p')), int(L.member(p, 'e')), int(L.member(p, 'f')), int(e)) for p, e in zip(gr[3][0], gr[3][1])])
print('Tamagawa product %s ; torsion %s ; root number %s' % (gr[2], pari.elltors(E)[1], pari.ellrootno(E)))
e2, e3 = 2 * a * F.elt('14 + y'), 2 * a * F.elt('14 - y')
for r in (e2, e3):
    assert pari.ellisoncurve(E, [r, 0])
rts = [F.elt('0'), e2, e3]
print('2-torsion x-coordinates: 0, %s, %s' % (pari.lift(e2), pari.lift(e3)))

dims = []
print('\n-- model 1: y^2 = x (x - e2) (x - e3)')
D = L.TwoDescent(F, rts, seed=21)
describe(D, F, 'lepton')
span = selmer_report(D, F, [('T1', rts[0]), ('T2', rts[1]), ('T3', rts[2])], 'lepton')
print('  span of the images of E(K)[2]: dim %d' % span)
dims.append(D.dim)
results['lepton'] = dict(dim=D.dim, span_known=span)
print('  Selmer group basis (d1, d2) = (x - e1, x - e2) classes, as exponent vectors on b0..b%d:' % (D.n - 1))
tors_basis = {}
for nm, x in [('T1', rts[0]), ('T2', rts[1])]:
    L.f2_add(tors_basis, D.in_selmer(L.kummer(x, rts))[1])
for z in D.sel_A:
    a1, c1 = z & ((1 << D.n) - 1), z >> D.n
    tag = 'torsion image' if L.f2_reduce(dict(tors_basis), z) == 0 else 'not from E(K)[2]'
    print('    d1 = %s, d2 = %s   [%s]' % (format(a1, '0%db' % D.n)[::-1], format(c1, '0%db' % D.n)[::-1], tag))

print('\n-- model 2: roots permuted and translated by c = 7 - 3 sqrt42')
c = F.elt('7 - 3*y')
D2 = L.TwoDescent(F, [e3 + c, rts[0] + c, e2 + c], seed=22, verbose=False)
print('  dim Sel_2 = %d' % D2.dim)
dims.append(D2.dim)
print('\n-- model 3: twist representative alpha\' = alpha * u^2, u = 1 + sqrt42 (same curve over K), roots scaled by u^2')
u = F.elt('1 + y')
D3 = L.TwoDescent(F, [rts[1] * u * u, rts[0], rts[2] * u * u], seed=23, verbose=False)
print('  dim Sel_2 = %d   (S has %d primes)' % (D3.dim, len(D3.S)))
dims.append(D3.dim)
assert len(set(dims)) == 1, dims
w = int(pari.ellrootno(E))
print('\nLEPTON RESULT: dim_F2 Sel_2(E/K) = %d on all three models; 2-torsion contributes 2' % D.dim)
print('  => rank E(K) + dim Sha(E/K)[2] = %d' % (D.dim - 2))
print('  2-parity: (-1)^(dim - 2) = %+d, root number %+d : %s' % ((-1) ** (D.dim - 2), w, 'consistent' if (-1) ** (D.dim - 2) == w else 'INCONSISTENT'))
results['lepton']['w'] = w

# ------------------------------------------------------------------------------------------------------------ verdict
print('\n' + '=' * 100)
pred = {'quark': 3, 'lepton': 4}
for k in ('quark', 'lepton'):
    print('%-6s: dim Sel_2 = %d, frozen prediction %d -> %s' % (k, results[k]['dim'], pred[k], 'MATCH' if results[k]['dim'] == pred[k] else 'DIFFER'))
