"""STP.36 refined (11-08): the half-angle twist on the on-shell locus, the Artin factor W of the Jacobian, and L(J, s) for the quark.
STP.36: Jac C ~ E1 x E1^sigma over K = Q(sqrt(p m)), E1 = E0^(alpha), alpha = 2qs(m + rho), m = p + s, rho = sqrt(p m), and V_J = V_E0 (x) W.
  (1) On the on-shell locus q^2 = p + s (so m = q^2, K = Q(sqrt p), rho = q sqrt p): alpha = 2(q - sqrt p) [q(q + sqrt p)]^2, so alpha is
      2(q - sqrt p) mod squares, an element of norm 4s. The same factorisation s = (q + sqrt p)(q - sqrt p) is the point m = 1 of
      STP.30's descent quartic n^2 = p m^4 + s, i.e. the generator G1. For (2, 3, 7): alpha is 3 - sqrt 2 mod squares (2 is a square),
      a prime above s = 7, and E1^sigma is the twist by 3 + sqrt 2. Their ratio is tan^2(gamma/2) = (3 - sqrt2)/(3 + sqrt2) (BOD.31).
  (2) W = Ind_K^Q psi, psi the character of K(sqrt(3 - sqrt 2))/K: the field x^4 - 6x^2 + 7 is totally real with group D4 and
      discriminant 2^10 7, so W is an even irreducible dihedral representation of conductor 896 = 2^7 7 and determinant chi_56,
      i.e. a dihedral Maass form of eigenvalue 1/4 (level 896, character chi_56). Every prime < 3000 obeys
      tr(Frob_l | J) = a_l(E0) (psi(P) + psi(Pbar)) when l splits in Q(sqrt 2), and tr = 0 when l is inert.
  (3) L(J, s) = L(E1/Q(sqrt 2), s): Tate's algorithm over Q(sqrt 2) gives cond J = d_K^2 N(f) = 2^13 3^4 7^3 = 227598336, the functional
      equation holds to 2^-140 or better, the root number is -1 and L(J, 1) = 0 to order exactly 1: J has analytic rank 1.
      lfungenus2 does not know the conductor exponent at 2, uses 3^4 7^3 = 27783 and fails its own functional equation (about 2^-6);
      that is where the report's L(J, 1) = 1.3087 and 'rank 0' came from.
Run: python3 checks/stp36_half_angle_maass.py   (about a minute)
"""
import cypari2, sympy as sp
P = cypari2.Pari(); P.allocatemem(2*10**9); P('default(realprecision, 38)')
ok = []
def check(name, cond): ok.append(bool(cond)); print(('PASS ' if cond else 'FAIL ') + name)
p, q = sp.symbols('p q', positive=True); sp_ = sp.sqrt(p)
s = q**2 - p; m = p + s; rho = q*sp_
alpha = 2*q*s*(m + rho)
check('(1) on q^2 = p + s: alpha = 2(q - sqrt p)[q(q + sqrt p)]^2, N(q +- sqrt p) = s = the m = 1 point of n^2 = p m^4 + s (G1)',
      sp.expand(alpha - 2*(q - sp_)*(q*(q + sp_))**2) == 0 and sp.expand((q + sp_)*(q - sp_) - s) == 0
      and sp.expand(q**2 - (p*1**4 + s)) == 0)
g = sp.acos(sp.sqrt(2)/3)                                            # cos^2 gamma = 2/9 (tan^2 gamma = 7/2)
P('K = nfinit(y^2 - 2); al = Mod(126*(3 + y), y^2 - 2); be = Mod(3 - y, y^2 - 2)')
check('(1) quark: alpha = 126(3 + sqrt 2) = (3 - sqrt 2) x square in Q(sqrt 2), and tan^2(gamma/2) = (3 - sqrt 2)/(3 + sqrt 2)',
      int(P('#nfroots(K, x^2 - lift(al/be))')) > 0
      and sp.simplify((1 - sp.cos(g))/(1 + sp.cos(g)) - (3 - sp.sqrt(2))/(3 + sp.sqrt(2))) == 0
      and abs(sp.N(sp.tan(g/2)**2 - (3 - sp.sqrt(2))/(3 + sp.sqrt(2)), 50)) < 1e-45)
f = 'x^4 - 6*x^2 + 7'
dets = all(int(P(f'kronecker(56, {l})')) == ((int(P(f'kronecker(7, {l})'))) * (1 if l % 8 in (1, 7) else -1))
           for l in [int(t) for t in P('primes([3, 2000])')] if l not in (7,))
check('(2) Q(sqrt(3 - sqrt 2)): D4, totally real, disc 2^10 7, so W = Ind psi is even dihedral with conductor 896 and det chi_56',
      str(P(f'polgalois({f})[4]')) == 'D(4)' and int(P(f'polsturm({f})')) == 4 and int(P(f'nfdisc({f})')) == 7168
      and int(P(f'nfdisc({f})')) // 8 == 896 and dets)
P('C = -x*(2*x-3)*(7*x+3)*(14*x^2+9); E0 = ellinit([0,-36,0,252,0])')
bad = n_s = n_i = 0
for l in [int(t) for t in P('primes([5, 3000])')]:
    if l == 7: continue
    tr = -int(P(f'polcoef(hyperellcharpoly(Mod(1,{l})*C), 3)'))
    if l % 8 in (1, 7):
        r = int(P(f'lift(sqrt(Mod(2,{l})))'))
        b = int(P(f'kronecker({(3 - r) % l},{l})')) + int(P(f'kronecker({(3 + r) % l},{l})'))
        n_s += 1; bad += tr != int(P(f'ellap(E0,{l})'))*b
    else:
        n_i += 1; bad += tr != 0
check(f'(2) tr(Frob | J) = a_l(E0)(psi(P) + psi(Pbar)) at {n_s} split primes and 0 at {n_i} inert primes < 3000', bad == 0)
P('d = 3 - y; E1 = ellinit([0, -36*d, 0, 252*d^2, 0], K); G = ellglobalred(E1); L = lfuncreate(E1)')
condJ = int(P('64*idealnorm(K, G[1])')); feq = int(P('lfuncheckfeq(L)'))
check(f'(3) cond J = 64 N(f(E1/Q(sqrt2))) = {condJ} = 2^13 3^4 7^3; functional equation to 2^{feq}; root number -1; '
      f'L(J, 1) = 0 to order 1 (analytic rank 1)', condJ == 2**13*3**4*7**3 and feq < -100 and int(P('ellrootno(E1)')) == -1
      and int(P('lfunorderzero(L)')) == 1 and abs(complex(P('lfun(L, 1, 1)'))) > 0.01)
P('Lg = lfungenus2(C)')
check('(3) lfungenus2 uses the odd part 3^4 7^3 only and fails its functional equation (the source of the report\'s L(J,1) = 1.3087)',
      int(P('Lg[5]')) == 27783 and int(P('lfuncheckfeq(Lg)')) > -20
      and abs(float(P('lfun(Lg, 1)')) - 1.3086198931968862) < 1e-9)
print('\n%d/%d passed' % (sum(ok), len(ok)))
assert all(ok)
