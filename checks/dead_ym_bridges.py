"""DEAD (11-07): three proposed bridges from the corpus to the Yang-Mills mass gap, grounded. Each dies by its own definitions.
The Clay problem asks for quantum Yang-Mills on R^4 for a compact simple gauge group, with a mass gap. A mass gap from a running
coupling needs dimensional transmutation: a MARGINAL coupling at the free point (beta(g) = -b0 g^3 - ..., beta'(0) = 0), so that
Lambda = mu exp(-1/(2 b0 g^2)) appears with no scale put in.
  (1) The corpus flow beta(r) = -r(2r - 3)(7r + 3)/(14r^2 + 9) (STP.02) has no marginal fixed point: beta' = +1 at r = 0 and at r = oo,
      and -1 at r+ = 3/2 and r- = -3/7. Its Euler step is z -> z^2 in z = (7r + 3)/(3 - 2r), the decimation of the Ising chain
      (tanh K' = tanh^2 K, STP.09). So the saddle is a critical point with power-law scaling (multiplier 2 per tick), the attractors are
      trivial phases, and the 'gap' is the chain's m = -ln tanh K, known exactly and positive for every K. Not a 4D gauge statement.
  (2) GRV.12's |G| = 1/2: G_conf(q) = (1 - q)/(1 + q) is non-zero for every q >= 2, and Kesten's spectral gap of the (q+1)-regular tree,
      1 - 2 sqrt(q)/(q + 1) = (sqrt(q) - 1)^2/(q + 1), is positive for every q >= 2. A tree (like hyperbolic space) always has a gap; only
      its value depends on q. A null model of the same grammar produces 'a gap' with probability 1.
  (3) STP.09's exceptional point as a Lee-Yang edge: an exceptional point of the transfer matrix T(K, h) is where its two eigenvalues
      coincide (discriminant 0 at sinh h = +-i e^(-2K)), so the transfer-matrix gap ln|lambda1/lambda2| is 0 there. A distance between
      K_c and K_EP joins two gapless points; it is not a mass.
Run: python3 checks/dead_ym_bridges.py   (seconds)
"""
import sympy as sp
ok = []
def check(name, cond): ok.append(bool(cond)); print(('PASS ' if cond else 'FAIL ') + name)
r, u, K, h, q = sp.symbols('r u K h q')
beta = -r*(2*r - 3)*(7*r + 3)/(14*r**2 + 9)
db = sp.diff(beta, r)
slopes = {x: sp.simplify(db.subs(r, x)) for x in (0, sp.Rational(3, 2), sp.Rational(-3, 7))}
beta_u = sp.simplify(-u**2*beta.subs(r, 1/u))                      # flow of u = 1/r near r = oo
slopes['oo'] = sp.simplify(sp.diff(beta_u, u).subs(u, 0))
check(f'(1) no zero of beta is marginal: beta\' = {slopes} (YM needs beta\'(0) = 0)',
      slopes == {0: 1, sp.Rational(3, 2): -1, sp.Rational(-3, 7): -1, 'oo': 1})
z = lambda x: (7*x + 3)/(3 - 2*x)
check('(1) the Euler step r -> r + beta(r) is z -> z^2 (STP.02), and z -> z^2 is the Ising-chain decimation tanh K\' = tanh^2 K',
      sp.simplify(z(r + beta) - z(r)**2) == 0
      and sp.simplify(((sp.cosh(2*K) - 1)/(sp.cosh(2*K) + 1)) - sp.tanh(K)**2) == 0)
gq = [(1 - Q)/sp.Integer(1 + Q) for Q in range(2, 200)]
kesten = [1 - 2*sp.sqrt(Q)/(Q + 1) for Q in range(2, 200)]
check('(2) |G_conf(q)| = (q-1)/(q+1) > 0 and the tree gap (sqrt q - 1)^2/(q + 1) > 0 for every q in 2..199 (a gap at every q; '
      '|G| = 1/2 only fixes q = 3)', all(g != 0 for g in gq) and all(k > 0 for k in kesten)
      and sp.simplify(1 - 2*sp.sqrt(q)/(q + 1) - (sp.sqrt(q) - 1)**2/(q + 1)) == 0 and gq[1] == sp.Rational(-1, 2))
T = sp.Matrix([[sp.exp(K + h), sp.exp(-K)], [sp.exp(-K), sp.exp(K - h)]])
disc = sp.simplify(T.trace()**2 - 4*T.det())
at_ep = sp.simplify(disc.subs(sp.sinh(h), sp.I*sp.exp(-2*K)).rewrite(sp.exp))
hv = sp.asinh(sp.I*sp.exp(-2*sp.Rational(1, 3)))                    # a sample K = 1/3
lam = T.subs({K: sp.Rational(1, 3), h: hv}).eigenvals()
vals = [complex(sp.N(v, 30)) for v in lam for _ in range(lam[v])]
check('(3) the exceptional points of T(K, h) are where its eigenvalues coincide (discriminant 0 at sinh h = i e^(-2K)), so the '
      'transfer-matrix gap vanishes there', sp.simplify(disc - 4*(sp.exp(2*K)*sp.sinh(h)**2 + sp.exp(-2*K)).rewrite(sp.exp)) == 0
      and len(vals) == 2 and abs(vals[0] - vals[1]) < 1e-12)
print('\n%d/%d passed' % (sum(ok), len(ok)))
assert all(ok)
