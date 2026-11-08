"""LNS.16: the rung phases e^{i delta_k} = (sqrt p + sqrt(-s))/sqrt(p + s), (p, s) = (k, 4k - 1), and their fields L_k = K_k(e^{i delta_k}),
K_k = Q(sqrt(-p s)). With g = p - s + 2 sqrt(-ps) (norm (p + s)^2), L_k = K_k(sqrt((p + s) g)).
L_k lies in Q(sqrt p, sqrt(-s), sqrt(p + s)), so L_k/Q is abelian. Then every rational ideal (a) has trivial Artin symbol in L_k/K_k,
so L_k lies in the ring class field R_f exactly when cond(L_k/K_k) divides f O_K (this replaces the Chebotarev test of part3 it.74).
Run: python3 checks/lns16_rung_phases.py"""
import cypari2
P = cypari2.Pari(); P.allocatemem(10**9)
ok = []
def check(name, cond): ok.append(bool(cond)); print(('PASS ' if cond else 'FAIL ') + name)

def setup(k):
    p, s = k, 4*k - 1
    P(f'K = bnfinit(y^2 + {p*s}, 1); g = Mod({p - s} + 2*y, y^2 + {p*s}); pol = x^2 - {p + s}*lift(g)')
    return p, s

# (1) the ladder law, k <= 30
law, cs = True, []
for k in range(1, 31):
    p, s = setup(k)
    m = p + s
    if P('#nfroots(K, pol)') > 0:          # L_k = K_k (k = 1: e^{i pi/3} is in K)
        nrm = 1
    else:
        P('cf = rnfconductor(K, pol)[1][1]'); nrm = int(P('idealnorm(K, cf)'))
    sq = int(P(f'issquare({m})')) == 1
    if nrm == 1:
        law &= sq
    else:
        c = int(P(f'sqrtint({nrm})')); cs.append(c)
        law &= (not sq) and c*c == nrm and int(P(f'idealhnf(K, {c}) == cf')) == 1 and int(P(f'ispower({c}/core({m}))')) >= 0 and c % int(P(f'core({m})')) == 0 \
            and bin(c // int(P(f'core({m})'))).count('1') == 1
print('conductor c for the ramified rungs k = 3, 4, ...:', cs[:12])
check('(1) k <= 30: L_k/K_k unramified iff p + s = 5k - 1 is a square (k = 1, 2, 10, 13, 29); otherwise cond = (c), c = core(5k - 1) 2^j', law)

# (2) the lepton rung k = 3: L = Q(sqrt(-33), sqrt 42), cond = (28), abelian over Q, so L lies in R_f iff 28 | f
setup(3)
P('c = rnfconductor(K, pol); A = polredabs(rnfequation(K, pol))')
check('(2) k = 3: polredabs = x^4 + 56x^2 + 2401, Galois group (Z/2)^2, conductor of L/K_3 is the ideal (28)',
      str(P('A')) == 'x^4 + 56*x^2 + 2401' and str(P('polgalois(A)[1..3]')) == '[4, 1, 2]'
      and int(P('idealhnf(K, 28) == c[1][1]')) == 1)
check('(2) L contains sqrt 42 and sqrt(-33); L is not inside the Hilbert class field Q(i, sqrt -3, sqrt -11) (it is ramified at 7)',
      int(P('#nfroots(nfinit(subst(A, x, t)), x^2 - 42)')) == 2 and int(P('#nfroots(nfinit(subst(A, x, t)), x^2 + 33)')) == 2 and int(P('idealnorm(K, c[1][1]) % 7')) == 0)
# the old Chebotarev count, now a consequence: all primes x^2 + 25872 y^2 < 4e5 split completely in L
cnt = P('v = []; for(X = 1, 632, for(Y = 1, 3, n = X^2 + 25872*Y^2; if(n < 400000 && isprime(n), v = concat(v, n)))); v')
spl = P('vector(#v, i, #polrootsmod(A, v[i]))')
check('(2) 141 primes x^2 + 25872 y^2 < 4e5, all split completely in L', len(cnt) == 141 and all(int(t) == 4 for t in spl))

# (3) capitulation and the quark rung
setup(3)
P('F = idealfactor(K, g); J0 = idealmul(K, F[1, 1], F[2, 1])')
check('(3) k = 3: (g) = (-8 + 2 sqrt(-33)) = (p2 p7)^2, [p2 p7] has order 2 in Cl = (Z/2)^2, K_3(sqrt g) unramified = x^4 - 2x^3 + x^2 + 33',
      str(P('[F[, 2], [F[1, 1].p, F[2, 1].p]]')) == '[[2, 2]~, [2, 7]]' and int(P('idealhnf(K, g) == idealpow(K, J0, 2)')) == 1 and str(P('K.cyc')) == '[2, 2]'
      and str(P('bnfisprincipal(K, J0, 0)')) != '[0, 0]~' and int(P('idealnorm(K, rnfconductor(K, x^2 - lift(g))[1][1])')) == 1
      and str(P('polredabs(rnfequation(K, x^2 - lift(g)))')) == 'x^4 - 2*x^3 + x^2 + 33')
setup(2)
check('(3) k = 2: g = -5 + 2 sqrt(-14) has norm 3^4 and K(e^{i gamma}) = K(sqrt g) is unramified over K = Q(sqrt -14)',
      int(P('norm(g)')) == 81 and int(P('idealnorm(K, rnfconductor(K, pol)[1][1])')) == 1)
print('%d/%d passed' % (sum(ok), len(ok)))
assert all(ok)
