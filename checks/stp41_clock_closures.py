#!/usr/bin/env python3
"""STP.41: where the wall clocks close. Over R the angles gamma_m/pi of the walls are irrational (Niven) except wall b;
over a finite field every clock is finite, and the question becomes at which primes a near-miss period is exact.
(1) wall c: u = e^{2i gamma} = (-5 + 2 sqrt-14)/9, tick t = e^{i gamma} = (sqrt2 + sqrt-7)/3. gamma/pi = [0; 2, 1, 10, 357, ...];
    the closures at the convergent denominators 2 and 3 happen at no good prime (U_3 = -1: 2*19^2 + 7 = 3^6);
    the period-32 closure (u^16 = -1, the near-miss 11/32) happens at exactly one prime, 6079 = -9^8 cos 16 gamma,
    inert in K, where the tick has order 64 = the 2-part of the torus of order 6080.
(2) wall a: u_a = pi2/conj(pi2), pi2 = (1 + sqrt-7)/2. arctan(sqrt7)/pi = [0; 2, 1, 1, 2, 16, ...]: the convergent
    denominators 2, 3, 5, 13 are the Ramanujan-Nagell exponents (|U_n| = 1), so these closures happen at no prime.
(3) wall b: e^{2i gamma_b} = i, a root of unity: closes at every odd prime (Niven's exception, cos = 0)."""
import sympy as sp, mpmath as mp
mp.mp.dps = 60
ok = []
def check(name, cond):
    ok.append(bool(cond)); print('  [%s] %s' % ('ok' if cond else 'FAIL', name))
def cf(x, n):
    out = []
    for _ in range(n):
        a = int(mp.floor(x)); out.append(a); x = 1 / (x - a)
    return out
def convergent_dens(c):                                         # q_n = a_n q_{n-1} + q_{n-2}, q_{-1} = 0, q_{-2} = 1
    q2, q1 = 1, 0; out = []
    for a in c:
        q2, q1 = q1, a * q1 + q2; out.append(q1)
    return out
# arithmetic in O_K / ell for K = Q(sqrt(-D)): elements (a, b) = a + b w, w^2 = -D
def mul(x, y, D, l): return ((x[0] * y[0] - D * x[1] * y[1]) % l, (x[0] * y[1] + x[1] * y[0]) % l)
def pw(x, n, D, l):
    r = (1, 0)
    while n:
        if n & 1: r = mul(r, x, D, l)
        x = mul(x, x, D, l); n >>= 1
    return r
def order_mod(x, D, l):                                           # order of x in (O_K/ell)^*, x a unit there; residue field F_l or F_l^2
    N = l * l - 1 if sp.legendre_symbol(-D % l, l) == -1 else l - 1
    if sp.legendre_symbol(-D % l, l) == 1:                       # split: reduce at one prime above l
        w = sp.sqrt_mod(-D % l, l); v = (x[0] + x[1] * w) % l
        return sp.n_order(v, l)
    o = N
    for pr, e in sp.factorint(N).items():
        for _ in range(e):
            if pw(x, o // pr, D, l) == (1, 0): o //= pr
            else: break
    return o

print('(1) wall c: gamma = arctan sqrt(7/2)')
g = mp.atan(mp.sqrt(mp.mpf(7) / 2)); c_c = cf(g / mp.pi, 6); print('   gamma/pi =', c_c, ' convergent denominators', convergent_dens(c_c)[:6])
check('gamma/pi = [0; 2, 1, 10, 347, 1, ...]: denominators 2, 3, 32, 11107 (STP.38 had 357)', c_c[:5] == [0, 2, 1, 10, 347] and convergent_dens(c_c)[1:5] == [2, 3, 32, 11107])
print('   |gamma/pi - 11/32| = %.3e' % float(abs(g / mp.pi - mp.mpf(11) / 32)))
cos16 = sp.chebyshevt(8, sp.Rational(-5, 9))
check('cos 16 gamma = T_8(-5/9) = -6079/9^8, 6079 prime (the corpus tower a_3, STP.04)', cos16 == sp.Rational(-6079, 9**8) and sp.isprime(6079))
al8 = sp.expand((-5 + 2 * sp.sqrt(-14))**8)
check('alpha^8 = -6079 - 11504720 sqrt(-14), so u^16 + 1 = alpha^8 Tr(alpha^8)/9^16 with Tr(alpha^8) = -2*6079', sp.simplify(al8 - (-6079 - 11504720 * sp.sqrt(-14))) == 0)
check('6079 is inert in K (-14 a non-residue) and 6080 = 2^6 * 5 * 19', sp.legendre_symbol(-14 % 6079, 6079) == -1 and sp.factorint(6080) == {2: 6, 5: 1, 19: 1})
inv9 = pow(9, -1, 6079); u = ((-5 * inv9) % 6079, (2 * inv9) % 6079)
check('in F_6079^2 the clock u = e^{2 i gamma} has order 32 (u^16 = -1)', order_mod(u, 14, 6079) == 32 and pw(u, 16, 14, 6079) == (6078, 0))
s2 = sp.sqrt_mod(2, 6079); inv3 = pow(3, -1, 6079); t = ((s2 * inv3) % 6079, inv3)    # t = (sqrt2 + sqrt-7)/3 in F_6079(sqrt-7)
check('the tick t = (sqrt2 + sqrt-7)/3 has order 64 in F_6079^2: it generates the 2-part of the torus', order_mod(t, 7, 6079) == 64)
# uniqueness by brute force: primes ell < 40000 (not 2, 3, 7) where u has order exactly 32
hits = [l for l in sp.primerange(5, 40000) if l != 7 and order_mod(((-5 * pow(9, -1, l)) % l, (2 * pow(9, -1, l)) % l), 14, l) == 32]
check('6079 is the only prime < 40000 where u has order 32 (and the only odd one at all: u^16 + 1 has numerator 2*6079)', hits == [6079])
tower = {5: 4, 31: 8, 4639: 16, 6079: 32}
check('the tower a_0..a_3 = 5, 31, 4639, 6079 closes the clock at periods 4, 8, 16, 32 (ranks of apparition)',
      all(order_mod(((-5 * pow(9, -1, l)) % l, (2 * pow(9, -1, l)) % l), 14, l) == o for l, o in tower.items()))
w = sp.sqrt(2) + sp.sqrt(-7); wb = sp.sqrt(2) - sp.sqrt(-7)
U3 = sp.expand(w**2 + w * wb + wb**2)
check('closures at the convergents 2 and 3 happen at no good prime: u + 1 = 2(2 + sqrt-14)/9 (norm 72 = 2^3 3^2), U_3(sqrt2 + sqrt-7) = -1 (2*19^2 + 7 = 3^6)',
      U3 == -1 and 2 * 19**2 + 7 == 3**6 and sp.expand(sp.sqrt(-7)**0 * (4 + 2 * sp.sqrt(-14)) * (4 - 2 * sp.sqrt(-14))) == 72)

print('(2) wall a: gamma_a = arctan sqrt 7, pi2 = (1 + sqrt-7)/2')
ga = mp.atan(mp.sqrt(7)); c_a = cf(ga / mp.pi, 6); print('   gamma_a/pi =', c_a, ' convergent denominators', convergent_dens(c_a)[:6])
U = [0, 1]
for n in range(2, 301): U.append(U[-1] - 2 * U[-2])
RN = [n for n in range(1, 301) if abs(U[n]) == 1]
check('|U_n(1, 2)| = 1 exactly for n = 1, 2, 3, 5, 13 (n <= 300; Ramanujan-Nagell, STP.14)', RN == [1, 2, 3, 5, 13])
check('the convergent denominators of gamma_a/pi are 2, 3, 5, 13, 213: the first four are the Ramanujan-Nagell exponents',
      c_a[:6] == [0, 2, 1, 1, 2, 16] and convergent_dens(c_a)[1:6] == [2, 3, 5, 13, 213])
ua = lambda l: ((-3 * pow(4, -1, l)) % l, pow(4, -1, l))          # (-3 + sqrt-7)/4
bad = [l for l in sp.primerange(3, 40000) if l != 7 and order_mod(ua(l), 7, l) in (2, 3, 5, 13)]
check('no prime < 40000 (other than 2, 7) where u_a has order 2, 3, 5 or 13: these closures happen nowhere', bad == [])
print('   181^2 + 7 = 2^15:', 181**2 + 7 == 2**15)

print('(3) wall b: e^{2 i gamma_b} = i')
check('u_b = i has order 4 at every odd prime (tested < 2000): the b clock closes everywhere', all(order_mod((0, 1), 1, l) == 4 for l in sp.primerange(3, 2000)))
print('%d/%d checks pass' % (sum(ok), len(ok)))
