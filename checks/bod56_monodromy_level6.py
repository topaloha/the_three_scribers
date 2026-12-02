#!/usr/bin/env python3
"""BOD.56: the monodromy of the hexagon family P_k = (1 + x)(1 + y)(x + y) - kxy (Beauville's Gamma_1(6) pencil, t = -k).
(1) Weierstrass model [2 - k, -3, -2, 3, -1]; Delta = k^3 (k + 1)^2 (k - 8); fibres I_3 (k = 0), I_2 (k = -1), I_1 (k = 8), I_6 (infinity).
(2) Monodromy by continuation of the period lattice around each fibre (base point 3 + 2.5i): parabolic with widths 2, 3, 1, 6;
    M_{-1} M_0 M_8 = the big loop; all fix the 6-torsion vector (1, 0) mod 6, image mod 6 of order 6: the group is a conjugate
    of Gamma_1(6) (no -I; projectively Gamma_0(6)); torsion-free, so no element of order 4 and no square = -I.
(3) Image mod 4: order 16, 7 involutions, 8 elements of order 4, centre (Z/2)^2, no Q_8; M_0 mod 4 has order 4 and square [1,0;2,1].
(4) k(tau) = 8 eta(2tau)^9 eta(3tau)^3/(eta(tau)^9 eta(6tau)^3): j(E_k(tau)) = j(tau); cusps inf, 1/2, 1/3, 0 -> 8, 0, -1, inf;
    k(tau) k(W_2 tau) = -8; the corpus relation k(k - 8) = 576 eta(2t)^10 eta(3t)^2 eta(6t)^2/eta(t)^14.
(5) On Re tau = 1/2 (the band 0 < k < 8): Omega_re = (pi/sqrt3) f(tau), f = eta(tau)^6 eta(6tau)/(eta(2tau)^3 eta(3tau)^2), weight 1,
    so the density of states is f(tau(k))/(4 sqrt3 pi).
(6) The egg's Tamagawa numbers are c_2 = 1 (I_3, nonsplit), c_7 = 6 (I_6, split); c_2 = 2, c_7 = 3 are those of X0(14).
Frozen a765da6ecb757ecb before computing. About one minute."""
import cypari2, cmath, math, itertools, collections
pari = cypari2.Pari(); pari.allocatemem(2 * 10**9); pari.set_real_precision(30)
G = lambda s: pari(s)
ok = []
def check(name, cond):
    ok.append(bool(cond)); print('  [%s] %s' % ('ok' if cond else 'FAIL', name), flush=True)

print('(1) the Weierstrass model and its fibres')
G('W = ellfromeqn((1 + x)*(1 + y)*(x + y) - K*x*y); e = ellinit(W)')
check('ellfromeqn gives [2 - k, -3, -2, 3, -1] with Delta = k^3 (k + 1)^2 (k - 8) and c4 nonzero at 0, -1, 8: fibres I_3, I_2, I_1, and I_6 at infinity (deg Delta = 6, deg c4 = 4); Beauville\'s Gamma_1(6) fibres',
      G('W') == G('[-K + 2, -3, -2, 3, -1]') and G('factor(e.disc)') == G('[K - 8, 1; K, 3; K + 1, 2]')
      and all(G('subst(e.c4, K, %d)' % k) != 0 for k in (0, -1, 8)) and int(G('poldegree(e.disc)')) == 6 and int(G('poldegree(e.c4)')) == 4)

print('(2) monodromy of the period lattice')
def basis(k):
    G('ee = ellinit([2 - (%.17g + %.17g*I), -3, -2, 3, -1])' % (k.real, k.imag))
    w = G('ee.omega'); return complex(w[0]), complex(w[1])
def solve_int(w, b1, b2):
    a11, a12, a21, a22 = b1.real, b2.real, b1.imag, b2.imag
    det = a11 * a22 - a12 * a21
    m1 = (w.real * a22 - a12 * w.imag) / det; m2 = (a11 * w.imag - a21 * w.real) / det
    return round(m1), round(m2), max(abs(m1 - round(m1)), abs(m2 - round(m2)))
def track(path, w):
    w1, w2 = w; worst = 0
    for k in path[1:]:
        b1, b2 = basis(k); p, q, e1 = solve_int(w1, b1, b2); r, s, e2 = solve_int(w2, b1, b2)
        worst = max(worst, e1, e2); w1, w2 = p * b1 + q * b2, r * b1 + s * b2
    return (w1, w2), worst
seg = lambda a, b, n: [a + (b - a) * j / n for j in range(n + 1)]
circ = lambda c, r, th0, n: [c + r * cmath.exp(1j * (th0 + 2 * math.pi * j / n)) for j in range(n + 1)]
k0 = 3 + 2.5j; w0 = basis(k0); mats = {}; worst_all = 0
for s, r in ((-1, 0.3), (0, 0.3), (8, 0.5), ('inf', 40)):
    c = 3 if s == 'inf' else s
    d = (k0 - c) / abs(k0 - c); p1 = c + r * d
    n1, n2 = (3000, 8000) if s == 'inf' else (1500, 3000)
    (w1f, w2f), worst = track(seg(k0, p1, n1) + circ(c, r, cmath.phase(d), n2)[1:] + seg(p1, k0, n1)[1:], w0)
    a, b, _ = solve_int(w1f, *w0); cc, dd, _ = solve_int(w2f, *w0)
    mats[s] = G('[%d, %d; %d, %d]' % (a, b, cc, dd)); worst_all = max(worst_all, worst)
    print('     loop around %-3s: M = %s (continuation rounding %.3f)' % (s, mats[s], worst), flush=True)
widths = {s: int(G('content(%s - 1)' % mats[s])) for s in mats}
fixed = [(a, b) for a, b in itertools.product(range(6), repeat=2) if int(G('gcd([%d, %d, 6])' % (a, b))) == 1
         and all(G('([%d, %d] * %s - [%d, %d]) %% 6' % (a, b, mats[s], a, b)) == G('[0, 0]') for s in (-1, 0, 8))]
def image(n):
    gens = [G('Mod(%s, %d)' % (mats[s], n)) for s in (-1, 0, 8)]
    one = G('Mod([1,0;0,1], %d)' % n); S = {str(one): one}; fr = [one]
    while fr:
        nw = []
        for x in fr:
            for g in gens:
                y = x * g
                if str(y) not in S: S[str(y)] = y; nw.append(y)
        fr = nw
    return list(S.values())
im6 = image(6)
check('local monodromies are parabolic (trace 2) with widths 2 (k = -1), 3 (k = 0), 1 (k = 8), 6 (infinity); M_{-1} M_0 M_8 equals the big loop; continuation rounding below 0.05',
      all(int(G('trace(%s)' % mats[s])) == 2 for s in mats) and widths == {-1: 2, 0: 3, 8: 1, 'inf': 6}
      and mats[-1] * mats[0] * mats[8] == mats['inf'] and worst_all < 0.05)
check('all three fix the order-6 vector (1, 0) mod 6 and the image mod 6 has order 6 = |Gamma_1(6) mod 6|: the monodromy group is a conjugate of Gamma_1(6) (cusp widths 1 + 2 + 3 + 6 = 12 = projective index), without -I, projectively Gamma_0(6)',
      fixed == [(1, 0), (5, 0)] and len(im6) == 6)
check('the monodromy around k = 0 has infinite order and M_0^2 != -I; the group is torsion-free (Gamma_1(6)), so no element has order 4 and none squares to -I',
      int(G('trace(%s)' % mats[0])) == 2 and mats[0] != G('[1,0;0,1]') and mats[0] * mats[0] != G('[-1,0;0,-1]'))

print('(3) the image mod 4')
im4 = image(4); one4 = G('Mod([1,0;0,1],4)'); mI4 = G('Mod([-1,0;0,-1],4)')
def order(x):
    y, n = x, 1
    while y != one4: y = y * x; n += 1
    return n
cnt = collections.Counter(order(x) for x in im4)
cent = [x for x in im4 if all(x * y == y * x for y in im4)]
sqm = [x for x in im4 if x * x == mI4]
q8pairs = sum(1 for a, b in itertools.combinations(sqm, 2) if a * b * a**-1 == b**-1 and a * b != b * a)
m0 = G('Mod(%s, 4)' % mats[0])
check('image mod 4: order 16 with 7 involutions and 8 elements of order 4, centre (Z/2)^2 (not the Z/4 of the Pauli group), no Q_8 subgroup; M_0 mod 4 has order 4 and squares to the central [1,0;2,1], not to -I',
      len(im4) == 16 and dict(cnt) == {1: 1, 2: 7, 4: 8} and len(cent) == 4 and all(x * x == one4 for x in cent) and q8pairs == 0
      and order(m0) == 4 and m0 * m0 == G('Mod([1,0;2,1],4)'))

print('(4) the Hauptmodul')
pari.set_real_precision(60)
G('jK(K) = (K - 2)^3*(K^3 - 6*K^2 - 12*K - 8)^3/(K^3*(K - 8)*(K + 1)^2)')
G('ef(z, n) = eta(n*z, 1)')
G('kk(z) = 8*ef(z,2)^9*ef(z,3)^3/(ef(z,1)^9*ef(z,6)^3)')
pts = ('0.1 + 0.9*I', '-0.23 + 0.61*I', '0.5 + 0.35*I', '0.31 + 0.2*I')
errs = [float(G('my(z = %s, K = kk(z)); abs(jK(K)/ellj(z) - 1) + abs(K*(K - 8) - 576*ef(z,2)^10*ef(z,3)^2*ef(z,6)^2/ef(z,1)^14) + abs(K*kk((2*z - 1)/(6*z - 2)) + 8)' % z)) for z in pts]
check('k(tau) = 8 eta(2tau)^9 eta(3tau)^3/(eta(tau)^9 eta(6tau)^3) satisfies j(E_k(tau)) = j(tau), k(k - 8) = 576 eta(2tau)^10 eta(3tau)^2 eta(6tau)^2/eta(tau)^14 and k(tau) k(W_2 tau) = -8 (W_2 = [2,-1;6,-2]) to 1e-50 at four points; cusp values k(i inf) = 8, k -> 0 at 1/2, -1 at 1/3, infinity at 0',
      max(errs) < 1e-50 and float(G('abs(kk(30*I) - 8)')) < 1e-40 and float(G('abs(kk(1/2 + 0.02*I))')) < 1e-9
      and float(G('abs(kk(1/3 + 0.015*I) + 1)')) < 1e-8 and float(G('abs(kk(0.02*I))')) > 1e9)

print('(5) the band period as a weight-1 form')
G('ff(z) = ef(z,1)^6*ef(z,6)/(ef(z,2)^3*ef(z,3)^2)')
rs = [float(G('my(z = 1/2 + %s*I, K = real(kk(z))); abs(ellinit([2 - K, -3, -2, 3, -1]).omega[1]/(2*Pi*ff(z)) - 1/(2*sqrt(3)))' % t)) for t in ('0.6', '0.9', '1.4')]
check('on Re tau = 1/2, where 0 < k(tau) < 8, Omega_re(k(tau)) = (pi/sqrt3) eta(tau)^6 eta(6tau)/(eta(2tau)^3 eta(3tau)^2) (to 1e-40 at three points): the density of states equals f(tau(k))/(4 sqrt3 pi) with a weight-1 form f on Gamma_1(6)',
      max(rs) < 1e-40)

print('(6) the egg\'s local data')
check('the egg [1,0,1,-36,-70] has Kodaira I_3 (c_2 = 1) at 2 and I_6 (c_7 = 6) at 7; X0(14) has I_6 (c_2 = 2) and I_3 (c_7 = 3)',
      [str(G('my(r = elllocalred(ellinit([1,0,1,-36,-70]), %d)); [r[2], r[4]]' % p)) for p in (2, 7)] == ['[7, 1]', '[10, 6]']
      and [str(G('my(r = elllocalred(ellinit([1,0,1,4,-6]), %d)); [r[2], r[4]]' % p)) for p in (2, 7)] == ['[10, 2]', '[7, 3]'])
print('%d/%d checks passed' % (sum(ok), len(ok)))
