"""BOD.29: the characters of the minimal model M(2, 7) and the Klein quartic.
chi_s = q^{e_s} prod_{n != 0, +-s (mod 7)} (1 - q^n)^{-1}, s = 1, 2, 3, e = 17/42, 5/42, -1/42 (c = -68/7, h = 0, -2/7, -3/7).
Checks:
 (a) (x : y : z) = (chi_1 : -chi_2 : -chi_3) lies on x^3 y + y^3 z + z^3 x = 0, i.e. -q X^3 Y + Y^3 Z - Z^3 X = 0 exactly to q^80;
 (b) S acts on (x, y, z) by (2/sqrt 7)[[s1, s2, s4], [s2, s4, s1], [s4, s1, s2]], s_k = sin(2 pi k/7) (numerically at two points);
 (c) at tau = F = i/sqrt 14 the values (y/x)^7 = -95.04596685..., (z/y)^7 = 6.51846288... are roots of one degree-12 polynomial
     x^12 + 1110 x^11 + 60037 x^10 ... + 31046 x + 1; its field: disc -2^18 7^9, signature (6, 3), h = 1, the four stated subfields, no Q(sqrt -14);
 (d) S_{rr'} = (2/sqrt 7) sin(2 pi r r'/7), T = diag(z^4, z^2, z) on r = 1, 2, 4: S^2 = 1, (ST)^3 = -1, T^7 = 1, T proportional to e^{2 pi i (h - c/24)};
 (e) Verlinde fusion, in the basis of the characters chi_s (S conjugated by diag(1, -1, -1)): a x a = 1 + b, a x b = a + b, b x b = 1 + a + b; Perron dimensions 2cos(pi/7), 1 + 2cos(2pi/7);
 (f) eta^4 chi_s = q^{1/7}(1 - 3q + 4q^3 + 2q^4 + 3q^5 - 12q^6 ...), q^{2/7}(1 - 3q - q^2 + 8q^3 - 6q^5 ...), q^{4/7}(1 - 4q + 3q^2 + 5q^3 - 5q^4 ...).
 (i) at Q3 = (F - 1)/3 the values are complex roots of the same polynomial (Galois conjugates).
 (h) L12 = Q(zeta7)^+ . Q(u(F)), with u(F) the eta quotient that generates the Hilbert class field of K (OBS.30).
 (g) the fixed |U|^2 column of FLV.15 at tau = i: the one-dimensional S-eigenspace, |v|^2 = roots of 56y^3 - 56y^2 + 14y - 1.
 (The identification with the triplet of arXiv 2004.12662 is a literature statement and is not checked here.)
Run: python3 checks/bod29_m27_klein.py"""
import numpy as np, mpmath as mp, cypari2
P = cypari2.Pari(); P.allocatemem(10**9)
ok = []
def check(name, cond): ok.append(bool(cond)); print(('PASS ' if cond else 'FAIL ') + name)
N = 82

def series(s, N=N):                         # integer power series of prod_{n != 0, +-s mod 7} 1/(1 - q^n)
    a = [1] + [0] * N
    for n in range(1, N + 1):
        if n % 7 in (0, s, 7 - s): continue
        for k in range(n, N + 1): a[k] += a[k - n]
    return a
def mul(a, b): return [sum(a[i] * b[k - i] for i in range(k + 1)) for k in range(min(len(a), len(b)))]
X, Y, Z = series(1), series(2), series(3)
lhs = [(-([0] + mul(mul(X, X), mul(X, Y)))[k]) + mul(mul(Y, Y), mul(Y, Z))[k] - mul(mul(Z, Z), mul(Z, X))[k] for k in range(N)]
check('(a) (chi_1 : -chi_2 : -chi_3) on the Klein quartic: -q X^3 Y + Y^3 Z - Z^3 X = 0 to q^%d' % (N - 1), all(c == 0 for c in lhs))

mp.mp.dps = 130
E = [mp.mpf(17)/42, mp.mpf(5)/42, mp.mpf(-1)/42]
def chis(tau, terms=900):
    q = mp.e**(2j * mp.pi * tau)
    out = []
    for s, e in zip((1, 2, 3), E):
        pr = mp.mpf(1)
        for n in range(1, terms):
            if n % 7 not in (0, s, 7 - s): pr /= (1 - q**n)
        out.append(mp.e**(2j * mp.pi * tau * e) * pr)
    return out
sk = [mp.sin(2 * mp.pi * k / 7) for k in (1, 2, 4)]
M = (2 / mp.sqrt(7)) * mp.matrix([[sk[0], sk[1], sk[2]], [sk[1], sk[2], sk[0]], [sk[2], sk[0], sk[1]]])
okb = True
for tau in (mp.mpc(0.1, 1.1), mp.mpc(-0.2, 0.9)):
    c1, c2 = chis(tau, 400), chis(-1 / tau, 400)
    v1, v2 = mp.matrix([c1[0], -c1[1], -c1[2]]), mp.matrix([c2[0], -c2[1], -c2[2]])
    okb &= mp.norm(v2 - M * v1) < mp.mpf(10)**-40 * mp.norm(v1)
check('(b) S acts on (x, y, z) by (2/sqrt 7)[[s1, s2, s4], [s2, s4, s1], [s4, s1, s2]] (two test points, 1e-40)', okb)

F = 1j / mp.sqrt(14)
c = chis(F)
r1, r2 = ((-c[1]) / c[0])**7, ((-c[2]) / (-c[1]))**7
r1, r2 = mp.re(r1), mp.re(r2)
P.set_real_precision(120)
P(f'v1 = {mp.nstr(r1, 125)}; v2 = {mp.nstr(r2, 125)}; Q = algdep(v1, 12); Q = Q*sign(pollead(Q))')
coef = [int(t) for t in P('Vec(Q)')]
check('(c) (y/x)^7 = %s, (z/y)^7 = %s at F' % (mp.nstr(r1, 12), mp.nstr(r2, 12)),
      abs(r1 + mp.mpf('95.04596685')) < 1e-8 and abs(r2 - mp.mpf('6.51846288')) < 1e-8)
check('(c) one polynomial x^12 + 1110x^11 + 60037x^10 ... + 31046x + 1 has both as roots, (z/x)^7 a root of its reciprocal',
      coef[:3] == [1, 1110, 60037] and coef[-2:] == [31046, 1] and int(P('polisirreducible(Q)')) == 1
      and abs(float(P('subst(Q, x, v2)'))) < 1e-60 and abs(float(P('subst(polrecip(Q), x, v1*v2)'))) < 1e-40)
P('A = polredabs(Q); nf = nfinit(A); bnf = bnfinit(A, 1)')
subs = [str(P(f'polredabs(nfsubfields(A, {d})[{i}][1])')) for d in (2, 3, 4, 6) for i in range(1, int(P(f'#nfsubfields(A, {d})')) + 1)]
check('(c) L12: disc = -2^18 7^9, signature (6, 3), h = 1',
      int(P('nf.disc')) == -2**18 * 7**9 and str(P('nf.sign')) == '[6, 3]' and int(P('bnf.no')) == 1)
check('(c) subfields include Q(sqrt 2), Q(zeta_7)^+, Q(sqrt(2 sqrt 2 - 1)), Q(sqrt 2, zeta_7^+); Q(sqrt -14) is not one',
      'x^2 - 2' in subs and 'x^3 - x^2 - 2*x + 1' in subs and str(P('polredabs(x^4 + 2*x^2 - 7)')) in subs
      and str(P('polredabs(polcompositum(x^2 - 2, x^3 - x^2 - 2*x + 1)[1])')) in subs and 'x^2 - x + 4' not in subs and 'x^2 + 14' not in subs)

z = np.exp(2j * np.pi / 7)
S = (2 / np.sqrt(7)) * np.array([[np.sin(2 * np.pi * r * t / 7) for t in (1, 2, 4)] for r in (1, 2, 4)])
T = np.diag([z**4, z**2, z])
hc = np.exp(2j * np.pi * np.array([17, 5, -1]) / 42)
check('(d) S^2 = 1, (ST)^3 = -1, T^7 = 1, T proportional to e^{2 pi i (h - c/24)}',
      np.allclose(S @ S, np.eye(3)) and np.allclose(np.linalg.matrix_power(S @ T, 3), -np.eye(3))
      and np.allclose(np.linalg.matrix_power(T, 7), np.eye(3)) and np.allclose(np.diag(T) / hc, (np.diag(T) / hc)[0]))
Dg = np.diag([1, -1, -1]); Sc = Dg @ S @ Dg      # S in the basis of the characters (chi_1, chi_2, chi_3), whose leading terms are positive
Nf = np.array([[[sum(Sc[i, m] * Sc[j, m] * Sc[k, m] / Sc[0, m] for m in range(3)) for k in range(3)] for j in range(3)] for i in range(3)])
want = {(1, 1): [1, 0, 1], (1, 2): [0, 1, 1], (2, 2): [1, 1, 1]}
pf = [max(abs(np.linalg.eigvals(Nf[i]))) for i in (1, 2)]
check('(e) Verlinde: a x a = 1 + b, a x b = a + b, b x b = 1 + a + b; Perron dimensions 2cos(pi/7), 1 + 2cos(2 pi/7)',
      all(np.allclose(Nf[i, j], w) for (i, j), w in want.items())
      and np.allclose(pf, [2 * np.cos(np.pi / 7), 1 + 2 * np.cos(2 * np.pi / 7)]))
eta4 = [1] + [0] * N
for n in range(1, N + 1):
    for _ in range(4): eta4 = [eta4[k] - (eta4[k - n] if k >= n else 0) for k in range(N + 1)]
f3, f2, f1 = mul(eta4, Z), mul(eta4, Y), mul(eta4, X)
check('(f) eta^4 chi_3, eta^4 chi_2, eta^4 chi_1 start as stated',
      f3[:7] == [1, -3, 0, 4, 2, 3, -12] and f2[:6] == [1, -3, -1, 8, 0, -6] and f1[:5] == [1, -4, 3, 5, -5])
w_, V_ = np.linalg.eigh(S)
one = [i for i in range(3) if sum(abs(w_ - w_[i]) < 1e-9) == 1][0]
col = sorted(abs(V_[:, one])**2)
cc = np.cos(2 * np.pi / 7)
check('(g) FLV.15: the one-dimensional eigenspace of S (eigenvalue %+d on (x, y, z); the other is double) has |v|^2 = roots of 56y^3 - 56y^2 + 14y - 1, the largest (2 + 3c + 2c^2)/7' % round(w_[one]),
      all(abs(56*y**3 - 56*y**2 + 14*y - 1) < 1e-12 for y in col) and abs(col[2] - (2 + 3*cc + 2*cc*cc)/7) < 1e-12)
P('U = x^4 - 2*x^3 + x^2 - 2*x + 1; Cm = polcompositum(x^3 - x^2 - 2*x + 1, U); uF = eta(I/sqrt(14),1)*eta(14*I/sqrt(14),1)/(eta(2*I/sqrt(14),1)*eta(7*I/sqrt(14),1))')
check('(h) L12 = Q(zeta7)^+ . Q(u(F)): U = x^4 - 2x^3 + x^2 - 2x + 1 is the minimal polynomial of u(F) (eta quotient, generator of the Hilbert class field H = K(u(F)), OBS.30), and the compositum with the real cubic field of 7 is L12',
      int(P('#Cm == 1 && polredabs(Cm[1]) == A')) == 1 and float(P('abs(subst(U, x, uF))')) < 1e-30)
Q3pt = (F - 1) / 3
c3v = chis(Q3pt, 3000)
w1, w2_ = ((-c3v[1]) / c3v[0])**7, ((-c3v[2]) / (-c3v[1]))**7
P(f'Qp = Vec(Q)')
def qval(w):
    acc = mp.mpc(0); mag = mp.mpf(0)
    for k, cf in enumerate(reversed([int(t) for t in P('Vec(Q)')])):
        acc += cf * w**k; mag += abs(cf) * abs(w)**k
    return abs(acc) / mag
check('(i) at Q3 = (F - 1)/3 the values (y/x)^7, (z/y)^7 are complex roots of the same degree-12 polynomial (Galois conjugates of the values at F; frozen 07c85033d5987f2e)',
      qval(w1) < mp.mpf(10)**-60 and qval(w2_) < mp.mpf(10)**-60 and abs(mp.im(w1)) > 0.1)
print('%d/%d passed' % (sum(ok), len(ok)))
assert all(ok)
