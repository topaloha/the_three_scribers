"""stp_owed_v1.py -- checks for T claims of theory/STP_step.md that had no covering check (audit of 11-08).
Expected values are the numbers and forms exactly as stated in STP_step.md; nothing was adjusted to pass.
A FAIL means the stated claim disagrees with the computation (the line is kept, the main session decides).

Blocks, cheap exact identities first:
  STP.03 (V4 in z, e^{-t} Joukowski, dt = d ln, multiplicative independence of e^{2chi}, EP time 4 i gamma)
  STP.04 (closed Lucas form on 7 triples to k = 16, shift law, r = 0 series, tower valuations, tower a_n,
          primitive divisors, parity clock)
  STP.28 (g in tau, bisector geodesics, Atkin-Lehner permutations, Moebius stabilizer of the six points)
  STP.29 (u*, singularities, T conjugate to z^2), STP.21 (j-invariants, rank pair, points on E14),
  STP.30 (N^2 = 2A^4 + 7B^4, class a + b odd, clock-curve reduction, heights, period law),
  STP.34 (minimal conductors, y^2 = x^3 + 126x, nu factors, splitting law, Fricke, y_k on X0(2)),
  STP.06 (Kerr discriminant, light g2/g3, parabolic orbit), STP.08, STP.10,
  STP.32 (clock values, basin fractions), STP.35 (level formula, CM list, level-4 curve, quark L'(J,1), lepton j),
  STP.36 (three Frobenius forms by class, odd conductor rule k = 2..40).
Not covered here (see the report): STP.33, Sato-Tate moments, monodromy M ~ S, STP.10 208-pair grammar, STP.11 table,
PSLQ negatives, Weyl test on 2740 points, Hilbert-modular (D4) case, Schwarzschild Jacobian level 64, 2-adic conductors.
Run: OMP_NUM_THREADS=1 python3 checks/stp_owed_v1.py   (cypari2, sympy, mpmath; a few minutes)
"""
import time, itertools, math
from fractions import Fraction as Fr
import sympy as sp
import mpmath as mp
import cypari2

T0 = time.time()
ok = []
def check(name, cond):
    ok.append(bool(cond))
    print(('PASS ' if cond else 'FAIL ') + name, flush=True)
def guarded(name, fn):
    try:
        res = fn()
    except Exception as ex:                      # a crash is reported as FAIL, not hidden
        check(name + '  [exception: %r]' % (ex,), False)
        return
    check(name, res)

mp.mp.dps = 40
pari = cypari2.Pari(); pari.allocatemem(2 * 10**9); pari('default(realprecision, 38)')
r = sp.symbols('r'); p, q, s = sp.symbols('p q s', positive=True)
beta = -r*(p*r - q)*(s*r + q)/(p*s*r**2 + q**2)
TRIPLES7 = [(2, 3, 7), (1, 1, 3), (3, 5, 11), (5, 2, 13), (1, 4, 15), (1, 6, 35), (4, 7, 15)]

# ---------- exact Taylor coefficients of beta at a rational point -------------------------------
def pmul(a, b):
    out = [Fr(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return out
def taylor(p_, q_, s_, r0, K):
    r0 = Fr(r0)
    N = pmul(pmul([-r0, Fr(-1)], [p_ * r0 - q_, Fr(p_)]), [s_ * r0 + q_, Fr(s_)])
    D = [p_ * s_ * r0 * r0 + q_ * q_, 2 * p_ * s_ * r0, Fr(p_ * s_)]
    N += [Fr(0)] * (K + 1 - len(N))
    c = []
    for k in range(K + 1):
        v = N[k] - sum(D[j] * c[k - j] for j in (1, 2) if k - j >= 0)
        c.append(v / D[0])
    return c
def U(n, P, Q):
    a, b = 0, 1
    for _ in range(n):
        a, b = b, P * b - Q * a
    return a
def val(x, l):
    x = Fr(x)
    if x == 0: return 10**9
    v = 0; n, d = x.numerator, x.denominator
    while n % l == 0: n //= l; v += 1
    while d % l == 0: d //= l; v -= 1
    return v

# =============================== STP.03 =========================================================
print('== STP.03 ==')
z = sp.symbols('z'); W = -s/p
zr = (s*r + q)/(q - p*r)
f = -q**2/(p*s*r)
guarded('STP.03: f(r) = z0^2/r acts in the step coordinate as z -> W/z; V4 {1,-z,W/z,-W/z} closes as a group',
        lambda: sp.simplify(zr.subs(r, f) - W/zr) == 0 and
        all(sp.simplify(a.subs(z, b) - c) == 0 for a, b, c in
            [(-z, -z, z), (W/z, W/z, z), (-z, W/z, -W/z), (W/z, -z, -W/z), (-W/z, -z, W/z), (-W/z, W/z, -z), (-W/z, -W/z, z)]))
dz = z*(z - 1)*(p*z + s)/(p*z**2 + s)
guarded('STP.03: dt = d ln[(z-1)(z-W)/z] i.e. d/dz ln[...] = 1/(dz/dt) (residues +1 at 1/0... zero set {0,1,inf,W})',
        lambda: sp.simplify(sp.diff(sp.log((z - 1)*(z - W)/z), z) - 1/dz) == 0)
wj = r - q**2/(p*s*r); uj = r + q**2/(p*s*r); z02 = -q**2/(p*s)
guarded('STP.03: e^{-t} = P(r)/r = ps*w + q(p-s) with w = r + z0^2/r;  u^2 - w^2 = -4 z0^2 (u = r - z0^2/r)',
        lambda: sp.simplify((p*r - q)*(s*r + q)/r - (p*s*wj + q*(p - s))) == 0 and sp.simplify(uj**2 - wj**2 - 4*q**2/(p*s)) == 0)
def primes_vec(x):
    out = []
    for l in (2, 3, 7, 11):
        out.append(val(Fr(x), l))
    return out
rows = [primes_vec(Fr(3)), primes_vec(Fr(7, 2)), primes_vec(Fr(11, 3))]
check('STP.03: e^{2chi} = 3, 7/2, 11/3 are multiplicatively independent (rank 3 on primes 2,3,7,11); gravity e^{2chi} = 1',
      sp.Matrix(rows).rank() == 3)
def ep_time(P_, Q_, S_):
    rp, rm = Fr(Q_, P_), Fr(-Q_, S_); z0 = mp.mpc(0, Q_) / mp.sqrt(P_ * S_)
    t = lambda x: mp.log(x / ((x - rp) * (x - rm)))
    d = t(z0) - t(-z0)
    g = mp.atan(mp.sqrt(mp.mpf(S_) / P_))
    return d, g, mp.arg(2 * z0 - (rp + rm))
okE = True
for (P_, Q_, S_) in [(1, 1, 3), (2, 3, 7), (3, 5, 11)]:
    d, g, a2 = ep_time(P_, Q_, S_)
    okE &= abs(mp.exp(d) - mp.exp(-4j * g)) < 1e-30 and abs(a2 - 2 * g) < 1e-30
check('STP.03/28: t(z0) - t(-z0) = -4 i gamma (STP.28 sign; STP.03 gives the magnitude 4 i gamma) and arg(2 z0 - w*) = 2 gamma on 3 members', okE)
g4 = [4 * mp.atan(mp.sqrt(mp.mpf(S_) / P_)) for (P_, Q_, S_) in [(1, 1, 3), (2, 3, 7), (3, 5, 11)]]
check('STP.28: 4A = 4pi/3 (nu), 4.3197 (quark), 4.3581 (lepton) as stated  [computed %s]' % [mp.nstr(x, 7) for x in g4],
      abs(g4[0] - 4*mp.pi/3) < 1e-30 and round(float(g4[1]), 4) == 4.3197 and round(float(g4[2]), 4) == 4.3581)

# =============================== STP.04 =========================================================
print('== STP.04 ==')
def lucas_ok(p_, q_, s_, K=16):
    cm = taylor(p_, q_, s_, Fr(-q_, s_), K); cp = taylor(p_, q_, s_, Fr(q_, p_), K)
    good = True
    for k in range(2, K + 1):
        lm = s_ * Fr(s_, q_ * (p_ + s_)) ** (k - 1) * U(k - 1, 2 * p_, p_ * (p_ + s_))
        lp = (-1) ** (k + 1) * p_ * Fr(p_, q_ * (p_ + s_)) ** (k - 1) * U(k - 1, 2 * s_, s_ * (s_ + p_))
        good &= (cm[k] == lm) and (cp[k] == lp)
    return good
for tr in TRIPLES7:
    guarded('STP.04: closed Lucas form c_k(r-), c_k(r+) for k = 2..16 at %s' % (tr,), lambda tr=tr: lucas_ok(*tr))
def shift_ok(p_, q_, s_):
    cm = taylor(p_, q_, s_, Fr(-q_, s_), 20); cq = taylor(p_, q_, s_, Fr(q_, s_), 20)
    fac = Fr(s_ * s_ * p_, q_ * q_ * (p_ + s_)) ** 2
    return all(cm[k + 4] == (-1) ** k * fac * cq[k] for k in range(2, 17))
check('STP.04: shift law c_{k+4}(-q/s) = (-1)^k (s^2 p/(q^2(p+s)))^2 c_k(+q/s), k = 2..16 at (2,3,7) (factor (98/81)^2)',
      shift_ok(2, 3, 7) and Fr(2 * 49, 81) == Fr(98, 81))
for tr in TRIPLES7[1:]:
    check('STP.04: shift law, same statement, at %s' % (tr,), shift_ok(*tr))
c0 = taylor(2, 3, 7, 0, 16)
check('STP.04: at r = 0, c_{2m+1} = 2(-14/9)^m and c_{2m} = -(15/14)(-14/9)^m for m >= 1 (k <= 16)',
      all(c0[2*m + 1] == 2 * Fr(-14, 9) ** m for m in range(1, 8)) and all(c0[2*m] == -Fr(15, 14) * Fr(-14, 9) ** m for m in range(1, 9)))
cmK = taylor(2, 3, 7, Fr(-3, 7), 72); cmir = taylor(2, 3, 7, Fr(3, 7), 72)
check('STP.04: v_3(c_k) = -3(k-1) at r- = -3/7, k = 2..30', all(val(cmK[k], 3) == -3 * (k - 1) for k in range(2, 31)))
check('STP.04: v_3(c_k) = -3(k-1) also at the mirror point 3/7, k = 2..30 (the text names no point; this reading is mine)', all(val(cmir[k], 3) == -3 * (k - 1) for k in range(2, 31)))
check('STP.04: v_7(c_k) = k + v_7(k-1) at r-, k = 2..60', all(val(cmK[k], 7) == k + val(Fr(k - 1) if k > 1 else 1, 7) for k in range(2, 61)))
check('STP.04: v_7(c_k) = k + v_7(k+3) at 3/7, k = 2..60', all(val(cmir[k], 7) == k + val(Fr(k + 3), 7) for k in range(2, 61)))
a = [5]
for n in range(10): a.append(3 ** (2 ** (n + 2)) - 2 * a[-1] ** 2)
check('STP.04: a_n = 5, 31, 4639, 6079, 1853020114943359 (n = 0..4); a_4 = 383*1983743*2438911',
      a[:5] == [5, 31, 4639, 6079, 1853020114943359] and a[4] == 383 * 1983743 * 2438911)
def V(m, P_, Q_):
    x, y = 2, P_
    if m == 0: return 2
    for _ in range(m - 1): x, y = y, P_ * y - Q_ * x
    return y
check('STP.04: a_n = -V_{2^{n+1}}(4,18)/2^{2^n+1} (n = 0..4)', all(a[n] * 2 ** (2 ** n + 1) == -V(2 ** (n + 1), 4, 18) for n in range(5)))
mpm = mp.mp
check('STP.04: a_n = -3^{2^{n+1}} cos(2^{n+1} gamma), cos 2gamma = -5/9 (n = 0..3, 60 digits)',
      all(abs(a[n] + mp.mpf(3) ** (2 ** (n + 1)) * mp.cos(2 ** (n + 1) * mp.atan(mp.sqrt(mp.mpf(7) / 2)))) < mp.mpf(10) ** (-20) * abs(a[n]) for n in range(4)))
def num(x): return Fr(x).numerator
tower_ok = True; detail = []
for n, an in enumerate(a[:4]):
    for k in range(2, 71):
        lhs = num(cmir[k]) % an == 0
        rhs = (k + 3) % (2 ** (n + 2)) == 0
        if lhs != rhs: tower_ok = False; detail.append((n, k, lhs, rhs))
check('STP.04: a_n | num c_k(3/7) <=> 2^{n+2} | k+3 (n = 0..3, k = 2..70)%s' % (' mismatches ' + str(detail[:4]) if detail else ''), tower_ok)
cp_ = taylor(2, 3, 7, Fr(3, 2), 20)
def first_k(cs, pr, kmax):
    for k in range(2, kmax + 1):
        if num(cs[k]) % pr == 0: return k
check('STP.04: primitive divisors at r- first appear at k = 6 (71), 7 (19), 8 (113), 9 (31), 10 (17,127), 11 (109)',
      [first_k(cmK, pr, 30) for pr in (71, 19, 113, 31, 17, 127, 109)] == [6, 7, 8, 9, 10, 10, 11])
check('STP.04: primitive divisors at r+ first appear at k = 4 (19), 6 (109), 8 (449), 9 (31)',
      [first_k(cp_, pr, 20) for pr in (19, 109, 449, 31)] == [4, 6, 8, 9])
def parity(n):
    x = abs(a[n] + 1); v2 = 0
    while x % 2 == 0: x //= 2; v2 += 1
    v5 = 0
    while x % 5 == 0: x //= 5; v5 += 1
    j = sp.jacobi_symbol
    return v2 == n + 3 and v5 >= 1 and j(-14 % x, x) == (-1) ** (n + 1) and j(-7 % x, x) == (-1) ** (n + 1) and j(2, x) == 1 and j(-1 % x, x) == 1
check('STP.04: parity clock, a_n + 1 = +-2^{n+3} 5 m_n: (-14/m_n) = (-7/m_n) = (-1)^{n+1}, (2/m_n) = (-1/m_n) = 1, n = 5..9',
      all(parity(n) for n in range(5, 10)))

# =============================== STP.28 =========================================================
print('== STP.28 ==')
t = sp.symbols('t')
gtau = sp.simplify((-3*(2*(3*t) - 3) / (2*(7*(3*t) + 3))) / 3)
num_, den_ = sp.fraction(sp.together(gtau))
A_ = sp.Poly(num_, t).all_coeffs(); B_ = sp.Poly(den_, t).all_coeffs()
mat = sp.Matrix([[A_[0], A_[1]], [B_[0], B_[1]]])
mat = mat / sp.gcd(list(mat))
check('STP.28: g in tau = r/3 has matrix [[-2,1],[14,2]] (up to sign), det -18 = -2*3^2',
      mat in (sp.Matrix([[-2, 1], [14, 2]]), sp.Matrix([[2, -1], [-14, -2]])) and mat.det() == -18)
fix_g = sp.solve(sp.Eq(gtau, t), t)
check('STP.28: g fixes the ends (-2 +- 3 sqrt2)/14 = roots of 14x^2 + 4x - 1 (bisector [14,4,-1])',
      set(sp.simplify(x) for x in fix_g) == {sp.simplify((-2 + 3*sp.sqrt(2))/14), sp.simplify((-2 - 3*sp.sqrt(2))/14)}
      and sp.expand(14*t**2 + 4*t - 1).subs(t, (-2 + 3*sp.sqrt(2))/14).simplify() == 0)
ftau = -1/(14*t)
fgtau = sp.simplify(ftau.subs(t, gtau))
fix_fg = sp.solve(sp.Eq(fgtau, t), t)
check('STP.28: fg fixes the roots of 14x^2 - 14x - 1 (bisector [14,-14,-1]) = (7 +- 3 sqrt7)/14',
      set(sp.simplify(x) for x in fix_fg) == {sp.simplify((7 + 3*sp.sqrt(7))/14), sp.simplify((7 - 3*sp.sqrt(7))/14)})
Fpt = sp.I/sp.sqrt(14)
check('STP.28: the reflections sigma g, sigma fg, sigma f-type fix F = i/sqrt14 (conj(g(F)) = F, conj(fg(F)) = F, f(F) = F)',
      sp.simplify(sp.conjugate(gtau.subs(t, Fpt)) - Fpt) == 0 and sp.simplify(sp.conjugate(fgtau.subs(t, Fpt)) - Fpt) == 0
      and sp.simplify(ftau.subs(t, Fpt) - Fpt) == 0)
cus = {'0': sp.Integer(0), 'oo': sp.oo, '1/2': sp.Rational(1, 2), '-1/7': sp.Rational(-1, 7)}
cls = {'0': 1, '-1/7': 7, '1/2': 2, 'oo': 14}                       # gcd(denominator, 14) classes of cusps of Gamma_0(14)
def perm(fn):
    out = {}
    for nm, c in cus.items():
        img = sp.limit(fn, t, sp.oo) if c == sp.oo else sp.simplify(fn.subs(t, c))
        img = sp.oo if img in (sp.oo, sp.zoo, -sp.oo) else sp.nsimplify(img)
        inv = {v: k for k, v in cus.items()}
        out[cls[nm]] = cls[inv[img]]
    return tuple(sorted(out.items()))
def AL(Qn):
    out = {}
    for d in (1, 2, 7, 14):
        out[d] = d * Qn // math.gcd(d, Qn) ** 2
    return tuple(sorted(out.items()))
pf, pg, pfg = perm(ftau), perm(gtau), perm(fgtau)
check('STP.28: V4 {1,f,g,fg} induces on the cusp classes of X0(14) exactly {1, w14, w2, w7}; f = w14 (Fricke)  [f,g,fg = %s]' % ([pf, pg, pfg],),
      {pf, pg, pfg} == {AL(14), AL(2), AL(7)} and pf == AL(14))
def stab_order(P_, Q_, S_):
    z0 = 1j * Q_ / math.sqrt(P_ * S_)
    pts = [0j, None, Q_ / P_ + 0j, -Q_ / S_ + 0j, z0, -z0]
    c = 0.37 + 0.21j
    sp_ = [1 / (x - c) if x is not None else 0j for x in pts]
    import numpy as np
    def mob3(z1, z2, z3):
        return np.array([[z2 - z3, -z1 * (z2 - z3)], [z2 - z1, -z3 * (z2 - z1)]], dtype=complex)
    cnt = 0
    for ia, ib, ic in itertools.permutations(range(6), 3):
        Mm = np.linalg.inv(mob3(sp_[ia], sp_[ib], sp_[ic])) @ mob3(sp_[0], sp_[1], sp_[2])
        good = True
        for j in range(6):
            img = (Mm[0, 0] * sp_[j] + Mm[0, 1]) / (Mm[1, 0] * sp_[j] + Mm[1, 1])
            if min(abs(img - y) for y in sp_) > 1e-8: good = False; break
        cnt += good
    return cnt
check('STP.28: Moebius stabilizer of {0,oo,r+,r-,+-z0} has order 4 at (2,3,7), 4 at (3,5,11) and 24 (octahedron) at (1,1,1)',
      (stab_order(2, 3, 7), stab_order(3, 5, 11), stab_order(1, 1, 1)) == (4, 4, 24))

# =============================== STP.29 =========================================================
print('== STP.29 ==')
rp, rm = Fr(3, 2), Fr(-3, 7)
sig = rp + rm; dl = rp - rm
ust = [(-sig + 2j * 3 / math.sqrt(14)) / dl ** 2, (-sig - 2j * 3 / math.sqrt(14)) / dl ** 2]
A2 = 2 * math.atan(math.sqrt(3.5))
check('STP.29: discriminant (r+ - r-)^2 u^2 + 2 sigma u + 1 has roots u* = (14/27) e^{+-2iA}, |u*| = 1/(r+ - r-); u>0 singularities at Im t = +-2A',
      all(abs(abs(x) - 14 / 27) < 1e-14 for x in ust) and abs(math.atan2(ust[0].imag, ust[0].real) - A2) < 1e-12 and dl == Fr(27, 14))
Tr = 3*r*(5*r + 6)/(14*r**2 + 9)
zeta = -sp.Rational(2, 7)*(r - sp.Rational(3, 2))/(r + sp.Rational(3, 7))
check('STP.29: T(r) = 3r(5r+6)/(14r^2+9) = r + beta; zeta = -(p/s)(r-r+)/(r-r-) satisfies zeta(T r) = zeta(r)^2; T\'(0) = 2, T\'(r+) = T\'(r-) = 0',
      sp.simplify(Tr - (r + beta.subs({p: 2, q: 3, s: 7}))) == 0 and sp.simplify(zeta.subs(r, Tr) - zeta**2) == 0
      and sp.diff(Tr, r).subs(r, 0) == 2 and sp.diff(Tr, r).subs(r, sp.Rational(3, 2)) == 0 and sp.diff(Tr, r).subs(r, sp.Rational(-3, 7)) == 0)
check('STP.30: T(30/11) = 240/169 and X = s(r - r-)/(r - r+) sends r = 30/11 to X = 18 = (18,78) on E14',
      Tr.subs(r, sp.Rational(30, 11)) == sp.Rational(240, 169) and (7*(sp.Rational(30, 11) + sp.Rational(3, 7))/(sp.Rational(30, 11) - sp.Rational(3, 2))) == 18 and 78**2 == 18**3 + 14*18)

# =============================== STP.21 =========================================================
print('== STP.21 ==')
Eb = pari.ellinit([0, 15, 0, -126, 0])         # Y^2 = X(X+21)(X-6)
check('STP.21: j(E_beta) = 19248832/3969 (the twist by 3 is the omega-curve Z.93b); conductor 2016',
      str(Eb[12]) == '19248832/3969' and int(pari.ellglobalred(Eb)[0]) == 2016)
check('STP.21: j = 1728 for {0, +-z0} (y^2 = x(x^2 + 9/14)); j = -32/81 for {r+, +-z0} (y^2 = (x - 3/2)(x^2 + 9/14))',
      str(pari.ellinit([0, 0, 0, pari('9/14'), 0])[12]) == '1728' and str(pari.ellinit([0, pari('-3/2'), 0, pari('9/14'), pari('-27/28')])[12]) == '-32/81')
def rk(A, B):
    return int(pari.ellanalyticrank(pari.ellinit([0, A - B, 0, -A * B, 0]))[0])
check('STP.21: Y^2 = X(X+qs)(X-qp) has rank 0 for (p,q,s) = (2,1,7) and rank 1 for (2,3,7)',
      rk(7, 2) == 0 and rk(21, 6) == 1)
E14 = pari.ellinit([0, 0, 0, 14, 0])
G1, G2 = pari('[2,6]'), pari('[18,78]')
m1G = pari.ellneg(E14, G1)
ptinf = pari.elladd(E14, m1G, pari('[0,0]'))
check('STP.21: r = oo maps to (7, 21) = -G1 + (0,0) on E14', str(ptinf) in ('[7, 21]', '[7, -21]') and str(ptinf) == '[7, 21]')
xx = mp.sqrt(-14 + 0j) * (mp.sqrt(2) + 1)
y2 = xx ** 3 + 14 * xx
check('STP.21: 2-torsion (sqrt(-14),0) is halved at x = sqrt(-14)(sqrt2 + 1) (x(2Q) = sqrt(-14)); (0,0) halves at x^2 = 14',
      abs((xx ** 2 - 14) ** 2 / (4 * y2) - mp.sqrt(-14 + 0j)) < 1e-30)

# =============================== STP.30 =========================================================
print('== STP.30 ==')
sols = sorted((A, B, int(math.isqrt(2 * A**4 + 7 * B**4))) for A in range(1, 60) for B in range(1, 60)
              if math.gcd(A, B) == 1 and math.isqrt(2 * A**4 + 7 * B**4) ** 2 == 2 * A**4 + 7 * B**4)
check('STP.30: solutions of N^2 = 2A^4 + 7B^4, A,B<60 coprime: (1,1,3), (3,1,13), (9,7,173)  [found %s]' % (sols,),
      {(1, 1, 3), (3, 1, 13), (9, 7, 173)} <= set(sols) and set(sols) == {(1, 1, 3), (3, 1, 13), (9, 7, 173)})
check('STP.30: (11,5,14): 11*5^4 + 14 = 83^2 (not a selection)', 11 * 5**4 + 14 == 83**2)
def xsq(P):
    x = pari.ellxy if False else P[0]
    return int(pari.issquare(x / 2))
bad = []
for aa in range(-5, 6):
    for bb in range(-5, 6):
        if aa == 0 and bb == 0: continue
        P = pari.elladd(E14, pari.ellmul(E14, G1, aa), pari.ellmul(E14, G2, bb))
        if len(P) < 2: continue
        inx = (P[0] > 0) and int(pari.issquare(P[0] / 2))
        if bool(inx) != ((aa + bb) % 2 == 1): bad.append((aa, bb))
check('STP.30: x(aG1 + bG2) in 2*Q*^2 exactly when a + b is odd (|a|,|b| <= 5)  [violations %s]' % (bad[:6],), not bad)
t_ = sp.symbols('t_')
Y2 = (sp.Symbol('u') - t_) * (t_ * sp.Symbol('u') + 1) * (sp.Symbol('u')**2 + 1)
check('STP.30: Y^2 = (u-t)(tu+1)(u^2+1) at t = 0 is Y^2 = u^3 + u', sp.expand(Y2.subs(t_, 0) - (sp.Symbol('u')**3 + sp.Symbol('u'))) == 0)
Ec, Ed = pari.ellinit([0, 0, 0, 1, 0]), pari.ellinit([0, 0, 0, -4, 0])
iso = pari.ellisogeny(Ec, pari('[0,0]'))
check('STP.30: y^2 = x^3 - 4x is 2-isogenous to y^2 = x^3 + x (image j = 1728, both conductor 64)',
      str(pari.ellinit(iso[0])[12]) == '1728' and int(pari.ellglobalred(Ec)[0]) == int(pari.ellglobalred(Ed)[0]) == 64)
pari('E14s = ellinit([0,0,0,14,0])')
h1, h2, h12 = [pari('ellheight(E14s,[2,6])'), pari('ellheight(E14s,[18,78])'), pari('ellheight(E14s,[2,6],[18,78])')]
hh = [float(h1), float(h2), float(h12)]
check('STP.30: heights h(G1) = 1.24824, h(G2) = 2.64507, <G1,G2> = -0.57812 (PARI 2.17 normalization)  [computed %s, %s, %s]' % (hh[0], hh[1], hh[2]),
      abs(hh[0] - 1.24824) < 6e-6 and abs(hh[1] - 2.64507) < 6e-6 and abs(hh[2] + 0.57812) < 6e-6)
lem = mp.gamma(mp.mpf(1) / 4) ** 2 / (2 * mp.sqrt(2 * mp.pi))
okP = True
for a_ in (1, 3, 14, 33):
    om = mp.mpf(str(pari('ellinit([0,0,0,%d,0]).omega[1]' % a_)))
    okP &= abs(om - mp.sqrt(2) * lem * mp.mpf(a_) ** (-mp.mpf(1) / 4)) < mp.mpf(10) ** -30
check('STP.30: period law Omega(y^2 = x^3 + ax) = sqrt2 * varpi * a^(-1/4), a = 1,3,14,33 to 30 digits; Omega(E14) = varpi (2/7)^(1/4)',
      okP and abs(mp.mpf(str(pari('E14s.omega[1]'))) - lem * (mp.mpf(2) / 7) ** (mp.mpf(1) / 4)) < mp.mpf(10) ** -30)
reg = h1 * h2 - h12 * h12
check('STP.30: Reg(E14) = 2.967456798443183901, Omega = 1.917013667193226974, c2 = c7 = 2 (type III at 7)  [Reg computed %s]' % str(reg)[:22],
      abs(mp.mpf(str(reg)) - mp.mpf('2.967456798443183901')) < mp.mpf(10) ** -17 and
      abs(mp.mpf(str(pari('E14s.omega[1]'))) - mp.mpf('1.917013667193226974')) < mp.mpf(10) ** -17 and
      int(pari.elllocalred(E14, 2)[3]) == 2 and int(pari.elllocalred(E14, 7)[3]) == 2)

# =============================== STP.34 =========================================================
print('== STP.34 ==')
def Emin_twist_cond(p_, q_, s_):
    m_ = p_ + s_
    E = pari.ellinit([0, -4 * m_, 0, 4 * s_ * m_, 0])
    D = pari.ellminimaltwist(E)
    return int(pari.ellglobalred(pari.ellinit(pari.elltwist(E, D)))[0])
conds = [Emin_twist_cond(*t3) for t3 in [(1, 1, 3), (2, 3, 7), (3, 5, 11), (4, 7, 15)]]
check('STP.34: minimal-twist conductors of E0 (X0(2) factor): nu 96, quark 896, lepton 413952, k=4 21660  [computed %s]' % (conds,),
      conds == [96, 896, 413952, 21660])
Ea126 = pari.ellinit([0, 0, 0, 126, 0]); P735 = pari('[7,35]')
check('STP.34: y^2 = x^3 + 126x has N = 112896, rank 1, (7,35) on it, of infinite order and saturated',
      int(pari.ellglobalred(Ea126)[0]) == 112896 and int(pari.ellisoncurve(Ea126, P735)) == 1 and int(pari.ellorder(Ea126, P735)) == 0
      and int(pari.ellrank(Ea126)[0]) == 1 and str(pari.ellsaturation(Ea126, [P735], 200)) == '[[7, 35]]')
Nu1, Nu2 = pari.ellinit([0, -1, 0, -2, 0]), pari.ellinit([0, 0, 0, -21, -20])
check('STP.34: nu factors E1 = [0,-1,0,-2,0] (N = 96, torsion (Z/2)^2, rank 0), twist [0,0,0,-21,-20] (N = 288, rank 1), common j = 21952/9',
      int(pari.ellglobalred(Nu1)[0]) == 96 and str(pari.elltors(Nu1)[1]) == '[2, 2]' and int(pari.ellanalyticrank(Nu1)[0]) == 0
      and int(pari.ellglobalred(Nu2)[0]) == 288 and int(pari.ellanalyticrank(Nu2)[0]) == 1
      and str(Nu1[12]) == str(Nu2[12]) == '21952/9')
Fp_, Fs_ = beta.subs({p: p, s: s}), None
Fpqs = lambda P_, S_: lambda x: x + (-x * (P_ * x - 1) * (S_ * x + 1) / (P_ * S_ * x**2 + 1))
rr = sp.symbols('rr')
sw = sp.simplify((-(-rr) * (s * (-rr) - q) * (p * (-rr) + q) / (p * s * rr**2 + q**2)).subs({p: s, s: p}) )  # placeholder not used
bf = beta.subs(r, rr)
bswap = sp.simplify(bf.subs({p: s, s: p}, simultaneous=True).subs(rr, -rr))
check('STP.34: Fricke p <-> s: F_{s,q,p}(-r) = -F_{p,q,s}(r) (symbolic, all p,q,s)',
      sp.simplify((-rr + bswap) - (-(rr + bf))) == 0)
def split_law(k):
    p_, q_, s_ = k, 2 * k - 1, 4 * k - 1; m_ = p_ + s_
    f = pari('-x*(%d*x-%d)*(%d*x+%d)*(%d*x^2+%d)' % (p_, q_, s_, q_, p_ * s_, q_ * q_))
    E0 = pari.ellinit([0, -4 * m_, 0, 4 * s_ * m_, 0]); X = pari('x'); good = True; nsp = 0
    for l in pari.primes([5, 400]):
        l = int(l)
        if (2 * p_ * q_ * s_ * m_) % l == 0: continue
        if int(pari.kronecker(p_ * m_ % l, l)) != 1: continue
        a_ = int(pari.ellap(E0, l)); cp = pari.hyperellcharpoly(pari.Mod(1, l) * f)
        sg = int(pari.kronecker(s_ * m_ % l, l))
        good &= any(cp == (X**2 - e * a_ * X + l) * (X**2 - e * sg * a_ * X + l) for e in (1, -1))
        nsp += 1
    return good, nsp
res = [split_law(k) for k in range(1, 7)]
check('STP.34: splitting law, l split in K = Q(sqrt(p(p+s))): P_l = (x^2 - a x + l)(x^2 - (s(p+s)/l) a x + l) up to the twist sign, k = 1..6, l < 400  [%s primes]' % sum(n for _, n in res),
      all(g for g, _ in res))
def inert_zero(k):
    p_, q_, s_ = k, 2 * k - 1, 4 * k - 1; m_ = p_ + s_
    f = pari('-x*(%d*x-%d)*(%d*x+%d)*(%d*x^2+%d)' % (p_, q_, s_, q_, p_ * s_, q_ * q_)); n = 0
    for l in pari.primes([5, 400]):
        l = int(l)
        if (2 * p_ * q_ * s_ * m_) % l == 0: continue
        if any(int(pari.kronecker(d % l, l)) == -1 for d in (p_ * s_, p_ * m_, s_ * m_)):
            cp = pari.hyperellcharpoly(pari.Mod(1, l) * f)
            if int(pari.polcoef(cp, 3)) != 0: return False
            n += 1
    return True
check('STP.34: a_l = 0 (trace of Frobenius on J) whenever l is inert in one of Q(sqrt ps), Q(sqrt p(p+s)), Q(sqrt s(p+s)); rungs k = 1..9, l < 400',
      all(inert_zero(k) for k in range(1, 10)))
def y_of_w(w):
    f = lambda y: (lambda qq: (1 / qq) * mp.nprod(lambda n: ((1 - qq**n) / (1 - qq**(2 * n))) ** 24, [1, mp.inf]))(mp.e ** (-2 * mp.pi * y)) - 64 * w
    return mp.findroot(f, 0.6)
mp.mp.dps = 20
ys = [y_of_w(mp.mpf(1) / 3), y_of_w(mp.mpf(2) / 7), y_of_w(mp.mpf(3) / 11), y_of_w(mp.mpf(4) / 15), y_of_w(mp.mpf(1))]
mp.mp.dps = 40
check('STP.34: rungs at tau = i y on X0(2) with 64 w = (eta(tau)/eta(2 tau))^24: y = 0.58508 (nu), 0.57026 (quark), 0.56590 (lepton), 0.56381 (k=4); Fricke point 0.70711  [computed %s]' % [mp.nstr(y, 6) for y in ys],
      [round(float(y), 5) for y in ys] == [0.58508, 0.57026, 0.56590, 0.56381, 0.70711])

# =============================== STP.06 =========================================================
print('== STP.06 ==')
v, aK = sp.symbols('v a')
quart = 1 - 6*v**2 + 8*aK*v**3 - 3*aK**2*v**4
check('STP.06: Kerr disc_v(1 - 6v^2 + 8av^3 - 3a^2v^4) = -6912 a^2 (a-1)^2 (a+1)^2',
      sp.simplify(sp.discriminant(quart, v) + 6912*aK**2*(aK - 1)**2*(aK + 1)**2) == 0)
P_, e_ = sp.symbols('P e', positive=True)
g2 = ((P_ - 6)**2 + 12*e_**2)/(12*P_**2); g3 = (P_ - 6)*((P_ - 6)**2 - 36*e_**2)/(216*P_**3)
Dl = sp.factor(sp.simplify(g2**3 - 27*g3**2))
check('STP.06: Delta = g2^3 - 27 g3^2 vanishes on e = 0 and on p = 6 +- 2e (l = (6 +- 2e) M); g2 = 0 only at e = 0, p = 6; lambda = 1/2 on the ISCO family p = 6(1+e)',
      sp.simplify(Dl.subs(e_, 0)) == 0 and sp.simplify(Dl.subs(P_, 6 + 2*e_)) == 0 and sp.simplify(Dl.subs(P_, 6 - 2*e_)) == 0
      and sp.solve(sp.Eq((P_ - 6)**2 + 12*e_**2, 0), [P_, e_], dict=True) in ([{P_: 6, e_: 0}], [])
      and sp.simplify((4*e_/(P_ - 6 + 2*e_)).subs(P_, 6*(1 + e_)) - sp.Rational(1, 2)) == 0)
X_, c_ = sp.symbols('X c')
ul = X_/2 + sp.Rational(1, 6)
cub = sp.expand(sp.expand(4*(2*ul**3 - ul**2 + c_)) / 4 * 4)   # (x')^2 = 4 (u')^2 with x = 2u - 1/3
cub = sp.expand(4*(2*ul**3 - ul**2 + c_))
# x = 2u - 1/3  =>  u = x/2 + 1/6 ;  (x')^2 = x^3 - x/3 - 2/27 + 4c ;  x = 4 wp: (wp')^2 = 4 wp^3 - wp/12 - (2/27 - 4c)/16
G2l = sp.Rational(1, 12); G3l = (sp.Rational(2, 27) - 4*c_)/16
check('STP.06: light: g2 = 1/12 identically, g3 = 0 at c = 1/b^2 = 1/54 (b^2 = 54 M^2), turning point u = 1/6M',
      sp.expand(cub - (X_**3 - X_/3 - sp.Rational(2, 27) + 4*c_)) == 0 and sp.simplify(G3l.subs(c_, sp.Rational(1, 54))) == 0
      and (2*sp.Rational(1, 6)**3 - sp.Rational(1, 6)**2 + sp.Rational(1, 54)) == 0)
phi_par = 2*mp.sqrt(3)*lem
check('STP.06: lemniscate constant 2.62205755, parabolic orbit Phi = 2 sqrt3 varpi = 9.0830738, deflection 340.42 degrees',
      round(float(lem), 8) == 2.62205755 and round(float(phi_par), 7) == 9.0830738 and round(float(mp.degrees(phi_par - mp.pi)), 2) == 340.42)
Rr = sp.symbols('R')
check('STP.06: Re t = (3/2) ln 2 at R = 2, 4 and ln 3 at R = 3 (t = 1/2 ln(R(R-6))); t(3) = ln3 + i pi/2',
      all(abs(mp.re(mp.log(mp.mpc(Rv * (Rv - 6)))) / 2 - tv) < 1e-30 for Rv, tv in [(2, 1.5 * mp.log(2)), (4, 1.5 * mp.log(2)), (3, mp.log(3))])
      and abs(mp.im(mp.log(mp.mpc(-9)) / 2) - mp.pi / 2) < 1e-30)
check('STP.06: {n >= 2 : phi(n) <= 2} = {2, 3, 4, 6}', [n for n in range(2, 500) if sp.totient(n) <= 2] == [2, 3, 4, 6])

# =============================== STP.08 =========================================================
print('== STP.08 ==')
def n_ord(P_):
    return len([aa for aa in range(1, int(2 * math.sqrt(P_)) + 1) if aa % P_ != 0])
check('STP.08: ordinary Weil classes (|a| coprime to p, |a| <= 2 sqrt p): p = 2 -> 1 (D = -7), p = 3 -> 2 (D = -11, -8), p = 5 -> 4; p = 2 is the only prime with one class (p < 200)',
      n_ord(2) == 1 and n_ord(3) == 2 and n_ord(5) == 4 and [P_ for P_ in sp.primerange(2, 200) if n_ord(P_) == 1] == [2]
      and {1 - 4*2, 1 - 4*3, 4 - 4*3} == {-7, -11, -8})
check('STP.08: eps14 = 15 + 4 sqrt14 = (sqrt8 + sqrt7)^2, cosh(R/2) = 2 sqrt2, sinh(R/2) = sqrt7; pi\' (k=7): (2 sqrt7 + 3 sqrt3)^2 = eps21^3 with eps21 = (5 + sqrt21)/2',
      sp.expand((2*sp.sqrt(2)) ** 2 - 1) == 7 and sp.simplify(sp.expand((sp.sqrt(8) + sp.sqrt(7)) ** 2) - (15 + 4*sp.sqrt(14))) == 0
      and sp.simplify(sp.expand((2*sp.sqrt(7) + 3*sp.sqrt(3)) ** 2) - sp.expand(((5 + sp.sqrt(21)) / 2) ** 3)) == 0 and 28 - 1 == 27)
pell = [k for k in range(1, 2001) if (2*k - 1)**2 * ((4*k - 1) - k)**2 - k*(4*k - 1)*k**4 == 1]
check('STP.08: Pell q^2 (s-p)^2 - p s p^4 = 1 on the ladder (k, 2k-1, 4k-1) holds only at k = 1, 2 (k <= 2000)  [solutions %s]' % (pell,), pell == [1, 2])

# =============================== STP.10 =========================================================
print('== STP.10 ==')
check('STP.10: Catalan: q^2 - 2^q = 1 only at q = 3 (q <= 300); neighbours miss by one: (2,2,3): p+s = 5 vs q^2 = 4; (2,4,15): 17 vs 16',
      [qq for qq in range(1, 301) if qq * qq - 2 ** qq == 1] == [3] and (2 + 3, 2 * 2) == (5, 4) and (2 + 15, 4 * 4) == (17, 16))
check('STP.10: (p,q,s) = (2,3,7) = (|F2|, |P1(F2)|, |P2(F2)|) and |P1(Z/14)| = 24 = #X(F8)',
      (2, 3, 7) == (2, 2 + 1, 4 + 2 + 1) and 14 * (1 + Fr(1, 2)) * (1 + Fr(1, 7)) == 24)

# =============================== STP.32 =========================================================
print('== STP.32 ==')
mp.mp.dps = 25
Phi = lambda psi: mp.re(mp.quad(lambda x: 2 * x / mp.sqrt(abs(mp.sin(2 * x * x))), [0, mp.sqrt(psi)]))   # t = x^2 removes the endpoint singularity
lemP = mp.gamma(mp.mpf(1) / 4) ** 2 / (2 * mp.sqrt(2 * mp.pi))
dlt = lambda P_, S_: mp.atan(mp.sqrt(mp.mpf(S_) / P_))
rungs = {'nu': (1, 3), 'quark': (2, 7), 'lepton': (3, 11), 'k4': (4, 15), 'k5': (5, 19)}
aG = {nme: Phi(dlt(*ps_)) / (2 * lemP) for nme, ps_ in rungs.items()}
check('STP.32: varpi_lem = 2.62205755429; a(G1) = Phi(delta)/(2 varpi_lem) = 0.301122 (nu), 0.307892 (quark), 0.309908 (lepton)  [computed %s]' % [mp.nstr(aG[n], 6) for n in ('nu', 'quark', 'lepton')],
      abs(Phi(mp.pi / 2) - lemP) < 1e-9 and abs(lemP - mp.mpf('2.62205755429')) < 1e-10 and abs(aG['nu'] - mp.mpf('0.301122')) < 6e-7 and abs(aG['quark'] - mp.mpf('0.307892')) < 6e-7 and abs(aG['lepton'] - mp.mpf('0.309908')) < 6e-7)
dens = {n: 2 * aG[n] for n in aG}
check('STP.32: rational-point flow fractions Phi(delta)/varpi_lem = 0.61578 (quark), 0.60224 (nu), 0.61982 (lepton)',
      abs(dens['quark'] - mp.mpf('0.61578')) < 6e-6 and abs(dens['nu'] - mp.mpf('0.60224')) < 6e-6 and abs(dens['lepton'] - mp.mpf('0.61982')) < 6e-6)
w_inf = Fr(1, 4)
dinf = mp.atan(2)
UVR = {n: 1 - dens[n] for n in dens}; UVR['inf'] = 1 - Phi(dinf) / lemP
check('STP.32: UV fractions (real density): nu 0.3978, quark 0.3842, lepton 0.3802, k=4 0.3782, k=5 0.3771, k->oo 0.3727  [computed %s]' % [mp.nstr(UVR[n], 5) for n in ('nu', 'quark', 'lepton', 'k4', 'k5', 'inf')],
      [round(float(UVR[n]), 4) for n in ('nu', 'quark', 'lepton', 'k4', 'k5', 'inf')] == [0.3978, 0.3842, 0.3802, 0.3782, 0.3771, 0.3727])
def alphaC(w):
    w = mp.mpf(w)
    return 2 / lemP ** 2 * mp.quad(lambda sg: mp.ellipk(sg ** 4), [0, mp.sqrt(w)])   # K(sigma^2) = K of modulus sigma^2 (parameter sigma^4), as the 3F2 form requires
def alphaC3(w):
    w = mp.mpf(w)
    return mp.pi / lemP ** 2 * mp.sqrt(w) * mp.hyp3f2(0.5, 0.5, 0.25, 1, 1.25, w ** 2)
ws = [mp.mpf(1) / 3, mp.mpf(2) / 7, mp.mpf(3) / 11, mp.mpf(4) / 15, mp.mpf(5) / 19, mp.mpf(1) / 4]
ac = [alphaC(w) for w in ws]
check('STP.32: int_0^1 K(sigma^2) d sigma = varpi_lem^2/4 = Gamma(1/4)^4/(32 pi) (modulus sigma^2)', abs(mp.quad(lambda sg: mp.ellipk(sg ** 4), [0, 1]) - lemP ** 2 / 4) < 1e-18 and abs(lemP ** 2 / 4 - mp.gamma(mp.mpf(1) / 4) ** 4 / (32 * mp.pi)) < 1e-20)
check('STP.32: area fractions alpha_C: nu 0.2653, quark 0.2453, lepton 0.2395, k=4 0.2368, k=5 0.2352, k->oo (w = 1/4) 0.2292; 3F2 form agrees; alpha_C(1) = 1/2  [computed %s]' % [mp.nstr(x, 5) for x in ac],
      [round(float(x), 4) for x in ac] == [0.2653, 0.2453, 0.2395, 0.2368, 0.2352, 0.2292]
      and all(abs(alphaC(w) - alphaC3(w)) < 1e-15 for w in ws) and abs(alphaC(1) - mp.mpf(1) / 2) < 1e-15)
check('STP.32: Haar length L(w) = (4/sqrt s) K(m), m = (1 - sqrt(1-w^2))/2, L(1) = 2 omega_1 (p = s = 1: omega_1 = sqrt2 varpi_lem)',
      abs(4 * mp.ellipk(mp.mpf(1) / 2) - 2 * mp.sqrt(2) * lemP) < 1e-18)
check('STP.32: clock on E\': Phi(pi/2 - psi) = varpi_lem - Phi(psi); cos psi\' = 2 sqrt(ps)/(p+s) = sech chi, psi\' = gd chi = 2 delta - pi/2 (quark)',
      abs(Phi(mp.pi / 2 - dlt(2, 7)) - (lemP - Phi(dlt(2, 7)))) < 1e-12 and abs(mp.cos(2 * dlt(2, 7) - mp.pi / 2) - 2 * mp.sqrt(14) / 9) < 1e-20)
mp.mp.dps = 40
cnt = tot = 0
Ept = pari.ellinit([0, 0, 0, 14, 0]); Tt = pari('[0,0]')
for mm in range(-9, 10):
    for nn in range(-9, 10):
        P = pari.elladd(E14, pari.ellmul(E14, G1, mm), pari.ellmul(E14, G2, nn))
        for P2 in (P, pari.elladd(E14, P, Tt)):
            if len(P2) < 2: continue
            tot += 1; cnt += int(P2[0] > 2)
check('STP.32: direct count of 721 points mG1 + nG2 + eps T (|m|,|n| <= 9): fraction flowing to r+ (x > 2) = 0.61581  [counted %d of %d = %.5f]' % (cnt, tot, cnt / tot),
      tot == 721 and round(cnt / tot, 5) == 0.61581)

# =============================== STP.35 =========================================================
print('== STP.35 ==')
def level_u(a_, b_):
    e2 = 4 if b_ % 2 == 0 else (3 if a_ % 2 == 0 else 6)
    Nn = 2 ** e2
    for l, ex_ in sp.factorint(a_ * b_).items():
        if l != 2: Nn *= l
    for l, ex_ in sp.factorint(a_**2 + b_**2).items():
        if l != 2 and ex_ % 2 == 1: Nn *= l
    return Nn
check('STP.35: level formula N_u: 2/7 -> 2968, 4/5 -> 1640, 2/9 -> 2040, 1/9 -> 7872  [formula gives %s]' % ([level_u(2, 7), level_u(4, 5), level_u(2, 9), level_u(1, 9)],),
      [level_u(2, 7), level_u(4, 5), level_u(2, 9), level_u(1, 9)] == [2968, 1640, 2040, 7872])
def cond_genus2(a_, b_, q_=1):
    P_, S_ = a_ * a_, b_ * b_
    f = pari('-x*(%d*x-%d)*(%d*x+%d)*(%d*x^2+%d)' % (P_, q_, S_, q_, P_ * S_, q_ * q_))
    return int(pari.genus2red(f)[0])
cg = {(2, 7): None}
for (a_, b_) in [(2, 7), (4, 5), (2, 9), (1, 9)]:
    cg[(a_, b_)] = cond_genus2(a_, b_)
check('STP.35: ODD part of cond J_u equals odd part of N_u^2 via genus2red (u = 2/7, 4/5, 2/9, 1/9, q = 1; genus2red returns no 2-part, so 2^6, 2^6... not tested)  [genus2red %s vs N_u^2 %s]' % ([cg[k] for k in [(2, 7), (4, 5), (2, 9), (1, 9)]], [level_u(*k) ** 2 for k in [(2, 7), (4, 5), (2, 9), (1, 9)]]),
      all(cg[k] == (level_u(*k) // 2 ** sp.multiplicity(2, level_u(*k))) ** 2 for k in [(2, 7), (4, 5), (2, 9), (1, 9)]))
CM = [0, 1728, -3375, 8000, -32768, 54000, 287496, -12288000, 16581375, -884736, -884736000, -147197952000, -262537412640768000]
w_ = sp.symbols('w_')
jfg = 64*(w_ + 4)**3/w_**2; jg = 64*(4*w_ + 1)**3/w_
sol = set()
for jc in CM:
    for J_ in (jfg, jg):
        nn, dd = sp.fraction(sp.together(J_ - jc))
        for rt in sp.Poly(nn, w_).ground_roots() if False else sp.roots(sp.Poly(nn, w_), filter='Q'):
            sol.add(sp.Rational(rt))
sol = {x for x in sol if x != 0}
check('STP.35: rational w with a CM factor (13 CM j): {-64, -4, -1, -1/4, -1/64, 1/8, 1, 8}; with p, s > 0 only 1, 8, 1/8  [found %s]' % (sorted(sol),),
      sol == {-64, -4, -1, sp.Rational(-1, 4), sp.Rational(-1, 64), sp.Rational(1, 8), 1, 8})
Ea32, Eb64 = pari.ellinit([0, 0, 0, -1, 0]), pari.ellinit([0, 0, 0, -4, 0])
LL = mp.mpf(str(pari.lfun(pari.lfuncreate(Ea32), 1))) * mp.mpf(str(pari.lfun(pari.lfuncreate(Eb64), 1)))
check('STP.35: at w = 1/8: L(J,1) = L(E_32a,1) L(E_64a,1) = varpi_lem^2/(8 sqrt2) = 0.6076863  [computed %s]' % mp.nstr(LL, 9),
      abs(LL - lemP ** 2 / (8 * mp.sqrt(2))) < 1e-12 and round(float(LL), 7) == 0.6076863)
angs = [180 - 2 * math.degrees(math.atan(math.sqrt(sv / pv))) for (pv, sv) in [(2, 7), (1, 3), (3, 11)]] + \
       [180 - 2 * math.degrees(math.atan(2)), 180 - 2 * math.degrees(math.atan(math.sqrt(8))), 180 - 2 * math.degrees(math.atan(math.sqrt(2)))]
check('STP.35: angle (A1, A3) = pi - 2 delta: 56.251 (quark), 60 (nu), 55.150 (lepton), 53.130 (limit), 38.942 (w = 1/8), 70.529 (w = 1/2)  [computed %s]' % [round(x, 3) for x in angs],
      [round(angs[0], 3), round(angs[1], 3), round(angs[2], 3), round(angs[3], 3), round(angs[4], 3), round(angs[5], 3)] == [56.251, 60.0, 55.150, 53.130, 38.942, 70.529])
jn = sp.numer(sp.together(64*(4*w_**2 + 1)**3/w_**2 - 1728))
fib = lambda poly: sorted(m_ for fa, m_ in sp.sqf_list(poly, w_)[1] for _ in range(sp.degree(fa, w_)))
pat1728, pat0 = fib(jn), fib(sp.numer(64*(4*w_**2 + 1)**3/w_**2))
ord_inf = sp.degree(64*(4*w_**2 + 1)**3, w_) - 2; ord_zero = 2
check('STP.35: u -> 64(4u^2+1)^3/u^2: degree 6; fibre over 0 = (3,3); over oo = (2,4) (pole orders at u = 0 and u = oo); over 1728 = (1,1,2,2)  [computed 0: %s, oo: %s, 1728: %s]' % (pat0, sorted([ord_zero, ord_inf]), pat1728),
      sp.degree(jn, w_) == 6 and pat0 == [3, 3] and sorted([ord_zero, ord_inf]) == [2, 4] and pat1728 == [1, 1, 2, 2])
pari('K = bnfinit(y^2 - 2, 1); d = Mod(3 - y, y^2 - 2); E1 = ellinit([0,0,0,-180*d^2,-432*d^3], K); Lf = lfuncreate(E1)')
Lp = mp.mpf(str(pari('lfun(Lf, 1, 1)')))
check('STP.35: quark L\'(J,1) = L\'(E1/Q(sqrt2),1) = 13.0275047282072  [computed %s]' % mp.nstr(Lp, 16), abs(Lp - mp.mpf('13.0275047282072')) < 1e-12)
E0lep = pari.ellinit([0, -4 * 14, 0, 4 * 11 * 14, 0])
check('STP.35: lepton E0 has j = 778688/363 (= 64(4w+1)^3/w, w = 3/11)  [computed %s]' % E0lep[12],
      str(E0lep[12]) == '778688/363' and Fr(64) * (Fr(12, 11) + 1) ** 3 / Fr(3, 11) == Fr(778688, 363))

# =============================== STP.36 =========================================================
print('== STP.36 ==')
def forms(p_, q_, s_, L=1500):
    m_ = p_ + s_
    f = pari('-x*(%d*x-%d)*(%d*x+%d)*(%d*x^2+%d)' % (p_, q_, s_, q_, p_ * s_, q_ * q_))
    E0 = pari.ellinit([0, -4 * m_, 0, 4 * s_ * m_, 0]); X = pari('x'); good = True; n = 0
    for l in pari.primes([5, L]):
        l = int(l)
        if (2 * p_ * q_ * s_ * m_) % l == 0: continue
        a_ = int(pari.ellap(E0, l)); cp = pari.hyperellcharpoly(pari.Mod(1, l) * f)
        c1, c2 = int(pari.kronecker(p_ * s_ % l, l)), int(pari.kronecker(p_ * m_ % l, l))
        if c1 == 1 and c2 == 1: good &= any(cp == (X**2 - e * a_ * X + l) ** 2 for e in (1, -1))
        elif c1 == 1 and c2 == -1: good &= cp == (X**2 - l) ** 2 + a_ * a_ * X**2
        else: good &= cp == (X**2 + l) ** 2 - a_ * a_ * X**2
        n += 1
    return good, n
t9 = [(1, 1, 3), (2, 3, 7), (3, 5, 11), (4, 7, 15), (5, 9, 19), (1, 1, 1), (3, 2, 1), (2, 5, 23), (5, 3, 4)]
fr = []
for tr in t9:
    fr.append(forms(*tr))
check('STP.36: Frobenius polynomial has one of three forms by class ((ps/l),(pm/l)) = (1,1): (T^2 - tT + l)^2; (1,-1): (T^2 - l)^2 + a^2 T^2; (-1,*): (T^2 + l)^2 - a^2 T^2, a = a_l(E0); 9 triples, l < 1500  [primes %d, failing triples %s]' % (sum(n for _, n in fr), [t9[i] for i, (g, _) in enumerate(fr) if not g]),
      all(g for g, _ in fr))
def odd_cond(k):
    p_, q_, s_ = k, 2 * k - 1, 4 * k - 1; m_ = p_ + s_
    f = pari('-x*(%d*x-%d)*(%d*x+%d)*(%d*x^2+%d)' % (p_, q_, s_, q_, p_ * s_, q_ * q_))
    N = int(pari.genus2red(f)[0])
    pred = {}
    for l in sp.primefactors(p_ * q_ * s_ * m_):
        if l == 2: continue
        vm, vq, vps = sp.multiplicity(l, m_), sp.multiplicity(l, q_), sp.multiplicity(l, p_ * s_)
        pred[l] = 2 if vm % 2 else (4 if vq % 2 else (3 if vps % 2 else (2 if p_ * s_ % l == 0 else 0)))
    got = {l: sp.multiplicity(l, N) for l in sp.primefactors(N) if l != 2}
    return {l: e for l, e in pred.items() if e} == got
t_start = time.time(); badk = []
for kk in range(2, 41):
    if time.time() - t_start > 150: badk.append('timeout at %d' % kk); break
    try:
        if not odd_cond(kk): badk.append(kk)
    except Exception as ex:
        badk.append((kk, repr(ex)[:40]))
check('STP.36: odd-part conductor exponents of J_k (2 if v(p+s) odd, 4 if v(q) odd, 3 if v(ps) odd, 2 if l | ps, else 0), k = 2..40, via genus2red  [failures %s]' % (badk,), not badk)

# ================================================================================================
print('\n%d/%d passed in %.0f s' % (sum(ok), len(ok), time.time() - T0))
assert all(ok)
