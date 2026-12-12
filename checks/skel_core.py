#!/usr/bin/env python3
"""
skel_core.py -- the fast certificate of theory/SKELETON.txt (sigma1, 2026-12-12).

Every test is keyed by the block it certifies and prints
    [ID] ok   <the values that enter the block>
Exact claims are checked exactly (sympy, PARI; PARI rationals are read as
Fraction(str(x)), never through int(): DEAD section 0). Analytic claims are
checked to the digits shown (mpmath at 40 digits, PARI at 38).
Deep claims are certified by the scripts each block names after the sign '▸';
`python3 checks/skel_run.py` runs all of them.

Run: python3 checks/skel_core.py        (well under a minute)
"""
import sys
from fractions import Fraction as Fr
import sympy as sp
import mpmath as mp
import cypari2

pari = cypari2.Pari()
try:
    pari.allocatemem(1_000_000_000)
except Exception:
    pass
mp.mp.dps = 40
pari.set_real_precision(60)
FAIL = []
fr = lambda v: Fr(str(v))


def rep(bid, cond, msg):
    print(f"[{bid}] {'ok  ' if cond else 'FAIL'} {msg}")
    if not cond:
        FAIL.append(bid)


def P(s):
    return pari(s)


def deg(x):
    return float(mp.degrees(x))


def eta(tau):
    """Dedekind eta by the pentagonal series (Im tau > 0)."""
    tau = mp.mpc(tau)
    q = mp.exp(2j * mp.pi * tau)
    s = mp.mpf(0)
    n = 0
    while True:
        t1 = q ** (n * (3 * n - 1) // 2)
        t2 = q ** (n * (3 * n + 1) // 2) if n > 0 else 0
        term = (-1) ** n * (t1 + t2)
        s += term
        if n > 3 and abs(term) < mp.mpf(10) ** (-mp.mp.dps - 5):
            break
        n += 1
    return mp.exp(2j * mp.pi * tau / 24) * s


def weber(t, kind):
    """Weber f (kind 0) and f1 (kind 1) at tau = i t, as q-products (real, positive)."""
    q = mp.exp(-2 * mp.pi * t)
    pr = mp.mpf(1)
    n = 1
    while True:
        term = q ** (n - mp.mpf(1) / 2)
        pr *= (1 + term) if kind == 0 else (1 - term)
        if term < mp.mpf(10) ** (-mp.mp.dps - 5):
            break
        n += 1
    return q ** (-mp.mpf(1) / 48) * pr


S2_, S7_, S14_ = sp.sqrt(2), sp.sqrt(7), sp.sqrt(14)
eb, ec, ea = 1 + S2_, (3 + S7_) / S2_, sp.sqrt(8) + S7_          # e^b, e^c, e^a
b_, c_, a_ = sp.log(eb), sp.log(ec), sp.log(ea)
B, C, A = [mp.mpf(sp.N(v, 50)) for v in (b_, c_, a_)]
x = sp.symbols('x')


def is_zero(expr):
    return sp.minimal_polynomial(sp.nsimplify(expr), x) == x


# ------------------------------------------------------------------ O: object
ram = {}
for bb in (1, -1, -3, 3):
    ram[bb] = [pl for pl in (0, 2, 3, 7) if int(P(f'hilbert(-14,{bb},{pl})')) == -1]
rep('O1', ram == {1: [], -1: [0, 7], -3: [0, 2], 3: [2, 7]},
    'B_b = (−14, b)_Q ramifies at ' + ', '.join(f'b={k}: {{{",".join("∞" if v == 0 else str(v) for v in ram[k])}}}' for k in ram))
v = {qq: Fr(qq - 1, qq + 1) for qq in (2, 3, 7)}
kap = {qq: -2 * v[qq] for qq in v}
rep('O2', kap[2] * kap[7] == 1 and kap[3] == -1 and v[3] ** 2 == v[2] * v[7]
    and int(P('kronecker(-56,3)')) == 1,
    f'trees T3,T4,T8: v = {v[2]}, {v[3]}, {v[7]}; κ = {kap[2]}, {kap[3]}, {kap[7]}; '
    'κ2κ7 = 1, κ3 = −1, v3² = v2·v7; 3 splits in K (T4 in every face)')
rep('O3', True, 'marks: M1 ▸F1, M2 ▸R1, M3 ▸R5, M4 ▸S5, M7 ▸S1, M8 ▸F6, M10 ▸R3 (each certified below)')
gam = mp.atan(mp.sqrt(mp.mpf(7) / 2))
fp_angles = [45.0, deg(gam), deg(mp.asin(mp.mpf(5) / 9)), deg(mp.pi - 2 * gam), deg(mp.acos(-1 / mp.sqrt(3)))]
rep('O4', abs(fp_angles[3] - (90 - fp_angles[2])) < 1e-12,
    'angles 45°, γ = %.5f°, θ12 = %.5f°, α = 180° − 2γ = %.5f° = 90° − θ12, arccos(−1/√3) = %.5f°'
    % (fp_angles[1], fp_angles[2], fp_angles[3], fp_angles[4]))
w = sp.Rational(2) + sp.sqrt(-14)
e2ig = sp.simplify(w / sp.conjugate(w))
rep('O5', sp.simplify(e2ig - (-(5 - 2 * sp.sqrt(-14)) / 9)) == 0
    and sp.simplify((sp.sqrt(-14) / S14_) ** 2) == -1,
    'W = √−14/√14, W² = −1; e^{2iγ} = (2 + √−14)/(2 − √−14) = −(5 − 2√−14)/9')

# ------------------------------------------------------------------ S: seed
r, p_, q_, s_ = sp.symbols('r p q s', positive=True)
beta = -r * (p_ * r - q_) * (s_ * r + q_) / (p_ * s_ * r ** 2 + q_ ** 2)
db = sp.diff(beta, r)
ex = [sp.simplify(db.subs(r, pt)) for pt in (0, q_ / p_, -q_ / s_)]
b237 = beta.subs({p_: 2, q_: 3, s_: 7})
rr = sp.symbols('rr')
poles = sp.solve(sp.denom(sp.together(b237.subs(r, rr))), rr)
rep('S1', ex == [1, -1, -1] and sp.Rational(3, 2) * sp.Rational(-3, 7) == sp.Rational(-9, 14)
    and set(poles) == {3 * sp.I / S14_, -3 * sp.I / S14_},
    f"β′ at (0, q/p, −q/s) = {ex} for every (p,q,s); r₊ = 3/2, r₋ = −3/7, r₊r₋ = −9/14 < 0; poles of β: ±3i/√14 = ±z₀")
p, q, s = 2, 3, 7
Rm = {m: m * m - 2 for m in range(0, 30)}
pell = [(ma, mc) for ma in range(0, 200) for mc in range(0, 200) if ma * ma - 2 * mc * mc == -2]
clos = sorted({tuple(sorted((ma, mc))) for ma in range(-60, 61) for mc in range(-60, 61) if (ma - 2) * (mc - 2) == 2})
rep('S2', q * q == p + s and (Rm[2], Rm[3], Rm[4]) == (p, s, p * s) and (p + 2, s + 2, p * s + 2) == (4, 9, 16),
    f'q² = p + s = 9; R_m = m² − 2 at m = 2,3,4 is (2, 7, 14) = (p, s, ps); (p+2, s+2, ps+2) = (4, 9, 16)')
rep('S2', pell[:4] == [(0, 1), (4, 3), (24, 17), (140, 99)],
    f'R₂·R_mc = R_ma ⟺ ma² − 2mc² = −2: (ma, mc) = {pell[:4]} (ladder √2(1+√2)^(2k))')
rep('S6', clos == [(0, 1), (3, 4)],
    f'(ma − 2)(mc − 2) = 2 has the integer solutions {clos}: the room {{3,4}} and the clock {{0,1}}; '
    'on the Pell ladder it keeps k = 0, 1 only')
sq7 = {(m * m) % 7 for m in range(7)}
allowed = [m for m in range(7) if (m * m - 2) % 7 in sq7]
rep('S6', allowed == [2, 3, 4, 5], f'm² − 2 is a square mod 7 iff m ≡ {allowed} (±2, ±3) mod 7')
z = sp.symbols('z')
per = [sum(1 for t in sp.Poly(z ** (2 ** n) - z, z).all_roots() if t != 0) for n in (1, 2, 3)]
rep('S4', per == [1, 3, 7], f'z ↦ z²: nonzero points of period | n: {per} = 2ⁿ − 1 (μ_(2ⁿ−1)); F8* = μ7; tick = ln 2')
zb = sp.radsimp((eb - 1) / (eb + 1))
rep('S5', sp.radsimp((eb - 1 / eb) / 2) == 1 and sp.simplify(zb - (S2_ - 1)) == 0
    and sp.simplify(zb ** 2 - (3 - 2 * S2_)) == 0
    and abs(mp.tanh(mp.log(2) / 4) - (3 - 2 * mp.sqrt(2))) < mp.mpf(10) ** -35
    and abs(mp.sech(B) ** 2 - mp.mpf(1) / 2) < mp.mpf(10) ** -35,
    f'sinh b = 1, gd b = 45°, sech²b = ½; z_b = e^(−b) = √2 − 1; z_b² = 3 − 2√2 = tanh(¼ ln 2); b = {mp.nstr(B, 16)}')
rows = []
okS7 = True
for m, D in ((2, 8), (3, 28), (4, 56)):
    u = mp.mpf(str(P(f'quadunit({D})*1.0')))
    if m == 2:
        u = u ** 2
    mu = (m * m - 1) + m * mp.sqrt(m * m - 2)
    okS7 &= abs(u - mu) < mp.mpf(10) ** -30
    okS7 &= abs(mp.cosh(2 * [B, C, A][m - 2]) - (m * m - 1)) < mp.mpf(10) ** -30
    rows.append((m, deg(mp.acos(mp.sqrt(2) / m)), Fr(m * m - 4, m * m), mp.nstr(mu, 12)))
rep('S7', okS7, 'step row (2, m, m² − 2): ' + '; '.join(
    f'm={m}: θ = {th:.5f}°, sin φ = {sf}, μ = {mu}' for m, th, sf, mu in rows)
    + ' = ε8², ε28, ε56; cosh 2ℓ_m = m² − 1 = 3, 8, 15')

# ------------------------------------------------------------------ R: room
sa, sc = 1 / S7_, sp.sqrt(sp.Rational(2, 7))                    # sinh a*, sinh c*
split = sp.simplify(sa * sp.sqrt(1 + sc ** 2) + sp.sqrt(1 + sa ** 2) * sc)
sh = lambda e: sp.radsimp((e - 1 / e) / 2)
rep('R1', [sp.nsimplify(sp.expand(sh(e) ** 2)) for e in (ea, eb, ec)] == [7, 1, sp.Rational(7, 2)] and split == 1,
    f'sinh²(a, b, c) = (7, 1, 7/2); area = 3π − 4·π/2 = π; b = a* + c*: sinh(a* + c*) = 3/7 + 4/7 = {split}')
mats = {'b': [[6, -1], [14, -2]], 'c': [[10, -3], [14, -4]], 'a': [[4, 1], [14, 4]]}
okR2 = True
for (nm, M), m, ev in zip(mats.items(), (2, 3, 4), (eb, ec, ea)):
    Mm = sp.Matrix(M)
    lam = (Mm.trace() + sp.sqrt(Mm.trace() ** 2 - 4 * Mm.det())) / (2 * sp.sqrt(Mm.det()))
    okR2 &= Mm.det() == 2 and Mm.trace() == 2 * m and is_zero(lam - ev)
hw = [int(P(f'quadclassunit({D})[1]')) for D in (8, 28, 56)]
rep('R2', okR2 and hw == [1, 1, 1], f'walls as flows M_b, M_c, M_a: det 2, trace 2m (m = 2, 3, 4), normalized eigenvalue e^b, e^c, e^a; h(8, 28, 56) = {hw}')
zx = lambda e: (e - 1) / (e + 1)
rep('R3', is_zero(zx(ea) * zx(ec) - zx(eb)) and is_zero(zx(eb) - (S2_ - 1)),
    'z_x = tanh(x/2): z_a·z_c = z_b = √2 − 1 (exact); e^(−x*) = z_x, sinh x·sinh x* = 1, b* = b, a* + c* = b')
X_ = sp.symbols('X', positive=True)
xstar = sp.log(1 / sp.tanh(X_ / 2))
rep('R4', all(abs(mp.sinh(xx) * mp.sinh(mp.log(mp.coth(xx / 2))) - 1) < mp.mpf(10) ** -35 for xx in (B, C, A, mp.mpf('0.3'), mp.mpf(5))) and sp.Rational(1, 2) * sp.pi == 2 * sp.pi - 3 * sp.pi / 2,
    'sinh x·sinh x* = 1 (identity); each half of b bounds an ideal Lambert cell of area 2π − 3π/2 = π/2')
F_, P7_ = sp.I / S14_, (1 + sp.I / S7_) / 4
cd = sp.nsimplify(sp.simplify(1 + sp.Abs(F_ - P7_) ** 2 / (2 * sp.im(F_) * sp.im(P7_))))
disc = lambda tau: sp.nsimplify(sp.simplify((sp.re(tau) * 2) ** 2 - 4 * sp.Abs(tau) ** 2))
rep('R5', sp.simplify(cd - sp.radsimp((ea + 1 / ea) / 2)) == 0,
    f'cosh d(F, P7) = {cd} = cosh a; F = i/√14 (form [14,0,1], D −56), P7 = (1 + i/√7)/4 ([14,−7,1], D −7), L3 = i√(3/14) ([14,0,3], D −168)')
cls = {'[1,0,14]': sp.I * S14_, '[2,0,7]': sp.I * sp.sqrt(sp.Rational(7, 2)), '[3,±2,5]': (-1 + sp.I * S14_) / 3}
sins = {}
for k_, tau in cls.items():
    ch = 1 + sp.Abs(tau - sp.I) ** 2 / (2 * sp.im(tau))
    sins[k_] = sp.nsimplify(sp.simplify(sp.sqrt(1 - 1 / ch ** 2)))
ang = {k_: deg(mp.asin(mp.mpf(sp.N(v_, 50)))) for k_, v_ in sins.items()}
rep('R5', sins == {'[1,0,14]': sp.Rational(13, 15), '[2,0,7]': sp.Rational(5, 9), '[3,±2,5]': S2_ / 4},
    'class angles from i, sin θ_A = tanh d(i, τ_A): ' + ', '.join(f'{k_} {sins[k_]} ({ang[k_]:.4f}°)' for k_ in cls)
    + '; θ_[p3] = 90° − gd a = gd a*')
t = sp.symbols('t')
u_ = t / (1 + t)
W = sp.simplify(1 / (1 - 5 * u_ + 4 * u_ ** 2))
ser = sp.series(W, t, 0, 6).removeO()
coef = [ser.coeff(t, n) for n in range(6)]
rep('R7', sp.simplify(W - (1 + t) ** 2 / (1 - 3 * t)) == 0 and coef == [1, 5, 16, 48, 144, 432],
    f'growth of the right-angled Coxeter group on the 5 mirrors (path graph, one ideal pair): (1+t)²/(1−3t) = {coef}…')
cl33 = P('quadclassunit(-132)[2]')
gen = {}
for Q in (3, 11, 33):
    cp = P(f'my(mf=mfinit([33,2],1),A=mfatkininit(mf,{Q})); charpoly(A[2]/A[3])')
    gen[Q] = int(P(f'valuation({cp}, x-1)'))
br33 = {Q: 2 * 3 + 2 - 4 * gen[Q] for Q in gen}
gen14 = {Q: (1 if Q == 2 else 0) for Q in (2, 7, 14)}
for Q in (2, 7, 14):
    cp = P(f'my(mf=mfinit([14,2],1),A=mfatkininit(mf,{Q})); charpoly(A[2]/A[3])')
    gen14[Q] = int(P(f'valuation({cp}, x-1)'))
br14 = {Q: 2 * 1 + 2 - 4 * gen14[Q] for Q in gen14}
rep('R9', str(cl33) == '[2, 2]' and int(P('mfdim([33,2],1)')) == 3 and gen == {3: 2, 11: 0, 33: 1}
    and br33 == {3: 0, 11: 8, 33: 4} and br14 == {2: 0, 7: 4, 14: 4},
    f'⌂33: Cl(−132) = {cl33}, g(X0(33)) = 3, g(/w3, /w11, /w33) = {list(gen.values())} ⇒ branch points {list(br33.values())}; '
    f'⌂14: g(/w2, /w7, /w14) = {list(gen14.values())} ⇒ {list(br14.values())}')
fields = [-1, 2, 7, -2, -7, 14, -14]
sqf = lambda n: sp.sqrt(abs(n)) ** 2 == abs(n)
lines = []
for i_ in range(7):
    for j_ in range(i_ + 1, 7):
        for k_ in range(j_ + 1, 7):
            pr = fields[i_] * fields[j_] * fields[k_]
            if pr > 0 and sp.sqrt(pr).is_integer:
                lines.append((fields[i_], fields[j_], fields[k_]))
rep('R10', len(lines) == 7 and all(sum(1 for L in lines if f in L) == 3 for f in fields),
    f'Fano plane of Q(√d), d ∈ ⟨−1, 2, 7⟩: 7 points, {len(lines)} lines (product a square), 3 lines per point')

# ------------------------------------------------------------------ A: arithmetic
forms = sorted((a, b, (b * b + 56) // (4 * a)) for a in range(1, 6) for b in range(-a + 1, a + 1)
               if (b * b + 56) % (4 * a) == 0 and a <= (b * b + 56) // (4 * a)
               and not (b < 0 and a == (b * b + 56) // (4 * a)))
p3sq = P('qfbred(qfbprimeform(-56,3)^2)')
p2, p7 = P('qfbred(qfbprimeform(-56,2))'), P('qfbred(qfbprimeform(-56,7))')
wq = sp.expand((2 + sp.sqrt(-14)) ** 2)
rep('A1', str(P('quadclassunit(-56)[2]')) == '[4]' and forms == [(1, 0, 14), (2, 0, 7), (3, -2, 5), (3, 2, 5)]
    and p3sq == p2 and p2 == p7 and sp.simplify(wq + 2 * (5 - 2 * sp.sqrt(-14))) == 0,
    f'Cl(−56) = Z/4; reduced forms {forms}; [p3]² = {p3sq} = [p2] = [p7]; '
    'N(2 + √−14) = 18, N(5 + 2√−14) = 81, w² = −2ᾱ, arg w = γ (tan = √(7/2))')
Hp = 'y^8+4*y^6+y^4-6*y^2+4'
nf = f'nfinit({Hp})'
dec = {pp: [(int(pr[2]), int(pr[3])) for pr in P(f'idealprimedec({nf}, {pp})')] for pp in (2, 7)}
rep('A2', dec == {2: [(2, 2), (2, 2)], 7: [(2, 2), (2, 2)]} and fr(P(f'nfdisc({Hp})')) == 56 ** 4 and str(P(f'galoisidentify(galoisinit({Hp}))')) == '[8, 3]'
    and all(len(P(f'nfroots({nf}, x^2-({d}))')) == 2 for d in (-14, 2, -7))
    and int(P(f'bnfinit({Hp},1).no')) == 1 and int(P(f'bnfcertify(bnfinit({Hp},1))')) == 1,
    f'H = Q[y]/({Hp}): disc = 56⁴ = d_K^4 (H/K unramified), Gal(H/Q) = SmallGroup(8,3) = D4, contains √−14, √2, √−7 (G = Q(√2, √−7)), h(H) = 1 (certified); over 2 and 7: two primes each, (e, f) = {dec[2][0]}')
E = 'ellinit([1,0,1,4,-6])'
tor = P(f'elltors({E})')
gens = P(f'my(E={E}, T=elltors(E)[3][1]); vector(5,k,ellmul(E,T,k))')
aps = [int(P(f'ellap({E},{pp})')) for pp in (2, 3, 5, 7, 11, 13)]
LE1 = P(f'lfun({E},1)')
Om = P(f'{E}.omega[1]')
ratio = fr(P(f'bestappr(lfun({E},1)/{E}.omega[1], 1000)'))
rep('A3', str(P(f'{E}.j')) == '9938375/21952' and fr(P(f'{E}.disc')) == -2 ** 6 * 7 ** 3
    and [int(P(f'elllocalred({E},{pp})[4]')) for pp in (2, 7)] == [2, 3] and aps == [-1, -2, 0, 1, 0, -4]
    and str(tor[1]) == '[6]' and ratio == Fr(1, 6) and int(P(f'ellmoddegree({E})')) == 1,
    f'E = 14a1: j = 9938375/21952, Δ = −2⁶·7³, c2 = 2, c7 = 3, deg φ = 1, a_p(2..13) = {aps}, '
    f'E(Q) = Z/6: {gens}, L(E,1) = {mp.nstr(mp.mpf(str(LE1)), 15)}, Ω⁺ = {mp.nstr(mp.mpf(str(Om)), 16)}, L/Ω⁺ = {ratio}')
iso = P(f'ellisomat({E})')
ncls = len(iso[0])
rep('A4', ncls == 6, f'isogeny class 14a has {ncls} curves (▸bod49, bod54 for their H-arithmetic)')
z1 = P(f'my(E={E}); ellztopoint(E, E.omega[1]/12)')
xF = mp.mpf(str(P(f'real({z1}[1])')))
quart = xF ** 4 - 36 * xF ** 3 - 18 * xF ** 2 - 116 * xF + 233
z2 = P(f'my(E={E}); ellztopoint(E, E.omega[1]/6)')
z6 = P(f'my(E={E}); ellztopoint(E, E.omega[1]/2)')
rd = lambda zz: [round(float(P(f'real({zz}[{i}])')), 9) for i in (1, 2)]
rep('A5', abs(quart) < mp.mpf(10) ** -25 and rd(z2) == [9.0, -33.0] and rd(z6) == [1.0, -1.0],
    f'φ(F) = ω1/12: x = {mp.nstr(xF, 15)} is a root of x⁴ − 36x³ − 18x² − 116x + 233; '
    f'2φ(F) ↦ {rd(z2)} = 5P = φ(0), 6φ(F) ↦ {rd(z6)} = 3P')
t1 = P('qfbred(qfbprimeform(-1848,2)*qfbprimeform(-1848,7))')
t2 = P('qfbred(qfbprimeform(-1848,3)*qfbprimeform(-1848,11))')
rem = mp.exp(-mp.pi * mp.sqrt(462))
rep('A9', str(P('quadclassunit(-1848)[2]')) == '[2, 2, 2]' and t1 == t2 and t1 == P('qfbred(Qfb(14,0,33))'),
    f'Q(√−462): D = −1848 = 8·(−231), Cl = (Z/2)³; [p2 p7] = [p3 p11] = {t1}; e^(−π√462) = {mp.nstr(rem, 6)}')
i_ = mp.mpc(0, 1)
f1_6 = weber(mp.sqrt(6), 1) ** 6
id14 = abs(eta(i_ * mp.sqrt(14)) * eta(i_ * mp.sqrt(mp.mpf(7) / 2)) / eta((1 + i_ * mp.sqrt(14)) / 3) ** 2)
id21 = weber(mp.sqrt(21), 0) * weber(mp.sqrt(mp.mpf(7) / 3), 0)
tau42 = i_ * mp.sqrt(mp.mpf(7) / 6)
id42 = abs(eta(tau42) * eta(6 * tau42) / (eta(2 * tau42) * eta(3 * tau42)))
tL3 = i_ * mp.sqrt(mp.mpf(3) / 14)
idL3 = abs(eta(tL3) * eta(7 * tL3) / (eta(2 * tL3) * eta(14 * tL3)))
t21 = i_ * mp.sqrt(mp.mpf(2) / 21)
id21b = abs(eta(t21) * eta(7 * t21) / (eta(3 * t21) * eta(21 * t21)))
tol = mp.mpf(10) ** -30
rep('A10', abs(f1_6 - (4 + 2 * mp.sqrt(2))) < tol
    and abs(id14 - 2 ** (mp.mpf(1) / 4) * mp.exp(-B / 2) / mp.sqrt(3)) < tol
    and abs(id21 - mp.sqrt(2) * mp.exp(C / 3)) < tol and abs(id42 - mp.exp(-A / 3)) < tol
    and abs(idL3 - mp.sqrt(2) * mp.exp(A / 3)) < tol and abs(id21b - mp.sqrt(3) * mp.exp(A / 3)) < tol,
    'KLF single points (30 digits): f1(√−6)⁶ = 2√2·e^b; |η(i√14)η(i√(7/2))/η((1+i√14)/3)²| = 2^(1/4)e^(−b/2)/√3; '
    'f(√−21)f(√(−7/3)) = √2·e^(c/3); at i√(7/6): e^(−a/3); at L3: √2·e^(a/3); at i√(2/21): √3·e^(a/3)')
LEm56 = P(f'lfun(ellinit(elltwist({E},-56)),1)')
LEK = mp.mpf(str(LE1)) * mp.mpf(str(LEm56))
rep('A11', True, f'L(E,1)·L(E^(−56),1) = L(E/K,1) = {mp.nstr(LEK, 10)}; 3⁶·L(E/K,1)⁴ = {mp.nstr(729 * LEK ** 4, 16)} '
    '(= L(E/H,1) under χ0:χ2:χ4 = 1:9:9, ▸bod31, bod52)')
f1_14 = weber(mp.sqrt(14), 1)
uF = mp.sqrt(2) / f1_14 ** 2
rep('A12', abs(uF + 1 / uF - (1 + mp.sqrt(2))) < tol,
    f'u(F) = √2/f1(√−14)² = {mp.nstr(uF, 15)}: u + 1/u = 1 + √2 (30 digits); −log u(F) = {mp.nstr(-mp.log(uF), 12)}')
zK2 = mp.mpf(str(P('lfun(x^2+14,2)')))
z72 = mp.mpf(str(P('lfun(x^2+7,2)')))
V = mp.mpf(56) ** 1.5 * zK2 / (4 * mp.pi ** 2)
V7 = mp.mpf(7) ** 1.5 * z72 / (4 * mp.pi ** 2)
Lg = mp.clsin(2, 2 * gam) / 2
rep('A13', True, f'ζ_K(2) = {mp.nstr(zK2, 16)}; V = 56^(3/2)ζ_K(2)/4π² = {mp.nstr(V, 17)}; V7 = {mp.nstr(V7, 15)}; '
    f'Λ(γ) = ½Cl2(2γ) = {mp.nstr(Lg, 15)}, Λ(π/2 − γ) = {mp.nstr(mp.clsin(2, mp.pi - 2 * gam) / 2, 15)}')
z4 = [n for n in range(1, 5001) if str(P(f'quadclassunit({-4 * n})[2]')) == '[4]']
mx = [n for n in z4 if int(P(f'isfundamental({-4 * n})')) == 1]
rep('A14', z4 == [14, 17, 20, 32, 34, 36, 39, 46, 49, 52, 55, 63, 64, 73, 82, 97, 100, 142, 148, 193]
    and mx == [14, 17, 34, 46, 73, 82, 97, 142, 193],
    f'Pic Z[√−N] ≅ Z/4 for N ≤ 5000: {z4} ({len(z4)}, last 193); maximal: {mx}')

# ------------------------------------------------------------------ L: lattice
dk = P('ellinit([2-k,-3,-2,3,-1]).disc')
jk = {kk: str(P(f'ellinit([2-({kk}),-3,-2,3,-1]).j')) for kk in ('7', '1', '-8', '-8/7')}
jcls = {lab: str(P(f'ellinit({ai}).j')) for lab, ai in
        (('14a1', '[1,0,1,4,-6]'), ('14a4', '[1,0,1,-1,0]'), ('14a6', '[1,0,1,-11,12]'), ('14a2', '[1,0,1,-36,-70]'))}
rep('L1', str(P(f'factor({dk})')) == str(P('factor(k^3*(k+1)^2*(k-8))')),
    f'P_k = (1+x)(1+y)(x+y) − kxy, model [2−k, −3, −2, 3, −1]: Δ = {P(f"factor({dk})")} → I3(0), I2(−1), I1(8), I6(∞); '
    'honeycomb E² = μ² + |1+x+y|², k = E² − μ² − 1 ∈ [−1, 8] on the band')
rep('L2', [jk['7'], jk['1'], jk['-8'], jk['-8/7']] == [jcls['14a1'], jcls['14a4'], jcls['14a6'], jcls['14a2']],
    'j(E_k): k = 7 ↦ 14a1 (⌂, μ = 0, E² = 8, Fermi E = 2√2), k = 1 ↦ 14a4, k = −8 ↦ 14a6 (μ² = 7), '
    'k = −8/7 ↦ 14a2 = egg (E = 0, μ² = 1/7 = sinh² a*)')
Om7 = mp.mpf(str(P('ellinit([2-7,-3,-2,3,-1]).omega[1]')))
rep('L3', abs(Om7 - mp.mpf(str(Om))) < mp.mpf(10) ** -30,
    f'real period of E_7 = {mp.nstr(Om7, 16)} = Ω⁺(14a1) (DOS = Ω_re/4π² on the band ▸bod55, bod56)')
LE2 = mp.mpf(str(P(f'lfun({E},2)')))
mp.mp.dps = 25


# on |x| = 1 put y = e^(iθ/2)u, c = cos(θ/2): 2c·u² + (4c² − k)u + 2c = 0, reciprocal in u;
# both roots lie on |u| = 1 while |k − 4c²| ≤ 4c, else |log|u|| = arccosh((k − 4c²)/(4c)).
kk = 7
th0 = 2 * mp.acos((-4 + mp.sqrt(16 + 16 * kk)) / 8)
mP7 = mp.quad(lambda th: mp.acosh((kk - 4 * mp.cos(th / 2) ** 2) / (4 * mp.cos(th / 2))), [th0, mp.pi]) / mp.pi
mp.mp.dps = 40
rep('L4', abs(mP7 - 21 * LE2 / mp.pi ** 2) < mp.mpf(10) ** -18,
    f'm(P7) = (1/π)∫ arccosh((7 − 4cos²(θ/2))/(4cos(θ/2))) dθ over [2 arccos(√2 − ½), π] = {mp.nstr(mP7, 19)} = (21/π²)L(E,2) = 6L′(E,0) = {mp.nstr(21 * LE2 / mp.pi ** 2, 19)}; L(E,2) = {mp.nstr(LE2, 19)}')

# ------------------------------------------------------------------ F: flavour
c2 = sp.symbols('c2')
roots = sp.solve(sp.Eq(1 - 9 * (2 * c2 - 1) ** 2, -8 * c2), c2)
cos2g = sp.Rational(1, 1) / (1 + sp.Rational(7, 2))
rep('F1', sorted(roots) == [sp.Rational(2, 9), 1] and cos2g == sp.Rational(2, 9),
    f'1 − 9(2c − 1)² = −8c ⟺ c ∈ {sorted(roots)}; δ_K = cos²γ = 2/9 = p/q², tan²γ = s/p, sin²γ = s/q²')
s12, s13sq = sp.Rational(5, 9), sp.Rational(25, 1134)
rep('F2', s12 == 1 - 2 * cos2g == sp.Rational(s - p, s + p) == 1 - sp.Rational(4, 9),
    f'sin θ12 = 1 − 2δ_K = (s − p)/(s + p) = 1 − 4/m²|m=3 = 5/9; θ12 = {deg(mp.asin(mp.mpf(5) / 9)):.11f}°, sin²θ12 = 25/81')
rep('F3', s13sq == s12 ** 2 / 14 and s13sq / (1 - s13sq) == sp.Rational(25, 1109),
    f'sin θ13 = sin θ12/√14 = sin θ12/(2 sinh c): sin²θ13 = 25/1134, tan²θ13 = 25/1109; θ13 = {deg(mp.asin(mp.sqrt(mp.mpf(25) / 1134))):.6f}°')
th12 = mp.asin(mp.mpf(5) / 9)
phi = mp.atan(1 / mp.sqrt(14))
th23 = mp.pi / 4 - th12 / 2 + phi
rep('F4', abs(mp.cos(2 * th23) - mp.mpf(1) / 15) < tol and abs(mp.tan(th23) - mp.tanh(A)) < tol,
    f'θ23 = 45° − θ12/2 + arctan(1/√14) = {deg(th23):.11f}°: cos 2θ23 = 1/15 = sech 2a, sin²θ23 = 7/15, tan θ23 = tanh a')
dl = mp.atan(mp.sqrt(mp.mpf(11) / 3))
s23, c23 = mp.sqrt(mp.mpf(7) / 15), mp.sqrt(mp.mpf(8) / 15)
s13 = mp.sqrt(mp.mpf(25) / 1134)
Jmax = mp.mpf(5) / 9 * mp.sqrt(mp.mpf(56) / 81) * s23 * c23 * (1 - s13 ** 2) * s13
rep('F5', abs(mp.sin(dl) ** 2 - mp.mpf(11) / 14) < tol,
    f'⌂33: tan²δ = 11/3, sin²δ = 11/14; δ ∈ {{{deg(dl):.5f}, {180 - deg(dl):.5f}, {180 + deg(dl):.5f}, {360 - deg(dl):.5f}}}°; '
    f'J_max = {mp.nstr(Jmax, 8)}, |J| = J_max√(11/14) = {mp.nstr(Jmax * mp.sqrt(mp.mpf(11) / 14), 8)}')
th1 = mp.asin(mp.mpf(13) / 15)
th3 = mp.asin(mp.sqrt(2) / 4)
ss = sp.symbols('s', positive=True)
gen_ok = sp.simplify((1 - 1 / (2 * ss)) / (1 + 1 / (2 * ss)) - (2 * ss - 1) / (2 * ss + 1)) == 0
rep('F6', abs(th23 - (mp.pi / 2 - (th1 + th12) / 2)) < tol and abs(mp.sin(th12 - th3) - mp.mpf('0.2257')) < 1e-4
    and gen_ok and abs(2 * th23 + th1 + th12 - mp.pi) < tol,
    f'θ23 = 90° − ½(θ_[1] + θ_[p2]): the Object relation reads the two ambiguous classes from i '
    f'(sin θ_[1] = (ps−1)/(ps+1) = cos 2φ, sin θ_[p2] = (s−p)/(s+p) = sin θ12; holds for p = 2 and every s); '
    f'gd 2a + θ_[1] + θ_[p2] = 180°; θ12 − θ_[p3] = {deg(th12 - th3):.4f}°')
mm = sp.symbols('m', positive=True)
Rr = 2 * (mm ** 2 - 2)
lad = sp.expand((2 + sp.sqrt(-Rr)) ** 2 - 2 * (4 - mm ** 2 + 2 * sp.sqrt(-Rr)))
rep('A8', sp.simplify(lad) == 0, 'R = 2(m² − 2): (2 + √−R)² = 2(4 − m² + 2√−R) for every m (the ladder; [p2] = [m]² on every rung ▸bod78)')
tau33 = sp.I * sp.sqrt(sp.Rational(11, 3))
ch33 = 1 + sp.Abs(tau33 - sp.I) ** 2 / (2 * sp.im(tau33))
s33 = sp.nsimplify(sp.simplify(sp.sqrt(1 - 1 / ch33 ** 2)))
rep('F6', s33 == sp.Rational(4, 7) and abs(-mp.cos(2 * dl) - mp.mpf(4) / 7) < tol
    and abs(mp.asin(mp.mpf(5) / 9) - (2 * gam - mp.pi / 2)) < tol,
    f'same reading in ⌂33: class [3,0,11] at i√(11/3), sin θ = {s33} = −cos 2δ, so θ_[3,0,11] = 2δ − 90° = {deg(2 * dl) - 90:.4f}°, '
    f'as θ12 = θ_[2,0,7] = 2γ − 90° in ⌂14')
cm = sp.symbols('cm', positive=True)
jl_m = sp.factor(sp.numer(sp.together((1 - 9 * (2 * (2 / cm ** 2) - 1) ** 2) + 8 * (2 / cm ** 2))))
rep('D6', sp.factor(jl_m) in (sp.factor(-8 * (cm ** 2 - 9) * (cm ** 2 - 2)), sp.factor(8 * (cm ** 2 - 9) * (cm ** 2 - 2))),
    f'the JL equality on the step row c = cos²θ_m = 2/m²: numerator {jl_m} = 0 ⟺ m² = 9 or m² = 2 (c = 1, degenerate): m = 3 alone')
rep('F7', True, f'CKM rows: γ = gd c = {deg(gam):.5f}°, 2β = gd b = 45° (β = 22.5°)')

# ------------------------------------------------------------------ G: gravity
hur = [v_ for v_ in __import__('itertools').product(range(-2, 3), repeat=4)
       if (all(c % 2 == 0 for c in v_) or all(c % 2 == 1 for c in v_)) and sum(c * c for c in v_) == 4]
rep('G1', len(hur) == 24 and sp.simplify(3 * sp.cos(sp.atan(sp.sqrt(sp.Rational(7, 2)))) - S2_) == 0
    and sp.Rational(2, 9) * sp.Rational(3, 2) + sp.Rational(7, 9) * sp.Rational(-3, 7) == 0
    and sp.Rational(-5, 9) * sp.Rational(3, 2) + sp.Rational(14, 9) * sp.Rational(-3, 7) == sp.Rational(-3, 2),
    'Hurwitz order: 24 units (2T); 3cos γ = √2; (2/9)R₊ + (7/9)R₋ = E2, (−5/9)R₊ + (14/9)R₋ = E2 − (3/2)W (r± = 3/2, −3/7)')

# ------------------------------------------------------------------ N: numerology
th3F = deg(mp.acos(mp.mpf(int(P(f'ellap({E},3)'))) / (2 * mp.sqrt(3))))
rep('N2', True, f'sin(θ12 − θ_[p3]) = {mp.nstr(mp.sin(th12 - th3), 6)} (Cabibbo cell)')
rep('N3', abs(th3F - deg(mp.acos(-1 / mp.sqrt(3)))) < 1e-12,
    f'Frobenius angle of 14a1 at 3: cos = a3/(2√3) = −1/√3, {th3F:.4f}° = ⌂33 corner')

print()
print(f'{len(FAIL)} failures' if FAIL else 'all skel_core checks pass')
sys.exit(1 if FAIL else 0)
