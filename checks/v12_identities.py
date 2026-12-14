# v12_identities.py — checks for the T claims added in v12 (2026-11-02) that need only sympy/mpmath.
# Blocks: STP.28, STP.29, STP.30 (parts), STP.32 (lemniscate clock), STP.34 (V4 lifts, X0(2) family),
# LNS.15 (closure), BOD.27-28 (quadrilateral), OBS.30 (u(F), e^{i gamma/2}).
# Usage: python3 checks/v12_identities.py   (a few seconds; the v11 set is checks/pure_theory_checks.py)
import sympy as sp
import mpmath as mp
from sympy import Rational as R, sqrt, I

mp.mp.dps = 60
results = []
def check(name, cond):
    results.append((bool(cond), name))
    print(("OK   " if cond else "FAIL ") + name)

r, z, x, th = sp.symbols('r z x theta')
p, q, s = sp.symbols('p q s', positive=True)
beta = -r*(p*r - q)*(s*r + q)/(p*s*r**2 + q**2)
f = -q**2/(p*s*r)                                  # sheet exchange r -> z0^2/r
g = -q*(p*r - q)/(p*(s*r + q))                     # time reversal
Rg = q*(p*r + q)/(p*(q - s*r))                     # CP tick (element 2 - sqrt(-14) at (2,3,7))
zr = (s*r + q)/(q - p*r)                           # step coordinate: r + beta <-> z^2
W = -s/p
pull = lambda h: sp.simplify(beta.subs(r, h) - sp.diff(h, r)*beta)   # 0 iff h preserves the flow
push = lambda h: sp.simplify(beta.subs(r, h) + sp.diff(h, r)*beta)   # 0 iff h reverses the flow

print("== STP.28 full symmetry, T vs CP ==")
check("f preserves the flow (all p,q,s)", pull(f) == 0)
check("g reverses the flow (all p,q,s)", push(g) == 0)
check("fg reverses the flow (all p,q,s)", push(sp.simplify(f.subs(r, g))) == 0)
check("g^2 = id, fg = gf", sp.simplify(g.subs(r, g) - r) == 0 and sp.simplify(f.subs(r, g) - g.subs(r, f)) == 0)
check("g(r) = R_gamma(-r)", sp.simplify(g - Rg.subs(r, -r)) == 0)
check("R_gamma fixes +-z0 and maps 0 -> r+, oo -> r-",
      sp.simplify(Rg.subs(r, I*q/sp.sqrt(p*s)) - I*q/sp.sqrt(p*s)) == 0 and sp.simplify(Rg.subs(r, 0) - q/p) == 0
      and sp.simplify(sp.limit(Rg, r, sp.oo) + q/s) == 0)
rz = sp.solve(sp.Eq(z, zr), r)[0]
gz = sp.simplify(zr.subs(r, g.subs(r, rz)))
Rz = sp.simplify(zr.subs(r, Rg.subs(r, rz)))
check("in z: g(z) = (z - W)/(z - 1)", sp.simplify(gz - (z - W)/(z - 1)) == 0)
check("in z: R_gamma(z) = -g(z), i.e. R_gamma o g = (z -> -z), the deck of the step", sp.simplify(Rz + gz) == 0
      and sp.simplify(Rz.subs(z, gz) + z) == 0)
check("one step cannot tell T from CP: (r+beta) o g = (r+beta) o R_gamma",
      sp.simplify(zr.subs(r, g)**2 - zr.subs(r, Rg)**2) == 0)
check("R_gamma^2(0) = R_gamma(r+) = -2q/(s-p) = r*, and r* is the second preimage of the saddle",
      sp.simplify(Rg.subs(r, Rg.subs(r, 0)) + 2*q/(s - p)) == 0
      and sp.simplify((r + beta).subs(r, -2*q/(s - p))) == 0)
P_, Q_, S_ = 2, 3, 7
A = sp.atan(sp.sqrt(R(S_, P_)))
b0 = beta.subs({p: P_, q: Q_, s: S_})
z0a = Q_/sp.sqrt(P_*S_)
rt = z0a*sp.tan(th)
dth = sp.simplify(b0.subs(r, rt)/sp.diff(rt, th))
ang = -sp.sin(2*th)*sp.sin(2*th - 2*A)/(2*sp.sin(2*A))
phi = 4*th - 2*A - sp.pi/2
th12 = 2*A - sp.pi/2
adl = (sp.sin(th12) - sp.sin(phi))/sp.cos(th12)
pts = [R(1, 10), R(7, 10), R(13, 10), R(29, 10)]   # exact points (floats would cap precision at 1e-16)
check("angular form d theta/dt = -sin2th sin(2th-2A)/(2 sin2A) at (2,3,7)",
      max(abs(sp.N((dth - ang).subs(th, t0), 30)) for t0 in pts) < 1e-25)
check("Adler form d phi/dt = (sin th12 - sin phi)/cos th12, phi = 4th - 2gamma - pi/2",
      max(abs(sp.N((4*dth - adl).subs(th, t0), 30)) for t0 in pts) < 1e-25)
check("sin th12 = 5/9 (detuning/coupling ratio of the locked oscillator)", sp.nsimplify(sp.N(sp.sin(th12), 40)) == R(5, 9))

print("== STP.29 exact solution, homogeneity, Julia circle ==")
rp, rm = q/p, -q/s
tsol = sp.log(r/((r - rp)*(r - rm)))
check("t(r) = ln[r/((r-r+)(r-r-))] solves dt/dr = 1/beta", sp.simplify(sp.diff(tsol, r) - 1/beta) == 0)
xs = sp.symbols('xs')
b1 = beta.subs(q, 1)
check("homogeneity beta_{p,q,s}(q x) = q beta_{p,1,s}(x)", sp.simplify(beta.subs(r, q*xs) - q*b1.subs(r, xs)) == 0)
rs = -2*q/(s - p)
check("Julia circle |r - r-|/|r - r+| = p/s passes through 0 and r*",
      sp.simplify(sp.Abs(0 - rm)/sp.Abs(0 - rp) - p/s) == 0
      and sp.simplify(((rs - rm)/(rs - rp))**2 - (p/s)**2) == 0)

print("== STP.30 genus 1 (sympy-level parts) ==")
X = s*(r - rm)/(r - rp)
check("X = s(r - r-)/(r - r+) sends r* to X = p", sp.simplify(X.subs(r, rs) - p) == 0)
E = lambda X0, Y0: Y0**2 - (X0**3 + 14*X0)
check("G1 = (2, 6), G2 = (18, 78) lie on y^2 = x^3 + 14x", E(2, 6) == 0 and E(18, 78) == 0)
check("2-descent n^2 = 2 m^4 + 7: m = 1 -> 3, m = 3 -> 13", 2 + 7 == 3**2 and 2*3**4 + 7 == 13**2)
ok = True
for ell in sp.primerange(11, 84):
    if ell % 4 != 3:
        continue
    cnt = 1 + sum(1 + sp.legendre_symbol((xx**3 + 14*xx) % ell, ell) if (xx**3 + 14*xx) % ell else 1
                  for xx in range(ell))
    two_tors = 1 + sum(1 for xx in range(ell) if (xx**3 + 14*xx) % ell == 0)
    cyclic = (two_tors == 2)
    inert = sp.legendre_symbol((-14) % ell, ell) == -1
    ok &= (cnt == ell + 1) and (cyclic == inert)
check("y^2 = x^3 + 14x over F_s, s = 3 mod 4, 11..83: #E = s + 1, cyclic (= T1) iff s inert in Q(sqrt-14)", ok)

print("== LNS.15 clocks ==")
T1 = sp.symbols('T1')
lad = (T1/4, T1/2 - 1, T1 - 1)
check("(p,q,s) = (|T1|/4, |T1|/2 - 1, |T1| - 1): p + s = q^2 <=> |T1| in {1, 8}; |T1| = 4k excludes 1",
      sp.solve(sp.Eq(lad[0] + lad[2], lad[1]**2), T1) == [1, 8])
check("anisotropic torus a^2 + b^2 = 1 over F_7 has 8 elements",
      sum(1 for a in range(7) for b in range(7) if (a*a + b*b) % 7 == 1) == 8)

print("== BOD.27-28 the quadrilateral ==")
c0, rad = R(5, 28), R(9, 28)      # IR geodesic (-1/7, 1/2): centre 5/28, radius 9/28
check("IR geodesic has ends -1/7 and 1/2", c0 - rad == R(-1, 7) and c0 + rad == R(1, 2))
y2 = rad**2 - c0**2
check("the diagonals cross at F = i/sqrt(14)", y2 == R(1, 14))
# angle at F between the imaginary axis (tangent (0,1)) and the IR circle (tangent perpendicular to (0 - c0, y))
yF = sp.sqrt(y2)
tang = sp.Matrix([yF, c0])          # tangent to the circle at (0, yF): perpendicular to radius (-c0, yF)
cosang = sp.simplify(tang.dot(sp.Matrix([0, 1]))/tang.norm())
check("crossing angle: cos = 5/9 (= sin th12), i.e. alpha = arccos(5/9)", sp.simplify(sp.Abs(cosang) - R(5, 9)) == 0)
check("cross-ratio CR(0, oo; r+, r-) = r+/r- = W = -7/2", R(3, 2)/R(-3, 7) == R(-7, 2))
order = [(-R(1, 7), 7), (0, 1), (R(1, 2), 2), (sp.oo, 14)]
gray = all(len(sp.primefactors(sp.lcm(a[1], b[1])//sp.gcd(a[1], b[1]))) == 1
           for a, b in zip(order, order[1:] + order[:1]))
check("cusp circle -1/7, 0, 1/2, oo carries divisors 7, 1, 2, 14 as a Gray code", gray)

print("== STP.32 the lemniscate clock (on E14: y^2 = x^3 + 14x, G1 = (2, 6)) ==")
Phi = lambda psi: mp.quad(lambda t: 1/mp.sqrt(mp.sin(2*t)), [0, psi])
lem = Phi(mp.pi/2)
A14 = 14
zG1 = mp.quad(lambda x0: 1/(2*mp.sqrt(x0**3 + A14*x0)), [2, 10, mp.inf])
om1 = mp.quad(lambda x0: 1/mp.sqrt(x0**3 + A14*x0), [0, 1, mp.inf])
gam0 = mp.atan(mp.sqrt(mp.mpf(7)/2))
check("lemniscate constant Phi(pi/2) = Gamma(1/4)^2/(2 sqrt(2 pi)) = 2.62205755...",
      abs(lem - mp.gamma(mp.mpf(1)/4)**2/(2*mp.sqrt(2*mp.pi))) < mp.mpf(10)**-30)
check("elliptic log z(G1) = 14^(-1/4) Phi(gamma)/sqrt 2 (tan psi = sqrt(14)/2 => psi = gamma)",
      abs(zG1 - A14**(-mp.mpf(1)/4)*Phi(gam0)/mp.sqrt(2)) < mp.mpf(10)**-30)
check("real period omega1 = sqrt2 * lem * 14^(-1/4) = 1.91701366719322697... (the BSD period)",
      abs(om1 - mp.sqrt(2)*lem*A14**(-mp.mpf(1)/4)) < mp.mpf(10)**-30 and abs(om1 - mp.mpf('1.917013667193226974')) < 1e-17)
check("elliptic time a(G1) = Phi(gamma)/(2 lem) = 0.307892...; basin density Phi(gamma)/lem = 0.61578...",
      abs(zG1/om1 - Phi(gam0)/(2*lem)) < mp.mpf(10)**-30 and abs(Phi(gam0)/lem - mp.mpf('0.61578494')) < 1e-7)

print("== STP.34 the genus-5 cover: V4 lifts and the X0(2) family ==")
m_inv = q*(s*r + q)/(s*(p*r - q))
check("part3's m(r) = q(sr+q)/(s(pr-q)) is f o g (so fm = g): the V4 of the six points is {1, f, g, fg}",
      sp.simplify(f.subs(r, g) - m_inv) == 0 and sp.simplify(f.subs(r, m_inv) - g) == 0)
w_ = sp.symbols('w')
j_fg = 64*(w_ + 4)**3/w_**2
j_g = 64*(4*w_ + 1)**3/w_
Xs, Ys = sp.symbols('Xs Ys')
Phi2 = (Xs**3 + Ys**3 - Xs**2*Ys**2 + 1488*(Xs**2*Ys + Xs*Ys**2) - 162000*(Xs**2 + Ys**2)
        + 40773375*Xs*Ys + 8748000000*(Xs + Ys) - 157464000000000)
check("Phi_2(j_fg(w), j_g(w)) = 0 identically: the two factors are j(tau), j(2 tau) on X0(2)",
      sp.simplify(sp.together(Phi2.subs({Xs: j_fg, Ys: j_g}))) == 0)
check("p <-> s (w -> 1/w) swaps the factors: Fricke W2", sp.simplify(j_fg.subs(w_, 1/w_) - j_g) == 0)
check("Fricke fixed point w = 1 (gravity (1,1,1)) has j = 8000 (CM by Z[sqrt-2])", j_fg.subs(w_, 1) == 8000)
check("quark w = 2/7: j_fg = 432000/7, j_g = 108000/49",
      j_fg.subs(w_, R(2, 7)) == R(432000, 7) and j_g.subs(w_, R(2, 7)) == R(108000, 49))
check("j_fg - 1728 = 64 (w + 1)(w - 8)^2 / w^2", sp.simplify(j_fg - 1728 - 64*(w_ + 1)*(w_ - 8)**2/w_**2) == 0)
check("structure B: j_B(w) = 64 (4 - w^2)^3 / w^4 = j_fg(-w^2)",
      sp.simplify(64*(4 - w_**2)**3/w_**4 - j_fg.subs(w_, -w_**2)) == 0)

print("== OBS.30 the class field tower as angle halving ==")
tauF = mp.mpc(0, 1)/mp.sqrt(14)
qq = lambda t: mp.exp(2j*mp.pi*t)
def eta(t):
    qt = qq(t)
    return mp.exp(2j*mp.pi*t/24)*mp.qp(qt)
u = eta(tauF)*eta(14*tauF)/(eta(2*tauF)*eta(7*tauF))
check("u(F) = eta(t)eta(14t)/(eta(2t)eta(7t)) is a root of x^4 - 2x^3 + x^2 - 2x + 1",
      abs(u**4 - 2*u**3 + u**2 - 2*u + 1) < mp.mpf(10)**-50)
check("u(F) + 1/u(F) = 1 + sqrt 2 = eps", abs(u + 1/u - (1 + mp.sqrt(2))) < mp.mpf(10)**-50)
eps = 1 + mp.sqrt(2)
varpi = mp.sqrt(2) + 1j*mp.sqrt(7)
rho0 = 1 + (3*mp.sqrt(2) + 1j*mp.sqrt(14))/2
theta = rho0/(1/u - u)
gam = mp.atan(mp.sqrt(mp.mpf(7)/2))
check("theta = rho0/(1/u - u): theta^2 = eps*varpi and arg theta = gamma/2",
      abs(theta**2 - eps*varpi) < mp.mpf(10)**-45 and abs(mp.arg(theta) - gam/2) < mp.mpf(10)**-45)
check("varpi^2 = -5 + 2 sqrt(-14) has norm 3^4 = 5^2 + 14*2^2", 5**2 + 14*2**2 == 3**4)

n_ok = sum(c for c, _ in results)
print(f"\n{n_ok}/{len(results)} checks passed")
