"""BOD.32, the Eisenstein twin (11-04): the room's bulk is coherent, its tone incoherent, in the same variable sqrt(D).
Winding of a closed geodesic around the cusps of X0(14): psi_t(gamma) = Phi(gamma) - Phi(gamma_t), t in {2, 7, 14}, the period of
E2(z) - t E2(tz), where Phi is Rademacher's function (Phi([[a,b],[c,d]]) = (a+d)/c - 12 s(d, c)) and gamma_t = [[a, tb], [c/t, d]]
(from log eta(gamma z) - log eta(z); the log(cz + d) terms cancel). Found, for genus-only real quadratic D <= Dmax (default 1500):
  (1) psi_t is an integer-valued homomorphism on the automorphs (checked on products);
  (2) positive genus channels (D0, D1 > 0, the trivial one included) have twisted winding sums 0: L(0, chi) = 0 for real fields;
  (3) every negative genus channel (D0, D1 < 0) has  sum_A chi(A) psi_t(A) = +-12 (1 - chi(n_t)) h(D0) h(D1)/(w0 w1),
      with n_t the ideal of norm t and w = half the number of roots of unity.
By the class number formula h(d)/w = sqrt|d| L(1, chi_d)/pi, so |psi| = (12/pi^2)(1 - chi(n_t)) sqrt(D) L(1, chi_D0) L(1, chi_D1):
LINEAR in N_eff = sqrt(D), with L-values at the edge s = 1. The cusp channel (BOD.32's constant) has |R|^2 = 2^nu sqrt(D) L L at the
centre, so |R| ~ sqrt(N_eff). Coherent (Eisenstein, the bulk) against incoherent (cusp form, the tone), as N against sqrt(N).
  (4) (11-07) Where (3) comes from: it is Meyer's theorem. With Psi(g) = Phi(g) - 3 sgn(c(a+d)) (Rademacher-Meyer), zeta(0, B) = Psi(B)/12
      for a narrow class B (Hecke, Meyer 1957; Zagier, Math. Ann. 213 (1975) (9.6); Duke, "Rademacher symbol", Thm 4). The level-14
      forms of one beta run once over the narrow classes, and gamma_t is the automorph of [A/t, B, tC], the class times n_t^(+-1). So
      S0 = sum chi(A) Psi(gamma_A) = +-12 L(0, chi) = +-12 h(D0) h(D1)/(w0 w1) and S_t = sum chi(A) Psi(gamma_A,t) = chi(n_t) S0; then
      (3) is S0 - S_t = (1 - chi(n_t)) S0. The 3 sgn terms cancel in psi_t. The whole identity is a corollary of the classical one.
Run: python3 checks/bod32_eisenstein_twin.py [Dmax]   (seconds)
"""
import cypari2, math, sys, random
from fractions import Fraction as Fr
P = cypari2.Pari(); P.allocatemem(2*10**9); P('default(realprecision, 30)')
P('E = ellinit([1,0,1,4,-6]); Mm = msfromell(E, -1);')
Om_m = abs(2*float(P('imag(E.omega[2])')))
ok = []
def check(name, cond): ok.append(bool(cond)); print(('PASS ' if cond else 'FAIL ') + name)
def ded(h, k):
    h %= k; res = Fr(0); sg = 1
    while h:
        res += sg*((Fr(h, k) + Fr(k, h) + Fr(1, h*k))/12 - Fr(1, 4)); h, k = k % h, h; sg = -sg
    return res
def Phi(a, b, c, d):
    if c < 0: a, b, c, d = -a, -b, -c, -d
    return Fr(a + d, c) - 12*ded(d, c)
def psi(g, t): a, b, c, d = g; return Phi(a, b, c, d) - Phi(a, t*b, c//t, d)
def Psi(a, b, c, d): return Phi(a, b, c, d) - 3*((c*(a + d) > 0) - (c*(a + d) < 0))
def mul(g, h): return (g[0]*h[0] + g[1]*h[2], g[0]*h[1] + g[1]*h[3], g[2]*h[0] + g[3]*h[2], g[2]*h[1] + g[3]*h[3])
sq56 = {(r*r) % 56 for r in range(56)}
def kron(a, n): return int(P(f'kronecker({a}, {n})'))
def is_fund(D):
    if D % 4 == 1: return int(P(f'issquarefree({D})')) == 1
    if D % 4 == 0: return (D//4) % 4 in (2, 3) and int(P(f'issquarefree({D//4})')) == 1
    return False
def prime_discs(D):
    out = [p if p % 4 == 1 else -p for p in (int(q) for q in P(f'factor({D})[,1]~')) if p != 2]
    rest = D
    for q in out: rest //= q
    return out + ([rest] if rest != 1 else [])
def unit(D):
    P(f'e = quadunit({D}); if (norm(e) == -1, e = e^2);')
    x, y = int(P('real(e)')), int(P('imag(e)'))
    return (2*x, y) if D % 4 == 0 else (2*x + y, y)
def hw(d): return Fr(int(P(f'qfbclassno({d})')), {-3: 3, -4: 2}.get(d, 1))
Dmax = int(sys.argv[1]) if len(sys.argv) > 1 else 1500
integral = hom = pos_zero = neg_ok = meyer_ok = True; n_neg = n_pos = n_mey = 0; lin, sq = [], []
autos = []
for D in range(5, Dmax + 1):
    if not is_fund(D) or D % 56 not in sq56 or int(P(f'issquare({D})')): continue
    pd = prime_discs(D); tt = len(pd)
    pol = f'x^2 - {D//4}' if D % 4 == 0 else f'x^2 - x - {(D-1)//4}'
    cyc = [int(c) for c in P(f'bnfnarrow(bnfinit({pol}, 1))[2]')]
    if not (all(c == 2 for c in cyc) and len(cyc) == tt - 1): continue
    t, u = unit(D)
    table = {}
    for amax, bmax in ((8, 300), (20, 800), (40, 1600)):
        for a in range(-amax, amax + 1):
            if a == 0: continue
            A = 14*a
            for b in range(-bmax, bmax + 1):
                if (b*b - D) % (4*A): continue
                c = (b*b - D)//(4*A)
                vals = [A, c, A + b + c, A - b + c, 4*A + 2*b + c, A + 2*b + 4*c, 9*A + 3*b + c, A + 3*b + 9*c]
                g = tuple(kron(d, next(v for v in vals if v and math.gcd(v, d) == 1)) for d in pd)
                key = (b % 28, g)
                if key in table: continue
                gm = ((t - b*u)//2, -c*u, A*u, (t + b*u)//2); autos.append(gm)
                ev = tuple(psi(gm, s) for s in (2, 7, 14)); integral &= all(v.denominator == 1 for v in ev)
                mey = (Psi(*gm),) + tuple(Psi(gm[0], s*gm[1], gm[2]//s, gm[3]) for s in (2, 7, 14))
                table[key] = {'eis': ev, 'mey': mey, '-': Fr(str(P(f'mseval(Mm[1], Mm[2], [oo, {gm[0]}/{gm[2]}])')))}
        betas = sorted({k[0] for k in table})
        if all(len([k for k in table if k[0] == bb]) == 2**(tt - 1) for bb in betas): break
    for mask in range(1 << tt):
        D0 = 1
        for i in range(tt):
            if mask >> i & 1: D0 *= pd[i]
        D1 = D // D0
        if (D0 > 0) != (D1 > 0): continue
        for bb in betas:
            Ev = [Fr(0)]*3; Rm = Fr(0); Sm = [Fr(0)]*4
            for (b2, g), per in table.items():
                if b2 != bb: continue
                chi = 1; rem = D0
                for d, gi in zip(pd, g):
                    if rem != 1 and rem % d == 0: rem //= d; chi *= gi
                Ev = [x + chi*y for x, y in zip(Ev, per['eis'])]; Rm += chi*per['-']
                Sm = [x + chi*y for x, y in zip(Sm, per['mey'])]
            if D0 > 0:
                n_pos += 1; pos_zero &= all(x == 0 for x in Ev)
                meyer_ok &= all(x == 0 for x in Sm)
                continue
            n_neg += 1
            x = {p: kron(D0 if D0 % p else D1, p) for p in (2, 7)}
            chi_n = {2: x[2], 7: x[7], 14: x[2]*x[7]}
            hh = hw(D0) * hw(D1)
            for x_t, s in zip(Ev, (2, 7, 14)):
                neg_ok &= abs(x_t) == 12*(1 - chi_n[s])*hh
            meyer_ok &= abs(Sm[0]) == 12*hh and all(Sm[i] == chi_n[s]*Sm[0] for i, s in ((1, 2), (2, 7), (3, 14)))
            n_mey += 1
            if any(Ev):
                lin.append(float(max(abs(v) for v in Ev))/math.sqrt(D))
            if Rm: sq.append(abs(float(Rm))*Om_m/D**0.25)
for _ in range(60):
    g, h = random.choice(autos), random.choice(autos); gh = mul(g, h)
    if gh[2] != 0: hom &= all(psi(gh, s) == psi(g, s) + psi(h, s) for s in (2, 7, 14))
check('(1) the winding periods psi_t (t = 2, 7, 14) are integers and additive on products of automorphs', integral and hom)
check(f'(2) all {n_pos} positive genus channels (trivial included) have twisted winding sums 0', pos_zero)
check(f'(3) all {n_neg} negative genus channels: sum chi(A) psi_t(A) = +-12 (1 - chi(n_t)) h(D0) h(D1)/(w0 w1) for t = 2, 7, 14', neg_ok)
check(f'(4) Meyer: in all {n_mey} negative channels S0 = sum chi Psi(gamma) = +-12 h0 h1/(w0 w1) = +-12 L(0, chi) and S_t = chi(n_t) S0 '
      '(t = 2, 7, 14); in the positive channels S0 = S_t = 0. So (3) = (1 - chi(n_t)) S0, a corollary of the classical identity', meyer_ok)
print('Eisenstein |psi|/sqrt(D):  min %.3f  median %.3f  max %.3f   (coherent: O(1) in N_eff = sqrt D)' % (min(lin), sorted(lin)[len(lin)//2], max(lin)))
print('cusp      |R|/D^(1/4):     min %.3f  median %.3f  max %.3f   (incoherent: O(1) in sqrt(N_eff))' % (min(sq), sorted(sq)[len(sq)//2], max(sq)))
print('\n%d/%d passed' % (sum(ok), len(ok)))
assert all(ok)
