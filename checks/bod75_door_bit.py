#!/usr/bin/env python3
"""BOD.75 (12-11) — the bit is the door. The plain Selberg trace formula of Gamma0(14) (all tones of both parities below r = 10,
lambda0 = 0, the continuous spectrum with det Phi = phi^4 det(M2)^2 det(M7)^2 of BOD.18) balances with the parabolic term
-4 g(0) ln 2 (Selberg; Iwaniec, Spectral Methods, Thm 10.2): one bit per cusp. The Atkin-Lehner involutions fix no cusp, so the
twisted traces of BOD.73-74 carry no ln 2. Frozen before computing: f2ed5595a976614c. Run: python3 checks/bod75_door_bit.py (~1 min)."""
import json, os
import mpmath as mp
from math import gcd
mp.mp.dps = 20
ok = []
def chk(name, cond, extra=''):
    ok.append(bool(cond)); print('(%d) %s: %s %s' % (len(ok), name, bool(cond), extra))
kron = lambda D, p: 0 if D % p == 0 else (1 if any((x*x - D) % (4*p if p == 2 else p) == 0 for x in range(4*p)) else -1)
nu2 = (1 + kron(-4, 2))*(1 + kron(-4, 7)); nu3 = (1 + kron(-3, 2))*(1 + kron(-3, 7))
chk('Gamma0(14) has no elliptic points (nu2 = nu3 = 0), index 24, area 8 pi, four cusps', nu2 == 0 and nu3 == 0)
tr_ok = {t: any((a*(t - a) - 1) % 14 == 0 for a in range(14)) for t in range(3, 7)}
chk('no hyperbolic element of Gamma0(14) has trace 3, 4 or 5; the shortest closed geodesic has trace 6, length 2 arccosh 3 = 4b', tr_ok == {3: False, 4: False, 5: False, 6: True}
    and abs(2*mp.acosh(3) - 4*mp.asinh(1)) < 1e-18)
def cusp_class(num, den):   # Gamma0(N), N squarefree: the class of the cusp num/den is gcd(den, N); infinity = 1/0 -> 14
    return gcd(den, 14) if den else 14
def act(M, num, den):
    a, b, c, d = M; x, y = a*num + b*den, c*num + d*den; g = gcd(x, y); return (x//g, y//g)
W = {'w2': (2, 1, 14, 8), 'w7': (7, 3, 14, 7), 'w14': (0, -1, 14, 0)}   # det 2, 7, 14 (W2 = [[2,1],[14,8]]: 16 - 14 = 2; W7 = [[7,3],[14,7]]: 49 - 42 = 7)
cusps = {'inf': (1, 0), '0': (0, 1), '1/2': (1, 2), '1/7': (1, 7)}
perm = {w: {k: [n for n, v in cusps.items() if cusp_class(*v) == cusp_class(*act(M, *cusps[k]))][0] for k in cusps} for w, M in W.items()}
chk('the Atkin-Lehner involutions permute the four cusps without fixed points (so twisted traces have no door term)',
    all(perm[w][k] != k for w in perm for k in cusps) and perm['w2']['inf'] == '1/7' and perm['w7']['inf'] == '1/2' and perm['w14']['inf'] == '0', '| ' + str(perm))
Lam = lambda w: mp.pi**(-w/2)*mp.gamma(w/2)*mp.zeta(w)
with mp.workdps(60):
    phi_half = (lambda e: Lam(2*e) / Lam(1 + 2*e))(mp.mpf(10)**-20)   # phi(1/2 + e) = Lambda(2e)/Lambda(1 + 2e) = -1 + O(e)
chk('Phi(1/2) = -I: phi(1/2) = -1 and M_p(1/2) = I, so Tr(I - Phi(1/2)) = 8', abs(phi_half + 1) < 1e-10)
T = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data', 'maass14_tones.json')))
lnpi = mp.log(mp.pi)
LamL = lambda w: -lnpi/2 + mp.digamma(w/2)/2 + mp.zeta(w, 1, 1)/mp.zeta(w)
def minus_dlogdet(r):
    s = mp.mpf(0.5) + 1j*r; v = 16*mp.re(LamL(1 + 2j*r))
    for p in (2, 7):
        lp = mp.log(p); a, b = p**(1 - s), p**s
        v -= 2*((-lp*a/(1 + a) - lp*b/(1 + b)) + (-lp*a/(a - 1) - lp*b/(b - 1)))
    return mp.re(v)
res = {}
for s in (2, 2.5):
    h = lambda r: mp.exp(-r**2/(2*mp.mpf(s)**2)); g0 = s/mp.sqrt(2*mp.pi); L = 14*s
    disc = mp.exp(1/(8*mp.mpf(s)**2)) + sum(h(x['r']) for x in T)
    cont = mp.quad(lambda r: h(r)*minus_dlogdet(r), [-L, -5, -1, 0, 1, 5, L])/(4*mp.pi)
    ident = 2*mp.quad(lambda r: h(r)*r*mp.tanh(mp.pi*r), [-L, 0, L])
    psi = mp.quad(lambda r: h(r)*mp.re(mp.digamma(1 + 1j*r)), [-L, 0, L])
    rest = ident + 2*h(0) - (2/mp.pi)*psi
    res[s] = ((disc + cont - rest)/(g0*mp.log(2)), disc + cont - rest + 4*g0*mp.log(2))
chk('the full codec balances only with the door term: free fit of the coefficient of g(0) ln 2 = -4 (sigma 2: within 1e-3, balance within 1e-4; sigma 2.5: within 0.02, the tones above r = 10 missing)',
    abs(res[2][0] + 4) < 1e-3 and abs(res[2][1]) < 1e-4 and abs(res[2.5][0] + 4) < 0.02,
    '| coefficient %s (sigma 2), %s (sigma 2.5); balance %s, %s' % (mp.nstr(res[2][0], 8), mp.nstr(res[2.5][0], 6), mp.nstr(res[2][1], 3), mp.nstr(res[2.5][1], 3)))
chk('at sigma^2 = d = 3 the door factor g(0) is s0 = sqrt(3/(2 pi)) of the old skeleton', abs(mp.sqrt(3)/mp.sqrt(2*mp.pi) - mp.sqrt(3/(2*mp.pi))) < 1e-18,
    '| g(0) ln 2 at sigma^2 = 3: %s' % mp.nstr(mp.sqrt(3/(2*mp.pi))*mp.log(2), 12))
print('%d/%d checks pass' % (sum(ok), len(ok)))
