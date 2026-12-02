#!/usr/bin/env python3
"""BOD.55: doubling and the dual isogeny on the egg's Sha; G and G2 from the special value; the density of states of the
hexagon family is its real period for every regular k (a theorem, checked at non-integer k); the Lehmer numbers of
sqrt2 + sqrt-7 have primitive divisors = +-1 mod m, never ramified; the Planck ratio against 2^127.
(1) E'(H)[2] has order 4 and E'[phihat] order 2; U_2 = a_2 = -1 on the class 14a, so on Sha(E'/H):
    ker(U_2 - 1) = ker[2] = ker(phihat) = the Cassels-Tate plane (BOD.54), on E'(H) not.
(2) G = a_2 L(E,1)/Omega+ = -1/6 exactly; G2 = 2G(1 + G)/(1 - G)^3 = -2(s - 1)(s - 2)/s^3 = -60/343; not a Tamagawa number,
    not L/Omega of any twist of the room.
(3) DOS of A = x + 1/x + y + 1/y + x/y + y/x at A0 = k - 2 equals Omega_re(P_k)/(4 pi^2) for k = 1, 5, 7, 9/2, 13/3, 63/10, 7/5.
(4) Lehmer numbers u_m of (alpha, beta) = (sqrt2 + sqrt-7, sqrt2 - sqrt-7), m <= 20: primitive divisors are +-1 mod m and
    never in {2, 7} u {p | m}; u_1 = u_2 = 1, u_3 = -1.
(5) The splittings that silence b produce the coin's partners: 2 = z zbar in Q(sqrt-7) (pi^2 = z, 2-part on the egg) and
    7 = (3 + sqrt2)(3 - sqrt2) in Q(sqrt2) (3-part on E/<2P>, BOD.50).
(6) (M_P/m_p)^2 = 1.693150e38 (CODATA); 2^127 is 0.488% too large, 217 sigma of G.
Frozen 61407091aff24aaf before computing. About one minute."""
import cypari2
from fractions import Fraction as Fr
pari = cypari2.Pari(); pari.allocatemem(2 * 10**9); pari.set_real_precision(38)
G = lambda s: pari(s)
ok = []
def check(name, cond):
    ok.append(bool(cond)); print('  [%s] %s' % ('ok' if cond else 'FAIL', name), flush=True)

print('(1) kernels on the egg')
G('Hf = nfinit(t^8 + 4*t^6 + t^4 - 6*t^2 + 4); Eg = ellinit([1,0,1,-36,-70], Hf); tg = elltors(Eg)')
G('T = List(); for (i = 0, tg[2][1]-1, for (j = 0, tg[2][2]-1, listput(T, elladd(Eg, ellmul(Eg, tg[3][1], i), ellmul(Eg, tg[3][2], j))))); T = Vec(T)')
check("E'(H)_tors = Z/6 x Z/2 with E'(H)[2] of order 4 (E'[phihat] has order 2); a_2 = -1 on every curve of 14a, so U_2 - 1 = -2 = -phi phihat on E': on Sha(E'/H) its kernel is the Cassels-Tate plane ker(phihat) (BOD.54), on E'(H) it is twice as large",
      G('tg[2]') == G('[6, 2]') and int(G('#select(P -> #P == 1 || ellorder(Eg, P) <= 2, T)')) == 4
      and all(int(G('ellap(ellinit(%s), 2)' % e)) == -1 for e in ('[1,0,1,4,-6]', '[1,0,1,-36,-70]', '[1,0,1,-1,0]', '[1,0,1,-11,12]', '[1,0,1,-171,-874]', '[1,0,1,-2731,-55146]')))

print('(2) G and G2')
G('E = ellinit([1,0,1,4,-6]); r = bestappr(lfun(E, 1)/E.omega[1], 10^6); g = ellap(E, 2)*r')
tw = {d: G('my(Ed = ellinit(elltwist(E, %d))); Ed = ellchangecurve(Ed, ellglobalred(Ed)[2]); my(L = lfun(Ed, 1), om = if (Ed.disc > 0, 2*Ed.omega[1], Ed.omega[1])); if (abs(L) < 1e-20, 0, bestappr(L/om, 10^5))' % d) for d in (-7, 8, -8, -4, 28, -56, 56)}
print('     twists L/Omega:', {d: str(v) for d, v in tw.items()})
check('L(E,1)/Omega+ = 1/6 = prod c_p/|E(Q)_tors|^2 (6/36); G = a_2 L(E,1)/Omega+ = -1/6; G2 = 2G(1 + G)/(1 - G)^3 = -2(s-1)(s-2)/s^3 = -60/343 with s = 7 = 1 + |E(Q)_tors|; -60/343 is no Tamagawa number and no L/Omega of the twists by -7, 8, -8, -4, 28, -56, 56',
      G('r') == G('1/6') and G('g') == G('-1/6') and G('2*g*(1+g)/(1-g)^3') == G('-60/343') and Fr(-2*6*5, 343) == Fr(-60, 343)
      and G('ellglobalred(E)[3]') == 6 and all(str(v) != '-60/343' for v in tw.values()))

print('(3) density of states = period on the whole band')
G('cc(a, A0) = (A0 - 2*cos(a))/(4*cos(a/2))')
G('f(a, A0) = my(c = cc(a, A0)); if (abs(c) >= 1, 0, 2/(4*abs(cos(a/2))*sqrt(1 - c^2)))')
G('''rho(A0) = my(ends = List(), N = 2000, s = 0);
  for (j = 0, N - 1, my(a1 = -Pi + 2*Pi*j/N, a2 = -Pi + 2*Pi*(j+1)/N); if ((abs(cc(a1, A0)) < 1) != (abs(cc(a2, A0)) < 1), listput(ends, solve(a = a1, a2, abs(cc(a, A0)) - 1))));
  ends = vecsort(Vec(ends));
  if (#ends == 0, s = intnum(a = -Pi, Pi, f(a, A0)),
    my(pts = concat(concat([-Pi], ends), [Pi])); for (j = 1, #pts - 1, my(m = (pts[j] + pts[j+1])/2); if (abs(cc(m, A0)) < 1, s += intnum(a = [pts[j], -1/2], [pts[j+1], -1/2], f(a, A0)))));
  s/(4*Pi^2)''')
rat = {}
for k in ('1', '5', '7', '9/2', '13/3', '63/10', '7/5'):
    rat[k] = float(G('abs(4*Pi^2*rho((%s) - 2)/ellinit(ellfromeqn((1 + x)*(1 + y)*(x + y) - (%s)*x*y)).omega[1] - 1)' % (k, k)))
print('     |ratio - 1|:', rat)
check('DOS(A0 = k - 2) = Omega_re(P_k)/(4 pi^2) to better than 1e-17 at k = 1, 5, 7 and at the non-integer k = 9/2, 13/3, 63/10, 7/5 (coarea formula: DOS = (1/4pi^2)|int over the torus cycle of dx/F_y|, a period; its homology class is constant on the regular interval 0 < k < 8); at k = 7 the period is Omega+(14a1)',
      all(v < 1e-17 for v in rat.values()) and float(G('abs(ellinit(ellfromeqn((1 + x)*(1 + y)*(x + y) - 7*x*y)).omega[1] - ellinit([1,0,1,4,-6]).omega[1])')) < 1e-30)

print('(4) Lehmer numbers of sqrt2 + sqrt-7')
G('L = nfinit(subst(polcompositum(x^2 - 2, x^2 + 7)[1], x, y))')
G('r2 = nfroots(L, x^2 - 2)[1]; r7 = nfroots(L, x^2 + 7)[1]; al = Mod(nfbasistoalg(L, r2) + nfbasistoalg(L, r7), L.pol); be = Mod(nfbasistoalg(L, r2) - nfbasistoalg(L, r7), L.pol)')
seen, bad, allpm, us = set(), [], True, []
for m in range(1, 21):
    u = int(G('polcoef(lift((al^%d - be^%d)/(if (%d %% 2, al - be, al^2 - be^2))), 0)' % (m, m, m)))
    us.append(u)
    ps = [int(p) for p in G('factor(%d)[,1]' % abs(u))] if abs(u) > 1 else []
    prim = [p for p in ps if p not in seen and p not in (2, 7)]
    seen.update(ps)
    ram = set([2, 7] + ([int(p) for p in G('factor(%d)[,1]' % m)] if m > 1 else []))
    if set(prim) & ram: bad.append(m)
    if any(p % m not in (1, m - 1) for p in prim): allpm = False
check('(alpha + beta)^2 = 8, alpha beta = 9; u_1..u_20 = 1, 1, -1, -10, -71, 19, 791, 620, -2159, -7739, ...; every primitive prime divisor is +-1 mod m and none lies in {2, 7} u {p | m}, the only primes that can ramify in K(pi^(1/m)) over Q: the identification of primitive divisors with ramified primes fails for all m',
      G('lift((al + be)^2)') == 8 and G('lift(al*be)') == 9 and us[:10] == [1, 1, -1, -10, -71, 19, 791, 620, -2159, -7739] and bad == [] and allpm)

print('(5) the splittings behind the silence of b and behind the partners of the coin')
check('chi_-7(2) = +1 and 2 = z zbar with z = (-1 + sqrt-7)/2 (= pi^2, the coin\'s 2-partner on the egg); chi_8(7) = +1 and 7 = (3 + sqrt2)(3 - sqrt2) (3 + sqrt2 the coin\'s 3-partner on E/<2P>, BOD.50); these two signs are the Euler factors 1 - chi(p2), 1 - chi(p7) = 0 that silence b',
      int(G('kronecker(-7, 2)')) == 1 and int(G('kronecker(8, 7)')) == 1 and G('norm(Mod((-1 + w)/2, w^2 + 7))') == 2 and G('norm(Mod(3 + v, v^2 - 2))') == 7)

print('(6) the Planck ratio')
from mpmath import mp, mpf
mp.dps = 30
X = mpf('1.054571817e-34') * 299792458 / (mpf('6.67430e-11') * mpf('1.67262192595e-27')**2)
dev = mpf(2)**127 / X - 1
check('(M_P/m_p)^2 = hbar c/(G m_p^2) = 1.693150e38 (CODATA 2022); 2^127 exceeds it by 0.488%, i.e. 217 standard deviations of G (2.2e-5): any formula must supply the factor 0.995144',
      abs(X / mpf('1.693150e38') - 1) < 1e-6 and abs(dev - mpf('0.0048792')) < 1e-6 and 200 < dev / mpf('2.25e-5') < 230)
print('%d/%d checks passed' % (sum(ok), len(ok)))
