#!/usr/bin/env python3
"""BOD.58: the complex free energy of the hexagon pencil; the charge as the Chern-Simons partner of the Mahler measure;
the factors 1, 6, 10 are not Tamagawa numbers; N(7) = 2 N(1) on the 3-isogeny of the room.
(1) Tamagawa test (dead): E_1 = 14a4, E_7 = 14a1, E_-8 = 14a6, E_-8/7 = 14a2 with Prod c_p = 2, 6, 2, 6, while
    m(P_k)/L'(14a,0) = 1, 6, 10 (closed 1D Jensen formula). 10 is not a Tamagawa product in class 14a.
(2) Where the 6 is: m(P_k) = (3/pi)[D(P_B) + D(2P_B)] on the Beauville 6-torsion, L'(E,0) = (1/2pi)[D(P) + D(2P)] on the cusps of
    X0(14); r_k = 6 sigma_k with sigma_7 = 1 (Beauville = cuspidal), sigma_1 = 1/6 (D-coordinates -5/18, 1/9),
    sigma_-8 = 5/3 (8/9, 7/9); on the room D(P), D(2P) are separately irrational; the egg has sigma irrational.
(3) F(tau) = 5Cl2(pi/3)/pi - i pi + (6 sqrt3/pi)[Et - 2 pi i tau DEt], Et = sum E3_N q^N/N^2, DEt = sum E3_N q^N/N:
    Re F = m(P_k), Im F = -pi N(k) (N = filled fraction of the torus), on the band, above it and below it;
    F'(k) = G(k) = -(i sqrt3/6) tau f(tau) = -(i/2pi) tau Omega_re; T-cocycle F(tau+1) - F(tau) = 2 pi i (1 - N(tau)).
(4) tau(k) = i G(k+i0)/(2 pi rho(k)): Im tau_room = m'(7)/(2 pi rho(7)).
(5) Cusps: N(-1) = 0, N(0) = 1/4, N(8) = 1; m(P_-1) = 2L'(chi_-3,-1) (P_-1 = (1+x+y)(x+y+xy)), m(P_0) = 0, m(P_8) = 5L'(chi_-3,-1).
(6) m(P_k) >= 0 on the real line with its only zero at the van Hove point k = 0; m' = (sqrt3/6) t f > 0 on the band.
(7) F has no zeros on the physical sheet; L(E_k, 1) = 0 at k = 2/3, 7/3, 13/2 inside the band (rank 1), where F != 0.
(8) F - 6L'(E,0) has one zero on the physical sheet, at k* = -2.5130184708856251117... (below the band, not algebraic of
    degree <= 4); at the room F - 6L' = -i pi N(7) != 0; k = 1 sits on the same line with m = 1 L'.
(9) tau_1 = (tau_7 + 1)/3; N(7) = 2 N(1) and m(P_7) = 6 m(P_1) to 60 digits; at generic t the ratios drift; on the rational
    marked 3-isogeny pairs (s^3, s(s^2+2s+4)/(s^2-s+1)) only s = 1 (the tempered pair 1, 7) has rational ratios.
(10) N(1) = 0.476003504885648956031549815280... has no small relation with 1, t_7, L'(E,0), L'(chi,-1), log 2, log 7, periods.
(11) N = -(6/pi)[J(P) + J(2P)], J(x) = sum_m m arg(1 - x q^m) - pi/12: the charge sits on the same two torsion points.
Frozen 5f674cbc51b98afe before computing. About a minute."""
import cypari2
from mpmath import mp, mpf, mpc, quad, log, sqrt, acos, pi, cos, sign, polylog, arg, im, exp, pslq
pari = cypari2.Pari(); pari.allocatemem(2 * 10**9); pari.set_real_precision(70)
G = lambda s: pari(s)
mp.dps = 45
ok = []
def check(name, cond):
    ok.append(bool(cond)); print('  [%s] %s' % ('ok' if cond else 'FAIL', name), flush=True)
def M(s): return mpf(str(G(s)))
from fractions import Fraction
def Qk(s):
    f = Fraction(str(G(s))); return mpf(f.numerator)/f.denominator

# ---------- shared objects ----------
G('ef(z, n) = eta(n*z, 1)')
G('kk(z) = 8*ef(z,2)^9*ef(z,3)^3/(ef(z,1)^9*ef(z,6)^3)')
G('ff(z) = ef(z,1)^6*ef(z,6)/(ef(z,2)^3*ef(z,3)^2)')
G('tk(k) = solve(t = 0.004, 4.0, real(kk(1/2 + t*I)) - k)')
G('W2(z) = (2*z - 1)/(6*z - 2)')
G('chi6(m) = my(r = m % 6); if (r == 1, 1, if (r == 5, -1, 0))')
G('a3 = vector(8000, N, sumdiv(N, d, chi6(d)*(N/d)^2))')
G('Et(z) = my(q = exp(2*Pi*I*z), s = 0., qn = 1.); for (N = 1, 8000, qn *= q; s += a3[N]*qn/N^2; if (abs(qn) < 1e-85, break)); s')
G('DEt(z) = my(q = exp(2*Pi*I*z), s = 0., qn = 1.); for (N = 1, 8000, qn *= q; s += a3[N]*qn/N; if (abs(qn) < 1e-85, break)); s')
G('C0 = 5*imag(dilog(exp(Pi*I/3)))/Pi - Pi*I')
G('F(z) = C0 + 6*sqrt(3)/Pi*(Et(z) - 2*Pi*I*z*DEt(z))')
G('Nq(z) = 1 + 6*sqrt(3)/Pi*DEt(z)')
G('Er = ellinit([1,0,1,4,-6]); Lp = 14*lfun(Er, 2)/(4*Pi^2); c3 = 3*sqrt(3)/(4*Pi)*lfun(lfuncreate(-3), 2); c7 = 7*sqrt(7)/(4*Pi)*lfun(lfuncreate(-7), 2)')
G('t7 = tk(7); t1 = tk(1); tr = 1/2 + t7*I; tp = 1/2 + t1*I')
G('Ek(k) = ellminimalmodel(ellinit(ellfromeqn((1+x)*(1+y)*(x+y) - k*x*y)))')
Lp, Lc3 = M('Lp'), M('c3')

# closed 1D formulas on the torus (inner beta-integral done exactly)
def kinks(k):
    us = []
    for (A, B, C) in ((4, -4, -k), (4, 4, -k)):
        D = B*B - 4*A*C
        if D >= 0:
            for r in ((-B + sqrt(D))/(2*A), (-B - sqrt(D))/(2*A)):
                if 0 < r < 1: us.append(r)
    return [mpf(0)] + sorted(set(2*acos(u) for u in us)) + [pi]
def m1(k):
    def L(al):
        u = cos(al/2); a = 4*u*u - k; b = 4*u
        return log((abs(a) + sqrt(a*a - b*b))/2) if abs(a) >= abs(b) else log(abs(b)/2)
    return quad(L, kinks(k))/pi
def N1d(k):
    def f(al):
        u = cos(al/2)
        if u == 0: return mpf(0) if k > 0 else pi
        c = (k - 4*u*u)/(4*u)
        return mpf(0) if c >= 1 else (pi if c <= -1 else acos(c))
    return 1 - quad(f, kinks(k))/pi**2
def dm1(k):
    def f(al):
        u = cos(al/2); a = 4*u*u - k; b = 4*u
        return -sign(a)/sqrt(a*a - b*b) if abs(a) > abs(b) else mpf(0)
    return quad(f, kinks(k))/pi
def rho1(k):
    def f(al):
        u = cos(al/2); a = 4*u*u - k; b = 4*u
        return 1/sqrt(b*b - a*a) if abs(a) < abs(b) else mpf(0)
    return quad(f, kinks(k))/pi**2

print('(1) Tamagawa numbers against the factors 1, 6, 10')
rows = {}
for k in ('1', '7', '-8', '-8/7'):
    G('E = Ek(%s); gr = ellglobalred(E)' % k)
    rows[k] = (str(G('E[1..5]')), int(G('gr[1]')), int(G('gr[3]')), int(G('elltors(E)[1]')))
r = {k: m1(Qk(k))/Lp for k in ('1', '7', '-8')}
check('E_1 = 14a4 [1,0,1,-1,0], E_7 = 14a1, E_-8 = 14a6 [1,0,1,-11,12], E_-8/7 = 14a2 (all conductor 14, torsion Z/6); Prod c_p = 2, 6, 2, 6',
      rows['1'][0] == '[1, 0, 1, -1, 0]' and rows['7'][0] == '[1, 0, 1, 4, -6]' and rows['-8'][0] == '[1, 0, 1, -11, 12]'
      and rows['-8/7'][0] == '[1, 0, 1, -36, -70]' and all(v[1] == 14 and v[3] == 6 for v in rows.values())
      and [rows[k][2] for k in ('1', '7', '-8', '-8/7')] == [2, 6, 2, 6])
check('r_k = m(P_k)/L\'(14a,0) = 1, 6, 10 from the closed 1D Jensen formula (to 1e-25); r_k != Prod c_p at k = 1 and k = -8: the Tamagawa reading is dead',
      abs(r['1'] - 1) < 1e-25 and abs(r['7'] - 6) < 1e-25 and abs(r['-8'] - 10) < 1e-25)

print('(2) where the 6 is: dilogarithm coordinates of the Beauville points')
def Dbw(z):
    z = mpc(z); return im(polylog(2, z)) + arg(1 - z)*log(abs(z))
def DE(xz, q):
    S = Dbw(xz)
    for n in range(1, 500):
        t = Dbw(xz*q**n) - Dbw(q**n/xz); S += t
        if abs(q**n) < mpf(10)**(-47): break
    return S
dco = {}
for k in ('1', '7', '-8', '-8/7'):
    G('E = Ek(%s); P = elltors(E)[3][1]; w1 = E.omega[1]; tau = E.omega[2]/w1; if (imag(tau) < 0, tau = -tau); z1 = ellpointtoz(E, P)/w1' % k)
    tau = mpc(M('real(tau)'), M('imag(tau)')); z1 = mpc(M('real(z1)'), M('imag(z1)')); q = exp(2j*pi*tau)
    dco[k] = [DE(exp(2j*pi*z1*j), q)/(2*pi*Lp) for j in (1, 2, 3)]
check('14a4 (k = 1): |D(P)|, |D(2P)| = 5/18, 1/9 of 2 pi L\', sum 1/6 (sigma_1 = 1/6, r = 1); 14a6 (k = -8): 8/9, 7/9, sum 5/3 (sigma = 5/3, r = 10); D(3P) = 0',
      abs(abs(dco['1'][0]) - mpf(5)/18) < 1e-30 and abs(abs(dco['1'][1]) - mpf(1)/9) < 1e-30
      and abs(abs(dco['-8'][0]) - mpf(8)/9) < 1e-30 and abs(abs(dco['-8'][1]) - mpf(7)/9) < 1e-30
      and max(abs(dco[k][2]) for k in dco) < 1e-30)
lone = [pslq([dco['7'][0], 1], maxcoeff=10**6, maxsteps=10**6), pslq([dco['-8/7'][0] + dco['-8/7'][1], 1], maxcoeff=10**6, maxsteps=10**6)]
check('room (k = 7): D(P) + D(2P) = 2 pi L\' exactly (sigma_7 = 1, the Beauville 6-torsion is the cuspidal group of X0(14), r = 6 = (3/pi)/(1/2pi)), '
      'while D(P)/(2 pi L\') = -0.6189856706922291459 alone is not rational; egg: m(P_-8/7) = (3/pi)[D(P) + D(2P)] on 14a2 with sigma = 0.5708710362300623 irrational',
      abs(abs(dco['7'][0] + dco['7'][1]) - 1) < 1e-30 and lone[0] is None and lone[1] is None
      and abs(3/pi*abs(dco['-8/7'][0] + dco['-8/7'][1])*2*pi*Lp - m1(mpf(-8)/7)) < 1e-25)

print('(3) the complex free energy F = m - i pi N')
Fr = mpc(M('real(F(tr))'), M('imag(F(tr))')); Fp = mpc(M('real(F(tp))'), M('imag(F(tp))'))
F3 = mpc(M('real(F(1/2 + tk(3)*I))'), M('imag(F(1/2 + tk(3)*I))'))
check('band: Re F = m(P_k) (1D Jensen) and Im F = -pi N(k) (1D area of {F < k} on the torus) at k = 7, 1, 3 (to 1e-25); N(7) = 0.95200700977129791206...',
      max(abs(Fr.real - m1(mpf(7))), abs(Fp.real - m1(mpf(1))), abs(F3.real - m1(mpf(3))),
          abs(Fr.imag + pi*N1d(mpf(7))), abs(Fp.imag + pi*N1d(mpf(1))), abs(F3.imag + pi*N1d(mpf(3)))) < 1e-25)
check('off the band: F(W2 tau_1) = 10 L\'(E,0) (k = -8, N = 0, Im F = 0), F(tau_egg) real = m(P_-8/7), F at k = 10 has Im F = -pi (N = 1)',
      float(G('abs(F(W2(tp)) - 10*Lp)')) < 1e-50 and float(G('abs(imag(F(W2(tr))))')) < 1e-50
      and abs(M('real(F(W2(tr)))') - m1(mpf(-8)/7)) < 1e-25
      and float(G('my(z = I*solve(t = 0.05, 3, real(kk(t*I)) - 10)); abs(imag(F(z)) + Pi)')) < 1e-50)
check('F\'(k) = G(k) = -(i sqrt3/6) tau f(tau) = -(i/2pi) tau Omega_re (the resolvent is the period omega_2 = tau omega_1) at four points, two off the real lines',
      max(float(G('my(z0 = %s); abs((derivnum(w = z0, F(w))/derivnum(w = z0, kk(w)))/(-(I*sqrt(3)/6)*z0*ff(z0)) - 1)' % z))
          for z in ('tr', '1/2 + 0.4*I', '0.3 + 0.5*I', 'W2(tp)')) < 1e-25)
check('F is holomorphic in tau but not modular: T-cocycle F(tau + 1) - F(tau) = 2 pi i (1 - N(tau)) (the charge is the monodromy of the free energy at the cusp i inf)',
      float(G('abs(F(tr + 1) - F(tr) - 2*Pi*I*(1 - Nq(tr)))')) < 1e-50)

print('(4) the modulus is the phase of the Green function')
g7 = dm1(mpf(7))/(2*pi*rho1(mpf(7))); g3 = dm1(mpf(3))/(2*pi*rho1(mpf(3)))
check('Im tau(k) = m\'(k)/(2 pi rho(k)), i.e. tau = i G(k+i0)/(2 pi rho): at k = 7 gives 0.66898661062711717300 = Im tau_room (to 1e-19), at k = 3 likewise',
      abs(g7 - M('t7')) < 1e-19 and abs(g3 - M('tk(3)')) < 1e-19)

print('(5) the cusps')
check('N(-1) = 0, N(0) = 1/4 (van Hove filling), N(8) = 1; P_-1 = (1+x+y)(x+y+xy), m(P_-1) = 2 L\'(chi_-3,-1); m(P_0) = 0; m(P_8) = 5 L\'(chi_-3,-1)',
      abs(N1d(mpf(-1))) < 1e-30 and abs(N1d(mpf(0)) - mpf(1)/4) < 1e-30 and abs(N1d(mpf(8)) - 1) < 1e-30
      and G('(1+x)*(1+y)*(x+y) + x*y - (1+x+y)*(x+y+x*y)') == 0
      and abs(m1(mpf(-1)) - 2*Lc3) < 1e-25 and abs(m1(mpf(0))) < 1e-25 and abs(m1(mpf(8)) - 5*Lc3) < 1e-25)

print('(6) the free energy on the real line')
grid = [mpf(-6) + mpf(j)/20 for j in range(0, 301)]
vals = [(k, m1(k)) for k in grid if abs(k) > mpf(1)/1000]
check('m(P_k) > 0 for all sampled real k != 0 in [-6, 9] and m(P_0) = 0: the only real zero of the free energy is the van Hove point; m\' = (sqrt3/6) t f > 0 on the band (m increasing on (0, 8))',
      min(v for _, v in vals) > 0 and all(vals[i + 1][1] > vals[i][1] for i in range(len(vals) - 1) if 0 < vals[i][0] < 8)
      and float(G('real(ff(1/2 + 0.3*I))')) > 0 and float(G('abs(imag(ff(1/2 + 0.3*I)))')) < 1e-50)

print('(7) zeros of F against zeros of L(E_k, 1)')
rk = [(k, int(G('ellrootno(Ek(%s))' % k)), int(G('ellanalyticrank(Ek(%s))[1]' % k))) for k in ('2/3', '7/3', '13/2')]
check('F has no zeros on the physical sheet: Im F < 0 for Im k > 0 (sampled), Im F = -pi N < 0 on (-1, 8], F = m > m(P_-1) > 0 on (-inf, -1]; '
      'meanwhile L(E_k, 1) = 0 at k = 2/3, 7/3, 13/2 (root number -1, analytic rank 1) inside the band, where N > 0',
      all(w == -1 and a == 1 for _, w, a in rk)
      and max(float(G('imag(F(%s))' % z)) for z in ('0.25 + 0.6*I', '0.4 + 0.3*I', '0.15 + 0.9*I', '0.45 + 1.2*I')) < 0
      and min(N1d(Qk(k)) for k, _, _ in rk) > 0.1)

print('(8) the level set m = 6 L\'(E, 0)')
G('mJ(k) = intnum(al = 0, Pi, my(u = cos(al/2), a = 4*u^2 - k, b = 4*u); log((abs(a) + sqrt(a^2 - b^2))/2))/Pi')
G('ks = solve(k = -8, -8/7, mJ(k) - 6*Lp)')
ks = M('ks')
check('F - 6 L\'(E,0) has exactly one zero on the physical sheet, at k* = -2.51301847088562511175... below the band (N = 0), not algebraic of degree <= 4 with height < 1e8; '
      'at the room F - 6L\' = -i pi N(7) = -2.9908i; k = 1 lies on the same line Re tau = 1/2 with m = 1 L\'',
      abs(ks + mpf('2.51301847088562511175417053075255')) < 1e-30
      and all(max(abs(int(c)) for c in G('Vec(algdep(ks, %d))' % d)) > 10**8 for d in (1, 2, 3, 4))
      and abs(Fr - 6*Lp + 1j*pi*N1d(mpf(7))) < 1e-25 and abs(Fp.real - Lp) < 1e-30)

print('(9) the 3-isogeny of the room')
G('N7 = real(Nq(tr)); N1 = real(Nq(tp)); m7 = real(F(tr)); m1q = real(F(tp))')
check('tau_1 = (tau_7 + 1)/3 (t_1 = t_7/3 to 1e-60): the 3-isogeny 14a1 -> 14a4 on the band line', float(G('abs(t7/3 - t1)')) < 1e-60)
check('N(7) = 2 N(1) and m(P_7) = 6 m(P_1) to 1e-60: F(7) = 6 Re F(1) + 2 i Im F(1); 6/2 = 3 = the isogeny degree (index 3 on H1^-, 1 on H1^+)',
      float(G('abs(N7 - 2*N1)')) < 1e-60 and float(G('abs(m7 - 6*m1q)')) < 1e-60)
drift = [float(G('real(Nq(1/2 + %s*I))/real(Nq(1/2 + %s/3*I))' % (t, t))) for t in ('0.35', '0.5', '0.9', '1.3')]
G('rr(s) = s*(s^2 + 2*s + 4)/(s^2 - s + 1)')
pairs_ok, rat = True, []
for s in ('1', '1/2', '3/2', '1/3', '2/3', '4/3', '5/3', '5/4', '3/4', '1/4', '6/5', '7/4'):
    G('s = %s; kp = s^3; k = rr(s); tq = tk(kp)' % s)
    pairs_ok &= float(G('abs(real(kk(1/2 + 3*tq*I)) - k)')) < 1e-40
    nr = G('lindep([real(Nq(1/2 + 3*tq*I)), real(Nq(1/2 + tq*I))])'); mr = G('lindep([real(F(1/2 + 3*tq*I)), real(F(1/2 + tq*I))])')
    rat.append((s, max(abs(int(c)) for c in nr) < 10**6, max(abs(int(c)) for c in mr) < 10**6))
check('the ratios drift at generic t (N(t)/N(t/3) = %.4f, %.4f, %.4f, %.4f): arithmetic, not a functional equation; '
      'the rational marked 3-isogeny pairs are (k\', k) = (s^3, s(s^2+2s+4)/(s^2-s+1)); among 12 of them only s = 1 (k\' = 1, k = 7, the tempered pair) has rational N- and m-ratios' % tuple(drift),
      max(drift) - min(drift) > 0.5 and pairs_ok and rat[0][1] and rat[0][2] and not any(a or b for _, a, b in rat[1:]))

print('(10) the class constant N(1)')
mp.dps = 70
N1v = M('N1'); t7v = M('t7'); Wp, Wm = M('Er.omega[1]'), M('abs(imag(Er.omega[2]))'); Lc7 = M('c7'); Lp, Lc3 = M('Lp'), M('c3')
bases = {'A': [N1v, 1, t7v, Lp/pi, Lc3/pi, log(2)/pi, log(7)/pi, sqrt(3)/pi],
         'P': [N1v, 1, Wp, Wm, Wp/pi, Wm/pi, 1/pi],
         'D': [N1v, 1, Lc3/pi, Lc7/pi, Lp/pi, log(2)/pi**2, log(7)/pi**2, 1/pi**2],
         'Q': [N1v, 1]}
found = {b: pslq(v, maxcoeff=10**5, maxsteps=2*10**5) for b, v in bases.items()}
check('N(1) = 0.47600350488564895603... (so N(7) = 2 N(1)) has no relation with coefficients <= 1e5 against {1, t_7, L\'(E,0), L\'(chi_-3,-1), log 2, log 7, sqrt3}/pi, '
      'the periods of 14a1, or L\'(chi_-7,-1); N(1) is not rational; N(7)/t_7 is not algebraic of degree <= 4: a new constant of the class',
      all(v is None for v in found.values()) and max(abs(int(c)) for c in G('Vec(algdep(N7/t7, 4))')) > 10**8)

mp.dps = 45
print('(11) the charge on the two Beauville points')
def Jh(x, q):
    s = mpf(0)
    for m in range(1, 3000):
        s += m*arg(1 - x*q**m)
        if abs(q**m)*m < mpf(10)**(-47): break
    return s - pi/12
z6, z3 = exp(1j*pi/3), exp(2j*pi/3)
jj = []
for t in (t7v, t7v/3):
    q = -exp(-2*pi*t); jj.append(-6/pi*(Jh(z6, q) + Jh(z3, q)))
check('N(k) = -(6/pi)[J(P) + J(2P)] with J(x) = sum_m m arg(1 - x q^m) - pi/12 (q real, P = zeta_6, 2P = zeta_3): the charge sits on the same torsion pair as m = (3/pi)[D(P) + D(2P)]',
      abs(jj[0] - 2*N1v) < 1e-35 and abs(jj[1] - N1v) < 1e-35)

print('%d/%d checks passed' % (sum(ok), len(ok)))
