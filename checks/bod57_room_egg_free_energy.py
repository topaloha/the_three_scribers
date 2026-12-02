#!/usr/bin/env python3
"""BOD.57: the room and the egg on X0(6); W_2 carries one to the other; the free energy of the room is 6 L'(14a1, 0).
(1) k(tau) = 8 eta(2t)^9 eta(3t)^3/(eta(t)^9 eta(6t)^3). The room k = 7 sits at tau_room = 1/2 + i*0.66898661062711717300...,
    the period ratio of 14a1 itself (Omega_im/Omega_re); the egg k = -8/7 at tau_egg = W_2 tau_room = 0.3138533147... +
    0.0781912297...i on |tau - 1/6| = 1/6; j(tau_room) = j(14a1), j(tau_egg) = j(14a2).
(2) W_2 = [2,-1;6,-2]: k(W_2 tau) k(tau) = -8 (Atkin-Lehner on eta quotients; constant from the cusps i inf -> 1/3);
    k is a Hauptmodul, so W_2 tau_room = tau_egg mod Gamma_0(6), and det W_2 = 2 makes the two curves 2-isogenous.
(3) The weight-3 Eisenstein series E3(tau) = sum_N (sum_{d|N} psi(d) (N/d)^2) q^N, psi = chi_-3 on odd d, equals f(tau) Dk(tau)/72
    with f = eta(t)^6 eta(6t)/(eta(2t)^3 eta(3t)^2), Dk = q dk/dq.
(4) Free energy: m(P_k) = 5 Cl2(pi/3)/pi + (6 sqrt3/pi) sum_N q^N (1 - N log|q|) E3_N/N^2 (zero hour + Eichler integral of E3) for real q;
    at the room it equals 6 L'(14a1, 0) = (21/pi^2) L(14a1, 2) to 35 digits (2D grid confirms m(P_7) to 1e-5); the corpus formula
    L(14a1, 2) = (pi/7)[D_E(P) + D_E(2P)] follows. m(P_1) = L'(E, 0), m(P_{-8}) = 10 L'(E, 0), m(P_8) = 5 L'(chi_-3, -1).
(5) The egg's polynomial 7(1+x)(1+y)(x+y) + 8xy is not tempered; no small relation with L'(E,0), log 2, log 7, L'(chi_-3,-1), L'(chi_-7,-1).
Frozen 564bfb6943a3b298 before computing. About two minutes."""
import cypari2, numpy as np
from mpmath import mp, mpf, mpc, pi as mpi, log, polylog, arg, im, quad, sqrt as msqrt
pari = cypari2.Pari(); pari.allocatemem(2 * 10**9); pari.set_real_precision(50)
G = lambda s: pari(s)
ok = []
def check(name, cond):
    ok.append(bool(cond)); print('  [%s] %s' % ('ok' if cond else 'FAIL', name), flush=True)

print('(1)-(2) the room and the egg on X0(6)')
G('ef(z, n) = eta(n*z, 1)')
G('kk(z) = 8*ef(z,2)^9*ef(z,3)^3/(ef(z,1)^9*ef(z,6)^3)')
G('W2(z) = (2*z - 1)/(6*z - 2)')
G('t7 = solve(t = 0.5, 1.0, real(kk(1/2 + t*I)) - 7); tr = 1/2 + t7*I; te = W2(tr); Er = ellinit([1,0,1,4,-6])')
check('tau_room = 1/2 + i t7 with k(tau_room) = 7 and t7 = 0.668986610627117173 = Omega_im/Omega_re of 14a1 (tau_room is the period ratio of the room itself); j(tau_room) = j(14a1)',
      float(G('abs(kk(tr) - 7)')) < 1e-45 and float(G('abs(t7 - abs(imag(Er.omega[2]))/Er.omega[1])')) < 1e-45 and float(G('abs(ellj(tr) - Er.j)')) < 1e-40)
check('tau_egg = W_2 tau_room = 0.313853314717520686 + 0.078191229772473898 i lies on |tau - 1/6| = 1/6 (the geodesic from cusp 0 to cusp 1/3), k(tau_egg) = -8/7 and j(tau_egg) = j(14a2) = j(X0(14)/w_2)',
      float(G('abs(abs(te - 1/6) - 1/6)')) < 1e-45 and float(G('abs(kk(te) + 8/7)')) < 1e-45 and float(G('abs(ellj(te) - ellinit([1,0,1,-36,-70]).j)')) < 1e-38)
pts = ('0.1 + 0.9*I', '-0.23 + 0.61*I', '0.31 + 0.2*I', '0.5 + 0.35*I')
check('k(W_2 tau) k(tau) = -8 at four points (W_2 permutes eta(t) <-> eta(2t), eta(3t) <-> eta(6t), so k(W_2 tau) = c/k(tau); c = k(i inf) k(1/3) = 8 (-1)); det W_2 = 2: E_k(tau) and E_k(W_2 tau) are 2-isogenous. Hence the egg is the W_2-image of the room on X0(6)',
      max(float(G('abs(kk(W2(%s))*kk(%s) + 8)' % (z, z))) for z in pts) < 1e-40 and float(G('abs(kk(30*I) - 8)')) < 1e-40
      and float(G('abs(kk(1/3 + 0.01*I) + 1)')) < 1e-12 and int(G('matdet([2,-1;6,-2])')) == 2)

print('(3) the weight-3 Eisenstein series')
G('ff(z) = ef(z,1)^6*ef(z,6)/(ef(z,2)^3*ef(z,3)^2)')
G('chi6(m) = my(r = m % 6); if (r == 1, 1, if (r == 5, -1, 0))')
G('E3(z) = my(q = exp(2*Pi*I*z)); sum(N = 1, 300, sumdiv(N, d, chi6(d)*(N/d)^2)*q^N)')
G('Dk(z) = derivnum(t = z, kk(t))/(2*Pi*I)')
check('E3 = sum_N (sum_{d|N} psi(d)(N/d)^2) q^N equals f Dk/72 (f = eta(t)^6 eta(6t)/(eta(2t)^3 eta(3t)^2), Dk = q dk/dq) at three points',
      max(float(G('abs(E3(%s)/(ff(%s)*Dk(%s)) - 1/72)' % (z, z, z))) for z in ('0.1 + 0.7*I', '0.5 + 0.6*I', '-0.2 + 0.9*I')) < 1e-30)

print('(4) the free energy')
mp.dps = 45
G('Lp0 = 14*lfun(Er, 2)/(4*Pi^2); d3 = 3*sqrt(3)/(4*Pi)*lfun(lfuncreate(-3), 2)')
Lp0 = mpf(str(G('Lp0'))); d3 = mpf(str(G('d3')))
def D(z):
    z = mpc(z); return im(polylog(2, z)) + arg(1 - z)*log(abs(z))
z6, z3 = mp.e**(1j*mpi/3), mp.e**(2j*mpi/3)
def echo_D(q):
    S = D(z6) + D(z3)
    for n in range(1, 300):
        t = D(q**n*z6) + D(q**n*z3) + D(q**(-n)*z6) + D(q**(-n)*z3); S += t
        if abs(t) < mpf(10)**(-44): break
    return 3/mpi*S
def chi6(m):
    r = m % 6; return 1 if r == 1 else (-1 if r == 5 else 0)
def echo_E(q, Nmax=160):
    lq = log(abs(q))
    return 5*mp.clsin(2, mpi/3)/mpi + 6*msqrt(3)/mpi*sum(q**N*(1 - N*lq)*sum(chi6(d)/mpf(d)**2 for d in range(1, N + 1) if N % d == 0) for N in range(1, Nmax))
qr = -mp.e**(-2*mpi*mpf(str(G('t7'))))
eD, eE = echo_D(qr), echo_E(qr)
n = 3000; th = (np.arange(n) + 0.5)*2*np.pi/n; X = np.exp(1j*th)[:, None]; Y = np.exp(1j*th)[None, :]
grid7 = float(np.mean(np.log(np.abs((1 + X)*(1 + Y)*(X + Y) - 7*X*Y))))
check('at the room (q = e^{2 pi i tau_room} = -0.0149451739705875...): the corpus sum (3/pi) sum_n [D(q^n zeta6) + D(q^n zeta3)] = zero hour 5 Cl2(pi/3)/pi + Eichler integral of E3 = 6 L\'(14a1, 0) = (21/pi^2) L(14a1, 2) = 1.364887338074106647... (to 1e-35); the free energy m(P_7) from a 3000^2 torus grid agrees to 1e-5',
      abs(eD - eE) < mpf(10)**(-35) and abs(eD - 6*Lp0) < mpf(10)**(-35) and abs(grid7 - float(6*Lp0)) < 1e-5)
check('zero hour = m(P_8) = 5 Cl2(pi/3)/pi = 5 L\'(chi_-3, -1) = 1.6153297360972525705; echoes at the room = 6 L\'(E,0) - 5 L\'(chi_-3,-1) = -0.2504423980231459',
      abs(5*mp.clsin(2, mpi/3)/mpi - 5*d3) < mpf(10)**(-40) and abs((6*Lp0 - 5*d3) - mpf('-0.2504423980231459')) < 1e-15)
# the other tempered members: k = 1 (on the band) and k = -8 (gapped graphene, mu^2 = 7), and k = 10 above the band
def mahler_gapped(k):
    def f(t):
        x = mp.e**(1j*t); A, B, C = 1 + x, (1 + x)**2 - k*x, x*(1 + x); d = msqrt(B*B - 4*A*C)
        v = log(abs(A))
        for r in ((-B + d)/(2*A), (-B - d)/(2*A)):
            if abs(r) > 1: v += log(abs(r))
        return v
    return quad(f, [0, mpi/2, mpi, 3*mpi/2, 2*mpi]) / (2*mpi)
mp.dps = 30
G('t1 = solve(t = 0.05, 0.6, real(kk(1/2 + t*I)) - 1); t10 = solve(t = 0.05, 3, real(kk(t*I)) - 10)')
e1 = echo_D(-mp.e**(-2*mpi*mpf(str(G('t1')))))
grid1 = float(np.mean(np.log(np.abs((1 + X)*(1 + Y)*(X + Y) - 1*X*Y))))
m10, e10 = mahler_gapped(10), echo_D(mp.e**(-2*mpi*mpf(str(G('t10')))))
m_8 = mahler_gapped(-8)
check('the class 14a on the pencil: m(P_1) = L\'(14a1, 0) (k = 1, 14a4, on the band; Eichler integral to 1e-25, grid to 1e-5), m(P_{-8}) = 10 L\'(14a1, 0) (k = -8, 14a6, massive graphene mu^2 = 7, to 1e-25), m(P_7) = 6 L\'(14a1, 0); above the band the Eichler formula equals the Mahler measure (k = 10, to 1e-25)',
      abs(e1 - Lp0) < mpf(10)**(-25) and abs(grid1 - float(Lp0)) < 1e-5 and abs(m_8 - 10*Lp0) < mpf(10)**(-25) and abs(m10 - e10) < mpf(10)**(-25))

print('(5) the egg polynomial')
mp.dps = 40
def mahler_egg():
    def f(t):
        x = mp.e**(1j*t); A, B, C = 7*(1 + x), 7*(1 + x)**2 + 8*x, 7*x*(1 + x); d = msqrt(B*B - 4*A*C)
        v = log(abs(A))
        for r in ((-B + d)/(2*A), (-B - d)/(2*A)):
            if abs(r) > 1: v += log(abs(r))
        return v
    return quad(f, [0, mpi/2, mpi, 3*mpi/2, 2*mpi]) / (2*mpi)
megg = mahler_egg()
G('megg = %s; d7 = 7*sqrt(7)/(4*Pi)*lfun(lfuncreate(-7), 2)' % mp.nstr(megg, 38))
big = float(G('vecmax(abs(lindep([megg, Lp0, log(2), log(7), d3, d7])))'))
check('m(7(1+x)(1+y)(x+y) + 8xy) = 2.7250847980789699494 (the egg at k = -8/7; not tempered: the faces carry 7) has no relation with coefficients below 10^5 with L\'(E,0), log 2, log 7, L\'(chi_-3,-1), L\'(chi_-7,-1)',
      abs(megg - mpf('2.7250847980789699494')) < 1e-18 and big > 1e5)
print('%d/%d checks passed' % (sum(ok), len(ok)))
