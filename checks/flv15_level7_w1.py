"""FLV.15: model W1 of arXiv:2004.12662 (Ding, King, Li, Zhou, level 7), rebuilt and fitted at the points of FLV.15.
Model: L ~ 3, k_L = 2, m_nu = Eq. 42 with weight-4 sextets Y6a (Eq. 26) and Y6b (Eq. 27), no prefactors (as printed);
 Y3 = (b1, b2, -b3) = eta^4 (chi3, chi2, -chi1) of M(2,7) (exact products, not the truncated Eq. 19);
 Y7 = Eq. 21 = Eq. B.12, rebuilt from Eq. B.8/B.11 (log-derivatives of eta((tau+j)/7), eta(7tau)), c = -i/(sqrt2 pi),
 checked against the b_i combinations of Eq. 21 (the b_i of Eq. 19 are printed only to q^9).
Charged leptons are taken diagonal (as FLV.15 did), i.e. PMNS = U_nu.  NOTE: in the paper the charged-lepton matrix of W1
(Table 2, C1, Eq. 35) is NOT diagonal; with a diagonal M_e the observables are not SL2(Z)-invariant, so tau = F and tau = -1/F differ.
Validation (asserted): Y3, Y6a, Y6b, Y7 under S (rho extracted numerically from >= 8 points) and T; Y6b has the same rho6(S) as Y6a.
Fit (printed, not asserted): chi2 = sum over 5 observables ((x - x0)/sigma)^2, x = sin^2 th12, sin^2 th13, sin^2 th23, delta (wrapped
to [-180, 180]), r = dm21^2/|dm31^2|; sigma = mean of the two NuFIT 1-sigma errors.  Free parameters: g2/g1 = tan(a) e^{i phi}
(grid 90 x 90 on a in [0, pi/2], phi in [0, 2 pi) + Nelder-Mead from the 12 best distinct grid cells); the scale drops out.
Data: NuFIT 6.0 (with SK) quoted from memory (the repository has only s12^2 = 0.308 and s13^2 = 0.02215 of NuFIT 6.1/6.0); see DATA below.
Compared with the frozen values of FLV.15 (hash 07c1120968c43bd2) in PASS/FAIL lines that do not assert.
Run: OMP_NUM_THREADS=1 python3 checks/flv15_level7_w1.py     (about 3-6 minutes)"""
import os
os.environ.setdefault('OMP_NUM_THREADS', '1')
import time, itertools, numpy as np
np.seterr(all='ignore')
from scipy.optimize import minimize
t0 = time.time()
ok = []
def check(name, cond): ok.append(bool(cond)); print(('PASS ' if cond else 'FAIL ') + name)
def note(name, cond): print(('PASS ' if cond else 'FAIL ') + name + '   [comparison with frozen value, not asserted]')

rho = np.exp(2j * np.pi / 7)
NMAX = 500
sig1 = np.zeros(NMAX + 1)
for d in range(1, NMAX + 1): sig1[d::d] += d            # sigma_1(n)
nn = np.arange(1, NMAX + 1)

def E2(z, N=NMAX):
    x = np.exp(2j * np.pi * z); return 1 - 24 * np.sum(sig1[1:N + 1] * x**nn[:N])
def Ybig(xs, tau, N=NMAX):                                # Eq. B.8
    t = 7 * xs[0] * E2(7 * tau, N) + sum(xs[j + 1] * E2((tau + j) / 7, N) for j in range(7)) / 7
    return t * 1j * np.pi / 12
c7 = -1j / (np.sqrt(2) * np.pi)
r_ = lambda k: rho**k
XV = [None,
      [7, -1, -1, -1, -1, -1, -1, -1],
      [0, 1, r_(-1), r_(-2), r_(-3), r_(3), r_(2), r_(1)],
      [0, 1, r_(-2), r_(3), r_(1), r_(-1), r_(-3), r_(2)],
      [0, 1, r_(-3), r_(1), r_(-2), r_(2), r_(-1), r_(3)],
      [0, 1, r_(3), r_(-1), r_(2), r_(-2), r_(1), r_(-3)],
      [0, 1, r_(2), r_(-3), r_(-1), r_(1), r_(3), r_(-2)],
      [0, 1, r_(1), r_(2), r_(3), r_(-3), r_(-2), r_(-1)]]
def Y7(tau, N=NMAX):
    v = [c7 / (2 * np.sqrt(2)) * Ybig(XV[1], tau, N)] + [c7 * Ybig(XV[k], tau, N) for k in range(2, 8)]
    return np.array(v)

def Y3(tau, NP=300):                                      # (b1, b2, -b3) = eta^4 (chi3, chi2, -chi1)
    q = np.exp(2j * np.pi * tau); n = np.arange(1, NP + 1); qn = q**n
    lg = np.sum(np.log1p(-qn))
    out = []
    for expo, s in ((1 / 7, 3), (2 / 7, 2), (4 / 7, 1)):
        keep = np.array([(m % 7) in (s, 7 - s) for m in n])        # n == +-s (mod 7) are KEPT in eta^4 * prod_{n != 0,+-s}(1-q^n)^-1
        # b = q^{expo} prod_{n} (1-q^n)^4 prod_{n != 0, +-s}(1-q^n)^{-1}: factor exponent 4 for n == 0 or +-s (mod 7)... see below
        ex = np.where(np.array([(m % 7) in (0, s, 7 - s) for m in n]), 4, 3)
        out.append(np.exp(2j * np.pi * tau * expo + np.sum(ex * np.log1p(-qn))))
    return np.array([out[0], out[1], -out[2]])

def sextets(tau, N=NMAX):
    t = Y3(tau); s = Y7(tau, N)
    s4, s5, s6, s7, s8, s9, s10 = s
    a = np.array([np.sqrt(2) * t[2]**2, np.sqrt(2) * t[0]**2, 2 * t[0] * t[1], np.sqrt(2) * t[1]**2, 2 * t[0] * t[2], 2 * t[1] * t[2]])
    b = np.array([2 * t[0] * s4 - 2 * np.sqrt(2) * s10 * t[1] - np.sqrt(2) * t[2] * s8,
                  -np.sqrt(2) * t[0] * s5 + 2 * t[1] * s4 - 2 * np.sqrt(2) * t[2] * s9,
                  -t[0] * s6 - 2 * s10 * t[2] + 3 * t[1] * s5,
                  -2 * np.sqrt(2) * t[0] * s7 - np.sqrt(2) * t[1] * s6 + 2 * t[2] * s4,
                  3 * t[0] * s8 - 2 * t[1] * s7 - t[2] * s5,
                  -2 * t[0] * s9 - t[1] * s8 + 3 * t[2] * s6])
    return a, b

# ---------------- validation ----------------
print('== validation ==')
# (i) Y3 against Eq. 19 (q^9) at Im tau = 1
tau = 0.13 + 1.0j; q = np.exp(2j * np.pi * tau)
b1 = q**(1/7) * (1 - 3*q + 4*q**3 + 2*q**4 + 3*q**5 - 12*q**6 - 5*q**7 + 7*q**9)
b2 = q**(2/7) * (1 - 3*q - q**2 + 8*q**3 - 6*q**5 - 4*q**6 + 2*q**8)
b3 = q**(4/7) * (1 - 4*q + 3*q**2 + 5*q**3 - 5*q**4 - 8*q**6 + 10*q**7 - 4*q**9)
d = np.abs(Y3(tau) - np.array([b1, b2, -b3])).max() / np.abs(b1)
check('Y3 = (b1, b2, -b3) of Eq. 19 (q^9 truncation), rel. diff %.1e < 1e-9' % d, d < 1e-9)
# (ii) Y7 against Eq. 21 combos of b_i (Eq. 19, q^9)
def bq(lead, c, qq): return qq**lead * sum(ci * qq**k for k, ci in enumerate(c))
Ib = lambda lead, c: bq(lead, c, q)
b4 = 1 + 252*q**5 - 840*q**6 + 1344*q**7 - 840*q**8 - 420*q**9 + 588*q**10
b11 = q + 69*q**5 - 234*q**6 + 385*q**7 - 231*q**8 - 130*q**9 + 168*q**10
b18 = q**2 - 8*q**5 + 39*q**6 - 62*q**7 + 38*q**8 + 28*q**9 - 28*q**10
b25 = q**3 - 15*q**5 + 55*q**6 - 88*q**7 + 54*q**8 + 34*q**9 - 41*q**10
b26 = q**4 - 6*q**5 + 17*q**6 - 26*q**7 + 18*q**8 + 4*q**9 - 7*q**10
b5 = Ib(1/7, [1, 0, 0, 15/2, 30, -41, 44, 0, 5, -8]); b12 = Ib(8/7, [1, 0, 7/2, 0, 4, 0, 11, -3, 9])
b19 = Ib(15/7, [1, -1, 0, 3, 0, -3, 5]); b6 = Ib(2/7, [1, 0, 0, 73/4, -13, 119/4, -43/4, -15/4, 30, 97/2])
b13 = Ib(9/7, [1, 0, 3, -1, 5, 0, 7, 0, 6]); b20 = Ib(16/7, [1, -9/4, 4, -15/4, 15/4, -1/4, -9/2])
b7 = Ib(3/7, [1, 0, 0, 15, -1, -3, 15, 11, -3, 27]); b14 = Ib(10/7, [1, 0, 2, 0, 3, 2, 4, 0, 5]); b21 = Ib(17/7, [1, -2, 2, 1, -1, -1, 4, -3])
s2 = np.sqrt(2)
eq21 = np.array([b4 + 4*b11 + 12*b18 + 16*b25 + 28*b26, -s2*(b5 + 15*b12 + 24*b19), -s2*(3*b6 + 13*b13 + 31*b20), -2*s2*(2*b7 + 9*b14 + 9*b21)])
dd = np.abs(Y7(tau)[:4] - eq21).max() / np.abs(Y7(tau)[0])
check('Y7 (B.8/B.11, c = -i/(sqrt2 pi)) = Eq. 21 b-combinations (first four components, q^9 data), rel. diff %.1e < 1e-6' % dd, dd < 1e-6)
# Y7 q-expansion leading terms of B.12
check('Y7_1 = 1 + 4q + 12q^2 + ... and Y7_2 = -sqrt2 q^{1/7}(1 + 15q + ...) (B.12)',
      abs(Y7(1j * 3.0)[0] - (1 + 4*np.exp(-6*np.pi) + 12*np.exp(-12*np.pi))) < 1e-12
      and abs(Y7(1j * 3.0)[1] / (-s2 * np.exp(2j*np.pi*3j/7)) - (1 + 15*np.exp(-6*np.pi))) < 1e-12)

pts = [r0 * np.exp(1j * np.radians(th)) for r0, th in zip([1.0, 1.08, 1.0, 1.04, 1.1, 1.0, 1.06, 1.02, 1.0, 1.09], [60, 66, 72, 78, 84, 90, 96, 102, 110, 120])]
def fitS(fun, k, dim):
    A = np.array([fun(t) for t in pts]); B = np.array([fun(-1 / t) / t**k for t in pts])   # B = rho A  ->  B^T = A^T rho^T
    sol, *_ = np.linalg.lstsq(A, B, rcond=None)
    Rm = sol.T
    res = np.abs(A @ Rm.T - B).max() / np.abs(B).max()
    return Rm, res
f3 = Y3
fa = lambda t: sextets(t)[0]; fb = lambda t: sextets(t)[1]; f7 = Y7
R3, e3 = fitS(f3, 2, 3)
s1, s2_, s3_ = [np.sin(2 * np.pi * k / 7) for k in (1, 2, 3)]
R3paper = (2 / np.sqrt(7)) * np.array([[-s2_, -s1, s3_], [-s1, s3_, -s2_], [s3_, -s2_, -s1]])
check('Y3(-1/tau) = tau^2 rho3(S) Y3(tau): lstsq residual %.1e < 1e-12 (10 points on |tau| in [1, 1.1], arg 60..120 deg)' % e3, e3 < 1e-12)
check('rho3(S) (numerical) = Appendix A matrix, max diff %.1e < 1e-12' % np.abs(R3 - R3paper).max(), np.abs(R3 - R3paper).max() < 1e-12)
check('rho3(S) unitary, rho3(S)^2 = 1: %.1e' % np.abs(R3 @ R3.conj().T - np.eye(3)).max(), np.abs(R3 @ R3.conj().T - np.eye(3)).max() < 1e-12 and np.abs(R3 @ R3 - np.eye(3)).max() < 1e-12)
Tp = lambda ph: np.array([rho**p for p in ph])
tt = 0.17 + 0.93j
dT3 = np.abs(Y3(tt + 1) - Tp([1, 2, 4]) * Y3(tt)).max() / np.abs(Y3(tt)).max()
check('Y3(tau+1) = diag(rho, rho^2, rho^4) Y3: %.1e' % dT3, dT3 < 1e-12)
R6a, e6a = fitS(fa, 4, 6)
R6b, e6b = fitS(fb, 4, 6)
c1_, c2_, c3_ = [np.cos(2 * np.pi * k / 7) for k in (1, 2, 3)]
h = lambda c: (1 - c) / np.sqrt(2)
R6paper = (2 * np.sqrt(2) / 7) * np.array([
    [h(c2_), h(c1_), c2_ - c1_, h(c3_), c3_ - c2_, c1_ - c3_],
    [h(c1_), h(c3_), c1_ - c3_, h(c2_), c2_ - c1_, c3_ - c2_],
    [c2_ - c1_, c1_ - c3_, h(c1_), c3_ - c2_, h(c2_), h(c3_)],
    [h(c3_), h(c2_), c3_ - c2_, h(c1_), c1_ - c3_, c2_ - c1_],
    [c3_ - c2_, c2_ - c1_, h(c2_), c1_ - c3_, h(c3_), h(c1_)],
    [c1_ - c3_, c3_ - c2_, h(c3_), c2_ - c1_, h(c1_), h(c2_)]])
check('Y6a(-1/tau) = tau^4 rho6(S) Y6a(tau): lstsq residual %.1e < 1e-12 (10 points, 6x6 matrix extracted)' % e6a, e6a < 1e-12)
A6 = np.array([fa(t) for t in pts] + [fb(t) for t in pts]); B6 = np.array([fa(-1 / t) / t**4 for t in pts] + [fb(-1 / t) / t**4 for t in pts])
R6s = np.linalg.lstsq(A6, B6, rcond=None)[0].T          # one rho6(S) fitted to Y6a and Y6b together
res6a = np.abs(np.array([fa(t) for t in pts]) @ R6s.T - B6[:len(pts)]).max() / np.abs(B6).max()
res6b = np.abs(np.array([fb(t) for t in pts]) @ R6s.T - B6[len(pts):]).max() / np.abs(B6).max()
check('Y6b has the same rho6(S) as Y6a: ONE 6x6 matrix fitted to Y6a and Y6b together (20 rows, cond %.1e) leaves residuals %.1e (6a), %.1e (6b) < 1e-12' %
      (np.linalg.cond(A6), res6a, res6b), res6a < 1e-12 and res6b < 1e-12)
check('that joint rho6(S) equals the Appendix A matrix to %.1e (< 1e-12) and is unitary with S^2 = 1' % np.abs(R6s - R6paper).max(),
      np.abs(R6s - R6paper).max() < 1e-12 and np.abs(R6s @ R6s - np.eye(6)).max() < 1e-12)
dR = np.abs(R6a - R6b).max()
print('   (info) Y6a alone and Y6b alone, extracted separately, agree only to %.1e (cond(A) = %.1e of Y6a alone)' % (dR, np.linalg.cond(np.array([fa(t) for t in pts]))))
print('   (info) max |rho6(S) numerical - Appendix A transcription| = %.1e ; unitary err %.1e ; S^2 = %s' %
      (np.abs(R6a - R6paper).max(), np.abs(R6a @ R6a.conj().T - np.eye(6)).max(), 'identity' if np.abs(R6a @ R6a - np.eye(6)).max() < 1e-10 else 'not identity'))
resP = max(np.abs(fn(-1 / t) - t**4 * (R6paper @ fn(t))).max() / np.abs(fn(-1 / t)).max() for fn in (fa, fb) for t in pts)
check('Y6a and Y6b both satisfy Y(-1/tau) = tau^4 rho6(S)_paper Y(tau) with the Appendix A matrix (transcribed), max rel. residual %.1e < 1e-12' % resP, resP < 1e-12)
dT6 = max(np.abs(sextets(tt + 1)[i] - Tp(range(1, 7)) * sextets(tt)[i]).max() / np.abs(sextets(tt)[i]).max() for i in (0, 1))
check('Y6a and Y6b: tau -> tau+1 gives diag(rho^1..rho^6): %.1e' % dT6, dT6 < 1e-12)
R7, e7 = fitS(f7, 2, 7)
check('Y7(-1/tau) = tau^2 rho7(S) Y7(tau): residual %.1e < 1e-12; rho7(S) unitary %.1e' % (e7, np.abs(R7 @ R7.conj().T - np.eye(7)).max()),
      e7 < 1e-12 and np.abs(R7 @ R7.conj().T - np.eye(7)).max() < 1e-12)
dT7 = np.abs(Y7(tt + 1) - Tp(range(7)) * Y7(tt)).max() / np.abs(Y7(tt)).max()
check('Y7(tau+1) = diag(1, rho, ..., rho^6) Y7: %.1e' % dT7, dT7 < 1e-12)
# direct evaluation at F against the S image (series at i sqrt14 transformed by rho)
F = 1j / np.sqrt(14); Fp = 1j * np.sqrt(14)
aD, bD = sextets(F); aP, bP = sextets(Fp)
# Y(F) = Y(-1/Fp) = Fp^4 rho Y(Fp)
dFa = np.abs(aD - Fp**4 * (R6s @ aP)).max() / np.abs(aD).max()
dFb = np.abs(bD - Fp**4 * (R6s @ bP)).max() / np.abs(bD).max()
dF3 = np.abs(Y3(F) - Fp**2 * (R3 @ Y3(Fp))).max() / np.abs(Y3(F)).max()
check('direct series at F = i/sqrt14 (Im 0.267) equals the S-image from i sqrt14: Y3 %.1e, Y6a %.1e, Y6b %.1e (all < 1e-10)' % (dF3, dFa, dFb), max(dFa, dFb, dF3) < 1e-10)
d500 = max(np.abs(sextets(F, 300)[1] - bD).max() / np.abs(bD).max(), 0)
print('   (info) series truncation: Y6b(F) with 300 vs 500 terms differs by %.1e' % d500)
print('   validation time %.1f s' % (time.time() - t0))

# ---------------- fit ----------------
# DATA (NuFIT 6.0, with SK atmospheric; quoted from memory, to be re-verified): x0, sigma = mean of +/- 1-sigma errors
def rr(dm21, e21, dm3, e3): r = dm21 / dm3; return r, r * np.hypot(e21 / dm21, e3 / dm3)
rNO, sNO_r = rr(7.49e-5, 0.19e-5, 2.513e-3, 0.020e-3)
rIO, sIO_r = rr(7.49e-5, 0.19e-5, 2.484e-3 - 7.49e-5, 0.020e-3)
DATA = {'NO': dict(s12=(0.308, 0.0115), s13=(0.02215, 0.00057), s23=(0.470, 0.015), dl=(212.0, 33.5), r=(rNO, sNO_r)),
        'IO': dict(s12=(0.308, 0.0115), s13=(0.02231, 0.00057), s23=(0.550, 0.0135), dl=(274.0, 23.5), r=(rIO, sIO_r))}

def selfmass(a, b, ca, cb):                                # Eq. 42, L ~ 3: Y_i = g1 Y6a_i + g2 Y6b_i ; ca, cb arrays (...)
    Y = ca[..., None] * a + cb[..., None] * b
    s2_ = np.sqrt(2)
    M = np.zeros(Y.shape[:-1] + (3, 3), complex)
    M[..., 0, 0] = s2_ * Y[..., 4]; M[..., 0, 1] = M[..., 1, 0] = Y[..., 3]; M[..., 0, 2] = M[..., 2, 0] = Y[..., 1]
    M[..., 1, 1] = s2_ * Y[..., 2]; M[..., 1, 2] = M[..., 2, 1] = Y[..., 0]; M[..., 2, 2] = s2_ * Y[..., 5]
    return M

def observables(M, order):
    w, v = np.linalg.eigh(np.conj(np.swapaxes(M, -1, -2)) @ M)          # m^dag m = U D^2 U^dag, ascending
    U = v if order == 'NO' else v[..., [1, 2, 0]]
    s2 = np.sort(w, axis=-1)
    if order == 'NO': r = (s2[..., 1] - s2[..., 0]) / (s2[..., 2] - s2[..., 0])
    else: r = (s2[..., 2] - s2[..., 1]) / (s2[..., 1] - s2[..., 0])
    A = np.abs(U)**2
    s13 = A[..., 0, 2]; c13 = 1 - s13
    s12 = A[..., 0, 1] / c13; s23 = A[..., 1, 2] / c13
    J = np.imag(U[..., 0, 0] * U[..., 1, 1] * np.conj(U[..., 0, 1]) * np.conj(U[..., 1, 0]))
    sq = lambda x: np.sqrt(np.clip(x, 0, None))
    den = sq(s12) * sq(1 - s12) * sq(s23) * sq(1 - s23) * sq(s13)
    cosd = (A[..., 1, 0] - s12 * (1 - s23) - (1 - s12) * s23 * s13) / (2 * den + 1e-300)
    sind = J / (den * c13 + 1e-300)
    dl = np.degrees(np.arctan2(sind, cosd)) % 360
    return dict(s12=s12, s13=s13, s23=s23, dl=dl, r=r)

def chi2(obs, order):
    D = DATA[order]; tot = 0
    for k in ('s12', 's13', 's23', 'r'): tot = tot + ((obs[k] - D[k][0]) / D[k][1])**2
    dd = (obs['dl'] - D['dl'][0] + 180) % 360 - 180
    return tot + (dd / D['dl'][1])**2

# self-test of the observable extraction: U(theta, delta) -> recovered
def Ustd(t12, t13, t23, dl):
    c12, s12, c13, s13, c23, s23 = np.cos(t12), np.sin(t12), np.cos(t13), np.sin(t13), np.cos(t23), np.sin(t23); e = np.exp(1j * dl)
    return np.array([[c12*c13, s12*c13, s13/e], [-s12*c23 - c12*s23*s13*e, c12*c23 - s12*s23*s13*e, s23*c13], [s12*s23 - c12*c23*s13*e, -c12*s23 - s12*c23*s13*e, c23*c13]])
Ut = Ustd(0.58, 0.15, 0.80, np.radians(212)); Dg = np.diag([0.01, 0.0135, 0.05])
mt = np.conj(Ut) @ Dg @ Ut.conj().T
ot = observables(mt, 'NO')
check('self-test of the observable extraction (th12 = 0.58, th13 = 0.15, th23 = 0.80, delta = 212 deg, r): %.3f %.3f %.3f %.2f' %
      (ot['s12'], ot['s13'], ot['s23'], ot['dl']),
      abs(ot['s12'] - np.sin(0.58)**2) < 1e-9 and abs(ot['s13'] - np.sin(0.15)**2) < 1e-9 and abs(ot['s23'] - np.sin(0.8)**2) < 1e-9 and abs(ot['dl'] - 212) < 1e-6)

AG, PG = np.meshgrid(np.linspace(0, np.pi / 2, 91), np.linspace(0, 2 * np.pi, 91)[:-1], indexing='ij')
CA = (np.cos(AG)).ravel().astype(complex); CB = (np.sin(AG) * np.exp(1j * PG)).ravel()
PERM = [None]
def mfun(a, b, x): return selfmass(a, b, np.array(np.cos(x[0]) + 0j), np.array(np.sin(x[0]) * np.exp(1j * x[1])))
def fit_point(tau, orders=('NO', 'IO'), N=NMAX, nstart=12, perm=None):
    a, b = sextets(tau, N)
    if perm is not None:                                   # diagnostic only: relabel the flavour rows, m -> P m P^T
        P_ = np.eye(3)[list(perm)]
        def selfmass_p(a_, b_, ca, cb): M_ = selfmass(a_, b_, ca, cb); return P_ @ M_ @ P_.T
    else: selfmass_p = selfmass
    out = {}
    Mg = selfmass_p(a, b, CA, CB)
    for order in orders:
        c2 = chi2(observables(Mg, order), order)
        idx = np.argsort(c2); starts = []
        for i in idx:
            if len(starts) >= nstart: break
            if all(abs(AG.ravel()[i] - AG.ravel()[j]) + min(abs(PG.ravel()[i] - PG.ravel()[j]), 2*np.pi - abs(PG.ravel()[i] - PG.ravel()[j])) > 0.25 for j in starts): starts.append(i)
        res = []
        mf = lambda x: selfmass_p(a, b, np.array(np.cos(x[0]) + 0j), np.array(np.sin(x[0]) * np.exp(1j * x[1])))
        fobj = lambda x: float(chi2(observables(mf(x), order), order))
        for i in starts:
            r = minimize(fobj, [AG.ravel()[i], PG.ravel()[i]], method='Nelder-Mead', options=dict(xatol=1e-9, fatol=1e-10, maxiter=600))
            res.append((r.fun, r.x))
        res.sort(key=lambda t: t[0])
        best = res[0]
        x = best[1]; ob = observables(mf(x), order)
        zc = np.sin(x[0]) * np.exp(1j * x[1]) / (np.cos(x[0]) if abs(np.cos(x[0])) > 1e-12 else 1e-12)
        out[order] = dict(chi2=best[0], obs={k: float(v) for k, v in ob.items()}, absz=abs(zc), argz=float(np.degrees(np.angle(zc)) % 360), allmin=res)
    return out

print('\n== fit at the five points (sigma and data: see DATA) ==')
print('NO data:', {k: v for k, v in DATA['NO'].items()}); print('IO data:', {k: v for k, v in DATA['IO'].items()})
PTS = [('F = i/sqrt14', 1j / np.sqrt(14)), ('3i/sqrt14', 3j / np.sqrt(14)), ('i sqrt2', 1j * np.sqrt(2)), ('i sqrt7', 1j * np.sqrt(7)), ('i', 1j)]
R = {}
for name, tau in PTS:
    R[name] = fit_point(tau)
    for order in ('NO', 'IO'):
        o = R[name][order]; ob = o['obs']
        print('%-12s %s chi2 = %9.3f  s12^2 = %.4f s13^2 = %.5f s23^2 = %.4f delta = %6.1f r = %.5f  |g2/g1| = %.4g arg = %.1f deg' %
              (name, order, o['chi2'], ob['s12'], ob['s13'], ob['s23'], ob['dl'], ob['r'], o['absz'], o['argz']))
print('   time %.1f s' % (time.time() - t0))

# stability: finer grid at F and at i, and truncation N
print('\n== stability ==')
for name, tau in [PTS[0], PTS[4]]:
    r2 = fit_point(tau, N=300, nstart=25)
    for order in ('NO', 'IO'):
        print('%-12s %s: chi2 %.6f (main run) vs %.6f (N = 300 terms, 25 starts)' % (name, order, R[name][order]['chi2'], r2[order]['chi2']))
# direct and S-image at F: the model with diagonal M_e is not invariant; show chi2 at the S image tau' = i sqrt14 for information
rS = fit_point(1j * np.sqrt(14))
print('(info) chi2 at i sqrt14 (the S image of F, different point when M_e is diagonal): NO %.3f IO %.3f' % (rS['NO']['chi2'], rS['IO']['chi2']))

# local minima at tau = i
print('\n== local minima at tau = i (NO), distinct, chi2 < 30 ==')
seen = []
for f_, x in R['i']['NO']['allmin']:
    if f_ < 30 and all(abs(f_ - s_) > 1e-4 or True for s_ in []):
        zc_ = np.tan(x[0]) * np.exp(1j * x[1]); key = (round(f_, 3), round(abs(zc_), 3), round(float(np.degrees(np.angle(zc_)) % 360), 1))
        if key not in seen:
            seen.append(key)
for k in sorted(seen): print('   chi2 = %.3f  |g2/g1| = %.4f  arg = %.1f deg   (x sqrt6 = %.4f, / sqrt6 = %.4f)' % (k[0], k[1], k[2], k[1] * np.sqrt(6), k[1] / np.sqrt(6)))

# ---------------- scan ----------------
print('\n== scan of the fundamental domain |Re| <= 1/2, |tau| >= 1 (diagonal M_e: NOT SL2Z invariant) ==')
best = {'NO': (1e99, None), 'IO': (1e99, None)}
res_scan = []
scan_pts = []
for x in np.linspace(-0.5, 0.5, 11):
    for y in np.concatenate([np.linspace(np.sqrt(1 - x * x), 1.6, 8)[:], [2.0, 2.5, 3.0]]):
        scan_pts.append(complex(x, y))
for tau in scan_pts:
    o = fit_point(tau, nstart=4)
    for order in ('NO', 'IO'):
        res_scan.append((o[order]['chi2'], order, tau, o[order]))
        if o[order]['chi2'] < best[order][0]: best[order] = (o[order]['chi2'], (tau, o[order]))
print('   scan: %d points, time %.1f s' % (len(scan_pts), time.time() - t0))
for order in ('NO', 'IO'):
    tau, o = best[order][1]
    # refine around the best point with more starts
    ob = o['obs']
    print('global min (coarse grid) %s: chi2 = %.3f at tau = %.3f%+.3fi  s12^2 = %.4f s13^2 = %.5f s23^2 = %.4f delta = %.1f r = %.5f |g2/g1| = %.4g arg %.1f' %
          (order, o['chi2'], tau.real, tau.imag, ob['s12'], ob['s13'], ob['s23'], ob['dl'], ob['r'], o['absz'], o['argz']))
print('lowest 6 grid points overall:')
for c2, order, tau, o in sorted(res_scan, key=lambda t: t[0])[:6]: print('   %s chi2 = %.3f tau = %.3f%+.3fi' % (order, c2, tau.real, tau.imag))

# supplement: region below the unit circle (diagonal M_e breaks the S symmetry), Im >= 0.25
print('\n== supplement: |Re| <= 1/2, 0.25 <= Im < sqrt(1 - Re^2) (not in the SL2Z domain) ==')
bestx = {'NO': (1e99, None, None), 'IO': (1e99, None, None)}
for x in np.linspace(-0.5, 0.5, 11):
    for y in np.linspace(0.25, np.sqrt(1 - x * x) - 0.03, 7):
        tau = complex(x, y); o = fit_point(tau, nstart=4)
        for order in ('NO', 'IO'):
            if o[order]['chi2'] < bestx[order][0]: bestx[order] = (o[order]['chi2'], tau, o[order])
for order in ('NO', 'IO'): print('   best below the arc, %s: chi2 = %.3f at tau = %.3f%+.3fi' % (order, bestx[order][0], bestx[order][1].real, bestx[order][1].imag))

# ---------------- diagnostic: relabelled flavour rows (NOT the task's model) ----------------
print('\n== diagnostic (not the task model): chi2 with the flavour rows of m_nu permuted, perm = (row order of e, mu, tau) ==')
for perm in itertools.permutations(range(3)):
    line = []
    for name, tau in PTS:
        o = fit_point(tau, nstart=6, perm=perm)
        line.append('%s NO %.1f IO %.1f' % (name.split()[-1], o['NO']['chi2'], o['IO']['chi2']))
    print('perm %s: ' % (perm,) + ' | '.join(line))

o = fit_point(1j, nstart=30, perm=(1, 0, 2))['NO']; ob = o['obs']
print('perm (1,0,2) (e <-> mu rows swapped, i.e. the fixed S-eigen column (0.664, 0.1315, 0.2045) in the e,mu,tau order of FLV.15) at tau = i, NO: chi2 = %.3f  s12^2 = %.4f s13^2 = %.5f s23^2 = %.4f delta = %.1f r = %.5f' % (o['chi2'], ob['s12'], ob['s13'], ob['s23'], ob['dl'], ob['r']))
seen = set()
for f_, x in o['allmin']:
    zc_ = np.tan(x[0]) * np.exp(1j * x[1]); key = (round(f_, 2), round(abs(zc_), 3), round(float(np.degrees(np.angle(zc_)) % 360)))
    if f_ < 30 and key not in seen:
        seen.add(key); mm = selfmass_p = None
        a_, b_ = sextets(1j); P_ = np.eye(3)[[1, 0, 2]]; ob2 = observables(P_ @ selfmass(a_, b_, np.array(np.cos(x[0]) + 0j), np.array(np.sin(x[0]) * np.exp(1j * x[1]))) @ P_.T, 'NO')
        print('   local min chi2 = %.3f |g2/g1| = %.4f arg = %d deg  s12^2 = %.4f s23^2 = %.4f delta = %.1f' % (f_, abs(zc_), key[2], ob2['s12'], ob2['s23'], ob2['dl']))

# ---------------- frozen comparison ----------------
print('\n== comparison with the frozen values of FLV.15 (not asserted) ==')
cF = R['F = i/sqrt14']
note('chi2(F) ~ 84 (computed: NO %.1f, IO %.1f)' % (cF['NO']['chi2'], cF['IO']['chi2']), 60 < min(cF['NO']['chi2'], cF['IO']['chi2']) < 110)
note('best at F is IO (computed IO %.1f vs NO %.1f)' % (cF['IO']['chi2'], cF['NO']['chi2']), cF['IO']['chi2'] < cF['NO']['chi2'])
note('IO at F: s12^2 = 0.211, s23^2 = 0.377 (computed %.3f, %.3f)' % (cF['IO']['obs']['s12'], cF['IO']['obs']['s23']),
     abs(cF['IO']['obs']['s12'] - 0.211) < 0.005 and abs(cF['IO']['obs']['s23'] - 0.377) < 0.005)
for nm, val in (('3i/sqrt14', 2320), ('i sqrt2', 1297), ('i sqrt7', 372)):
    c = min(R[nm]['NO']['chi2'], R[nm]['IO']['chi2'])
    note('chi2(%s) ~ %d (computed: best of NO/IO %.1f; NO %.1f, IO %.1f)' % (nm, val, c, R[nm]['NO']['chi2'], R[nm]['IO']['chi2']), abs(c - val) < 0.1 * val)
oi = R['i']['NO']; ob = oi['obs']
note('chi2(i), NO, ~1.2-1.4 (computed %.2f)' % oi['chi2'], 1.0 < oi['chi2'] < 1.6)
note('s12^2(i) = 0.3211 (computed %.4f)' % ob['s12'], abs(ob['s12'] - 0.3211) < 5e-4)
note('s23^2(i) = 0.4989 or 0.5011 (computed %.4f)' % ob['s23'], min(abs(ob['s23'] - 0.4989), abs(ob['s23'] - 0.5011)) < 5e-4)
note('delta(i) in {57.9, 122.1, 237.9, 302.1} (computed %.1f)' % ob['dl'], min(abs(ob['dl'] - v) for v in (57.9, 122.1, 237.9, 302.1)) < 0.3)
note('|g2/g1| = 0.164 with arg 120 or 202 deg (computed %.4f, %.1f; the paper normalisation has no 1/sqrt6, x sqrt6 = %.4f)' % (oi['absz'], oi['argz'], oi['absz'] * np.sqrt(6)),
     abs(oi['absz'] - 0.164) < 0.005 and min(abs(oi['argz'] - 120), abs(oi['argz'] - 202)) < 2)

# ---------------- assert only validation ----------------
print('\ntotal time %.1f s' % (time.time() - t0))
assert all(ok)
