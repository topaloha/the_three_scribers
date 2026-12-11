#!/usr/bin/env python3
"""BOD.62 — the charge is the imaginary half of one homomorphism (12-11; frozen a81841a150ac3d4e).
Hexagon pencil (1+x+y)(1+1/x+1/y) = k+1, band 0 < k < 8 on Re tau = 1/2:
 (a) the integral band points among k = a/b (b <= 6) are k = 1..7 (conductors 14, 36, 30, 20, 90, 84, 14); 14a is met twice;
 (b) both torsion classes integral only at k = 1, 2, 4, where N- - (m-/m+) N+ = -1, -5/9, -1/3;
 (c) at the singly integral points k = 3, 5, 6, 7 that combination is irrational.
Square family x+1/x+y+1/y+k: (d) m(P_2) = L'(E_24, 0) and its class partner k = 8*sqrt(2)/3 in the band has m/L' irrational.
Run: python3 checks/bod62_charge_homomorphism.py   (about a minute)
"""
import cypari2
from fractions import Fraction
from mpmath import mp, mpf, mpc, pi, exp, sqrt, clsin, re, im, quad, hyp2f1, binomial, log
pari = cypari2.Pari(); pari.allocatemem(4 * 10**9); pari.set_real_precision(70)
G = lambda s: pari(s)
mp.dps = 50
M = lambda s: mpf(str(G(s)).replace(' E', 'E'))
ok = []
def check(name, cond):
    ok.append(bool(cond)); print(('PASS ' if cond else 'FAIL ') + name)
G('ef(z, n) = eta(n*z, 1)'); G('kk(z) = 8*ef(z,2)^9*ef(z,3)^3/(ef(z,1)^9*ef(z,6)^3)')
NM = 6000
def chi6(d): r = d % 6; return 1 if r == 1 else (-1 if r == 5 else 0)
def chim3(j): r = j % 3; return 1 if r == 1 else (-1 if r == 2 else 0)
cP = [mpf(0)] * (NM + 1); cM = [mpf(0)] * (NM + 1)
for d in range(1, NM + 1):
    a = chi6(d); b = chim3(d // 2) if d % 2 == 0 else 0
    if a or b:
        w = mpf(1) / d**2
        for n in range(d, NM + 1, d):
            if a: cP[n] += a * w
            if b: cM[n] += b * w
C2 = clsin(2, pi / 3)
def F(tau, s):
    q = exp(2j*pi*tau); c = cP if s > 0 else cM; E = mpc(0); DE = mpc(0); qn = mpc(1)
    for n in range(1, NM + 1):
        qn *= q; E += c[n]*qn; DE += c[n]*n*qn
        if abs(qn) < mpf(10)**(-55): break
    return (5*C2/pi - 1j*pi if s > 0 else C2/pi) + 6*sqrt(3)/pi*(E - 2j*pi*tau*DE)
def israt(x, B):
    r = G('bestappr(%s, %d)' % (mp.nstr(x, 45), B)); fr = Fraction(str(r))
    return fr if abs(x - mpf(fr.numerator)/fr.denominator) < mpf(10)**-35 else None
def point(kq):
    G('E = ellinit(ellminimalmodel(ellinit(ellfromeqn((1+x+y)*(x+y+x*y) - (%s+1)*x*y))))' % kq)
    N = int(G('ellglobalred(E)[1]')); w = int(G('ellrootno(E)')); Lp = w*N*M('lfun(E, 2)')/(4*pi**2)
    t = M('solve(t = 0.03, 6.0, real(kk(1/2 + t*I)) - (%s))' % kq); tau = mpf(1)/2 + 1j*t
    Fp, Fm = F(tau, 1), F(tau, -1)
    return N, Lp, re(Fp), re(Fm), -im(Fp)/pi, -im(Fm)/pi
integral = {}
for b in range(1, 7):
    for a in range(1, 8*b):
        k = Fraction(a, b)
        if k.denominator != b or k >= 8 or k < Fraction(1, 3): continue
        N, Lp, mp_, mm_, Np, Nm = point('%d/%d' % (k.numerator, k.denominator))
        if N <= 200000 and israt(mp_/Lp, 2000) is not None:
            integral[k] = (N, Lp, mp_, mm_, Np, Nm)
check('(a) integral band points (b <= 6) are k = 1..7 with conductors 14, 36, 30, 20, 90, 84, 14: %s' % {str(k): v[0] for k, v in integral.items()},
      sorted(integral) == [Fraction(i) for i in range(1, 8)] and [integral[Fraction(i)][0] for i in range(1, 8)] == [14, 36, 30, 20, 90, 84, 14])
exp_delta = {1: Fraction(-1), 2: Fraction(-5, 9), 4: Fraction(-1, 3)}
for i in range(1, 8):
    N, Lp, mp_, mm_, Np, Nm = integral[Fraction(i)]
    r = israt(mm_/Lp, 2000); d = Nm - (mm_/mp_)*Np; dq = israt(d, 5000)
    if i in exp_delta:
        check('(b) k=%d: m-/L\' = %s rational and N- - (m-/m+)N+ = %s' % (i, r, dq), r is not None and dq == exp_delta[i])
    else:
        check('(c) k=%d: m-/L\' irrational and N- - (m-/m+)N+ irrational (%s)' % (i, mp.nstr(d, 12)), r is None and dq is None)
F6 = log(mpf(6)) - sum(binomial(2*n, n)**2/(2*n*mpf(6)**(2*n)) for n in range(1, 400))
def Fsq(k): return F6 + quad(lambda z: hyp2f1(0.5, 0.5, 1, 16/z**2)/z, [mpc(6, 0), mpc(6, 4), mpc(k, 4), mpc(k, mpf(10)**-40)])
def Lsq(r):
    a2 = r/4 - 2
    G('E = ellinit(ellminimalmodel(ellinit([0, %d/%d, 0, 1, 0])))' % (a2.numerator, a2.denominator))
    return int(G('ellglobalred(E)[1]')), M('ellglobalred(E)[1]*lfun(E, 2)')/(4*pi**2)
N1, L1 = Lsq(Fraction(4)); N2, L2 = Lsq(Fraction(128, 9))
q1 = re(Fsq(mpf(2)))/L1; q2 = re(Fsq(8*sqrt(mpf(2))/3))/L2
check('(d) square family: m(P_2) = L\'(E_24, 0) (%s) and k = 8 sqrt2/3 (conductor %d) has m/L\' = %s irrational' % (mp.nstr(q1, 20), N2, mp.nstr(q2, 15)),
      N1 == 24 and N2 == 24 and abs(q1 - 1) < mpf(10)**-35 and israt(q2, 5000) is None)
print('%d/%d checks passed' % (sum(ok), len(ok)))
