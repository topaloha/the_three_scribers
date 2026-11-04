"""BOD.31, the room as a resonator in RG time (11-04): quality factors of the cusp scattering of X0(14).
Time here is tau = log y, the depth into a cusp (UV/IR). A wave y^s comes back as phi(s) y^(1-s); the poles of phi with Re s < 1/2
are the damped modes (Lax-Phillips resonances). For a mode at s = sigma + i t the damping per unit tau is 1/2 - sigma, the angular
frequency t, so Q = t / (2 (1/2 - sigma)) and the amplitude falls by exp(-(1/2 - sigma) 2 pi / t) per period.
Found (exact):
  (1) BOD.31's local factor N_p(s) = [[p-1, p^s - p^(1-s)], [p^s - p^(1-s), p-1]]/(p^(2s) - 1) has the Atkin-Lehner eigenchannels
      lambda_+(s) = (1 + p^(1-s))/(1 + p^s)  (w_p = +1, vector (1, 1)) and lambda_-(s) = (p^(1-s) - 1)/(p^s - 1)  (w_p = -1);
      both are unitary on Re s = 1/2;
  (2) poles: lambda_+ at s = i pi (2k+1)/ln p, lambda_- at s = 2 pi i k / ln p (k != 0): damping 1/2, so
      Q_+ = pi (2k+1)/ln p and Q_- = 2 pi k/ln p. The fundamental even mode loses exactly a factor p in amplitude per period
      (period 2 ln p in tau, two W_p steps); the fundamental odd mode loses sqrt(p) per period. For p = 2: Q_+ = pi/ln 2 = 4.53,
      a factor 2 per period;
  (3) these poles are genuine: the level-one factor phi(s) = Lambda(2s - 1)/Lambda(2s) is finite and non-zero there;
  (4) the universal (level-free) resonances are s = rho/2, rho the zeros of zeta, with Q_n = gamma_n (14.13, 21.02, 25.01, ...);
      the Maass cusp forms are bound states (Q = infinity).
Run: python3 checks/bod31_cusp_resonances.py   (seconds)
"""
import sympy as sp, mpmath as mp
ok = []
def check(name, cond): ok.append(bool(cond)); print(('PASS ' if cond else 'FAIL ') + name)
s, p = sp.symbols('s p', positive=True)
Np = sp.Matrix([[p - 1, p**s - p**(1 - s)], [p**s - p**(1 - s), p - 1]]) / (p**(2*s) - 1)
lp = (1 + p**(1 - s))/(1 + p**s); lm = (p**(1 - s) - 1)/(p**s - 1)
e1 = sp.simplify(Np*sp.Matrix([1, 1]) - lp*sp.Matrix([1, 1])); e2 = sp.simplify(Np*sp.Matrix([1, -1]) - lm*sp.Matrix([1, -1]))
check('(1) N_p(s) has eigenchannels lambda_+ = (1 + p^(1-s))/(1 + p^s) on (1, 1) and lambda_- = (p^(1-s) - 1)/(p^s - 1) on (1, -1)',
      e1 == sp.zeros(2, 1) and e2 == sp.zeros(2, 1))
mp.mp.dps = 30
uni = all(abs(abs(complex(f.subs({p: pv, s: sp.Rational(1, 2) + sp.I*tv}).evalf())) - 1) < 1e-20
          for f in (lp, lm) for pv in (2, 7) for tv in (0.3, 1.7, 5.1))
check('(1) both channels are unitary on Re s = 1/2 (p = 2, 7)', uni)
def Lam(z): return mp.pi**(-z/2)*mp.gamma(z/2)*mp.zeta(z)
phi = lambda z: Lam(2*z - 1)/Lam(2*z)
rows = []; genuine = True; loss_ok = True
for pv in (2, 7):
    for k in (0, 1, 2):
        sp_ = mp.mpc(0, mp.pi*(2*k + 1)/mp.log(pv))                     # even channel pole
        near = abs((1 + pv**(1 - (sp_ + mp.mpf('1e-12'))))/(1 + pv**(sp_ + mp.mpf('1e-12'))))
        ph = phi(sp_); genuine &= mp.isfinite(ph) and abs(ph) > 1e-6 and near > 1e10
        Q = mp.im(sp_)/(2*mp.mpf(1)/2); T = 2*mp.pi/mp.im(sp_)
        loss = mp.e**(-T/2); loss_ok &= abs(loss - mp.mpf(pv)**(-mp.mpf(1)/(2*k + 1))) < 1e-25
        rows.append((pv, '+', k, float(Q), float(T), float(loss)))
    for k in (1, 2):
        sm = mp.mpc(0, 2*mp.pi*k/mp.log(pv))                               # odd channel pole
        ph = phi(sm); genuine &= mp.isfinite(ph) and abs(ph) > 1e-6
        Q = mp.im(sm); T = 2*mp.pi/mp.im(sm); loss = mp.e**(-T/2)
        loss_ok &= abs(loss - mp.mpf(pv)**(-mp.mpf(1)/(2*k))) < 1e-25
        rows.append((pv, '-', k, float(Q), float(T), float(loss)))
for r in rows: print('  p = %d, channel w_p = %s1, k = %d:  Q = %.4f   period in tau = %.4f   amplitude kept per period = %.6f' % r)
check('(2) Q_+ = pi(2k+1)/ln p, Q_- = 2 pi k/ln p; per period the even fundamental keeps 1/p, the odd fundamental 1/sqrt(p)', loss_ok
      and abs(rows[0][3] - float(mp.pi/mp.log(2))) < 1e-12)
check('(3) the level-one factor phi(s) = Lambda(2s-1)/Lambda(2s) is finite and non-zero at these poles (they are genuine)', genuine)
gam = [float(mp.im(mp.zetazero(n))) for n in (1, 2, 3)]
Qr = [g/2/(2*(0.5 - 0.25)) for g in gam]
check('(4) the universal resonances s = rho/2 have Q_n = gamma_n: %s' % [round(q, 3) for q in Qr], all(abs(q - g) < 1e-12 for q, g in zip(Qr, gam)))
print('\n%d/%d passed' % (sum(ok), len(ok)))
assert all(ok)
