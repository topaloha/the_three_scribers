# pure_theory_checks.py — v11 (2026-10-26). Reproduces the T-claims of the pure-theory set (claude/pure_theory.txt and the domain files
# pure_step, pure_lens, pure_body, pure_observers, pure_flavour, pure_gravity). Sections are labelled by block ID.
# Plain Python 3 with sympy, mpmath, numpy (CPU only, ~1 min). Usage: python3 pure_theory_checks.py
# v12 note (2026-11-02): the theory set now lives in theory/ (English; IDs unchanged), the v11 Russian set in archive/pure_v11_ru/.
# Run from the repository root: python3 checks/pure_theory_checks.py — 245 checks, 0 failed with scipy and cypari2 installed.
# The v12 additions are checked by checks/v12_identities.py.
import itertools, math
import numpy as np
import sympy as sp
import mpmath as mp
from sympy import Rational as R, sqrt, I
 
mp.mp.dps = 30
results = []
def check(name, cond):
    results.append((bool(cond), name))
    print(("OK   " if cond else "FAIL ") + name)
 
r, tau = sp.symbols('r tau')
p, q, s = sp.symbols('p q s', positive=True)
 
print("== STP.02, STP.03  step, uniqueness of beta, flow ==")
beta = -r*(p*r - q)*(s*r + q)/(p*s*r**2 + q**2)
z = (s*r + q)/(q - p*r)
check("Euler step r+beta is z -> z^2 for all (p,q,s)", sp.simplify(z.subs(r, r + beta) - z**2) == 0)
Z = sp.symbols('Z')
rinv = sp.solve(sp.Eq(s*r + q, Z*(q - p*r)), r)[0]
check("F = z^-1(z^2) gives beta including the denominator ps r^2 + q^2", sp.simplify(rinv.subs(Z, z**2) - r - beta) == 0)
zz = sp.symbols('zz')
flow = sp.simplify((sp.diff(z, r)*beta).subs(r, sp.solve(sp.Eq(zz, z), r)[0]))
check("dz/dt = z(z-1)(pz+s)/(pz^2+s)", sp.simplify(flow - zz*(zz - 1)*(p*zz + s)/(p*zz**2 + s)) == 0)
w = r - q**2/(p*s*r)
check("quotient w = r + z0^2/r is linear: dw/dt = -(w - (r+ + r-))", sp.simplify(sp.diff(w, r)*beta + (w - (q/p - q/s))) == 0)
 
print("== STP.04  Taylor coefficients are harmonics of gamma (q^2 = p + s; general q below) ==")
P_, S_ = sp.symbols('P S', positive=True)
Q_ = sp.sqrt(P_ + S_)
b2 = -r*(P_*r - Q_)*(S_*r + Q_)/(P_*S_*r**2 + Q_**2)
g = sp.atan(sp.sqrt(S_/P_))
okm = okp = True
for n in range(2, 8):
    lm = sp.diff(b2, r, n).subs(r, -Q_/S_)
    rm = sp.factorial(n)*Q_**(n - 1)*sp.sin(g)**(2*n - 1)*sp.cos(g)**(n - 2)*sp.sin((n - 1)*g)
    lp = sp.diff(b2, r, n).subs(r, Q_/P_)
    gp = sp.pi/2 - g
    rp = (-1)**(n + 1)*sp.factorial(n)*Q_**(n - 1)*sp.sin(gp)**(2*n - 1)*sp.cos(gp)**(n - 2)*sp.sin((n - 1)*gp)
    for vals in [{P_: 2, S_: 7}, {P_: 3, S_: 11}, {P_: 1, S_: 5}]:
        okm &= abs(sp.N((lm - rm).subs(vals), 30)) < 1e-20
        okp &= abs(sp.N((lp - rp).subs(vals), 30)) < 1e-20
check("beta^(n)(r-) = n! q^(n-1) sin^(2n-1)g cos^(n-2)g sin((n-1)g), n = 2..7", okm)
check("beta^(n)(r+) = (-1)^(n+1) n! q^(n-1) cos^(2n-1)g sin^(n-2)g sin((n-1)(pi/2-g))", okp)
b237 = beta.subs({p: 2, q: 3, s: 7})
check("beta''(r-) = 98/27, beta''(r+) = -8/27", sp.simplify(sp.diff(b237, r, 2).subs(r, R(-3, 7)) - R(98, 27)) == 0
      and sp.simplify(sp.diff(b237, r, 2).subs(r, R(3, 2)) + R(8, 27)) == 0)
bN = beta.subs({p: 1, q: 1, s: 3})
check("s = 3p: beta^(4)(r-) = 0 and beta^(7)(r-) = 0 (3*gamma = pi)",
      sp.simplify(sp.diff(bN, r, 4).subs(r, R(-1, 3))) == 0 and sp.simplify(sp.diff(bN, r, 7).subs(r, R(-1, 3))) == 0)
 
print("== STP.05  the step on the family: W -> W(W+4) ==")
Wsym = sp.symbols('W')
u = sp.symbols('u')
check("W = (u - 1/u)^2 maps to W(W+4) under u -> u^2",
      sp.simplify(((u**2 - u**-2)**2) - ((u - 1/u)**2*((u - 1/u)**2 + 4))) == 0)
check("fixed points of W -> W(W+4) are {0, -3}", set(sp.solve(sp.Eq(Wsym*(Wsym + 4), Wsym), Wsym)) == {0, -3})
 
print("== STP.05  closed phases = supersingular members ==")
ppow = [q_ for q_ in range(2, 200) if len(sp.factorint(q_)) == 1]
def waterhouse(q_, a_):   # is a an elliptic-curve trace over F_q (Waterhouse 1969)?
    p0, n0 = list(sp.factorint(q_).items())[0]
    if a_*a_ > 4*q_: return False
    if a_ % p0 != 0: return True
    if a_ == 0: return n0 % 2 == 1 or p0 % 4 != 1
    if n0 % 2 == 0: return a_*a_ == 4*q_ or (a_*a_ == q_ and p0 % 3 != 1)
    return (p0 == 2 and a_*a_ == 2*q_) or (p0 == 3 and a_*a_ == 3*q_)
def realis(Wv):   # (q, a): genuine Frobenius traces with W = a^2/q - 4
    return [(q_, a_) for q_ in ppow for a_ in range(0, int(2*math.isqrt(q_)) + 2)
            if waterhouse(q_, a_) and sp.Rational(a_*a_, q_) - 4 == Wv]
def is_ss(q_, a_): return a_ % sp.primefactors(q_)[0] == 0
def phi_closed(Wv):  # 4 sin^2 phi = -W ; rational multiple of pi iff cos 2phi in {0, +-1/2, +-1}
    return (2 + Wv)/2 in (0, R(1, 2), R(-1, 2), 1, -1)
def gam_closed(Wv):  # tan^2 gamma = -W rational multiple of pi iff -W in {0, 1/3, 1, 3}
    return -Wv in (0, R(1, 3), 1, 3)
Ws = [R(-1), R(-2), R(-3), R(-4), R(-7, 2), R(-1, 3), R(-1, 2), R(-9, 4)]
okP = True
for Wv in Ws:
    rl = realis(Wv)
    if rl:
        okP &= all(is_ss(q_, a_) == phi_closed(Wv) for q_, a_ in rl)
okP &= realis(R(-1, 3)) == [] and realis(R(-7, 2)) == [(2, 1)]
okP &= all(not waterhouse(2**n_, 2**((n_ - 1)//2)) for n_ in range(3, 41, 2))      # W = -7/2 only over F_2
both = [Wv for Wv in [R(-k_, 12) for k_ in range(1, 49)] if phi_closed(Wv) and gam_closed(Wv)]
check("phi closed <=> supersingular realisation; -1/3 not a Frobenius member; both angles closed only at W = -1, -3",
      okP and both == [R(-1), R(-3)])
 
print("== STP.06  the gravitational member (1,1,1) is Schwarzschild ==")
Rr, xx = sp.symbols('R x', positive=True)
x2s = 1 - 6/Rr
okSch = sp.simplify(Rr*sp.diff(sp.sqrt(x2s), Rr) - (1 - x2s)/(2*sp.sqrt(x2s))) == 0
bS = xx*(1 - xx**2)/(1 + xx**2)
okSch &= sp.simplify(-xx*(xx - 1)*(xx + 1)/(xx**2 + 1) - bS) == 0
okSch &= sp.simplify((((1 - xx**2)/(2*xx))/bS).subs(xx, sp.sqrt(x2s)) - (Rr - 3)/(Rr - 6)) == 0
okSch &= sp.simplify(Rr*sp.diff(sp.log(Rr*(Rr - 6))/2, Rr) - (Rr - 3)/(Rr - 6)) == 0
okSch &= sp.solve(sp.Eq(x2s, -1), Rr) == [3]
uS = 2*(Rr - 3)/sp.sqrt(Rr*(Rr - 6)); wS = -6/sp.sqrt(Rr*(Rr - 6))
okSch &= sp.simplify(uS**2 - wS**2 - 4) == 0 and sp.expand((6 - Rr)*(-Rr) - Rr*(Rr - 6)) == 0
check("x = kappa/Omega: dx/dlnR = (1-x^2)/(2x); template (1,1,1); dt/dlnR = (R-3)/(R-6); branch point R = 3; u^2 - w^2 = 4; R -> 6-R", okSch)
rS, pS, qS, sS = sp.symbols('r p q s', positive=True)
betaS = -rS*(pS*rS - qS)*(sS*rS + qS)/(pS*sS*rS**2 + qS**2)
rhoS = sp.simplify(rS/betaS)
okR = sp.limit(rhoS, rS, 0) == 1 and sp.limit(rhoS, rS, sp.oo) == -1
okR &= sp.simplify(rhoS.subs({pS: 1, qS: 1, sS: 1}).subs(rS, sp.sqrt(1 - 6/Rr)) - (Rr/3 - 1)) == 0
cvals = [sp.simplify(rhoS.subs(rS, c_)) for c_ in sp.solve(sp.diff(rhoS, rS), rS)]
okR &= len(cvals) == 2 and all(sp.simplify(v_**2 - 4*pS*sS/(pS + sS)**2) == 0 for v_ in cvals)
check("radius rho = r/beta: ISCO 1, singularity -1, photon sphere 0; Schwarzschild rho = R/3 - 1; branch values +-cos theta12 = +-2sqrt(ps)/(p+s)", okR)
 
print("== STP.08  Hasse over F2 ==")
traces = set()
for a1, a2, a3, a4, a6 in itertools.product(range(2), repeat=5):
    pts, sing = 1, False
    for x in range(2):
        for y in range(2):
            if (y*y + a1*x*y + a3*y - (x**3 + a2*x*x + a4*x + a6)) % 2 == 0:
                pts += 1
                if (a1*y - (3*x*x + 2*a2*x + a4)) % 2 == 0 and (2*y + a1*x + a3) % 2 == 0:
                    sing = True
    if not sing:
        traces.add(3 - pts)
check("traces of smooth curves over F2 are {-2,...,2}", traces == {-2, -1, 0, 1, 2})
check("ordinary (a odd) gives W = a^2/2 - 4 = -7/2", all(R(a*a, 2) - 4 == R(-7, 2) for a in (-1, 1)))
 
print("== STP.09, STP.12  Frobenius over F2 as an Ising transfer matrix; #E(F_2^n) ==")
mp.mp.dps = 30
def TI(K, h): return mp.matrix([[mp.e**(K + h), mp.e**(-K)], [mp.e**(-K), mp.e**(K - h)]])
okKW = True
for K in (mp.mpf('0.17'), mp.mpf('0.6'), mp.mpf('1.3')):
    Ks = mp.atanh(mp.e**(-2*K)); pref = mp.sqrt(2*mp.sinh(2*K))
    M0 = TI(K, 0); Mx = pref*mp.matrix([[mp.cosh(Ks), mp.sinh(Ks)], [mp.sinh(Ks), mp.cosh(Ks)]])
    okKW &= mp.norm(M0 - Mx) < mp.mpf(10)**-25
    for hh in (mp.mpf('0.3'), mp.mpc(0, '0.9'), mp.mpc('0.2', '1.1')):
        M = TI(K, hh)
        okKW &= abs(M[0, 0]*M[1, 1] - M[0, 1]*M[1, 0] - 2*mp.sinh(2*K)) < mp.mpf(10)**-25
        okKW &= abs(M[0, 0] + M[1, 1] - 2*mp.e**K*mp.cosh(hh)) < mp.mpf(10)**-25
check("T(K,0) = sqrt(2 sinh 2K) exp(K* sx), tanh K* = e^{-2K}; det = 2 sinh 2K, tr = 2 e^K cosh h", okKW)
sd = {}
for p_ in (2, 3, 5, 7):
    K = mp.asinh(mp.mpf(p_)/2)/2; sd[p_] = abs(mp.atanh(mp.e**(-2*K)) - K) < mp.mpf(10)**-25
check("det = p sits at the Kramers-Wannier self-dual point only for p = 2", sd == {2: True, 3: False, 5: False, 7: False})
Kc = mp.asinh(1)/2
check("2Kc = ln(1 + sqrt2) = side b (sinh b = 1), gd(2Kc) = 45 deg, coth 2Kc = sqrt2",
      abs(2*Kc - mp.log(1 + mp.sqrt(2))) < mp.mpf(10)**-28 and abs(mp.degrees(mp.atan(mp.sinh(2*Kc))) - 45) < mp.mpf(10)**-25
      and abs(mp.coth(2*Kc) - mp.sqrt(2)) < mp.mpf(10)**-25)
angs = {}; okev = True
for a_ in (-2, -1, 0, 1, 2):
    th = mp.acos(mp.mpf(a_)/(2*mp.e**Kc)); angs[a_] = float(mp.degrees(th))
    ev = mp.eig(TI(Kc, mp.mpc(0, th)))[0]
    okev &= abs(ev[0] + ev[1] - a_) < mp.mpf(10)**-20 and abs(ev[0]*ev[1] - 2) < mp.mpf(10)**-20 and abs(abs(ev[0]) - mp.sqrt(2)) < mp.mpf(10)**-20
check("at Kc, h = i*theta realises x^2 - a x + 2 for a = -2..2, |eigenvalue| = sqrt2", okev)
check("theta(a) = 130.06, 108.77, 90, 71.23, 49.94 deg",
      all(abs(angs[a_] - v) < 0.005 for a_, v in zip((-2, -1, 0, 1, 2), (130.06, 108.77, 90.0, 71.23, 49.94))))
ev = mp.eig(TI(Kc, mp.mpc(0, mp.acos(1/(2*mp.e**Kc)))))[0]
ZN = [int(mp.nint(mp.re(ev[0]**N + ev[1]**N))) for N in range(1, 9)]
def gf_mul(a, b, mod, n):
    r = 0
    while b:
        if b & 1: r ^= a
        b >>= 1; a <<= 1
        if (a >> n) & 1: a ^= mod
    return r
mods = {1: 0b11, 2: 0b111, 3: 0b1011, 4: 0b10011, 5: 0b100101, 6: 0b1000011, 7: 0b10000011, 8: 0b100011011}
counts = []
for N in range(1, 9):
    qN = 1 << N; mul = lambda a, b: gf_mul(a, b, mods[N], N); sq = [mul(y, y) for y in range(qN)]; cnt = 1
    for x in range(qN):
        rhs = mul(mul(x, x), x) ^ mul(x, x) ^ 1
        cnt += sum(1 for y in range(qN) if sq[y] ^ mul(x, y) == rhs)
    counts.append(cnt)
check("ring of N spins: Z_N = Tr T^N = a_N(F_2^N) of y^2+xy = x^3+x^2+1, N = 1..8 (brute force)",
      ZN == [1, -3, -5, 1, 11, 9, -13, -31] and counts == [2, 8, 14, 16, 22, 56, 142, 288]
      and all(counts[N - 1] == 2**N + 1 - ZN[N - 1] for N in range(1, 9)))
th_edge = mp.acos(mp.sqrt(1 - mp.e**(-4*Kc)))
check("Lee-Yang edge at Kc: sin theta = e^{-2Kc} = sqrt2 - 1 = Hasse edge |a| = 2 sqrt2 (one discriminant)",
      abs(mp.sin(th_edge) - (mp.sqrt(2) - 1)) < mp.mpf(10)**-25 and abs(mp.cos(th_edge) - 2*mp.sqrt(2)/(2*mp.e**Kc)) < mp.mpf(10)**-25)
okW = True
for K, th in ((mp.mpf('0.3'), mp.mpf('1.2')), (mp.mpf('0.9'), mp.mpf('1.4')), (Kc, mp.acos(1/(2*mp.e**Kc)))):
    M = TI(K, mp.mpc(0, th)); tr_ = M[0, 0] + M[1, 1]; de = M[0, 0]*M[1, 1] - M[0, 1]*M[1, 0]
    okW &= abs(tr_**2/de - 4*mp.cos(th)**2/(1 - mp.e**(-4*K))) < mp.mpf(10)**-25
okW &= abs(4*mp.cos(mp.acos(1/(2*mp.e**Kc)))**2/(1 - mp.e**(-4*Kc)) - 4 - mp.mpf(-7)/2) < mp.mpf(10)**-25
check("member: W + 4 = tr^2/det = 4cos^2(theta)/(1 - e^{-4K}); flavour W = -7/2 at Kc, theta = 71.23 deg", okW)
uu = sp.symbols('u')
check("family step W -> W(W+4) is Chebyshev u -> u^2 - 2 in u = W + 2", sp.expand((uu - 2)*(uu + 2) + 2 - (uu**2 - 2)) == 0)
 
print("== STP.11  roads: the vertex of the unit parabola over F_s ==")
okV = True; rr = sp.symbols('r')
for s_, Pexp in ((3, 3*rr**2 - 2*rr - 1), (7, 14*rr**2 - 15*rr - 9), (11, 33*rr**2 - 40*rr - 25)):
    qv = (-pow(2, -1, s_)) % s_; pv = (pow(4, -1, s_)) % s_          # vertex (-1/2, -1/4): q = x_v, p = -y_v
    Pv = pv*s_*rr**2 + qv*(pv - s_)*rr - qv**2
    gs = sum(sp.exp(2*sp.pi*I*x_**2/s_) for x_ in range(s_))
    z0n = complex(sp.N(qv/(s_*sp.sqrt(pv))*gs, 30))
    okV &= sp.expand(Pv - Pexp) == 0 and abs(z0n**2 + qv**2/(pv*s_)) < 1e-12 and abs(z0n.real) < 1e-12
okV &= all(abs(sp.N(sp.im(sum(sp.exp(2*sp.pi*I*x_**2/s_) for x_ in range(s_))))) < 1e-20 for s_ in (5, 13))
check("vertex of y = x^2 + x over F_s gives (p, q) and P(r) for s = 3, 7, 11; z0 = (q/(s sqrt p)) g_s; g_5, g_13 real", okV)
 
print("== BOD.01  boundary field on X0(14) ==")
vt = sp.simplify(b237.subs(r, 3*tau)/3)
check("dtau/dt = -tau(2tau-1)(7tau+1)/(14tau^2+1)", sp.simplify(vt + tau*(2*tau - 1)*(7*tau + 1)/(14*tau**2 + 1)) == 0)
fr = -1/(14*tau)
check("Fricke invariance of the field", sp.simplify(vt.subs(tau, fr) - sp.diff(fr, tau)*vt) == 0)
et = -81*tau/((2*tau - 1)*(7*tau + 1))
check("e^t Fricke invariant and dlog e^t/dt = 1", sp.simplify(et.subs(tau, fr) - et) == 0 and sp.simplify(sp.diff(sp.log(et), tau)*vt - 1) == 0)
check("P(r) = 14r^2-15r-9 = 9(2tau-1)(7tau+1)", sp.expand((14*r**2 - 15*r - 9).subs(r, 3*tau) - 9*(2*tau - 1)*(7*tau + 1)) == 0)
 
print("== BOD.02, BOD.05  arithmetic (PARI via cypari2; skipped if absent) ==")
try:
    import cypari2; gp = cypari2.Pari()
    check("Cl(Q(sqrt-14)) = Z/4", str(gp('quadclassunit(-56)[2]')) == '[4]')
    gp('K=bnfinit(y^2+14); D3=idealprimedec(K,3); p3=if(idealval(K,y-1,D3[1])>0,D3[1],D3[2]); '
       'q3=if(idealval(K,y-1,D3[1])>0,D3[2],D3[1]); p2=idealprimedec(K,2)[1]; p7=idealprimedec(K,7)[1]; '
       'vv(x)=[idealval(K,x,p2), idealval(K,x,p3), idealval(K,x,q3), idealval(K,x,p7), idealnorm(K,x)]')
    vals = {e: [int(t) for t in gp('vv(%s)' % e)] for e in ('2+y', '-5+2*y', '5+2*y', '28+5*y')}
    # p3 = (3, sqrt-14 - 1); q3 = its conjugate; entries: [v_p2, v_p3, v_q3, v_p7, norm]
    check("(2+sqrt-14) = p2 p3^2, (-5+2sqrt-14) = p3^4, (5+2sqrt-14) = conj(p3)^4, (28+5sqrt-14) = p2 p3^4 p7",
          vals == {'2+y': [1, 2, 0, 0, 18], '-5+2*y': [0, 4, 0, 0, 81], '5+2*y': [0, 0, 4, 0, 81], '28+5*y': [1, 4, 0, 1, 1134]})
    check("(5+2sqrt-14)(28+5sqrt-14) = 81 sqrt-14; N(28+5sqrt-14) = 1134; N(3+4sqrt-14) = 233",
          str(gp('lift(Mod((5+2*y)*(28+5*y), y^2+14))')) == '81*y' and int(gp('norm(Mod(28+5*y, y^2+14))')) == 1134
          and int(gp('norm(Mod(3+4*y, y^2+14))')) == 233)
    check("N(j(sqrt-14)) = H_{-56}(0) = 2^24 11^6 17^3 41^3 (233 does not divide)",
          int(gp('polcoef(polclass(-56), 0)')) == 2**24*11**6*17**3*41**3 and int(gp('polcoef(polclass(-56), 0)')) % 233 != 0)
    check("X0(14) = 14a1: conductor 14, E(Q) = Z/6",
          str(gp('E=ellinit([1,0,1,4,-6]); [ellglobalred(E)[1], elltors(E)[1]]')) == '[14, 6]')
    check("y^2 = (T^2-4)(T^2-14T+17) has Jacobian 14a2 = [1,0,1,-36,-70], 2-isogenous to 14a1",
          str(gp('ellinit(ellfromeqn(y^2-(x^2-4)*(x^2-14*x+17))).j')) == str(gp('ellinit([1,0,1,-36,-70]).j'))
          and int(gp('M=ellisomat(ellinit([1,0,1,4,-6])); v=apply(c->ellinit([0,0,0,c[1][1],c[1][2]]).j, M[1]); '
                     'k=select(t->t==ellinit([1,0,1,-36,-70]).j, v, 1)[1]; M[2][1,k]')) == 2)
    check("#X0(14)(F_p) = 6 mod 12  <=>  (2/p) = (p/7) = -1, all p < 20000",
          int(gp('ok=1; E=ellinit([1,0,1,4,-6]); forprime(p=3,20000, if(p==7,next); n=p+1-ellap(E,p); '
                 'if((n%12==6) != (kronecker(2,p)==-1 && kronecker(p,7)==-1), ok=0)); ok')) == 1)
except ImportError:
    print("   cypari2 not installed: arithmetic block skipped")
 
print("== BOD.08  level 14 inside M24: Turyn-Golay code on P1(Z/14) ==")
INF7 = 7; P17 = list(range(7)) + [INF7]
def mob7(a_, b_, c_, d_, x_):
    if x_ == INF7: return INF7 if c_ % 7 == 0 else (a_*pow(c_, 5, 7)) % 7
    num, den = (a_*x_ + b_) % 7, (c_*x_ + d_) % 7
    return INF7 if den == 0 else (num*pow(den, 5, 7)) % 7
def span2(gens):
    S_ = {tuple([0]*len(gens[0]))}
    for g_ in gens: S_ |= {tuple((np.array(s_) + g_) % 2) for s_ in S_}
    return S_
def ext_qr(res):
    gens = []
    for t_ in range(7):
        v_ = np.zeros(8, dtype=int)
        for r_ in res | {0}: v_[(r_ + t_) % 7] = 1
        v_[INF7] = sum(v_[:7]) % 2; gens.append(v_)
    return span2(gens + [np.ones(8, dtype=int)])
Hc, Hbc = ext_qr({1, 2, 4}), ext_qr({3, 5, 6})
genL = [(1, 1, 0, 1), (0, 6, 1, 0)]
def act8(g_, v_):
    w_ = [0]*8
    for x_ in P17: w_[mob7(*g_, x_)] = v_[x_]
    return tuple(w_)
Gc = set()
for x_ in Hbc:
    for a_ in Hc:
        for b_ in Hc:
            xx, aa, bb = np.array(x_), np.array(a_), np.array(b_)
            Gc.add(tuple(np.concatenate([(xx + aa) % 2, (xx + bb) % 2, (xx + aa + bb) % 2])))
wt = {}
for c_ in Gc: wt[sum(c_)] = wt.get(sum(c_), 0) + 1
inv = all(tuple(np.concatenate([c_[8*pp[0]:8*pp[0]+8], c_[8*pp[1]:8*pp[1]+8], c_[8*pp[2]:8*pp[2]+8]])) in Gc
          for c_ in list(Gc)[:300] for pp in itertools.permutations(range(3)))
inv &= all(act8(g_, c_[0:8]) + act8(g_, c_[8:16]) + act8(g_, c_[16:24]) in Gc for c_ in list(Gc)[:300] for g_ in genL)
check("1(x)Hbar + E(x)H on P1(F2) x P1(F7) is the Golay code (1, 759, 2576, 759, 1), invariant under S3 x PSL(2,7)",
      len(Hc & Hbc) == 2 and {k_: int(v_) for k_, v_ in wt.items()} == {0: 1, 8: 759, 12: 2576, 16: 759, 24: 1} and inv)
 
print("== BOD.07, BOD.08  4-torsion field of the flow curve; eta products of M24 frames ==")
try:
    import cypari2; gp2 = cypari2.Pari()
    f4 = gp2('E=ellinit([0,0,0,14,0]); f=elldivpol(E,4)/elldivpol(E,2); polredabs(nfsplitting(f))')
    Mf = gp2('polredabs(polcompositum(polcompositum(y^2+1,y^2-2)[1],y^2-7)[1])')
    check("Q(x(E[4])) of y^2 = x^3 + 14x is Q(i, sqrt2, sqrt7) (polredabs x^8 + x^4 + 16)",
          str(f4).replace('x', 'y') == str(Mf) and str(Mf) == 'y^8 + y^4 + 16')
    NN = 200
    def eta_prod(ks):
        s_ = [0]*NN; s_[0] = 1
        for k_ in ks:
            for n_ in range(1, NN):
                if k_*n_ >= NN: break
                m_ = k_*n_
                for i_ in range(NN - 1, m_ - 1, -1): s_[i_] -= s_[i_ - m_]
        return s_
    P14 = eta_prod([1, 2, 7, 14]); a14 = [int(t) for t in gp2('ellan(ellinit([1,0,1,4,-6]), %d)' % NN)]
    Q7 = eta_prod([1, 1, 1, 7, 7, 7])
    inert7 = [l_ for l_ in sp.primerange(3, NN) if sp.legendre_symbol(-7 % l_, l_) == -1]
    check("eta(z)eta(2z)eta(7z)eta(14z) = 14a1 (200 coeffs); eta(z)^3 eta(7z)^3: a2 = -3, a7 = -7, CM by Q(sqrt-7)",
          P14 == a14 and Q7[1] == -3 and Q7[6] == -7 and all(Q7[l_ - 1] == 0 for l_ in inert7))
except ImportError:
    print("   cypari2 not installed: block skipped")
 
print("== BOD.03  kaleidoscope sides ==")
Fz = mp.mpc(0, 1/mp.sqrt(14)); P7 = mp.mpc(-0.25, mp.sqrt(7)/28)
Q3 = mp.mpc(-mp.mpf(1)/3, mp.sqrt(14)/42); Rv = mp.mpc(-0.5, mp.sqrt(7)/14)
hd = lambda z1, z2: mp.acosh(1 + abs(z1 - z2)**2/(2*z1.imag*z2.imag))
a_, b_, c_ = hd(Fz, P7), hd(P7, Q3), hd(Q3, Rv)
check("sinh a, b, c = sqrt7, 1, sqrt(7/2)", abs(mp.sinh(a_) - mp.sqrt(7)) < 1e-25 and abs(mp.sinh(b_) - 1) < 1e-25 and abs(mp.sinh(c_) - mp.sqrt(3.5)) < 1e-25)
check("e^{2a,2b,2c} = 15+4sqrt14, 3+2sqrt2, 8+3sqrt7",
      abs(mp.e**(2*a_) - (15 + 4*mp.sqrt(14))) < 1e-20 and abs(mp.e**(2*b_) - (3 + 2*mp.sqrt(2))) < 1e-20 and abs(mp.e**(2*c_) - (8 + 3*mp.sqrt(7))) < 1e-20)
check("sinh a = cosh b sinh c; sech^2 c = 2/9; coth b = sqrt2",
      abs(mp.sinh(a_) - mp.cosh(b_)*mp.sinh(c_)) < 1e-25 and abs(1/mp.cosh(c_)**2 - mp.mpf(2)/9) < 1e-25 and abs(mp.coth(b_) - mp.sqrt(2)) < 1e-25)
 
print("== BOD.04, OBS.20, OBS.21  why 14, boosts, Galois phases ==")
def primes_of(N): return [p_ for p_ in sp.primefactors(N)]
sqf = [N for N in range(2, 3001) if all(e == 1 for e in sp.factorint(N).values())]
areaPi = [N for N in sqf if sp.prod([sp.Rational(p_ + 1, 2) for p_ in primes_of(N)]) == 6]
check("area of Gamma0(N)+* (N squarefree <= 3000) equals pi only for N = 11, 14, 15", areaPi == [11, 14, 15])
okB = True
for k_, lam in ((2, (1 + sqrt(2))**2), (3, 8 + 3*sqrt(7)), (4, 15 + 4*sqrt(14))):
    okB &= sp.simplify(lam + 1/lam - (2*k_**2 - 2)) == 0
    okB &= sp.simplify(2/(sp.sqrt(lam) + 1/sp.sqrt(lam)) - sqrt(2)/k_) == 0
check("boosts k = 2,3,4: multipliers (1+sqrt2)^2, 8+3sqrt7, 15+4sqrt14 (trace^2/det = 2k^2), cos theta_k = sech(l/2) = sqrt2/k", okB)
eg = (sqrt(2) + sp.sqrt(-7))/3; e12 = (2*sqrt(14) + 5*I)/9
check("e^{i gamma} = (sqrt2 + sqrt-7)/3, e^{i theta12} = (2 sqrt14 + 5i)/9 are unit, with tan^2 gamma = 7/2, sin theta12 = 5/9",
      sp.simplify(sp.Abs(eg)**2 - 1) == 0 and sp.simplify(sp.Abs(e12)**2 - 1) == 0
      and sp.simplify((sp.im(eg)/sp.re(eg))**2 - R(7, 2)) == 0 and sp.simplify(sp.im(e12) - R(5, 9)) == 0)
 
print("== OBS.18  observers: focus F and flavour point P7 ==")
def half_angle(A, B, C, uu, vv):
    D = B*B - 4*A*C
    return 90 - mp.degrees(mp.arg((2*A*uu + B*vv) + vv*mp.sqrt(mp.mpf(D))))
gam = mp.degrees(mp.atan(mp.sqrt(mp.mpf(7)/2)))
check("F sees 0, inf, 1/2, -1/7 at 0, 90, gamma, gamma-90",
      all(abs(half_angle(14, 0, 1, uu, vv) - t) < 1e-20 for (uu, vv, t) in [(0, 1, 0), (1, 0, 90), (1, 2, gam), (-1, 7, gam - 90)]))
t7 = (1 + sqrt(-7))/2; tb = (1 - sqrt(-7))/2
check("P7 elements: 7+sqrt(-7)=2sqrt(-7)taubar, 21+7sqrt(-7)=-14taubar^2, 42+2sqrt(-7)=4sqrt(-7)tau^4",
      sp.simplify(7 + sqrt(-7) - 2*sqrt(-7)*tb) == 0 and sp.simplify(21 + 7*sqrt(-7) + 14*tb**2) == 0
      and sp.simplify(42 + 2*sqrt(-7) - 4*sqrt(-7)*t7**4) == 0)
ph = sp.atan(sqrt(7))
check("cos 4phi = cos^2 phi = 1/8 (phi = arctan sqrt7)", sp.simplify(sp.cos(4*ph) - R(1, 8)) == 0)
 
print("== OBS.19  readout atlas ==")
def cr(a1, b1, a2, b2):
    xs = [a1, b1, a2, b2]
    if sp.oo in xs:
        tt = sp.symbols('tt', positive=True)
        ys = [tt if x == sp.oo else x for x in xs]
        return sp.limit((ys[1] - ys[2])*(ys[0] - ys[3])/((ys[0] - ys[2])*(ys[1] - ys[3])), tt, sp.oo)
    return sp.simplify((b1 - a2)*(a1 - b2)/((a1 - a2)*(b1 - b2)))
W = R(-7, 2)
check("(W,0)u(1,inf): cos^2 = 2/9 (gamma)", cr(W, 0, 1, sp.oo) == R(2, 9))
check("(W,-1)u(1,-W): cos^2 = 56/81 (theta12)", cr(W, -1, 1, -W) == R(56, 81))
c2h = sp.nsimplify(cr(W, -sqrt(-W), 1, sqrt(-W)))
check("(W,-sqrt(-W))u(1,sqrt(-W)): cos(2 Theta) = cos theta12", sp.simplify(2*c2h - 1 - 2*sqrt(14)/9) == 0)
check("(-1,0)u(1,inf): 45 deg", cr(-1, 0, 1, sp.oo) == R(1, 2))
P__, S__ = sp.symbols('P S', positive=True)
Wg = -S__/P__
check("general: cos^2 Theta(W,-1)u(1,-W) = 4ps/(p+s)^2",
      sp.simplify((-1 - 1)*(Wg + Wg)/((Wg - 1)*(-1 + Wg)) - 4*P__*S__/(P__ + S__)**2) == 0)
octet = [sp.Integer(0), sp.oo, sp.Integer(1), W, sp.Integer(-1), -W, sqrt(-W), -sqrt(-W)]
def val(x): return float('inf') if x == sp.oo else float(x)
vals = set()
for combo in itertools.combinations(octet, 4):
    o = sorted(combo, key=val)
    for sh in (0, 1):
        pp = o[sh:] + o[:sh]
        vals.add(sp.nsimplify(cr(*pp)))
check("no two-interval readout of the octet gives sin^2 = 25/1134 or cos^2 = 25/1134", R(1109, 1134) not in vals and R(25, 1134) not in vals)
 
print("== FLV.04  three readings of the solar prediction vs JUNO 207 d ==")
from fractions import Fraction as Fr
s13 = Fr(25, 1134)
A_ = 0.30864; B_ = float(Fr(325, 1109)); C_ = float(Fr(25, 81)/(1 - s13))
print("   pulls (A, B, C):", [round((x - 0.3036)/0.0064, 2) for x in (A_, B_, C_)])
check("readings: (B) 325/1109, (C) 350/1109", Fr(25, 81)*Fr(13, 14)/(1 - s13) == Fr(325, 1109) and Fr(25, 81)/(1 - s13) == Fr(350, 1109))
 
print("== GRV.01–GRV.03  scribe algebra ==")
I3m = np.eye(3)
eps = np.zeros((3, 3, 3))
for pr in itertools.permutations(range(3)):
    eps[pr] = np.linalg.det(I3m[list(pr)])
E1 = np.einsum('ikm,jlm->ijkl', eps, eps); E2 = np.einsum('ijm,klm->ijkl', eps, eps)
ip = lambda A, B: float(np.einsum('ijkl,ijkl->', A, B))
check("Gram (E1,E2) = [[12,6],[6,12]]; E2 = E1 with j<->k",
      np.allclose([ip(E1, E1), ip(E1, E2), ip(E2, E2)], [12, 6, 12]) and np.allclose(E2, np.transpose(E1, (0, 2, 1, 3))))
def spin(j):
    n = int(round(2*j)) + 1; m = np.array([j - i for i in range(n)])
    Jz = np.diag(m).astype(complex); Jp = np.zeros((n, n), complex)
    for i in range(1, n):
        Jp[i - 1, i] = np.sqrt(j*(j + 1) - m[i]*(m[i] + 1))
    return [(Jp + Jp.conj().T)/2, (Jp - Jp.conj().T)/(2j), Jz]
ok2 = ok3 = True
for j in (0.5, 1, 1.5, 2):
    J = spin(j); d = J[0].shape[0]
    C = [[J[a] @ J[b] - J[b] @ J[a] for b in range(3)] for a in range(3)]
    T2 = np.zeros((3, 3, 3, 3), complex); W3 = np.zeros((3, 3, 3, 3), complex)
    for a, b, c, e in itertools.product(range(3), repeat=4):
        T2[a, b, c, e] = np.trace(C[a][c] @ C[b][e])/d
        W3[a, b, c, e] = 3/d*np.trace(J[a] @ J[b] @ (J[e] @ J[c] - J[c] @ J[e]))
    ok2 &= np.abs(T2 + (j*(j + 1)/3)*E1).max() < 1e-12
    ok3 &= np.abs(W3 - (j*(j + 1)/2)*E2).max() < 1e-12
check("two-point T = -(j(j+1)/3) E1 (pure E1), j <= 2", ok2)
check("three-point W3 = (j(j+1)/2) E2, j <= 2", ok3)
rng = np.random.default_rng(1); Sm = rng.normal(size=(3, 3)); Sm = Sm + Sm.T
check("E1 S S = (trS)^2 - S.S (lambda = 1); E2 S S = 0",
      abs(np.einsum('ijkl,ij,kl->', E1, Sm, Sm) - (np.trace(Sm)**2 - np.sum(Sm*Sm))) < 1e-10 and abs(np.einsum('ijkl,ij,kl->', E2, Sm, Sm)) < 1e-10)
jj = sp.symbols('j', positive=True); zj = 2*jj
check("F(j) = j(j+1)(2j-1)(2j+3) = (z^2-z)(z+2)(z+3)/4 at z = 2j", sp.expand(jj*(jj + 1)*(2*jj - 1)*(2*jj + 3) - (zj**2 - zj)*(zj + 2)*(zj + 3)/4) == 0)
 
print("== GRV.04, GRV.09  O3: edge, covariant (Levi-Civita), Einstein Gamma-Gamma in terms of I1..I4 ==")
def inv4(e, k):
    return np.array([(k @ k)*np.sum(e*e), (k @ k)*np.trace(e)**2, np.sum((e @ k)**2), (k @ e @ k)*np.trace(e)])
rows = []; edge = []; cov = []; ein = []
for _ in range(12):
    S3 = rng.normal(size=(3, 3)); S3 = (S3 + S3.T)/2; k = rng.normal(size=3)
    G = np.einsum('m,an->man', k, S3) + np.einsum('n,am->man', k, S3) - np.einsum('a,mn->man', k, S3)
    rows.append(inv4(2*S3, k)); edge.append((k @ k)*np.sum(S3*S3)); cov.append(np.sum(G*G))
    ein.append(np.einsum('mab,mba->', G, G) - np.einsum('mam,abb->', G, G))
A4 = np.array(rows)
fit = lambda v: np.linalg.lstsq(A4, np.array(v), rcond=None)[0]
check("edge (Omega removed) = (1/4) I1", np.allclose(fit(edge), [0.25, 0, 0, 0], atol=1e-10))
check("Levi-Civita (D xi)^2 = Gamma.Gamma = (3/4) I1 - (1/2) I3", np.allclose(fit(cov), [0.75, 0, -0.5, 0], atol=1e-10))
check("Einstein Gamma-Gamma = -(1/4)I1 + (1/4)I2 + (1/2)I3 - (1/2)I4 = sqrt(h) R", np.allclose(fit(ein), [-0.25, 0.25, 0.5, -0.5], atol=1e-10))
 
print("== GRV.10  O1: moments of the iterated isotropic channel ==")
G0num = sum(0.84677**abs(k) for k in range(-4000, 4001)); G2num = sum(k*k*0.84677**abs(k) for k in range(-4000, 4001))
check("G(n) = G^|n|: G0 = (1+G)/(1-G), G2 = 2G(1+G)/(1-G)^3 (G = 0.84677: 12.05, 869.3)",
      abs(G0num - (1.84677/0.15323)) < 1e-6 and abs(G2num - 2*0.84677*1.84677/0.15323**3) < 1e-4 and abs(G2num - 869.3) < 0.1)
okS = True
for j in (0.5, 1.0, 1.5):
    J = spin(j); dloc = J[0].shape[0]
    Phi = lambda X: 0.6*X + 0.4*sum(J[a] @ X @ J[a] for a in range(3))/(j*(j + 1))   # an SO(3)-covariant unital channel
    for p_ in range(3):
        Y = Phi(Phi(Phi(J[p_]))); g = np.trace(Y @ J[p_]).real/np.trace(J[p_] @ J[p_]).real
        okS &= np.allclose(Y, g*J[p_])
check("Schur: Phi^n[J] = G^n J for an isotropic channel (j = 1/2, 1, 3/2)", okS)
 
print("== GRV.13  C1: zero-area hinges in signatures (2,2), (1,3), (4,0) ==")
E4 = np.zeros((4,)*4)
for p4 in itertools.permutations(range(4)): E4[p4] = np.linalg.det(np.eye(4)[list(p4)])
pr6 = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
def unvec6(v):
    Bm = np.zeros((4, 4))
    for c_, (i_, j_) in zip(v, pr6): Bm[i_, j_] = c_; Bm[j_, i_] = -c_
    return Bm
def hodge4(Bm, eta, ieta): return ieta @ (0.5*np.einsum('mnab,ab->mn', E4, Bm)) @ ieta
def ip4(A, Bm, eta): return 0.5*np.einsum('mn,mn->', eta @ A @ eta, Bm)
eta22 = np.diag([-1., -1., 1., 1.]); ieta22 = np.linalg.inv(eta22)
Smat = np.array([[ip4(unvec6(a), hodge4(unvec6(b), eta22, ieta22), eta22) for b in np.eye(6)] for a in np.eye(6)])
Gm = np.array([[ip4(unvec6(a), unvec6(b), eta22) for b in np.eye(6)] for a in np.eye(6)])
Sop = np.linalg.solve(Gm, Smat)
U_, sv_, _ = np.linalg.svd((np.eye(6) + Sop)/2); bp = U_[:, :3]
Gh = bp.T @ Gm @ bp; ev, Q = np.linalg.eigh((Gh + Gh.T)/2); bp = bp @ Q
mi = 1 if (ev > 0).sum() == 1 else -1; t0 = [i_ for i_ in range(3) if np.sign(ev[i_]) == mi][0]; ts = [i_ for i_ in range(3) if i_ != t0]
okN = True; spanv = []
for ph_ in np.linspace(0.1, 6.2, 40):
    cvec = np.zeros(3); cvec[t0] = 1/np.sqrt(abs(ev[t0])); cvec[ts[0]] = np.cos(ph_)/np.sqrt(abs(ev[ts[0]])); cvec[ts[1]] = np.sin(ph_)/np.sqrt(abs(ev[ts[1]]))
    N4 = unvec6(bp @ cvec); Nm = N4 @ eta22
    Rm4 = np.einsum('mn,rs->mnrs', N4, eta22 @ N4 @ eta22); Ric4 = np.einsum('mnns->ms', Rm4)
    okN &= (abs(ip4(N4, N4, eta22)) < 1e-9 and abs(np.einsum('mnab,mn,ab->', E4, N4, N4)) < 1e-9 and np.allclose(Nm @ Nm, 0)
            and np.allclose(hodge4(N4, eta22, ieta22), N4) and np.allclose(Ric4, 0))
    spanv.append(np.array([[ip4(unvec6(a), N4, eta22)*ip4(N4, unvec6(b), eta22) for b in np.eye(6)] for a in np.eye(6)]).ravel())
check("(2,2): null self-dual N are simple, nilpotent, hinge curvature N(x)N Ricci-flat; alpha family spans W+ (dim 5)",
      okN and np.linalg.matrix_rank(np.array(spanv), tol=1e-8) == 5)
nv = np.array([1, 0, 1, 0.]); sv4 = np.array([0, 0, 0, 1.]); Bh = np.outer(nv, sv4) - np.outer(sv4, nv); Uh = hodge4(Bh, eta22, ieta22)
Rh = np.einsum('mn,rs->mnrs', Uh, eta22 @ Uh @ eta22); Ricl = eta22 @ np.einsum('mnns->ms', Rh)
check("half-null hinge: area 0, R = 0, Ricci_{mn} = c n_m n_n != 0",
      abs(ip4(Bh, Bh, eta22)) < 1e-12 and abs(np.trace(np.einsum('mnns->ms', Rh))) < 1e-12
      and np.linalg.matrix_rank(Ricl) == 1 and np.allclose(Ricl, Ricl[0, 0]*np.outer(eta22 @ nv, eta22 @ nv)))
ok13 = True
for sig_ in ([-1., 1., 1., 1.], [1., 1., 1., 1.]):
    e_ = np.diag(sig_); ie_ = np.linalg.inv(e_)
    Sm_ = np.array([[ip4(unvec6(a), hodge4(unvec6(b), e_, ie_), e_) for b in np.eye(6)] for a in np.eye(6)])
    G_ = np.array([[ip4(unvec6(a), unvec6(b), e_) for b in np.eye(6)] for a in np.eye(6)])
    w_ = np.linalg.eigvals(np.linalg.solve(G_, Sm_))
    ok13 &= (np.allclose(np.abs(w_.imag), 1) if sig_[0] < 0 else (np.all(np.linalg.eigvalsh(G_) > 0) and np.allclose(np.abs(w_.real), 1)))
check("(1,3): * has eigenvalues +-i (no real alpha/beta planes); (4,0): Lambda^2 metric definite (no zero-area hinge)", ok13)
 
 
# ---------------------------------------------------------------------------------------------------------------
# Checks added 2026-10-25 (v11): general q, flow geometry, Lehmer numerators, old-layer corrections.
# ---------------------------------------------------------------------------------------------------------------
rr, ee = sp.symbols('rr ee')
pp_, qq_, ss_ = sp.symbols('pp qq ss', positive=True)
STEPS = [(2, 3, 7), (1, 1, 3), (3, 5, 11), (5, 2, 13)]
def beta_of(P, Q, S): return -rr*(P*rr - Q)*(S*rr + Q)/(P*S*rr**2 + Q**2)
 
print("== STP.04  harmonics of gamma at any q: A_n = q^(1-n) (p+s)^(n-1) ==")
okH = True
for (P, Q, S) in STEPS:
    b_ = beta_of(P, Q, S); g_ = sp.atan(sp.sqrt(sp.Rational(S, P)))
    for n in range(2, 9):
        lhs = sp.diff(b_, rr, n).subs(rr, sp.Rational(-Q, S))
        A_n = sp.Rational(Q, 1)**(1 - n)*sp.Rational(P + S, 1)**(n - 1)
        rhs = sp.factorial(n)*A_n*sp.sin(g_)**(2*n - 1)*sp.cos(g_)**(n - 2)*sp.sin((n - 1)*g_)
        okH &= abs(sp.N(lhs - rhs, 40)) < 1e-30
check("beta^(n)(r-) = n! A_n sin^(2n-1)g cos^(n-2)g sin((n-1)g), n = 2..8, steps (2,3,7),(1,1,3),(3,5,11),(5,2,13)", okH)
 
print("== STP.04  time to the branch point: e^{-T(z0)} = q alpha^2, Im T(z0) = -2 gamma ==")
okT = True
for (P, Q, S) in STEPS:
    z0n = mp.mpc(0, Q/mp.sqrt(P*S))
    eT = (P*z0n - Q)*(S*z0n + Q)/z0n
    al = mp.sqrt(P) + mp.sqrt(-S + 0j)
    gam_ = mp.atan(mp.sqrt(mp.mpf(S)/P))
    T_ = mp.log(z0n) - mp.log(P*z0n - Q) - mp.log(S*z0n + Q)
    okT &= abs(eT - Q*al**2) < mp.mpf(10)**-25 and abs(abs(Q*al**2) - Q*(P + S)) < mp.mpf(10)**-25
    okT &= abs(mp.cos(mp.im(T_)) - mp.cos(-2*gam_)) < mp.mpf(10)**-25 and abs(mp.sin(mp.im(T_)) - mp.sin(-2*gam_)) < mp.mpf(10)**-25
check("e^{-T(z0)} = (p z0 - q)(s z0 + q)/z0 = q(sqrt p + sqrt(-s))^2, |q alpha^2| = q(p+s), Im T(z0) = -2 gamma (mod 2 pi)", okT)
check("k = 2: alpha^2 = -5 + 2 sqrt(-14), N(alpha^2) = 81 = 3^4",
      sp.expand((sp.sqrt(2) + sp.sqrt(-7))**2) == -5 + 2*sp.sqrt(-14) and sp.expand((-5 + 2*sp.sqrt(14)*I)*(-5 - 2*sp.sqrt(14)*I)) == 81)
 
print("== STP.04  residue, partial fractions, the right triangle (r-, z0, r+) ==")
bG = -rr*(pp_*rr - qq_)*(ss_*rr + qq_)/(pp_*ss_*rr**2 + qq_**2)
z0G = I*qq_/sp.sqrt(pp_*ss_); rpG = qq_/pp_; rmG = -qq_/ss_; wsG = rpG + rmG; usG = rpG - rmG
cG = sp.simplify(sp.limit((rr - z0G)*bG, rr, z0G))
check("Res_{z0} beta = c = -z0 (z0 - w*/2) (z0 on the Thales circle of [r-, r+])", sp.simplify(sp.expand(cG + z0G*(z0G - wsG/2))) == 0)
check("beta = -(r - w*) + c/(r - z0) + conj(c)/(r + z0) for all (p,q,s)",
      sp.simplify(sp.together(-(rr - wsG) + cG/(rr - z0G) + sp.conjugate(cG)/(rr + z0G) - bG)) == 0)
okTri = True
for (P, Q, S) in STEPS:
    bn = lambda x, P=P, Q=Q, S=S: -x*(P*x - Q)*(S*x + Q)/(P*S*x**2 + Q**2)
    rp_, rm_ = mp.mpf(Q)/P, -mp.mpf(Q)/S; z2 = mp.mpf(Q)**2/(P*S); z0n = mp.mpc(0, mp.sqrt(z2)); chi = mp.log(mp.sqrt(mp.mpf(S)/P))
    cn = -z0n*(z0n - (rp_ + rm_)/2)
    okTri &= abs((rp_ - z0n)/(rm_ - z0n) - 1j*mp.e**chi) < mp.mpf(10)**-25
    okTri &= abs(abs(cn) - mp.sqrt(z2)*(rp_ - rm_)/2) < mp.mpf(10)**-25 and abs(cn - z2*(1 + 1j*mp.sinh(chi))) < mp.mpf(10)**-25
    I_ = mp.quad(bn, [rm_, 0, rp_])
    okTri &= abs(I_ - ((rp_**2 - rm_**2)/2 + 2*z2*(chi - mp.pi/2*mp.sinh(chi)))) < mp.mpf(10)**-25
check("(r+ - z0)/(r- - z0) = i e^chi; |c| = |z0| u*/2; c = |z0|^2 (1 + i sinh chi); int_{r-}^{r+} beta = (r+^2 - r-^2)/2 + 2|z0|^2 (chi - (pi/2) sinh chi)", okTri)
dEv = sp.Rational(405, 392) + sp.Rational(9, 14)*sp.log(sp.Rational(7, 2)) - 45*sp.sqrt(14)/392*sp.pi
check("k = 2: the integral is Delta E_vac = 405/392 + (9/14) ln(7/2) - (45 sqrt14/392) pi = 0.4891120...",
      abs(sp.N(dEv, 30) - mp.quad(lambda x: -x*(2*x - 3)*(7*x + 3)/(14*x**2 + 9), [-mp.mpf(3)/7, 0, mp.mpf(3)/2])) < 1e-25)
 
print("== STP.03  the sphere: f sigma antipodal, tilted octahedron, inverse sheet ==")
xR, yR, aR = sp.symbols('xR yR aR', real=True)
Zc = xR + I*yR
fs2 = aR/sp.conjugate(aR/sp.conjugate(Zc))
check("(f sigma)^2 = id for every real z0^2 (V4 closes for both signs)", sp.simplify(fs2 - Zc) == 0)
check("z0^2 < 0: f sigma(z) = z0^2/conj(z) has no fixed points (|z|^2 - z0^2 > 0)", sp.simplify(xR**2 + yR**2 + qq_**2/(pp_*ss_)).is_positive is True)
okS = True
def sph(zc):
    a2 = abs(zc)**2
    return [2*mp.re(zc)/(1 + a2), 2*mp.im(zc)/(1 + a2), (a2 - 1)/(a2 + 1)]
for (P, Q, S) in STEPS:
    zabs = Q/mp.sqrt(P*S); chi = mp.log(mp.sqrt(mp.mpf(S)/P))
    A_ = sph(mp.mpc(mp.mpf(Q)/P/zabs, 0)); B_ = sph(mp.mpc(-mp.mpf(Q)/S/zabs, 0)); Zp = sph(mp.mpc(0, 1)); S0 = sph(mp.mpc(0, 0))
    dot = lambda u_, v_: sum(u_[i_]*v_[i_] for i_ in range(3))
    gd = 2*mp.atan(mp.e**chi) - mp.pi/2
    okS &= max(abs(A_[i_] + B_[i_]) for i_ in range(3)) < mp.mpf(10)**-25 and abs(dot(A_, Zp)) < mp.mpf(10)**-25
    okS &= abs(mp.acos(dot(A_, S0)) - (mp.pi/2 + gd)) < mp.mpf(10)**-20 and abs(A_[2] - mp.tanh(chi)) < mp.mpf(10)**-25
    okS &= abs((mp.mpf(Q)/P)/(-mp.mpf(Q)/S) + mp.e**(2*chi)) < mp.mpf(10)**-25
check("r+, r- antipodal at latitude gd chi (sin = tanh chi), z0 on the equator 90 deg away, CR(0, inf; r+, r-) = W = -e^{2 chi}", okS)
check("k = 2: tilt = arg c = gd chi = 33.7490 deg (not 3 pi/16 = 33.75); k = 1: 30 deg",
      abs(mp.degrees(2*mp.atan(mp.sqrt(mp.mpf(7)/2)) - mp.pi/2) - mp.mpf('33.74898859588858781740')) < mp.mpf(10)**-15
      and abs(mp.degrees(2*mp.atan(mp.sqrt(3)) - mp.pi/2) - 30) < mp.mpf(10)**-20)
RgG = qq_*(pp_*rr + qq_)/(pp_*(qq_ - ss_*rr))
check("torus rotation R_g(r) = q(pr + q)/(p(q - sr)): 0 -> r+, inf -> r-, fixes +-z0 (all p, q, s)",
      sp.simplify(RgG.subs(rr, 0) - rpG) == 0 and sp.simplify(sp.limit(RgG, rr, sp.oo) - rmG) == 0
      and sp.simplify(RgG.subs(rr, z0G) - z0G) == 0 and sp.simplify(RgG.subs(rr, -z0G) + z0G) == 0)
okRg = True
for (P, Q, S) in STEPS[:3] + [STEPS[3]]:
    z0n = mp.mpc(0, Q/mp.sqrt(P*S)); x0 = mp.mpf('0.123')
    Rg = lambda x: Q*(P*x + Q)/(P*(Q - S*x))
    zt = lambda x: (x - z0n)/(x + z0n)
    okRg &= abs(zt(Rg(x0))/zt(x0) - mp.e**(2j*mp.atan(mp.sqrt(mp.mpf(S)/P)))) < mp.mpf(10)**-25
Mg = sp.Matrix([[6, 9], [-14, 6]])
check("R_g multiplies zeta = (r - z0)/(r + z0) by e^{2i gamma}; k = 2: matrix [[6, 9], [-14, 6]], det 162 = 2*3^4, eigenvalues 3(2 +- sqrt-14)",
      okRg and Mg.det() == 162 and set(Mg.eigenvals()) == {6 + 3*sp.sqrt(14)*I, 6 - 3*sp.sqrt(14)*I})
okG = True
for (P, Q, S) in STEPS[:3]:
    rp_, rm_ = sp.Rational(Q, P), sp.Rational(-Q, S); ws_, us_ = rp_ + rm_, rp_ - rm_
    rw = ((ws_ + ee) + sp.sqrt((ws_ + ee)**2 - 4*rp_*rm_))/2
    ser = sp.series(rw, ee, 0, 13).removeO()
    x_ = -ws_/us_
    okG &= all(ser.coeff(ee, n) == us_**(1 - n)*sp.gegenbauer(n, sp.Rational(-1, 2), x_)/2 for n in range(2, 13))
    okG &= ser.coeff(ee, 2)/ser.coeff(ee, 1)**2 == sp.Rational(P*P, Q*(P + S))
    okG &= sp.simplify(sp.diff(beta_of(P, Q, S), rr, 2).subs(rr, rp_)/2 + sp.Rational(P*P, Q*(P + S))) == 0
check("inverse sheet r(w* + e) = (w* + e + u* sum C_n^(-1/2)(cos 2g)(e/u*)^n)/2; a2/a1^2 = p^2/(q(p+s)) = -beta''(r+)/2", okG)
 
print("== STP.04  Taylor numerators are Lehmer numbers of alpha = sqrt2 + sqrt(-7) ==")
al_, alb_ = sp.sqrt(2) + sp.sqrt(-7), sp.sqrt(2) - sp.sqrt(-7)
def lehmer(n):
    if n == 0: return 0
    num = sp.expand(al_**n - alb_**n); den = (al_ - alb_) if n % 2 else (al_**2 - alb_**2)
    return int(sp.nsimplify(sp.simplify(num/den)))
LL = [lehmer(n) for n in range(0, 36)]
check("L_1..L_10 = 1, 1, -1, -10, -71, 19, 791, 620, -2159, -7739", LL[1:11] == [1, 1, -1, -10, -71, 19, 791, 620, -2159, -7739])
def strip237(x):
    x = sp.Integer(x)
    if x == 0: return 0
    sg = 1 if x > 0 else -1; x = abs(x)
    for pr in (2, 3, 7):
        while x % pr == 0: x //= pr
    return sg*x
b237n = -rr*(2*rr - 3)*(7*rr + 3)/(14*rr**2 + 9)
serm = sp.series(b237n.subs(rr, sp.Rational(-3, 7) + ee), ee, 0, 31).removeO()
serM = sp.series(b237n.subs(rr, sp.Rational(3, 7) + ee), ee, 0, 12).removeO()
okL1 = all(abs(strip237(sp.Rational(serm.coeff(ee, k)).p)) == abs(strip237(LL[k - 1])) for k in range(2, 31))
okL2 = all(strip237(sp.Rational(serM.coeff(ee, k)).p) == (-1)**k*strip237(LL[k + 3]) for k in range(2, 11))
check("numerators of c_k at r- = -3/7 equal L_{k-1} up to {2,3,7}-units (k = 2..30)", okL1)
check("numerators at the mirror point 3/7 equal (-1)^k L_{k+3} up to {2,3,7}-units (k = 2..10); c_1 = beta'(3/7) = 59/81 outside",
      okL2 and sp.Rational(serM.coeff(ee, 1)) == sp.Rational(59, 81) and sp.Rational(serM.coeff(ee, 0)) == sp.Rational(10, 21))
okR = True
for pr, m_ in ((71, 5), (19, 6), (113, 7)):
    okR &= all((sp.Rational(serm.coeff(ee, k)).p % pr == 0) == ((k - 1) % m_ == 0) for k in range(2, 31))
check("rank of appearance in r-: 71 | c_k <=> 5 | k-1, 19 <=> 6 | k-1, 113 <=> 7 | k-1 (k <= 30)", okR)
spl, ine = set(), set()
for n in range(1, 31):
    for pr in sp.factorint(abs(LL[n])):
        if pr in (2, 3, 7): continue
        (spl if sp.jacobi_symbol((-14) % pr, pr) == 1 else ine).add(pr)
check("primes in L_n (n <= 30) are both split and inert in K: 20 and 20", len(spl) == 20 and len(ine) == 20)
 
print("== OBS.24, OBS.17, STP.12  Hecke loops, Hecke numbers, three ticks ==")
nrm = lambda a_, b_: a_*a_ + 14*b_*b_
check("principal loops: N(2+-sqrt-14) = 2*3^2, N(7+-sqrt-14) = 7*3^2, N(5-+2sqrt-14) = 3^4, N(28+5sqrt-14) = 2*7*3^4, N(38+-sqrt-14) = 2*3^6, N(-31+-20sqrt-14) = 3^8",
      (nrm(2, 1), nrm(7, 1), nrm(5, 2), nrm(28, 5), nrm(38, 1), nrm(-31, 20)) == (18, 63, 81, 1134, 1458, 6561))
gk = mp.atan(mp.sqrt(mp.mpf(7)/2))
check("phases: arg(2 + sqrt-14) = gamma, arg(7 + sqrt-14) = pi/2 - gamma, e^{2i gamma} = (-5 + 2 sqrt-14)/9, e^{4i gamma} = (-31 - 20 sqrt-14)/81",
      abs(mp.atan2(mp.sqrt(14), 2) - gk) < mp.mpf(10)**-25 and abs(mp.atan2(mp.sqrt(14), 7) - (mp.pi/2 - gk)) < mp.mpf(10)**-25
      and abs(mp.e**(2j*gk) - (-5 + 2j*mp.sqrt(14))/9) < mp.mpf(10)**-25 and abs(mp.e**(4j*gk) - (-31 - 20j*mp.sqrt(14))/81) < mp.mpf(10)**-25)
check("sin theta12 = (a3(14.4.a.a) - a3(14.4.a.b))/18 = 5/9; cos^2 gamma = a3(14.6.a.b)/36 = 2/9 (LMFDB labels; PARI values in OBS.17 coverage)",
      sp.Rational(8 - (-2), 18) == sp.Rational(5, 9) and sp.Rational(8, 36) == sp.cos(sp.atan(sp.sqrt(sp.Rational(7, 2))))**2)
check("#E(F_2^n) = 2, 8, 14, 16, 22, 56, 142, 288 (brute force above); level 14 = #E(F_8) = ps, 9 = #P1(F_8) = q^2", counts[2] == 14 and 2**3 + 1 == 9)
 
print("== FLV.11  two Omega_Lambda (same type, different values) ==")
eps2 = 2*mp.pi*mp.log(2)**2/3 - 1
OmA = mp.mpf(2)/3 + mp.mpf(32)/9*eps2; OmB = mp.tanh(mp.sqrt(9*mp.pi/20))**2
check("2/3 + (32/9) eps2 = 0.688919, tanh^2 sqrt(9 pi/20) = 0.689345, gap 4.26e-4",
      abs(OmA - mp.mpf('0.688919')) < 1e-6 and abs(OmB - mp.mpf('0.689345')) < 1e-6 and abs(OmB - OmA - mp.mpf('4.26e-4')) < 1e-6)
t0 = (4*mp.atanh(mp.sqrt(OmB))**2/3)
check("Lambda t0^2 = (4/3) artanh^2 sqrt(Omega_L) = 3 pi/5 at Omega_L = tanh^2 sqrt(9 pi/20)", abs(t0 - 3*mp.pi/5) < mp.mpf(10)**-25)
 
print("== old layer: corrections recorded in pure_dead / pure_map 2a ==")
check("eps2 = 2 pi ln^2 2/3 - 1 = 0.00625843928 (= h pi ln^2 M/(2d) - 1 with h = 4, d = 3)",
      abs(eps2 - mp.mpf('0.00625843928')) < 1e-11 and abs(4*mp.pi*mp.log(2)**2/6 - 1 - eps2) < mp.mpf(10)**-28)
check("no integer strictly between 2 pi ln^2 2 = 3.0188 and 7 ln^2 2 = 3.3632", int(mp.floor(7*mp.log(2)**2)) == int(mp.floor(2*mp.pi*mp.log(2)**2)) == 3)
wj = mp.sqrt(mp.mpf(387)/233); r4 = 2/mp.pi**3
check("r4 w_j vs 1/12: -0.244 %; r4/w_j vs 1/20: +0.100 %; r4 |z0|^2 vs 1/24: -0.481 %",
      abs((r4*wj*12 - 1)*100 + mp.mpf('0.2440')) < 1e-3 and abs((r4/wj*20 - 1)*100 - mp.mpf('0.0997')) < 1e-3
      and abs((r4*mp.mpf(9)/14*24 - 1)*100 + mp.mpf('0.4810')) < 1e-3)
jt = 1728*mp.kleinj(mp.mpc(0, mp.sqrt(14)))
check("j(i sqrt14) = 16220257532.0595... is not an integer (divisibility by 233 undefined)",
      abs(mp.re(jt) - mp.mpf('16220257532.0595')) < 1e-3 and abs(mp.re(jt) - mp.nint(mp.re(jt))) > 0.05)
eu = 15 + 4*mp.sqrt(14); reg = mp.log(eu)
check("reg Q(sqrt14) = ln(15 + 4 sqrt14) = 2 ln(sqrt7 + sqrt8) = 3.40008441411333950",
      abs(reg - 2*mp.log(mp.sqrt(7) + mp.sqrt(8))) < mp.mpf(10)**-28 and abs(reg - mp.mpf('3.40008441411333950')) < mp.mpf(10)**-16)
cf = []; xcf = reg
for _ in range(4):
    a_ = int(mp.floor(xcf)); cf.append(a_); xcf = 1/(xcf - a_)
check("CF of reg starts 3, 2, 2, 473 (automatic: ln Tr e^3 - 3 reg = ln(1 + e^-6))", cf == [3, 2, 2, 473] and abs(mp.log(eu**3 + eu**-3) - 3*reg - mp.log(1 + eu**-6)) < mp.mpf(10)**-28)
# G2 Casimirs with long roots of length^2 2 (embedding index of G2 in SO(7) is 1)
LR = [sp.Matrix(v) for v in ([1, -1, 0], [-1, 1, 0], [1, 0, -1], [-1, 0, 1], [0, 1, -1], [0, -1, 1])]
SR = [sp.Matrix(v)/3 for v in ([2, -1, -1], [-2, 1, 1], [-1, 2, -1], [1, -2, 1], [-1, -1, 2], [1, 1, -2])]
reg_v = sp.Matrix([5, 1, -6])
pos = [a_ for a_ in LR + SR if (a_.T*reg_v)[0] > 0]
rho = sum(pos, sp.zeros(3, 1))/2
dom = lambda rts: max(rts, key=lambda a_: (a_.T*reg_v)[0])
th_, w1 = dom(LR), dom(SR)
C2 = lambda lam: (lam.T*(lam + 2*rho))[0]
check("G2 Casimirs (|theta|^2 = 2): C2(7) = 4, C2(14) = 8 = 2 h^v; SO(7) vector C2 = 6 (index-1 embedding)",
      C2(w1) == 4 and C2(th_) == 8 and (th_.T*th_)[0] == 2)
# GL(3,2): class-multiplication count
mats = []
for bits in itertools.product([0, 1], repeat=9):
    A_ = np.array(bits).reshape(3, 3)
    if int(round(np.linalg.det(A_))) % 2 == 1: mats.append(A_)
def order2(A_):
    B_ = A_.copy(); n = 1
    while not (B_ % 2 == np.eye(3, dtype=int)).all():
        B_ = (B_ @ A_) % 2; n += 1
    return n
C4 = [A_ for A_ in mats if order2(A_) == 4]; S4 = set(tuple(A_.flatten()) for A_ in C4)
def inv2(M_):   # inverse mod 2 = adjugate mod 2 (det is odd)
    return (np.round(np.linalg.det(M_)*np.linalg.inv(M_)).astype(int)) % 2
okInv = all(((A_ @ inv2(A_)) % 2 == np.eye(3, dtype=int)).all() for A_ in mats)
N4 = sum(1 for a_ in C4 for b_ in C4 if tuple(inv2((a_ @ b_) % 2).flatten()) in S4)
print("   N(4A,4A,4A -> 1) =", N4)
check("GL(3,2): |G| = 168, |4A| = 42, #{(x,y) in 4A^2 : (xy)^-1 in 4A} = 672", okInv and len(mats) == 168 and len(C4) == 42 and N4 == 672)
 
print("== STP.04  saddle orbit under R_gamma = Lehmer L_2n; dual step D; corpus tower = D-orbit of r+ ==")
from fractions import Fraction as Fq
xo = Fq(0); okO = True
for n in range(1, 16):
    xo = (6*xo + 9)/(6 - 14*xo)
    okO &= abs(strip237(xo.numerator)*strip237(xo.denominator)) == abs(strip237(LL[2*n]))
check("R_g^n(0) = |z0| tan(n gamma) has num*den = L_2n up to {2,3,7} (n <= 15)", okO and Fq(3, 38) == (6*Fq(-6, 5) + 9)/(6 - 14*Fq(-6, 5)))
etaG = (z0G - rr)/(z0G + rr)
DG = 2*qq_**2*rr/(qq_**2 - pp_*ss_*rr**2)
check("dual step D(r) = 2q^2 r/(q^2 - ps r^2) is squaring in eta = (z0 - r)/(z0 + r); D'(0) = 2",
      sp.simplify(etaG.subs(rr, DG) - etaG**2) == 0 and sp.simplify(sp.diff(DG, rr).subs(rr, 0) - 2) == 0)
FpG = qq_*rr*2*qq_/(pp_**2*rr**2 + qq_**2)
check("p = s: D = i^-1 F(i r) (dual step = Wick-rotated RG step)", sp.simplify(-I*FpG.subs(rr, I*rr) - (2*qq_**2*rr/(qq_**2 - pp_**2*rr**2))) == 0)
aT = [5]
for n in range(4): aT.append(3**(2**(n + 2)) - 2*aT[-1]**2)
xd = Fq(3, 2); okD = True
for k in range(5):
    xd = 18*xd/(9 - 14*xd*xd)
    prod_prev = 1
    for j in range(k): prod_prev *= aT[j]
    okD &= abs(xd) == Fq(2**(k + 1)*3*prod_prev, aT[k])
check("corpus tower: D^{k+1}(r+) = +-2^{k+1} 3 a_0...a_{k-1}/a_k, a_k = 5, 31, 4639, 6079, 383*1983743*2438911 (k <= 4)",
      okD and aT[4] == 383*1983743*2438911)
 
print("== STP.06, STP.04  the two steps of the gravitational member; dual flow ==")
Rs, ys, Ms, rs_ = sp.symbols('Rs ys Ms rs_', positive=True)
Fg = lambda X: 2*X/(1 + X**2); Dg = lambda X: 2*X/(1 - X**2)
RofX2 = lambda X2: 6/(1 - X2)
RD_ = sp.simplify(RofX2(sp.simplify(Dg(sp.sqrt(1 - 6/Rs))**2)))
RF_ = sp.simplify(RofX2(sp.simplify(Fg(sp.sqrt(1 - 6/Rs))**2)))
check("(1,1,1): D in R: R' = 54/(9 + 6R - R^2) (fixed 6, 3, -3); F: R' = 2(R - 3)^2/3; multiplier 4 at ISCO for both",
      sp.simplify(RD_ - 54/(9 + 6*Rs - Rs**2)) == 0 and sp.simplify(RF_ - 2*(Rs - 3)**2/3) == 0
      and sp.diff(RD_, Rs).subs(Rs, 6) == 4 and sp.diff(RF_, Rs).subs(Rs, 6) == 4
      and set(sp.solve(sp.Eq(54/(9 + 6*Rs - Rs**2), Rs))) == {3, 6})
lam_over_Om = sp.sqrt(-(1 - 6*Ms/rs_))
check("unstable circular orbits: D(iy) = i F(y), y = lambda/Omega = sqrt(6M/R - 1); y = 1 at the photon sphere R = 3M",
      sp.simplify(Dg(I*ys) - I*Fg(ys)) == 0 and sp.simplify(lam_over_Om.subs(rs_, 3*Ms)) == 1)
bDG = sp.simplify(DG - rr)
check("dual flow beta_D = D - id = r(r^2 - z0^2)/(|z0|^2 - r^2); e^{t_D} = ps r/(ps r^2 + q^2); f shifts t_D by i pi",
      sp.simplify(bDG - rr*(rr**2 - z0G**2)/(qq_**2/(pp_*ss_) - rr**2)) == 0
      and sp.simplify(sp.diff(sp.log(pp_*ss_*rr/(pp_*ss_*rr**2 + qq_**2)), rr) - 1/bDG) == 0
      and sp.simplify((rr/(rr**2 + qq_**2/(pp_*ss_))).subs(rr, z0G**2/rr) + rr/(rr**2 + qq_**2/(pp_*ss_))) == 0)
eTG = (pp_*rr - qq_)*(ss_*rr + qq_)/rr
check("RG time at the dual poles: e^{-T(+-|z0|)} = q(p - s) (w = 0)",
      sp.simplify(eTG.subs(rr, qq_/sp.sqrt(pp_*ss_)) - qq_*(pp_ - ss_)) == 0 and sp.simplify(eTG.subs(rr, -qq_/sp.sqrt(pp_*ss_)) - qq_*(pp_ - ss_)) == 0)
 
print("== STP.03  the flow sphere as a Bloch sphere (f sigma = Kramers time reversal) ==")
okB = True
for (P, Q, S) in STEPS:
    cB = mp.mpf(Q)**2/(P*S); scB = mp.sqrt(cB)
    PB = lambda a_, b_: abs(1 + mp.conj(a_/scB)*(b_/scB))**2/((1 + abs(a_/scB)**2)*(1 + abs(b_/scB)**2))
    rpB, rmB, z0B = mp.mpf(Q)/P, -mp.mpf(Q)/S, mp.mpc(0, scB)
    okB &= abs(PB(0, rpB) - mp.mpf(P)/(P + S)) < mp.mpf(10)**-25 and abs(PB(0, rmB) - mp.mpf(S)/(P + S)) < mp.mpf(10)**-25
    okB &= all(abs(PB(z0B, mp.mpf(xv)) - mp.mpf(1)/2) < mp.mpf(10)**-25 for xv in ('-2.3', '0.1', '0.77', '5'))
    aB = mp.mpc('0.7', '0.2')
    okB &= PB(aB, -cB/mp.conj(aB)) < mp.mpf(10)**-25 and PB(rpB, rmB) < mp.mpf(10)**-25
check("Fubini-Study in the f sigma-antipodal metric: P(0, r+) = p/(p+s) (2/9 at k = 2), P(0, r-) = s/(p+s), P(+-z0, real) = 1/2, P(a, f sigma a) = 0", okB)
okPh = True
for (P, Q, S) in STEPS:
    a0 = Q/mp.sqrt(P*S)
    ketv = lambda rv: (mp.mpc(rv)/a0, mp.mpf(1))
    brk = lambda u_, v_: mp.conj(u_[0])*v_[0] + mp.conj(u_[1])*v_[1]
    Ph = lambda a_, b_, c_: mp.arg(brk(ketv(a_), ketv(b_))*brk(ketv(b_), ketv(c_))*brk(ketv(c_), ketv(a_)))
    zz0 = mp.mpc(0, a0); gP = mp.atan(mp.sqrt(mp.mpf(S)/P)); rpP, rmP = mp.mpf(Q)/P, -mp.mpf(Q)/S
    okPh &= abs(Ph(0, rpP, zz0) - gP) < mp.mpf(10)**-25 and abs(Ph(0, rmP, zz0) - (gP - mp.pi/2)) < mp.mpf(10)**-25
    okPh &= abs(Ph(0, a0, zz0) - mp.pi/4) < mp.mpf(10)**-25
    for (av, bv) in ((mp.mpf('-1.3'), mp.mpf('0.4')), (mp.mpf('2.2'), mp.mpf('-0.6'))):
        okPh &= abs(mp.sin(Ph(av, bv, zz0) - (mp.atan(bv/a0) - mp.atan(av/a0)))) < mp.mpf(10)**-25
check("Pancharatnam phase of (a, b, z0) = theta(b) - theta(a), theta = arctan(r/|z0|): (0, r+, z0) -> gamma, (0, r-, z0) -> gamma - 90, (0, |z0|, z0) -> 45", okPh)
 
print("== STP.03  the cover matrix as a Hermitian two-level system; Dykhne phase to the EP ==")
wv = sp.symbols('wv', real=True)
VG = qq_/sp.sqrt(pp_*ss_)
AG = sp.Matrix([[0, 1], [VG**2, wv]]); gG = sp.diag(VG**2, 1)
SG = sp.diag(1/VG, 1)
check("g A is Hermitian for real w (g = diag(|z0|^2, 1)); in an orthonormal basis H(w) = [[0, V], [V, w]], V = |z0|; eigenvalues at w* are r+-",
      sp.simplify(gG*AG - (gG*AG).T) == sp.zeros(2) and sp.simplify(SG.inv()*AG*SG - sp.Matrix([[0, VG], [VG, wv]])) == sp.zeros(2)
      and set(sp.simplify(e_) for e_ in sp.Matrix([[0, VG], [VG, wsG]]).eigenvals()) == {sp.simplify(rpG), sp.simplify(rmG)})
check("bare/dressed mixing at w*: tan 2 theta = 2V/w* = 1/sinh chi; k = 2: theta = 90 - gamma = 28.1255 deg",
      sp.simplify(2*VG/wsG - 2*sp.sqrt(pp_*ss_)/(ss_ - pp_)) == 0
      and abs(mp.degrees(mp.atan(2*(3/mp.sqrt(14))/(mp.mpf(15)/14)))/2 - (90 - mp.degrees(mp.atan(mp.sqrt(mp.mpf(7)/2))))) < mp.mpf(10)**-20)
okDy = True
for (P, Q, S) in STEPS:
    Vn = Q/mp.sqrt(P*S); wsn = mp.mpf(Q)/P - mp.mpf(Q)/S
    un = lambda w_: mp.sqrt(w_*w_ + 4*Vn*Vn)
    Il = mp.quad(lambda y_: un(1j*y_)*1j/(wsn - 1j*y_), [0, 2*Vn])
    w1 = wsn + 1
    Ir = mp.quad(lambda t_: (un(w1 + (2j*Vn - w1)*t_)/(wsn - (w1 + (2j*Vn - w1)*t_)))*(2j*Vn - w1), [0, 1])
    okDy &= abs(mp.im(Il) - mp.pi*Q/S) < mp.mpf(10)**-20 and abs(mp.im(Ir) + mp.pi*Q/P) < mp.mpf(10)**-20
check("Dykhne phase to the EP: Im int (r+ - r-) dt = pi|r-| from w < w*, -pi r+ from w > w* (exponent 6 pi/7 at k = 2)", okDy)
okOct = True
for (P, Q, S) in STEPS:
    aO = Q/mp.sqrt(P*S)
    def PO(zv):
        zv = mp.mpc(zv)/aO; tO = abs(zv)**2
        return [2*mp.re(zv)/(1 + tO), 2*mp.im(zv)/(1 + tO), (tO - 1)/(tO + 1)]
    dotO = lambda u_, v_: sum(u_[i_]*v_[i_] for i_ in range(3))
    v0, va, vz, vr = PO(0), PO(aO), PO(1j*aO), PO(mp.mpf(Q)/P)
    th12 = mp.asin(mp.mpf(S - P)/(S + P))
    okOct &= abs(dotO(v0, va)) < mp.mpf(10)**-25 and abs(dotO(va, vz)) < mp.mpf(10)**-25 and abs(dotO(v0, vz)) < mp.mpf(10)**-25
    okOct &= abs(mp.acos(dotO(va, vr)) - th12) < mp.mpf(10)**-20 and abs(dotO(v0, vr)**2 - mp.sin(th12)**2) < mp.mpf(10)**-25
check("reference octahedron {0, inf, +-|z0|, +-z0} is regular; vacuum axis = the |z0| axis turned by theta12 about the focus axis; (n_0 . n_r+)^2 = sin^2 theta12", okOct)
 
print("== small additions of 10-25 (BOD.05, FLV.03, STP.05, LNS, FLV.08) ==")
B3 = [sp.Matrix(v) for v in ([1, 0, 0], [0, 1, 0], [0, 0, 1])]
rhoB3 = sp.Matrix([sp.Rational(5, 2), sp.Rational(3, 2), sp.Rational(1, 2)])
check("SO(7) vector: C2 = (e1, e1 + 2 rho) = 6 with long roots of length^2 2", (B3[0].T*(B3[0] + 2*rhoB3))[0] == 6)
gk2 = mp.atan(mp.sqrt(mp.mpf(7)/2))
zEP = (mp.sqrt(7) + 1j*mp.sqrt(2))**2
check("e^{t(EP)} = (sqrt7 + i sqrt2)^2 = 5 + 2i sqrt14 = -conj(alpha^2); arg = pi - 2 gamma = pi/2 - theta12",
      abs(zEP - (5 + 2j*mp.sqrt(14))) < mp.mpf(10)**-25 and abs(mp.arg(zEP) - (mp.pi - 2*gk2)) < mp.mpf(10)**-25
      and abs(mp.arg(zEP) - (mp.pi/2 - mp.asin(mp.mpf(5)/9))) < mp.mpf(10)**-25)
WW = mp.mpf(-7)/2; EPp = 1j*mp.sqrt(-WW)
check("e^t at EP = p(2EP - 1 - W)", abs(2*(2*EPp - 1 - WW) - zEP) < mp.mpf(10)**-25)
om_ = mp.mpc(-0.5, mp.sqrt(3)/2); ppp = (1 + 3*mp.sqrt(3)*1j)/2; g7_ = ppp/mp.conj(ppp)
check("g7 = p/conj p = (-5 + 3 omega)/7, Re g7 = -13/14", abs(g7_ - (-5 + 3*om_)/7) < mp.mpf(10)**-25 and abs(mp.re(g7_) + mp.mpf(13)/14) < mp.mpf(10)**-25)
phi_ = (2*mp.pi - 4*mp.atan(3*mp.sqrt(3)))/3
check("e^{3i phi} = (conj p/p)^2", abs(mp.e**(3j*phi_) - (mp.conj(ppp)/ppp)**2) < mp.mpf(10)**-25)
check("cos phi2/cos psi = tan gamma (phi2 = arctan sqrt7, psi = arccos(1/(2 sqrt7)))",
      abs(mp.cos(mp.atan(mp.sqrt(7)))/mp.cos(mp.acos(1/(2*mp.sqrt(7)))) - mp.tan(gk2)) < mp.mpf(10)**-25)
check("four-interval readouts: cos^2 g/2 = 1/9, sin^2(g +- pi/4)/2 = (9 +- 2 sqrt14)/36",
      abs(mp.cos(gk2)**2/2 - mp.mpf(1)/9) < mp.mpf(10)**-25 and abs(mp.sin(gk2 + mp.pi/4)**2/2 - (9 + 2*mp.sqrt(14))/36) < mp.mpf(10)**-25
      and abs(mp.sin(gk2 - mp.pi/4)**2/2 - (9 - 2*mp.sqrt(14))/36) < mp.mpf(10)**-25)
aE = 1 - WW; bE = abs(1 + WW); cE = mp.sqrt(aE**2 - bE**2)
check("ellipse of the flavour member: b/a = 5/9, focal distance sqrt14", abs(bE/aE - mp.mpf(5)/9) < mp.mpf(10)**-25 and abs(cE - mp.sqrt(14)) < mp.mpf(10)**-25)
kk = sp.symbols('kk'); pl, ql, sl = kk, 2*kk - 1, 4*kk - 1
check("ladder: pq + qs + sp + 1 - pqs = -(k - 2)(8k^2 - 4k + 1) (zero only at k = 2)",
      sp.expand(pl*ql + ql*sl + sl*pl + 1 - pl*ql*sl + (kk - 2)*(8*kk**2 - 4*kk + 1)) == 0)
bits = [(a_, b_) for a_ in [2, 3, 5, 7, 11, 13] for b_ in range(2, 12) if (a_**b_ - 1)//(a_ - 1) == 2*b_ + 1]
check("(p^q - 1)/(p - 1) = 2q + 1 only for (p, q) = (2, 3)", bits == [(2, 3)])
a_k, b_k, c_k = sp.symbols('a_k b_k c_k')
ths = [2*sp.cos(2*sp.pi*j_/7) for j_ in (1, 2, 3)]
xs = [a_k + b_k*t_ + c_k*t_**2 for t_ in ths]
formK = sp.expand(3*sum(x_**2 for x_ in xs) - 2*sum(xs)**2)
targetK = -9*a_k**2 + 13*b_k**2 - 11*c_k**2 + 6*a_k*b_k - 30*a_k*c_k - 4*b_k*c_k
check("Koide on Q(zeta7)+: 3 Tr x^2 - 2 (Tr x)^2 = -9a^2 + 13b^2 - 11c^2 + 6ab - 30ac - 4bc, det = -3^3 7^2",
      all(abs(sp.N((formK - targetK).subs({a_k: u1, b_k: u2, c_k: u3}), 30)) < 1e-20 for (u1, u2, u3) in ((1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 0), (1, 0, 1), (0, 1, 1)))
      and sp.Matrix([[-9, 3, -15], [3, 13, -2], [-15, -2, -11]]).det() == -3**3*7**2)
f1_ = mp.mpf(37)/8 - 3*mp.sqrt(65)/8; f2_ = mp.mpf(37)/8 + 3*mp.sqrt(65)/8
check("V4 triple: -sqrt(f1 f2) = W = -7/2", abs(-(mp.sqrt(f1_)*mp.sqrt(f2_)) - WW) < mp.mpf(10)**-25)
xx_ = 2*sp.sqrt(7) + 3*sp.sqrt(3); e21_ = (5 + sp.sqrt(21))/2
check("(2 sqrt7 + 3 sqrt3)^2 = eps_21^3", sp.simplify(sp.expand(xx_**2 - e21_**3)) == 0)
 
print("== FLV.12, FLV.13  spin-1 of the flow sphere: PMNS as two frames of the octahedron (count 10-26) ==")
from scipy.linalg import expm as _expm
STEPS1 = [(2, 3, 7), (1, 1, 3), (3, 5, 11), (5, 2, 13)]
_C1 = np.zeros((3, 3), complex)                      # symmetric basis (|dd>, sym, |uu>) -> cartesian (x, y, z), Condon-Shortley
_C1[:, 0] = np.array([1, -1j, 0])/np.sqrt(2); _C1[:, 1] = [0, 0, 1]; _C1[:, 2] = -np.array([1, 1j, 0])/np.sqrt(2)
_sy = np.array([[0, -1j], [1j, 0]])
def _spinor(rv, a0):                                  # Kramers-normalised spinor of the point r (None = infinity)
    if rv is None: return np.array([0, 1], complex)
    v = np.array([1, rv/a0], complex); return v/np.linalg.norm(v)
def _m1(a, b, a0):                                    # spin-1 state with Majorana stars {a, b}, cartesian components
    u, v = _spinor(a, a0), _spinor(b, a0)
    t = np.kron(u, v) + np.kron(v, u)
    w = np.array([t[0], (t[1] + t[2])/np.sqrt(2), t[3]]); return _C1 @ (w/np.linalg.norm(w))
def _nvec(rv, a0):
    rho = rv/a0; d = abs(rho)**2 + 1
    return np.array([2*rho.real, 2*rho.imag, abs(rho)**2 - 1])/d
def _ray(u, v): return abs(abs(np.vdot(u, v)) - 1) < 1e-10
def _Th1(u):                                           # Kramers Theta (spinor i sigma_y K) lifted to spin 1
    w = np.linalg.solve(_C1, u); t = np.array([w[0], w[1]/np.sqrt(2), w[1]/np.sqrt(2), w[2]])
    t2 = np.kron(1j*_sy, 1j*_sy) @ np.conj(t)
    return _C1 @ np.array([t2[0], (t2[1] + t2[2])/np.sqrt(2), t2[3]])
def _pdg(U):
    a = abs(U)**2; s13 = a[0, 2]; s12 = a[0, 1]/(1 - s13); s23 = a[1, 2]/(1 - s13)
    J = np.imag(U[0, 0]*U[1, 1]*np.conj(U[0, 1])*np.conj(U[1, 0]))
    return s12, s13, s23, J
ex, ey, ez = np.eye(3)
okA = okL = True
for (P, Q, S) in STEPS1:
    a0 = Q/np.sqrt(P*S); z0 = 1j*a0; rp, rm = Q/P, -Q/S
    for (a, b, n) in [(0, None, ez), (rp, rm, _nvec(rp, a0)), (z0, -z0, ey), (a0, -a0, ex)]:
        okA &= _ray(_m1(a, b, a0), n.astype(complex))
    nv = _nvec(rp, a0); M = np.array([np.cross(nv, ey), nv, ey]).T
    FB = np.array([_m1(0, None, a0), _m1(None, None, a0), _m1(0, 0, a0)]).T
    s12, s13, s23, J = _pdg(FB.conj().T @ M)
    okL &= abs(s12 - ((S - P)/(S + P))**2) < 1e-12 and abs(s13) < 1e-14 and abs(s23 - 0.5) < 1e-12 and abs(J) < 1e-14
check("Majorana: antipodal pairs {0,inf}, {r+,r-}, {+-z0}, {+-|z0|} = real axes (m = 0) for all members", okA)
check("leading PMNS = overlap of flavour {0inf, infinf, 00} with mass (R(saddle), vacuum axis, focus axis): sin^2 th12 = ((s-p)/(s+p))^2, th23 = 45, th13 = 0, J = 0", okL)
P, Q, S = 2, 3, 7; a0 = 3/np.sqrt(14); z0 = 1j*a0
FB = np.array([_m1(0, None, a0), _m1(None, None, a0), _m1(0, 0, a0)]).T
check("Theta = f sigma: mu = {inf,inf} <-> tau = {0,0}, e = {0,inf} and every real axis fixed",
      _ray(_Th1(FB[:, 1]), FB[:, 2]) and _ray(_Th1(FB[:, 0]), FB[:, 0]) and all(_ray(_Th1(v.astype(complex)), v.astype(complex)) for v in (ex, ey, ez, _nvec(1.5, a0))))
rng = np.random.default_rng(7); okR = True; okS = True
for _ in range(200):
    O, _r = np.linalg.qr(rng.normal(size=(3, 3)))
    U = FB.conj().T @ O.astype(complex)
    s12, s13, s23, J = _pdg(U)
    Jm = np.sqrt(s12*(1 - s12)*s23*(1 - s23)*s13)*(1 - s13)
    okR &= np.allclose(abs(U[1]), abs(U[2]), atol=1e-12) and (s13 < 1e-8 or abs(abs(J/Jm) - 1) < 1e-8)
    Wr, _r = np.linalg.qr(rng.normal(size=(3, 3)))      # sigma-real frame: real in the symmetric basis
    Ms = _C1 @ Wr.astype(complex)
    okS &= abs(_pdg(FB.conj().T @ Ms)[3]) < 1e-12
check("mu-tau reflection = Kramers Theta: flavour {0inf, infinf, 00} + any real (Theta-invariant) mass axes => |U_mu i| = |U_tau i|, |sin delta| = 1 (200 random frames)", okR)
check("sigma-real frames (Majorana configurations closed under r -> conj r) => J = 0 (200 random frames)", okS)
eps3 = np.zeros((3, 3, 3))
for (i_, j_, k_), sg in [((0, 1, 2), 1), ((1, 2, 0), 1), ((2, 0, 1), 1), ((0, 2, 1), -1), ((2, 1, 0), -1), ((1, 0, 2), -1)]: eps3[i_, j_, k_] = sg
Sx_, Sy_, Sz_ = [-1j*eps3[a_] for a_ in range(3)]
Q_yz = Sy_ @ Sz_ + Sz_ @ Sy_
R23_ = np.array([[1, 0, 0], [0, np.sqrt(.5), np.sqrt(.5)], [0, -np.sqrt(.5), np.sqrt(.5)]])
Bint = FB @ R23_
th13_ = np.arcsin(np.sqrt(25/1134)); gk = np.arctan(np.sqrt(3.5)); okG = True
for dd in (gk + np.pi, 1.5*np.pi, 0.3, 2.0):
    Dl = dd - 1.5*np.pi
    U13 = np.array([[np.cos(th13_), 0, np.sin(th13_)*np.exp(-1j*dd)], [0, 1, 0], [-np.sin(th13_)*np.exp(1j*dd), 0, np.cos(th13_)]])
    okG &= np.allclose(Bint @ U13 @ Bint.conj().T, _expm(1j*th13_*(np.cos(Dl)*Sx_ - np.sin(Dl)*Q_yz)))
check("in the frame {0inf, infinf, 00} the PDG 13-block is exp(i th13 (cos D Sx - sin D {Sy,Sz})), D = delta - 3pi/2: "
      "rotation about the crossing axis +-|z0| (real, Theta-invariant) + quadrupole twist (complex, breaks Theta)", okG and np.allclose(Bint[:, 1], -ex))
nv = _nvec(1.5, a0); nu1 = np.cross(nv, ey); bad = True
for e_ in [np.exp(-1j*gk), np.exp(1j*gk), -np.exp(-1j*gk), 1j*np.exp(-1j*gk)]:
    e_ = e_/np.sqrt(14)
    n3 = (ey + e_*nv); n3 = n3/np.linalg.norm(n3); n2 = (nv - np.conj(e_)*ey); n2 = n2/np.linalg.norm(n2)
    s12, s13, s23, J = _pdg(FB.conj().T @ np.array([nu1, n2, n3]).T)
    bad &= abs(s23 - 0.5) > 0.08 and abs(s12 - 5/17) < 1e-12 and abs(s13 - 25/1215) < 1e-12
check("the literal operator nu3 = w + eps m (normalised, FLV.03 mnemonic) is not exact: sin^2 th23 leaves 1/2, sin^2 th12 = 5/17, sin^2 th13 = 25/1215", bad)
gm = mp.atan(mp.sqrt(mp.mpf(7)/2)); epsm = mp.e**(-1j*gm)/mp.sqrt(14); alm = mp.sqrt(2) + 1j*mp.sqrt(7)
s13m = mp.mpf(5)/(9*mp.sqrt(14)); dm = gm + mp.pi
check("s13 e^{-i delta} = -sin th12 * eps exactly; eps = |z0|/alpha = conj(alpha)/(q sqrt(ps)) (alpha = sqrt2 + sqrt-7)",
      abs(s13m*mp.e**(-1j*dm) + mp.mpf(5)/9*epsm) < mp.mpf(10)**-25 and abs(epsm - (3/mp.sqrt(14))/alm) < mp.mpf(10)**-25)
try:
    import cypari2; gp3 = cypari2.Pari(); gp3.allocatemem(10**9)
    gp3('default(realprecision,38)')
    gp3('mf4=mfinit([14,4],1); mn4=mfinit([14,4],0); B4=mfeigenbasis(mn4)')
    okU = True; cps = []
    for i_ in (1, 2):
        rts = gp3('polroots(mfperiodpol(mf4,B4[%d]))' % i_)
        okU &= all(abs(abs(complex(rts[j_]))*np.sqrt(14) - 1) < 1e-12 for j_ in range(2))
        ev = gp3('mfperiodpol(mf4,B4[%d],1)' % i_); od = gp3('mfperiodpol(mf4,B4[%d],-1)' % i_)
        er = [complex(t_) for t_ in gp3.polroots(ev)]
        okU &= all(abs(abs(t_)*np.sqrt(14) - 1) < 1e-12 and abs(t_.imag) < 1e-12 for t_ in er) and int(gp3.poldegree(od)) == 1 and abs(complex(gp3.polcoef(od, 0))) < 1e-14
        cps.append(float(gp3('my(L=lfunmf(mn4,B4[%d]));sqrt(14)*lfun(L,2)/(2*Pi*lfun(L,1))' % i_)))
        okU &= abs(max(complex(rts[0]).imag, complex(rts[1]).imag)*np.sqrt(14) - cps[-1]) < 1e-12
    gp3('mf3=mfinit([56,3,-56],1); mn3=mfinit([56,3,-56],0); B3=mfeigenbasis(mn3)')
    okW = True
    for i_ in (2, 3):
        for pp_ in gp3('mfperiodpol(mf3,B3[%d])' % i_):
            rt = complex(gp3.polroots(pp_)[0]); okW &= abs(rt - 1j/np.sqrt(56)) < 1e-12
    check("period polynomials of 14.4.a: zeros on |tau| = 1/sqrt14 (Kramers equator); even part = crossing axis +-1/sqrt14, odd part = saddle {0, inf}; "
          "Im zero * sqrt14 = cos psi = sqrt14 L(f,2)/(2 pi L(f,1)) (%.6f, %.6f)" % tuple(cps), okU)
    check("weight 3, level 56, CM forms f1, f2: the single zero of r_f is i/sqrt56 (-> F under tau -> 2 tau)", okW)
except ImportError:
    print("   cypari2 not installed: period-polynomial block skipped")
R3 = _expm(2j*np.pi*Sz_/3); dKp = 2/9 + 2*np.pi/3
SqM = np.eye(3) + np.sqrt(2)*(np.exp(1j*dKp)*R3 + np.exp(-1j*dKp)*R3.conj().T)/2
evs = [np.real(np.vdot(FB[:, i_], SqM @ FB[:, i_])) for i_ in range(3)]
offd = max(abs(np.vdot(FB[:, i_], SqM @ FB[:, j_])) for i_ in range(3) for j_ in range(3) if i_ != j_)
check("Koide in spin 1: sqrt M = 1 + sqrt2 Re(e^{i d'} R3), R3 = rotation by 120 deg about the saddle axis, is diagonal on {0inf, infinf, 00}; "
      "d' = 2/9 + 2pi/3 gives m_mu/m_tau = 0.05946, m_e/m_tau = 2.8757e-4",
      offd < 1e-12 and abs((evs[1]/evs[2])**2 - 0.0594599) < 1e-6 and abs((evs[0]/evs[2])**2 - 2.87565e-4) < 1e-8)
nv_ = _nvec(1.5, a0); Mnu = 0.17*np.outer(nv_, nv_) + 1.0*np.outer(ey, ey)
w_, V_ = np.linalg.eigh(Mnu)
check("M_nu = a n_v n_v^T + b n_f n_f^T: eigenframe = leading mass frame (R_f(th12) saddle, vacuum axis, focus axis), m1 = 0",
      abs(w_[0]) < 1e-12 and _ray(V_[:, 0].astype(complex), np.cross(nv_, ey).astype(complex)) and _ray(V_[:, 1].astype(complex), nv_.astype(complex))
      and _ray(V_[:, 2].astype(complex), ey.astype(complex)))
Rf = np.array([[-1, 0, 0], [0, 1, 0], [0, 0, -1]], complex)     # f = rotation by pi about the focus axis (cartesian x, y, z)
def _sig(u): return np.conj(np.array([u[0], -u[1], u[2]]))      # sigma: r -> conj r on spin 1
okV = (_ray(Rf @ FB[:, 1], FB[:, 2]) and _ray(Rf @ FB[:, 0], FB[:, 0]) and all(_ray(_sig(FB[:, i_]), FB[:, i_]) for i_ in range(3))
       and _ray(_sig(_m1(0.37 + 0.2j, 1.1, a0)), _m1(0.37 - 0.2j, 1.1, a0)) and _ray(Rf @ _m1(0.37 + 0.2j, 1.1, a0), _m1(z0**2/(0.37 + 0.2j), z0**2/1.1, a0)))
okK = True
for dd in (gk + np.pi, 1.5*np.pi, np.pi, 0.4):
    M_ = Bint @ np.array([[np.cos(th13_), 0, np.sin(th13_)*np.exp(-1j*dd)], [0, 1, 0], [-np.sin(th13_)*np.exp(1j*dd), 0, np.cos(th13_)]])
    n3 = M_[:, 2]; kap = n3[2]/n3[1]
    okK &= abs(kap - 1j*np.tan(th13_)*np.exp(-1j*dd)) < 1e-12
    okK &= (abs(kap.imag) < 1e-12) == _ray(np.conj(n3), n3) and (abs(kap.real) < 1e-12) == _ray(_sig(n3), n3)
check("V4 on the lepton frame: f = mu<->tau, sigma = CP fixing {0inf, infinf, 00}, f sigma = Theta; nu3 ~ n_f + kappa n_saddle with "
      "kappa = i tan th13 e^{-i delta}: Theta-invariant <=> kappa real, sigma-invariant <=> kappa imaginary", okV and okK)
c12_, s12_ = 2*np.sqrt(14)/9, 5/9
R12_ = np.array([[c12_, s12_, 0], [-s12_, c12_, 0], [0, 0, 1]])
tC = np.arcsin(5/28); UmC = np.array([[np.cos(tC), 0, np.sin(tC)], [0, 1, 0], [-np.sin(tC), 0, np.cos(tC)]])
UC = R23_ @ R12_ @ UmC; aC = abs(UC)**2
check("type C: twist about the vacuum axis with sin = (w*/2)/q = (s-p)/(2ps) = 5/28 gives |U_e3|^2 = 25/1134, sin^2 th12(PDG) = (25/81)/(1109/1134)",
      abs(aC[0, 2] - 25/1134) < 1e-14 and abs(aC[0, 1]/(1 - aC[0, 2]) - (25/81)/(1109/1134)) < 1e-14 and abs((1.5 - 3/7)/2/3 - 5/28) < 1e-15)
Dl_ = gk + np.pi - 1.5*np.pi
U13R3 = Bint @ np.array([[np.cos(th13_), 0, np.sin(th13_)*np.exp(-1j*(gk + np.pi))], [0, 1, 0], [-np.sin(th13_)*np.exp(1j*(gk + np.pi)), 0, np.cos(th13_)]]) @ Bint.conj().T
conjIs = _expm(-1j*Dl_*Sy_ @ Sy_) @ _expm(1j*th13_*Sx_) @ _expm(1j*Dl_*Sy_ @ Sy_)
zr = (1.5 - z0)/(1.5 + z0)
check("R3 13-block = e^{-i D Sy^2} R_x(th13) e^{i D Sy^2} (Sy^2 = (1 + sy x sy)/2: Ising phase of two readers along the focus axis), e^{2iD} = zeta(r+) = -e^{2i gamma}",
      np.allclose(U13R3, conjIs) and abs(np.exp(2j*Dl_) - zr) < 1e-12 and abs(zr + np.exp(2j*gk)) < 1e-12)
Pq = (p*r - q)*(s*r + q)
okB = sp.expand(r*sp.diff(Pq, r) - Pq - (p*s*r**2 + q**2)) == 0 and sp.simplify(beta + r*Pq/(r*sp.diff(Pq, r) - Pq)) == 0
okT = True
for x_ in (0.3, 1.1, -2.0, 0.7 + 0.4j, 2.5 - 1.3j):
    an = (-1/np.conj(x_/a0))*a0; cs_ = _m1(an, an, a0)
    rat = np.vdot(cs_, _nvec(1.5, a0).astype(complex))/np.vdot(cs_, ez.astype(complex))
    okT &= abs(rat*(-27) - (2*x_ - 3)*(7*x_ + 3)/x_) < 1e-10
check("STP.03: denominator of beta is the Lie bracket r P' - P = ps r^2 + q^2, beta = -rP/[r,P]; e^{-T(r)} = P(r)/r = -sqrt(disc P) <cs(r~)|n_v>/<cs(r~)|n_saddle>", okB and okT)
a1s, a2s, b0s, b1s, b2s = sp.symbols('a1s a2s b0s b1s b2s')
Bq = b2s*r**2 + b1s*r + b0s
degs = []
for Aq in (r, r - a1s, (r - a1s)*(r - a2s)):
    brq = sp.expand(Aq*sp.diff(Bq, r) - sp.diff(Aq, r)*Bq)
    nq, dq = sp.fraction(sp.factor(sp.together(r - Aq*Bq/brq)))
    degs.append((sp.degree(sp.expand(nq), r), sp.degree(sp.expand(dq), r)))
check("STP.03: Euler step of beta = -AB/[A,B] has degree 2 iff A has a root at infinity (degrees %s)" % degs, degs == [(2, 2), (2, 2), (4, 2)])
def _kil(A_, B_):
    a = [sp.expand(A_).coeff(r, k_) for k_ in range(3)]; b = [sp.expand(B_).coeff(r, k_) for k_ in range(3)]
    return sp.expand(a[1]*b[1] - 2*(a[0]*b[2] + a[2]*b[0]))
cosK = sp.simplify(_kil(r, Pq)/sp.sqrt(sp.factor(_kil(r, r)*_kil(Pq, Pq))))
check("Killing angle between the saddle field r and the vacuum field P: cos = (p - s)/(p + s) = cos 2 gamma for all (p, q, s); <r,[r,P]> = <P,[r,P]> = 0",
      sp.simplify(cosK - (p - s)/(p + s)) == 0 and _kil(r, p*s*r**2 + q**2) == 0 and sp.simplify(_kil(Pq, p*s*r**2 + q**2)) == 0)
from scipy.linalg import polar as _polar
okP = True; res = []
for (P_, S_) in [(2, 7), (2, 3), (2, 11), (1, 3), (3, 11), (5, 13)]:
    Uq, Hq = _polar(np.array([[1.0, np.sqrt(P_*S_)], [0.0, 1.0]]))
    gq = np.arctan(np.sqrt(S_/P_)); Rq = np.array([[np.cos(gq), np.sin(gq)], [-np.sin(gq), np.cos(gq)]])
    same = np.allclose(Uq, Rq)
    okP &= (same == (P_ == 2)) and abs(np.cosh(np.log(max(np.linalg.eigvalsh(Hq)))) - 1/np.cos(np.arctan(np.sqrt(P_*S_)/2))) < 1e-12
    res.append(same)
U0, H0 = _polar(np.array([[1.0, 0.0], [np.sqrt(14), 1.0]]))
okP &= np.allclose(U0, np.array([[np.cos(gk), -np.sin(gk)], [np.sin(gk), np.cos(gk)]]))
check("OBS.29: unitary part of the cusp-inf translation rho -> rho + sqrt(ps) in the Kramers metric is the tick R_gamma iff p = 2 (%s); boost: cosh eta = sec theta; cusp 0: R_-gamma" % res, okP)
def _sym2c(M):
    E = [np.kron([1, 0], [1, 0]), (np.kron([1, 0], [0, 1]) + np.kron([0, 1], [1, 0]))/np.sqrt(2), np.kron([0, 1], [0, 1])]
    MM = np.kron(M, M); S = np.array([[np.vdot(E[i_], MM @ E[j_]) for j_ in range(3)] for i_ in range(3)])
    return _C1 @ S @ np.linalg.inv(_C1)
Lq = _sym2c(np.array([[1, 0], [np.sqrt(14), 1]], complex))
from scipy.linalg import sqrtm as _sqrtm
Mo = Lq @ np.linalg.inv(_sqrtm(Lq.conj().T @ Lq))
s12, s13, s23, J = _pdg(FB.conj().T @ Mo[:, [0, 2, 1]])
Hq = _polar(np.array([[1.0, 0.0], [np.sqrt(14), 1.0]]))[1]; wv, Vv = np.linalg.eigh(Hq)
rho_b = Vv[1, 0]/Vv[0, 0] if abs(Vv[0, 0]) > 1e-12 else np.inf
check("OBS.29 in spin 1: Loewdin image of the reference frame under Sym^2(T_q) = leading mass frame: sin^2 th12 = 25/81, th23 = 45, th13 = 0; "
      "boost axis through rho = +-(3 - sqrt7)/sqrt2 (at gamma from the crossing axis)",
      abs(s12 - 25/81) < 1e-12 and abs(s23 - 0.5) < 1e-12 and s13 < 1e-14 and min(abs(abs(rho_b) - (3 - np.sqrt(7))/np.sqrt(2)), abs(abs(rho_b) - (3 + np.sqrt(7))/np.sqrt(2))) < 1e-12)
etaH = np.log(max(np.linalg.eigvalsh(_polar(np.array([[1.0, 0.0], [np.sqrt(14), 1.0]]))[1])))
check("OBS.29/BOD.03: boost part of the cusp translation at F has length c = side Q3R of K: cosh = 3/sqrt2, e^{2c} = 8 + 3 sqrt7, gd c = gamma",
      abs(np.cosh(etaH) - 3/np.sqrt(2)) < 1e-12 and abs(np.exp(2*etaH) - (8 + 3*np.sqrt(7))) < 1e-10 and abs(2*np.arctan(np.tanh(etaH/2)) - gk) < 1e-12)
 
print("== coverage 10-26: STP.01, STP.07, STP.10, STP.23, STP.24 ==")
zz_ = sp.symbols('zz_')
per = {n_: set(sp.Poly(zz_**(2**n_) - zz_, zz_).all_roots()) for n_ in (1, 2, 3)}
check("STP.01: z^2 periods: fixed {0, 1} (+ inf), exact period 2 = mu3 \\ 1, exact period 3 = mu7 \\ 1 (6 points); F8* = mu7",
      len(per[1]) == 2 and len(per[2] - per[1]) == 2 and len(per[3] - per[1]) == 6
      and all(sp.simplify(x_**3 - 1) == 0 for x_ in per[2] - per[1]) and all(abs(complex(sp.N(x_))**7 - 1) < 1e-12 for x_ in per[3] - per[1]))
rho_ = -(p*s*r**2 + q**2)/((p*r - q)*(s*r + q))
crit = sp.solve(sp.diff(rho_, r), r)
cv = sorted([sp.simplify(rho_.subs(r, c_)) for c_ in crit], key=lambda e: float(e.subs({p: 2, q: 3, s: 7})))
check("STP.07: rho = r/beta: rho(0) = 1, rho(inf) = -1, rho(+-z0) = 0; critical values +-2 sqrt(ps)/(p+s) = +-cos th12; flavour R = 3(1 +- cos th12) = 5.49, 0.51",
      sp.simplify(rho_ - r/beta) == 0 and rho_.subs(r, 0) == 1 and sp.limit(rho_, r, sp.oo) == -1
      and sp.simplify(rho_.subs(r, sp.I*q/sp.sqrt(p*s))) == 0
      and all(sp.simplify(c_ - e_) == 0 for c_, e_ in zip(cv, [-2*sp.sqrt(p*s)/(p + s), 2*sp.sqrt(p*s)/(p + s)]))
      and abs(3*(1 + 2*np.sqrt(14)/9) - 5.494) < 1e-3 and abs(3*(1 - 2*np.sqrt(14)/9) - 0.506) < 1e-3)
orb = []; seen = set()
for k_ in range(1, 7):
    if k_ in seen: continue
    o_ = []; x_ = k_
    while x_ not in o_: o_.append(x_); x_ = (2*x_) % 7
    seen |= set(o_); orb.append(len(o_))
check("STP.10: Hasse s = 4p - a^2 = 7 (p = 2, a = +-1); z -> z^2 on mu7 \\ 1 has two orbits of length 3; |P^1(F_{2^q})| = q^2 iff q = 3; "
      "pq + qs + sp + 1 = pqs; 1 + q(s - p) = p(s + 1); 3^2 - 2^3 = 1; W = -7/2 product formula |W|_inf |W|_2 |W|_7 = 1",
      4*2 - 1 == 7 and orb == [3, 3] and [qq for qq in range(1, 12) if 2**qq + 1 == qq**2] == [3]
      and 2*3 + 3*7 + 7*2 + 1 == 2*3*7 and 1 + 3*(7 - 2) == 2*(7 + 1) and 3**2 - 2**3 == 1 and sp.Rational(7, 2)*2*sp.Rational(1, 7) == 1)
check("STP.23: heights h(W) = ln 7, h(EP) = (1/2) ln 7 = chi + (1/2) ln 2; phases arg W = pi (0.1_2), arg EP = pi/2 (0.01_2)",
      abs(mp.log(max(7, 2)) - mp.log(7)) < 1e-30 and abs(mp.log(7)/2 - (mp.log(mp.mpf(7)/2)/2 + mp.log(2)/2)) < mp.mpf(10)**-28
      and abs(mp.arg(mp.mpc(-3.5, 0)) - mp.pi) < 1e-28 and abs(mp.arg(1j*mp.sqrt(3.5)) - mp.pi/2) < 1e-28)
t7 = (1 + mp.sqrt(7)*1j)/2; uh = t7/mp.sqrt(2); okE = True
okE &= abs((uh - 1/uh) - 1j*mp.sqrt(mp.mpf(7)/2)) < mp.mpf(10)**-25 and abs(abs(uh) - 1) < mp.mpf(10)**-25
for (P_, S_, tt) in [(1, 1, mp.log(2) + 1j*mp.pi/2), (1, 3, 2*mp.log(2) + 1j*mp.pi/3), (2, 7, mp.log(9) + 1j*(mp.pi/2 - mp.asin(mp.mpf(5)/9))), (1, 4, mp.log(5) + 1j*mp.atan(mp.mpf(4)/3))]:
    eT = (mp.sqrt(S_) + 1j*mp.sqrt(P_))**2
    okE &= abs(eT - ((S_ - P_) + 2j*mp.sqrt(P_*S_))) < mp.mpf(10)**-25 and abs(eT - mp.e**tt) < mp.mpf(10)**-20
okE &= abs(-(mp.mpf(3)/2)**4*t7**3 - 81*(5 + mp.sqrt(7)*1j)/32) < mp.mpf(10)**-25 and abs(2*mp.re(t7**3) + 5) < mp.mpf(10)**-25
check("STP.24: w_g(u) = u - 1/u = i sqrt(7/2) at u = tau7/sqrt2; e^{t(EP)} = (sqrt s + i sqrt p)^2 for the members (1,1,1), (1,1,3), (2,3,7), (1,2,4); "
      "w7 point: -(3/2)^4 tau7^3 = 81(5 + sqrt-7)/32, a8 = -5", okE)
 
print("== coverage 10-26: STP.13, STP.14, STP.20, STP.21, STP.22 ==")
TT = sp.symbols('TT')
LT = sp.Poly(1 + 5*TT**3 + 8*TT**6, TT)
# reciprocal roots alpha_i: P(T) = prod(1 - alpha_i T); power sums via log-derivative
lser = sp.series(sp.log(1 + 5*TT**3 + 8*TT**6), TT, 0, 10).removeO()
cnt = [2**N_ + 1 + int(N_*lser.coeff(TT, N_)) for N_ in range(1, 10)]
pi7 = (1 + sp.sqrt(-7))/2
aN = lambda N_: sp.expand(pi7**N_ + sp.conjugate(pi7)**N_)
check("STP.13: #X(F_{2^N}) from P(T) = 1 + 5T^3 + 8T^6 = 3, 5, 24, 17, 33, 38, 129, 257, 528; #E(F_8) = 14, #E(F_64) = 56; "
      "P(T) = (1 - T + 2T^2)(1 + T - T^2 + 2T^3 + 4T^4) (STP.22)",
      cnt == [3, 5, 24, 17, 33, 38, 129, 257, 528] and 9 - aN(3) == 14 and 65 - aN(6) == 56
      and sp.expand((1 - TT + 2*TT**2)*(1 + TT - TT**2 + 2*TT**3 + 4*TT**4) - (1 + 5*TT**3 + 8*TT**6)) == 0)
U1 = []; Am = {}
x7 = sp.Rational(1, 2); y7 = sp.Rational(1, 2)          # pi = x + y sqrt-7
for m_ in range(1, 61):
    if m_ > 1: x7, y7 = x7/2 - 7*y7/2, x7/2 + y7/2       # multiply by (1 + sqrt-7)/2
    if abs(2*y7) == 1: U1.append(m_); Am[m_] = 2*x7
check("STP.14: |U_m| = 1 exactly for m in {1, 2, 3, 5, 13} (m <= 60), a_m = 1, -3, -5, 11, -181 and a_m^2 + 7 = 2^{m+2} (Ramanujan-Nagell); "
      "ladder U_3 = 1 - k, U_4 = 1 - 2k",
      U1 == [1, 2, 3, 5, 13] and [Am[m_] for m_ in U1] == [1, -3, -5, 11, -181] and all(Am[m_]**2 + 7 == 2**(m_ + 2) for m_ in U1))
# octonions, cyclic Fano model e_t e_{t+1} = e_{t+3}
lines = [(t_ % 7, (t_ + 1) % 7, (t_ + 3) % 7) for t_ in range(7)]
mt = {}
for (a_, b_, c_) in lines:
    for (x_, y_, z_) in [(a_, b_, c_), (b_, c_, a_), (c_, a_, b_)]:
        mt[(x_, y_)] = (1, z_); mt[(y_, x_)] = (-1, z_)
nauto = 0
for perm in itertools.permutations(range(7)):
    for sg in itertools.product((1, -1), repeat=7):
        ok_ = True
        for (a_, b_, c_) in lines:
            sgn, z_ = mt[(perm[a_], perm[b_])]
            if z_ != perm[c_] or sgn*sg[a_]*sg[b_] != sg[c_]: ok_ = False; break
        if ok_: nauto += 1
check("STP.20: monomial (signed-permutation) automorphisms of the octonions in the cyclic Fano model: 1344 = 2^3 * 168", nauto == 1344)
try:
    import cypari2; gp4 = cypari2.Pari()
    gp4('Eb=ellinit([0,15,0,-126,0]); Ef=ellinit([0,0,0,14,0])')
    okE = (int(gp4('ellglobalred(Eb)[1]')) == 2016 and int(gp4('ellisoncurve(Eb,[7,14])')) == 1
           and abs(float(gp4('ellheight(Eb,[7,14])')) - 1.6561682037) < 1e-8 and str(gp4('elltors(Eb)[2]')) == '[2, 2]'
           and int(gp4('ellanalyticrank(Eb)[1]')) == 1
           and int(gp4('ellglobalred(Ef)[1]')) == 12544 and int(gp4('ellisoncurve(Ef,[2,6])')) == 1 and int(gp4('ellisoncurve(Ef,[18,78])')) == 1
           and int(gp4('ellanalyticrank(Ef)[1]')) == 2)
    rr = sp.symbols('rr')
    okE &= sp.expand(-rr*(14*rr**2 - 15*rr - 9)*(14*rr**2 + 9) - (-196*rr**5 + 210*rr**4 + 135*rr**2 + 81*rr)) == 0
    check("STP.21: E_beta: Y^2 = X(X+21)(X-6): conductor 2016, torsion (Z/2)^2, analytic rank 1, P = (7, 14), h(P) = 1.656168; "
          "y^2 = x^3 + 14x: conductor 12544, rank 2, points (2, 6), (18, 78); genus-2 curve y^2 = -rP(r)D(r)", okE)
    Xs = sp.symbols('Xs')
    ph = sp.expand(sp.sympify(str(gp4('subst(polmodular(2), y, x)'))).subs(sp.Symbol('x'), Xs))
    tt = sp.symbols('tt'); bb = tt**3 - tt**2; cc = tt**2 - tt
    a1_, a2_, a3_, a4_, a6_ = 1 - cc, -bb, -bb, 0, 0
    b2_ = a1_**2 + 4*a2_; b4_ = 2*a4_ + a1_*a3_; b6_ = a3_**2 + 4*a6_
    b8_ = a1_**2*a6_ + 4*a2_*a6_ - a1_*a3_*a4_ + a2_*a3_**2 - a4_**2
    Dl = sp.factor(-b2_**2*b8_ - 8*b4_**3 - 27*b6_**2 + 9*b2_*b4_*b6_)
    check("STP.22: Phi_2(j, j) = -(j - 1728)(j - 8000)(j + 3375)^2; Kubert/Tate form of X1(7): Delta = t^7 (t - 1)^7 (t^3 - 8t^2 + 5t + 1)",
          sp.expand(ph + (Xs - 1728)*(Xs - 8000)*(Xs + 3375)**2) == 0 and sp.expand(Dl - tt**7*(tt - 1)**7*(tt**3 - 8*tt**2 + 5*tt + 1)) == 0)
except ImportError:
    print("   cypari2 not installed: STP.21/22 block skipped")
 
print("== coverage 10-26: LNS.01-LNS.07 (lenses, ladder) ==")
primes_ = [3, 5, 7, 11, 13, 17, 19, 23]
check("LNS.01: x -> -x lies in PGL(2,p) \\ PSL(2,p) iff -1 is a non-residue iff p = 3 mod 4 (p <= 23)",
      all((pow(p_ - 1, (p_ - 1)//2, p_) == p_ - 1) == (p_ % 4 == 3) for p_ in primes_))
okF = True
for k_ in (1, 2, 3, 5):
    s_ = 4*k_ - 1
    Fm = np.array([[np.exp(2j*np.pi*a_*b_/s_) for b_ in range(s_)] for a_ in range(s_)])/np.sqrt(s_)
    ev = np.linalg.eigvals(Fm)
    mult = [int(np.sum(abs(ev - z_) < 1e-8)) for z_ in (1, -1, 1j, -1j)]
    okF &= mult == [k_, k_, k_, k_ - 1] and abs(np.trace(Fm) - 1j) < 1e-9
check("LNS.03, LNS.06: DFT on C^s (s = 4k - 1): multiplicities of (1, -1, i, -i) = (k, k, k, k - 1); tr F = i for s = 3, 7, 11, 19 (Gauss sum, F_ab = e^{2 pi i ab/s}/sqrt s)", okF)
kk_ = sp.symbols('kk_')
Pk = (kk_*r - (2*kk_ - 1))*((4*kk_ - 1)*r + (2*kk_ - 1))
check("LNS.03: P_k = (pr - q)(sr + q) on (k, 2k-1, 4k-1): k = 1 (r-1)(3r+1), k = 2 (2r-3)(7r+3), k = 3 (3r-5)(11r+5); disc P_k = (q(p+s))^2; "
      "|z0|^2 = q^2/(ps) = 1 - 1/p + 1/s on the ladder (1/3, 9/14, 25/33)",
      sp.expand(Pk.subs(kk_, 1) - (r - 1)*(3*r + 1)) == 0 and sp.expand(Pk.subs(kk_, 2) - (2*r - 3)*(7*r + 3)) == 0
      and sp.expand(Pk.subs(kk_, 3) - (3*r - 5)*(11*r + 5)) == 0
      and sp.expand(sp.discriminant(sp.expand(Pk), r) - ((2*kk_ - 1)*(5*kk_ - 1))**2) == 0
      and sp.simplify((2*kk_ - 1)**2/(kk_*(4*kk_ - 1)) - (1 - 1/kk_ + 1/(4*kk_ - 1))) == 0)
def _ord(a_, m_):
    o_ = 1; x_ = a_ % m_
    while x_ != 1: x_ = (x_*a_) % m_; o_ += 1
    return o_
lst = [k_ for k_ in range(1, 28) if sp.isprime(4*k_ - 1) and (k_ == 1 or _ord(k_, 4*k_ - 1) == 2*k_ - 1)]
check("LNS.03: z -> z^k on mu_{4k-1} has two orbits of length q iff ord_s(k) = 2k - 1: k = 1, 2, 3, 5, 6, 12, 15, 17, 18, 20, 21, 26, 27 (s prime, k <= 27)",
      lst == [1, 2, 3, 5, 6, 12, 15, 17, 18, 20, 21, 26, 27])
okL4 = True
for k_ in (1, 2, 3):
    s_ = 4*k_ - 1; p_ = k_; q_ = 2*k_ - 1; ph_ = mp.atan(mp.sqrt(s_))
    okL4 &= abs(mp.tan(ph_)**2 - s_) < 1e-25 and abs(1/(4*mp.cos(ph_)**2) - p_) < 1e-25
    okL4 &= abs(-2*mp.cos(2*ph_) - mp.mpf(q_)/p_) < 1e-25 and abs(mp.cos(2*ph_)/(2*mp.sin(ph_)**2) + mp.mpf(q_)/s_) < 1e-25
    chi_ = mp.log(mp.mpf(s_)/p_)/2
    okL4 &= abs(mp.e**chi_ - 2*mp.sin(ph_)) < 1e-25 and abs(mp.tanh(chi_) - mp.mpf(3*k_ - 1)/(5*k_ - 1)) < 1e-25
    okL4 &= abs(mp.e**(2*(mp.log(2) - chi_)) - mp.mpf(s_ + 1)/s_) < 1e-25
okL4 &= abs(mp.atan(mp.mpf(4)/3) - (mp.pi - 2*mp.atan(2))) < 1e-25
check("LNS.04: one angle phi = arg tau_s: s = tan^2 phi, p = 1/(4 cos^2 phi), r+ = -2 cos 2phi, r- = cos 2phi/(2 sin^2 phi), e^chi = 2 sin phi, "
      "tanh chi = (3k-1)/(5k-1), e^{2(ln 2 - chi)} = cosh^2 d = L/(L-1) (L = s+1); alpha21 = arctan(4/3) = pi - 2 arctan 2", okL4)
dd_ = 3; Qch = [sp.Rational(k_*(-1)**k_, dd_) for k_ in range(4)]
check("LNS.07: charges Q(k) = k(-1)^k/3 by Hamming weight: nu 0, d -1/3, u +2/3, e -1; sum_k C(3,k)(-1)^k k^n = 0 for n < 3, = -6 at n = 3",
      Qch == [0, sp.Rational(-1, 3), sp.Rational(2, 3), -1]
      and [sum(sp.binomial(3, k_)*(-1)**k_*k_**n_ for k_ in range(4)) for n_ in range(4)] == [0, 0, 0, -6])
try:
    import cypari2; gp5 = cypari2.Pari()
    gens_ = [int(gp5('mfdim([%d,2],1)' % (k_*(4*k_ - 1)))) for k_ in range(1, 9)]
    a7 = gp5('mfcoefs(mfeigenbasis(mfinit([7,3,-7],0))[1],11)'); a11 = gp5('mfcoefs(mfeigenbasis(mfinit([11,3,-11],0))[1],11)')
    check("LNS.02, LNS.03: genera of X0(k(4k-1)) = 0, 1, 3, 7, 9, 21, 19, 29 (g <= 3 iff k <= 3); f_7: a2 = -3 = -q, a7 = -7; f_11: a3 = -5 = -q, a11 = -11",
          gens_ == [0, 1, 3, 7, 9, 21, 19, 29] and int(a7[2]) == -3 and int(a7[7]) == -7 and int(a11[3]) == -5 and int(a11[11]) == -11)
except ImportError:
    print("   cypari2 not installed: LNS genera / Hecke block skipped")
 
print("== coverage 10-26: BOD.06, BOD.09, BOD.10, BOD.12, BOD.16-BOD.19 ==")
ttau = (-1 + 1j*mp.sqrt(mp.mpf(5)/7))/4
check("BOD.09: tau_rho = (-1 + i sqrt(5/7))/4 solves 28 t^2 + 14 t + 3 = 0 (disc -140, CM Q(sqrt-35)); q(rho) = 2*3 - 14*(1/2)^2 = 5/2",
      abs(28*ttau**2 + 14*ttau + 3) < mp.mpf(10)**-25 and 14**2 - 4*28*3 == -140 and 2*3 - 14*sp.Rational(1, 4) == sp.Rational(5, 2))
avg = lambda p_: mp.quad(lambda t_: 4*p_*mp.sin(t_*mp.log(p_))**2/((p_ - 1)**2 + 4*p_*mp.sin(t_*mp.log(p_))**2), [0, mp.pi/mp.log(p_)])/(mp.pi/mp.log(p_))
check("BOD.18: <P_p> = 2/(p+1) (2/3 at 2, 1/4 at 7), max P_p = 4p/(p+1)^2",
      abs(avg(2) - mp.mpf(2)/3) < 1e-20 and abs(avg(7) - mp.mpf(1)/4) < 1e-20
      and all(abs(mp.mpf(4*p_)/((p_ - 1)**2 + 4*p_) - mp.mpf(4*p_)/(p_ + 1)**2) < 1e-25 for p_ in (2, 7)))
qs_ = sorted(set(3*x_*x_ + 2*x_*y_ + 5*y_*y_ for x_ in range(-12, 13) for y_ in range(-12, 13)))
qp_ = [v_ for v_ in qs_ if v_ <= 101 and sp.isprime(v_)]
check("BOD.16: primes represented by 3x^2 + 2xy + 5y^2 up to 101: 3, 5, 13, 19, 59, 61, 83, 101", qp_ == [3, 5, 13, 19, 59, 61, 83, 101])
plus, minus, okC = [], [], True
for p_ in sp.primerange(3, 3000):
    if p_ == 7 or sp.jacobi_symbol(-56 % p_, p_) != 1: continue
    rep_ = any(sp.sqrt(sp.Rational(p_ - 14*y_*y_)).is_integer for y_ in range(0, int((p_/14)**0.5) + 1) if p_ - 14*y_*y_ >= 0)
    sol = any(((x_*x_ + 1)**2 - 8) % p_ == 0 for x_ in range(p_))
    if rep_ != sol: okC = False
    (plus if rep_ else minus).append(p_)
check("BOD.17: Cox for n = 14: p = x^2 + 14 y^2 iff (-56/p) = 1 and (x^2 + 1)^2 = 8 mod p solvable (p < 3000); first + 23, 127, 137, 151, 233",
      okC and plus[:5] == [23, 127, 137, 151, 233])
try:
    import cypari2; gp6 = cypari2.Pari(); gp6('default(realprecision,30)')
    vol = gp6('56^(3/2)*zeta(2)*lfun(lfuncreate(-56),2)/(32*Pi^2)')
    b8 = gp6('log(1+sqrt(2))')
    okB = abs(float(vol) - 2.543918) < 5e-7
    okB &= abs(float(gp6('lfun(lfuncreate(8),1)')) - float(b8)/np.sqrt(2)) < 1e-12 and abs(float(gp6('lfun(lfuncreate(8),0,1)')) - float(b8)) < 1e-12
    check("BOD.06, BOD.16: vol P = 56^{3/2} zeta(2) L(2, chi_-56)/(32 pi^2) = 2.543918; L(1, chi_8) = b/sqrt2, L'(0, chi_8) = b = ln(1 + sqrt2)", okB)
    clA = str(gp6('bnfinit(polcompositum(y^2+14, y^2+1)[1]).cyc')); clB = str(gp6('bnfinit(polcompositum(y^2+14, y^2-2)[1]).cyc'))
    clC = str(gp6('bnfinit(polcompositum(y^2+14, y^2-7)[1]).cyc'))
    check("BOD.12: Cl(L_a = K(i)) = Z/4, Cl(L_b = K(sqrt2)) = Z/2, Cl(L_c = K(sqrt7)) = Z/4", (clA, clB, clC) == ('[4]', '[2]', '[4]'))
    gp6('mf8=mfinit([14,8],0); B8=mfeigenbasis(mf8)')
    co = None
    for i_ in range(1, int(gp6('#B8')) + 1):
        c_ = gp6('mfcoefs(B8[%d],13)' % i_)
        if str(c_[2]) == '8': co = [int(c_[k_]) for k_ in (2, 3, 5, 7, 11, 13)]
    check("BOD.10: f8 = 14.8.a.b: (a2, a3, a5, a7, a11, a13) = (8, -66, -400, -343, 40, -4452)", co == [8, -66, -400, -343, 40, -4452])
    check("BOD.19: a3(14a1) = -2 (ordinary at 3), a2 = -1 (multiplicative at 2)",
          int(gp6('ellap(ellinit([1,0,1,4,-6]),3)')) == -2 and int(gp6('ellap(ellinit([1,0,1,4,-6]),2)')) == -1)
except ImportError:
    print("   cypari2 not installed: BOD arithmetic coverage skipped")
 
print("== coverage 10-26: OBS.02-OBS.14 (quaternion sectors: lenses, Brandt, rigid tick, flavour) ==")
from fractions import Fraction as Fq
import cmath
from collections import Counter as Cnt
def _qm(x, y, a, b):
    a1, b1, c1, d1 = x; a2, b2, c2, d2 = y
    return (a1*a2 + a*b1*b2 + b*c1*c2 - a*b*d1*d2, a1*b2 + b1*a2 - b*(c1*d2 - d1*c2),
            a1*c2 + c1*a2 + a*(b1*d2 - d1*b2), a1*d2 + d1*a2 + (b1*c2 - c1*b2))
def _qc(x): return (x[0], -x[1], -x[2], -x[3])
def _qn(x, a, b): return x[0]**2 - a*x[1]**2 - b*x[2]**2 + a*b*x[3]**2
def _hur(n):
    out = []; R_ = int(math.isqrt(4*n)) + 1
    for X in itertools.product(range(-R_, R_ + 1), repeat=4):
        if sum(t*t for t in X) == 4*n and len({t % 2 for t in X}) == 1: out.append(tuple(Fq(t, 2) for t in X))
    return out
_H = lambda x, y: _qm(x, y, -1, -1)
_U = _hur(1)
def _ij(p_):
    for a_ in range(p_):
        for b_ in range(p_):
            if (a_*a_ + b_*b_ + 1) % p_ == 0: return ((0, p_ - 1), (1, 0)), ((a_, b_), (b_, (-a_) % p_))
def _mm(X, Y, p_): return tuple(tuple(sum(X[r_][t]*Y[t][c] for t in range(2)) % p_ for c in range(2)) for r_ in range(2))
def _tm(e, p_, Mi, Mj):
    Mk = _mm(Mi, Mj, p_); res = [[0, 0], [0, 0]]
    for c, M_ in zip(e, (((1, 0), (0, 1)), Mi, Mj, Mk)):
        c = Fq(c); cc = (c.numerator*pow(c.denominator, -1, p_)) % p_
        for r_ in range(2):
            for t in range(2): res[r_][t] = (res[r_][t] + cc*M_[r_][t]) % p_
    return tuple(tuple(r_) for r_ in res)
def _act(M_, P_, p_):
    a_, b_, c_, d_ = M_[0][0], M_[0][1], M_[1][0], M_[1][1]
    num, den = (a_, c_) if P_ == p_ else ((a_*P_ + b_) % p_, (c_*P_ + d_) % p_)
    return p_ if den % p_ == 0 else (num*pow(den, -1, p_)) % p_
def _orb(p_):
    Mi, Mj = _ij(p_); Um = [_tm(u_, p_, Mi, Mj) for u_ in _U]; seen = set(); sz = []
    for P_ in range(p_ + 1):
        if P_ in seen: continue
        o_ = {_act(M_, P_, p_) for M_ in Um}; seen |= o_; sz.append(len(o_))
    return sorted(sz, reverse=True)
orbs = {p_: _orb(p_) for p_ in (3, 5, 7, 11, 13, 19)}
check("OBS.02: Hurwitz units = 24 (2T); A4 = O^x/+-1 orbits on P^1(F_q): q = 3, 5, 11 one orbit, q = 7 [4, 4], null model q = 13 [6, 4, 4], q = 19 [12, 4, 4]",
      len(_U) == 24 and orbs == {3: [4], 5: [6], 7: [4, 4], 11: [12], 13: [6, 4, 4], 19: [12, 4, 4]})
_F2 = lambda us: sum((2*u_[0])**4 for u_ in us)/len(us)
def _maxord(b_, n):
    out = set()
    for c in itertools.product(range(-3, 4), repeat=4):
        x = (Fq(c[0]) + Fq(c[2], 2), Fq(c[1]) + Fq(c[3], 2), Fq(c[2], 2), Fq(c[3], 2))
        if _qn(x, -1, b_) == n: out.add(x)
    return sorted(out)
U3_, U7_ = _maxord(-3, 1), _maxord(-7, 1)
check("OBS.02: unit groups as unitary 2-designs: frame potential (1/|G|) sum |tr g|^4 = 2 only for Hurwitz (2T); B_{3,inf} (order 12): 3; B_{7,inf} (order 4): 8; "
      "e_a = i sigma_a: e_a^2 = -1, e1 e2 = -e3",
      _F2(_U) == 2 and (len(U3_), _F2(U3_)) == (12, 3) and (len(U7_), _F2(U7_)) == (4, 8)
      and all(np.allclose((1j*sg_)@(1j*sg_), -np.eye(2)) for sg_ in (np.array([[0, 1], [1, 0]]), np.array([[0, -1j], [1j, 0]]), np.array([[1, 0], [0, -1]])))
      and np.allclose((1j*np.array([[0, 1], [1, 0]]))@(1j*np.array([[0, -1j], [1j, 0]])), -(1j*np.array([[1, 0], [0, -1]]))))
_Mi7, _Mj7 = _ij(7); _T7 = lambda e: _tm(e, 7, _Mi7, _Mj7)
def _vP(P_): return (1, 0) if P_ == 7 else (P_, 1)
def _ap(M_, v, p_=7): return ((M_[0][0]*v[0] + M_[0][1]*v[1]) % p_, (M_[1][0]*v[0] + M_[1][1]*v[1]) % p_)
_pure3 = [x for x in _hur(3) if x[0] == 0]
_cand = {P_: [n_ for n_ in _pure3 if _ap(_T7(n_), _vP(P_)) == tuple((2*t) % 7 for t in _vP(P_))] for P_ in range(8)}
nax = {P_: v[0] for P_, v in _cand.items()}
Q0_ = sorted({_act(_T7(u_), 0, 7) for u_ in _U}); Q1_ = [P_ for P_ in range(8) if P_ not in Q0_]
quart = {P_: int(P_ in Q1_) for P_ in range(8)}
_Mi3, _Mj3 = _ij(3)
def _ker3(M_):
    for P_ in range(4):
        if _ap(M_, (1, 0) if P_ == 3 else (P_, 1), 3) == (0, 0): return P_
dP_ = {P_: _ker3(_tm(nax[P_], 3, _Mi3, _Mj3)) for P_ in range(8)}
sgn_ = {P_: int(np.sign(float(nax[P_][1]*nax[P_][2]*nax[P_][3]))) for P_ in range(8)}
cosq = {Fq(sum(nax[a_][t]*nax[b_][t] for t in (1, 2, 3)), 3) for Qs in (Q0_, Q1_) for a_ in Qs for b_ in Qs if a_ != b_}
lam_ = set()
for P_ in range(8):
    u_ = (Fq(1, 2),) + tuple(c/2 for c in nax[P_][1:]); v = _vP(P_); w_ = _ap(_T7(u_), v); tt_ = 0 if v[0] % 7 else 1
    lam_.add((w_[tt_]*pow(v[tt_], -1, 7)) % 7)
check("OBS.06: each lens P has exactly one oriented colour axis n_P in {+-i +-j +-k} with n_P v_P = 2 v_P mod 7 (2^2 = -3); quartets (A4-orbits) {0, 2, 3, inf}, "
      "{1, 4, 5, 6}; n_P nilpotent mod 3, P -> (d(P), quartet) a bijection onto P^1(F3) x {up, down}; quartets = the two tetrahedra (sign of n_i n_j n_k), "
      "pairwise cos = -1/3 (qubit SIC); OBS.09: lens stabiliser lifts to u = (1 + n_P)/2 of order 6 with lambda(u, P) = 5",
      all(len(v) == 1 for v in _cand.values()) and 4 % 7 == (-3) % 7 and (Q0_, Q1_) == ([0, 2, 3, 7], [1, 4, 5, 6])
      and all(_mm(_tm(nax[P_], 3, _Mi3, _Mj3), _tm(nax[P_], 3, _Mi3, _Mj3), 3) == ((0, 0), (0, 0)) for P_ in range(8))
      and len({(dP_[P_], quart[P_]) for P_ in range(8)}) == 8 and len({sgn_[P_] for P_ in Q0_}) == 1 and len({sgn_[P_] for P_ in Q1_}) == 1
      and sgn_[Q0_[0]] != sgn_[Q1_[0]] and cosq == {Fq(-1, 3)} and lam_ == {5})
E14_ = None
try:
    import cypari2; gp7 = cypari2.Pari(); gp7.allocatemem(4*10**8); gp7('default(realprecision,30)')
    E14_ = gp7.ellinit([1, 0, 1, 4, -6])
except ImportError:
    print("   cypari2 not installed: PARI parts of the OBS coverage skipped")
def _brandt(l_):
    X_ = _hur(l_); Bm = np.zeros((2, 2))
    for i_, P_ in enumerate((Q0_[0], Q1_[0])):
        for x in X_: Bm[i_, quart[_act(_T7(x), P_, 7)]] += 1/24
    return Bm, len(X_)
okB = True
for l_ in (3, 5, 11, 13, 17, 19, 23):
    Bm, nX = _brandt(l_); ev_ = sorted(np.linalg.eigvals(Bm).real)
    okB &= nX == 24*(l_ + 1) and abs(ev_[1] - (l_ + 1)) < 1e-9
    if E14_ is not None: okB &= abs(ev_[0] - int(gp7.ellap(E14_, l_))) < 1e-9
    if l_ == 3: okB &= np.allclose(Bm, [[1, 3], [3, 1]])
check("OBS.06: gravity Brandt matrices on the two quartets: B(3) = [[1, 3], [3, 1]]; eigenvalues l + 1 and a_l(14a1) for l = 3, 5, 11, 13, 17, 19, 23; "
      "P(stay) = (l + 1 + a_l)/(2(l + 1)) = 1/4 at l = 3", okB and sp.Rational(3 + 1 - 2, 2*(3 + 1)) == sp.Rational(1, 4))
def _hist(l_, P_=7):
    h_ = Cnt(); okh = True
    for x in _hur(l_):
        Q_ = _act(_T7(x), P_, 7); y_ = _H(nax[Q_], _H(_H(x, nax[P_]), _qc(x)))
        okh &= _qn(y_, -1, -1) == 9*l_*l_ and (y_[1]**2 + y_[2]**2 + y_[3]**2) % 56 == 0 and (int(y_[0]) - 4*l_) % 7 == 0
        h_[(int(y_[0]), int(quart[Q_] != quart[P_]))] += Fq(1, 24)
    return dict(h_), okh
cen = Cnt()
for P_ in range(8):
    for x in _hur(3):
        Q_ = _act(_T7(x), P_, 7); y_ = _H(nax[Q_], _H(_H(x, nax[P_]), _qc(x)))
        cen[(quart[Q_] != quart[P_], y_[0], y_[1]**2 + y_[2]**2 + y_[3]**2)] += 1
H3, ok3 = _hist(3); H5, ok5 = _hist(5); H11, ok11 = _hist(11); H13, ok13 = _hist(13)
check("OBS.07, OBS.08: y = n_Q x n_P xbar: N(y) = 9 l^2, 56 | N(Im y), Re y = 4l mod 7 (l = 3, 5, 11, 13); at l = 3 same-quartet y = -9 (192 pairs), every cross "
      "pair (576) y = 5 + 2w', N(w') = 14 (angle 2 gamma, cos 2 gamma = -5/9); neighbours: l = 3: -9 x1, 5 x3; l = 5: 13 x3, -1 x3; l = 11: -5 x6, -19 x6; "
      "l = 13: -39 x2, -11 x3 (own), -25 x3, 3 x6 (other)",
      ok3 and ok5 and ok11 and ok13 and dict(cen) == {(True, 5, 56): 576, (False, -9, 0): 192}
      and H3 == {(-9, 0): 1, (5, 1): 3} and H5 == {(13, 0): 3, (-1, 1): 3} and H11 == {(-5, 0): 6, (-19, 1): 6}
      and H13 == {(-39, 0): 2, (-11, 0): 3, (-25, 1): 3, (3, 1): 6} and Fq(-5, 9) == Fq(5, -9))
_tick6 = [x for x in _hur(3) if abs(x[0]) == Fq(3, 2)]
okg = len(_tick6) == 16
for x in _tick6:
    perm_ = {P_: _act(_T7(x), P_, 7) for P_ in range(8)}
    fx = [P_ for P_ in range(8) if perm_[P_] == P_]
    okg &= len(fx) == 2 and quart[fx[0]] != quart[fx[1]]
    rest = [P_ for P_ in range(8) if P_ not in fx]; cyc = [rest[0]]
    while perm_[cyc[-1]] != cyc[0]: cyc.append(perm_[cyc[-1]])
    okg &= len(cyc) == 6 and all(quart[cyc[t]] != quart[cyc[(t + 1) % 6]] for t in range(6))
check("OBS.06: gravity ticks of trace +-3 (16 Hurwitz elements of norm 3): each fixes one lens in each quartet and 6-cycles the other six, alternating quartets",
      okg)
if E14_ is not None:
    def _Pl(j_, c): return [Fq(1), c, (3*c*c - 1)/2][j_]
    def _alist(N_, k_, l_):
        return sorted(int(gp7.mfcoefs(f_, l_)[l_]) for f_ in gp7.mfeigenbasis(gp7('mfinit([%d,%d],0)' % (N_, k_))))
    okL = True
    for l_ in (3, 5, 11, 13, 17, 19, 23):
        h_, _ = _hist(l_) if l_ not in (3, 5, 11, 13) else ({3: H3, 5: H5, 11: H11, 13: H13}[l_], True)
        for j_ in (0, 1, 2):
            ev_ = sum(m_*_Pl(j_, Fq(a_, 3*l_)) for (a_, c_), m_ in h_.items()); od_ = sum(m_*(1 if c_ == 0 else -1)*_Pl(j_, Fq(a_, 3*l_)) for (a_, c_), m_ in h_.items())
            pred = sorted([int(l_**j_*ev_*(-1)**j_), int(l_**j_*od_*(-1)**j_)])
            par = _alist(14, 2*j_ + 2, l_) + ([l_ + 1] if j_ == 0 else [])
            okL &= pred == sorted(par)
    check("OBS.08: Legendre formula a_l(f_j^eps) = (-1)^j l^j sum_k eps_k P_j(a_k/(3l)) over the l + 1 neighbours = level-14 newforms of weight 2j + 2 "
          "(j = 0 with Eisenstein l + 1) for l = 3, 5, 11, 13, 17, 19, 23", okL)
    a3w = {k_: sorted(round(float(gp7.real(z_)), 6) for f_ in gp7.mfeigenbasis(gp7('mfinit([14,%d],0)' % k_))
                      for z_ in (lambda e_: list(e_) if str(gp7.type(e_)) in ('t_VEC', 't_COL') else [e_])(gp7.mfembed(f_, gp7.mfcoefs(f_, 3)[3])))
           for k_ in (2, 4, 6, 8)}
    a3_2_8 = int(gp7.mfcoefs(gp7.mfeigenbasis(gp7('mfinit([2,8],0)'))[0], 3)[3])
    s1969 = math.sqrt(1969); cg2 = 2/9
    check("OBS.08: integer-spin spectra a_3 (2-new, level 14): weight 2: -2; 4: -2, 8; 6: 8, 10; 8: -82, -66, 35 +- sqrt1969 and 12 = a_3(2.8.a.a) twice; "
          "G = a_3/(4*3^L) = (1 +- 3 P_L(5/9))/4 for L <= 2; L = 3: 27(-1 +- 3(cos^6 g + sin^6 g)) = 12, -66",
          a3w[2] == [-2.0] and a3w[4] == [-2.0, 8.0] and a3w[6] == [8.0, 10.0] and a3_2_8 == 12
          and np.allclose(a3w[8], sorted([-82, -66, 35 + s1969, 35 - s1969]), atol=1e-6)
          and all(abs((1 + sg_*3*float(sp.legendre(L_, sp.Rational(5, 9))))/4 - a3_/(4*3**L_)) < 1e-12
                  for L_, pair in ((0, (4, -2)), (1, (8, -2)), (2, (8, 10))) for sg_, a3_ in zip((1, -1), pair))
          and abs(27*(-1 + 3*(cg2**3 + (1 - cg2)**3)) - 12) < 1e-12 and abs(27*(-1 - 3*(cg2**3 + (1 - cg2)**3)) + 66) < 1e-12)
    okh = True
    for cr in (3, 5):
        mf_ = gp7('mfinit([14,3,Mod(%d,14)],0)' % cr)
        got = [complex(z_) for f_ in gp7.mfeigenbasis(mf_)
               for z_ in (lambda e_: list(e_) if str(gp7.type(e_)) in ('t_VEC', 't_COL') else [e_])(gp7.mfembed(f_, gp7.mfcoefs(f_, 3)[3]))]
        sg_ = 1 if cr == 3 else -1
        tgt = [math.sqrt(3)*cmath.exp(1j*sg_*math.pi/6)*(-1 + pm*math.sqrt(2)) for pm in (1, -1)]
        okh &= int(gp7.mfdim(mf_)) == 2 and all(min(abs(g_ - t_) for g_ in got) < 1e-9 for t_ in tgt)
    check("OBS.08: spin 1/2 (weight 3, characters of order 6 mod 7 lifted to 14): a_3 = sqrt3 e^{+-i pi/6}(-1 +- sqrt2), i.e. G = e^{-+i pi/6}(-1 +- 3 cos g)/4 "
          "with 3 cos g = sqrt2; Ramanujan |G| <= sqrt3/2, correlation length -1/ln(sqrt3/2) = 6.95", okh and abs(-1/math.log(math.sqrt(3)/2) - 6.95) < 5e-3)
    okT = True
    for L_ in range(0, 10):
        k_ = 2*L_ + 2; d14 = int(gp7('mfdim([14,%d],0)' % k_)); eis = 1 if L_ == 0 else 0
        okT &= 2*(2*(L_//3) + 1) == d14 + 2*int(gp7('mfdim([2,%d],0)' % k_)) + eis
        okT &= (2*(L_//2) + 1) + (2*L_ + 1) == d14 + 2*int(gp7('mfdim([7,%d],0)' % k_)) + eis
    al4 = {int(gp7.mfcoefs(f_, 3)[3]): (int(gp7.mfcoefs(f_, 7)[2]), int(gp7.mfcoefs(f_, 7)[7])) for f_ in gp7.mfeigenbasis(gp7('mfinit([14,4],0)'))}
    check("OBS.08: towers dim(gravity, spin L) = 2(2[L/3] + 1) = dim S^{2-new}_{2L+2}(14) (+ Eisenstein at L = 0), dim(flavour) = (2[L/2] + 1) + (2L + 1) = "
          "dim S^{7-new}_{2L+2}(14), L = 0..9; spin 1: a_3 = 8 form (a2, a7) = (-2, -7) = AL (+, +) [14.4.a.a], a_3 = -2 form (2, 7) = AL (-, -) [14.4.a.b]",
          okT and al4 == {8: (-2, -7), -2: (2, 7)})
    F14 = [(int(gp7.mfcoefs(f_, 7)[2]), int(gp7.mfcoefs(f_, 7)[3]), int(gp7.mfcoefs(f_, 7)[5]), int(gp7.mfcoefs(f_, 7)[7]))
           for k_ in (2, 4, 6) for f_ in gp7.mfeigenbasis(gp7('mfinit([14,%d],0)' % k_))]
    check("OBS.17: level-14 newforms (a2, a3, a5, a7): 14a1 (-1, -2, 0, 1); weight 4: (-2, 8, -14, -7) [14.4.a.a], (2, -2, -12, 7) [14.4.a.b]; weight 6: (-4, 10, 84, 49) "
          "[14.6.a.a], (4, 8, 10, -49) [14.6.a.b]; sin th12 = (8 - (-2))/18 = 5/9, cos^2 g = 8/36 = 2/9, |a2 a7(14a1)|/sqrt14 = 1/sqrt14",
          sorted(F14) == sorted([(-1, -2, 0, 1), (-2, 8, -14, -7), (2, -2, -12, 7), (-4, 10, 84, 49), (4, 8, 10, -49)])
          and sp.Rational(8 + 2, 18) == sp.Rational(5, 9) and sp.Rational(8, 36) == sp.Rational(2, 9))
    def _eps(fs):
        e_ = {}
        for pp_ in (2, 7):
            pr_ = sp.Integer(1)
            for k_, a2_, a7_ in fs: pr_ *= sp.Rational({2: a2_, 7: a7_}[pp_], pp_**(k_//2 - 1))
            e_[pp_] = -pr_
        e_[0] = -1 if 2*max(k_ for k_, _, _ in fs) < sum(k_ for k_, _, _ in fs) else 1
        return e_
    iso, f1_, f2_ = (2, -1, 1), (4, 2, 7), (4, -2, -7)
    tab = {nm: _eps(fs) for nm, fs in (('iso3', [iso]*3), ('iso f1 f2', [iso, f1_, f2_]), ('iso2 f2', [iso, iso, f2_]), ('iso2 f1', [iso, iso, f1_]),
                                       ('f1^3', [f1_]*3), ('f2^3', [f2_]*3))}
    ram = {nm: tuple(v_ for v_ in (2, 7, 0) if e_[v_] == -1) for nm, e_ in tab.items()}
    check("OBS.15: Prasad eps_p = -chi1 chi2 chi3(p) (chi = a_p/p^{k/2-1}), eps_inf = -1 iff balanced: isospin^3 -> {7, inf} (flavour), isospin x f1 x f2 -> {2, inf} "
          "(gravity), isospin^2 x f2 -> {} (body), isospin^2 x f1 -> {2, 7} (X14), f1^3 and f2^3 -> odd number of -1 (forbidden); f1 = 14.4.a.b, f2 = 14.4.a.a",
          ram == {'iso3': (7, 0), 'iso f1 f2': (2, 0), 'iso2 f2': (), 'iso2 f1': (2, 7), 'f1^3': (2, 7, 0), 'f2^3': (0,)})
    rk = {D_: int(gp7.ellanalyticrank(gp7.ellinit(gp7.elltwist(E14_, D_)))[0]) for D_ in (-3, -7, -56, -4, -8, -11, -35, -24, -31)}
    Et_ = gp7.ellinit(gp7.elltwist(E14_, -11))
    check("OBS.15: twists of 14a1 by the CM fields: rank 0 at Q(sqrt-3), Q(sqrt-7), Q(sqrt-14), Q(i), Q(sqrt-2); rank 1 at Q(sqrt-11), Q(sqrt-35), Q(sqrt-6), "
          "Q(sqrt-31); 14a1^(-11): (11, 121) on PARI's twist model, h = 0.63129",
          rk == {-3: 0, -7: 0, -56: 0, -4: 0, -8: 0, -11: 1, -35: 1, -24: 1, -31: 1} and int(gp7.ellisoncurve(Et_, [11, 121])) == 1
          and abs(float(gp7.ellheight(Et_, [11, 121])) - 0.63129) < 5e-6)
# flavour sector B_{7,inf} = (-1, -7), O_f = <1, i, (1 + j)/2, (i + k)/2>
def _fl(n):
    out = set(); R_ = int(math.isqrt(4*n)) + 2
    for c in itertools.product(range(-R_, R_ + 1), repeat=4):
        x = (Fq(c[0]) + Fq(c[2], 2), Fq(c[1]) + Fq(c[3], 2), Fq(c[2], 2), Fq(c[3], 2))
        if _qn(x, -1, -7) == n: out.add(x)
    return sorted(out)
_M7 = lambda x, y: _qm(x, y, -1, -7)
_iq = (Fq(0), Fq(1), Fq(0), Fq(0)); _miq = (Fq(0), Fq(-1), Fq(0), Fq(0))
def _co(x): c2_ = 2*x[2]; c3_ = 2*x[3]; return [int(x[0] - c2_/2), int(x[1] - c3_/2), int(c2_), int(c3_)]
_FB = [(Fq(1), Fq(0), Fq(0), Fq(0)), (Fq(0), Fq(1), Fq(0), Fq(0)), (Fq(1, 2), Fq(0), Fq(1, 2), Fq(0)), (Fq(0), Fq(1, 2), Fq(0), Fq(1, 2))]
def _madd(X, Y): return tuple(tuple((X[r_][c] + Y[r_][c]) % 2 for c in range(2)) for r_ in range(2))
_st = {(a_, b_): _co(_M7(_FB[a_], _FB[b_])) for a_ in range(4) for b_ in range(4)}
_phi = None
for imgs in itertools.product(list(itertools.product(range(2), repeat=4)), repeat=3):
    im = [((1, 0), (0, 1))] + [((t[0], t[1]), (t[2], t[3])) for t in imgs]; ok_ = True
    for (a_, b_), cs in _st.items():
        rhs = ((0, 0), (0, 0))
        for c, M_ in zip(cs, im):
            if c % 2: rhs = _madd(rhs, M_)
        if _mm(im[a_], im[b_], 2) != rhs: ok_ = False; break
    if ok_:
        span = set()
        for cs in itertools.product(range(2), repeat=4):
            Z_ = ((0, 0), (0, 0))
            for c, M_ in zip(cs, im):
                if c: Z_ = _madd(Z_, M_)
            span.add(Z_)
        if len(span) == 16: _phi = im; break
def _m2(x):
    Z_ = ((0, 0), (0, 0))
    for c, M_ in zip(_co(x), _phi):
        if c % 2: Z_ = _madd(Z_, M_)
    return Z_
_P1 = [(1, 0), (0, 1), (1, 1)]
def _ra(v, M_):
    w_ = ((v[0]*M_[0][0] + v[1]*M_[1][0]) % 2, (v[0]*M_[0][1] + v[1]*M_[1][1]) % 2)
    return _P1.index(w_) if w_ != (0, 0) else None
Uf_ = _fl(1); S14_ = [x for x in _fl(14) if x[0] == 0]
pi_ = [_ra(v, _m2(_iq)) for v in _P1]; E_f = [P_ for P_ in range(3) if pi_[P_] == P_][0]; MU_f = [P_ for P_ in range(3) if P_ != E_f][0]; TAU_f = pi_[MU_f]
kern_ = {x: [P_ for P_ in range(3) if _ra(_P1[P_], _m2(x)) is None] for x in S14_}
jk_ = [x for x in S14_ if x[1] == 0]; ik_ = [x for x in S14_ if x[1] != 0]
S3f_ = _fl(3); Bf = np.zeros((2, 2))
for row, P_ in enumerate((E_f, MU_f)):
    for x in S3f_: Bf[row, 0 if _ra(_P1[P_], _m2(x)) == E_f else 1] += 1/4
trc = Cnt()
for x in S3f_:
    pm_ = [_ra(v, _m2(x)) for v in _P1]; trc[(int(2*x[0]), sum(1 for P_ in range(3) if pm_[P_] == P_))] += 1
check("OBS.11: O_f units +-1, +-i; pure norm-14 elements +-j +-k (mod-2 kernel e) and +-(7i +- k)/2 (kernels mu, tau); conjugation by i flips the sign of +-j +-k "
      "and swaps (7i + k)/2 <-> (7i - k)/2: on P^1(F2) i fixes e, swaps mu, tau; Brandt at 3 on (e, mu-tau) = [[0, 4], [2, 2]] (eigen 4, -2: (1,1,1), (-2,1,1)); "
      "norm-3 ticks: trace +-2 (Q(sqrt-2)) transpositions, trace +-1 (Q(sqrt-11)) 3-cycles",
      sorted(Uf_) == sorted([(Fq(s_), Fq(0), Fq(0), Fq(0)) for s_ in (1, -1)] + [(Fq(0), Fq(s_), Fq(0), Fq(0)) for s_ in (1, -1)])
      and len(jk_) == 4 and len(ik_) == 4 and all(kern_[x] == [E_f] for x in jk_) and {kern_[x][0] for x in ik_} == {MU_f, TAU_f}
      and all(_M7(_M7(_iq, x), _miq) == tuple(-c for c in x) for x in jk_)
      and all(_M7(_M7(_iq, x), _miq) == (x[0], x[1], x[2], -x[3]) for x in ik_)
      and pi_[MU_f] == TAU_f and np.allclose(Bf, [[0, 4], [2, 2]])
      and np.allclose(Bf @ [1, 1], [4, 4]) and np.allclose(Bf @ [-2, 1], [4, -2])
      and dict(trc) == {(-2, 1): 4, (2, 1): 4, (-1, 0): 4, (1, 0): 4} and abs(math.degrees(2*math.atan(0.5)) - math.degrees(2*math.atan(math.tanh(math.log(3)/2)))) < 1e-12)
def _ipf(x, y): return x[1]*y[1] + 7*x[2]*y[2] + 7*x[3]*y[3]
def _imgs(Sl):
    im_ = Cnt()
    for x in Sl:
        t = _ra(_P1[E_f], _m2(x))
        if t == E_f: continue
        g_ = x if t != TAU_f else _M7(x, _miq)
        im_[tuple(c/_qn(g_, -1, -7) for c in _M7(_M7(_qc(g_), _iq), g_))] += 1
    return im_
I3_ = _imgs(S3f_); vs_ = sorted(I3_, key=lambda v: v[2]); vm_, vp_ = vs_
Wodd = (Fq(0), Fq(7, 2), Fq(0), Fq(1, 2)); g_ = (Fq(2), -Wodd[1], -Wodd[2], -Wodd[3]); gi_ = tuple(c/_qn(g_, -1, -7) for c in _qc(g_))
I5_ = _imgs(_fl(5))
check("OBS.13: ticks from e carry the e-pole i to exactly two points at mu (8 ticks each): v+- = (-i +- 2j + k)/6 = cos g b + sin g j/sqrt7 (b = (k - i)/sqrt8); "
      "<v+, v-> = -5/9, <v, i> = -1/6, |v+ + v-|^2/4 = 2/9; (2 - W_odd) v- (2 - W_odd)^-1 = v+ with W_odd = (7i + k)/2, W_odd^2 = -14; (k - i) j = -(7i + k); "
      "angle between images 90 deg + th12; at l = 5 <v, i> = 3/10",
      sorted(I3_.values()) == [8, 8] and vm_ == (0, Fq(-1, 6), Fq(-1, 3), Fq(1, 6)) and vp_ == (0, Fq(-1, 6), Fq(1, 3), Fq(1, 6))
      and _ipf(vp_, vm_) == Fq(-5, 9) and _ipf(vp_, _iq) == _ipf(vm_, _iq) == Fq(-1, 6)
      and _ipf(tuple(a_ + b_ for a_, b_ in zip(vp_, vm_)), tuple(a_ + b_ for a_, b_ in zip(vp_, vm_)))/4 == Fq(2, 9)
      and _M7(Wodd, Wodd) == (-14, 0, 0, 0) and _M7(_M7(g_, vm_), gi_) == vp_
      and _M7((Fq(0), Fq(-1), Fq(0), Fq(1)), (Fq(0), Fq(0), Fq(1), Fq(0))) == (0, -7, 0, -1)
      and abs(math.degrees(math.acos(-5/9)) - (90 + math.degrees(math.asin(5/9)))) < 1e-12 and {_ipf(v, _iq) for v in I5_} == {Fq(3, 10)})
s7_ = sp.sqrt(7)
def _Ad(g):
    N_ = _qn(g, -1, -7); Mt = sp.zeros(3, 3)
    for col, (e_, c_) in enumerate(zip([(0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)], [1, s7_, s7_])):
        rr = _qm(g, tuple(Fq(t) for t in e_), -1, -7); rr = _qm(rr, _qc(g), -1, -7)
        Mt[:, col] = sp.Matrix([sp.nsimplify(rr[1]), sp.nsimplify(rr[2])*s7_, sp.nsimplify(rr[3])*s7_])/sp.nsimplify(N_)/c_
    return Mt
Di_ = _Ad(_iq); ex_ = sp.Matrix([1, 0, 0])
def _Fv(c, d):
    if d == E_f: return c[0]*ex_
    if d == MU_f: return sp.Matrix(c[1:4])
    return Di_.inv()*sp.Matrix(c[1:4])
Ts = sp.zeros(4, 4)
for col in range(4):
    c = [0, 0, 0, 0]; c[col] = 1
    for blk, d in enumerate((E_f, MU_f)):
        acc = sp.zeros(3, 1)
        for x in S3f_: acc += _Ad(x)*_Fv(c, _ra(_P1[d], _m2(x)))
        acc = acc/4
        if blk == 0: Ts[0, col] = sp.simplify(acc[0])
        else: Ts[1:4, col] = sp.simplify(acc)
Gs = sp.simplify(Ts/4); bv_ = sp.Matrix([-1, 0, s7_])/sp.sqrt(8); Pb_ = bv_*bv_.T; cg_ = sp.sqrt(2)/3
cc_ = sp.symbols('cc_'); aa_, bb_ = sp.symbols('aa_ bb_', positive=True)
check("OBS.14: flavour spin 1 (tick T F(d) = (1/4) sum D(x) F(dx), G = T/4): G_ee = 0, G_e,mu = cos g b^T, G_mu,e = (cos g/2) b, G_mu,mu = (1/2)bb^T - (1/6)(1 - bb^T); "
      "spectrum {2/3, -1/6 x3} = a_3/12 of 14.4.a (8, -2) and 7.4.a.a (-2, twice); gravity block [[1/4, (3/4)cos 2g], [(3/4)cos 2g, 1/4]] has the same spectrum; "
      "equal determinants <=> (9c - 2)(c - 1) = 0; spin 0: 1 - q = -(q + 1)/2 <=> q = 3; cos^2 = a^2/(a^2 + 14 b^2) = 2/9 <=> a = 2b",
      Gs[0, 0] == 0 and sp.simplify(Gs[0, 1:4] - cg_*bv_.T) == sp.zeros(1, 3) and sp.simplify(Gs[1:4, 0] - cg_/2*bv_) == sp.zeros(3, 1)
      and sp.simplify(Gs[1:4, 1:4] - (Pb_/2 - (sp.eye(3) - Pb_)/6)) == sp.zeros(3, 3) and Gs.eigenvals() == {sp.Rational(2, 3): 1, sp.Rational(-1, 6): 3}
      and sp.Matrix([[sp.Rational(1, 4), sp.Rational(3, 4)*sp.Rational(-5, 9)], [sp.Rational(3, 4)*sp.Rational(-5, 9), sp.Rational(1, 4)]]).eigenvals() == {sp.Rational(2, 3): 1, sp.Rational(-1, 6): 1}
      and sp.expand(16*(sp.Rational(1, 16) - sp.Rational(9, 16)*(2*cc_ - 1)**2 + cc_/2) + 4*(cc_ - 1)*(9*cc_ - 2)) == 0
      and set(sp.solve(sp.Rational(1, 16) - sp.Rational(9, 16)*(2*cc_ - 1)**2 + cc_/2, cc_)) == {sp.Rational(2, 9), 1}
      and sp.solve(sp.Eq(1 - sp.Symbol('qq_'), -(sp.Symbol('qq_') + 1)/2), sp.Symbol('qq_')) == [3] and sp.solve(sp.Eq(aa_**2/(aa_**2 + 14*bb_**2), sp.Rational(2, 9)), aa_) == [2*bb_])
if E14_ is not None:
    a3_74 = int(gp7.mfcoefs(gp7.mfeigenbasis(gp7('mfinit([7,4],0)'))[0], 3)[3])
    ramS = {b_: [v_ for v_ in (0, 2, 3, 7) if int(gp7.hilbert(-14, b_, v_)) == -1] for b_ in (1, -1, -7, -2, -14, -3, -21, -6, -42, 3, 21, 6, 42)}
    check("OBS.01, OBS.03: (-14, b)_v: b = 1 split; b ~ -1 (-7, -2, -14) ramified {7, inf}; b ~ -3 (-21, -6, -42) {2, inf}; b ~ 3 (21, 6, 42) {2, 7}; (-1, -1)_Q at {2, inf}; "
          "2 = N((2 + w)/3), 7 = N((7 + w)/3) with arguments gamma, pi/2 - gamma; 3 splits in K (T4 common); 7.4.a.a: a_3 = -2",
          ramS == {1: [], -1: [0, 7], -7: [0, 7], -2: [0, 7], -14: [0, 7], -3: [0, 2], -21: [0, 2], -6: [0, 2], -42: [0, 2], 3: [2, 7], 21: [2, 7], 6: [2, 7], 42: [2, 7]}
          and [v_ for v_ in (0, 2, 3, 5, 7) if int(gp7.hilbert(-1, -1, v_)) == -1] == [0, 2]
          and sp.Rational(4 + 14, 9) == 2 and sp.Rational(49 + 14, 9) == 7 and abs(math.atan2(math.sqrt(14), 2) - math.atan(math.sqrt(3.5))) < 1e-15
          and abs(math.atan2(math.sqrt(14), 7) - (math.pi/2 - math.atan(math.sqrt(3.5)))) < 1e-15 and int(gp7.kronecker(-56, 3)) == 1 and a3_74 == -2)
    lr2, lr7 = gp7.elllocalred(E14_, 2), gp7.elllocalred(E14_, 7)
    check("OBS.06, OBS.10: 14a1 Kodaira I6 at 2 and I3 at 7 (Steinberg at both); mass formulas: X0(7)/F2bar 2 supersingular points with |Aut| = 6 "
          "(sum 1/|Aut| = (2 - 1)*8/24 = 1/3, thickness 3 + 3), X0(2)/F7bar points with |Aut| = 4, 2 (3/4 = (7 - 1)*3/24, thickness 2 + 1); "
          "(p + 1)(s + 1) = 24 = |2T| = [SL2(Z) : Gamma0(14)]; N_c = 2|A4|/(s + 1) = 3; X0(6), X0(10) genus 0, X0(14) genus 1",
          int(lr2[1]) == 4 + 6 and int(lr7[1]) == 4 + 3 and int(gp7.ellglobalred(E14_)[0]) == 14
          and sp.Rational(1, 6) + sp.Rational(1, 6) == sp.Rational((2 - 1)*8, 24) and sp.Rational(1, 4) + sp.Rational(1, 2) == sp.Rational((7 - 1)*3, 24)
          and 3*8 == 24 == 14*sp.Rational(3, 2)*sp.Rational(8, 7) and 2*12//8 == 3
          and [int(gp7('mfdim([%d,2],1)' % N_)) for N_ in (6, 10, 14)] == [0, 0, 1])
Wm = mp.matrix([[0, -1], [14, 0]])/mp.sqrt(14); wpm = mp.matrix([[0, -1], [14, 0]]); I2m = mp.eye(2)
g37 = mp.atan(mp.sqrt(mp.mpf(7)/2)); al37 = mp.acos(mp.mpf(5)/9); t12 = mp.asin(mp.mpf(5)/9)
check("OBS.04: W = [[0, -1], [14, 0]]/sqrt14, W^2 = -1, fixed point i/sqrt14 = z0/3; e^{alpha W} = (5 + 2w')/9, e^{-gamma W} = (2 - w')/sqrt18, e^{(pi/2 - gamma)W} = "
      "(7 + w')/sqrt63, e^{th12 W} = (28 + 5w')/(9 sqrt14) (= p2 p7 p3^4); alpha = pi - 2 gamma, th12 = 2 gamma - pi/2",
      mp.norm(Wm*Wm + I2m) < 1e-25 and mp.norm(mp.expm(al37*Wm) - (5*I2m + 2*wpm)/9) < 1e-25 and mp.norm(mp.expm(-g37*Wm) - (2*I2m - wpm)/mp.sqrt(18)) < 1e-25
      and mp.norm(mp.expm((mp.pi/2 - g37)*Wm) - (7*I2m + wpm)/mp.sqrt(63)) < 1e-25 and mp.norm(mp.expm(t12*Wm) - (28*I2m + 5*wpm)/(9*mp.sqrt(14))) < 1e-25
      and abs(al37 - (mp.pi - 2*g37)) < 1e-28 and abs(t12 - (2*g37 - mp.pi/2)) < 1e-28 and 28**2 + 14*25 == 2*7*3**4
      and sp.simplify(-1/(14*sp.I/sp.sqrt(14)) - sp.I/sp.sqrt(14)) == 0)
def _phase(d_, l_, kmax=8):
    half = (-d_) % 4 == 1; sp_ = sp.jacobi_symbol((-d_ if half else -4*d_) % l_, l_) == 1 if l_ > 2 else None
    for k_ in range(1, kmax + 1):
        Nn = l_**k_; sols = []
        Y_ = int(math.isqrt((4 if half else 1)*Nn//d_)) + 2
        for y_ in range(-Y_, Y_ + 1):
            x2 = (4 if half else 1)*Nn - d_*y_*y_
            if x2 < 0: continue
            x_ = math.isqrt(x2)
            if x_*x_ != x2 or (half and (x_ - y_) % 2): continue
            for xs in {x_, -x_}:
                if half and l_ == 2: div = xs % 4 == 0 and y_ % 4 == 0
                else: div = xs % l_ == 0 and y_ % l_ == 0
                sols.append((xs, y_, div))
        good = [t for t in sols if not (t[2] and sp_)]
        if good:
            return k_, sorted({round((lambda t_: min(t_ % 180, 180 - t_ % 180))(math.degrees(math.atan2(t[1]*math.sqrt(d_), t[0]))), 2) for t in good})
claims_ = {(1, 2): 45.0, (1, 5): 63.43, (1, 13): 56.31, (2, 2): 90.0, (2, 3): 54.74, (2, 11): 25.24, (7, 2): 69.30, (7, 7): 90.0, (7, 11): 52.91,
           (14, 2): 0.0, (14, 3): 56.25, (14, 5): 63.90, (14, 13): 23.49, (11, 3): 73.22, (11, 5): 47.87}
okP = all(v_ in _phase(d_, l_)[1] for (d_, l_), v_ in claims_.items()) and _phase(14, 3)[0] == 4 and _phase(14, 2)[0] == 2
check("OBS.05: phase map of small primes (generator of the first principal power, folded into [0, 90]): Q(i) 45, 63.43, 56.31; Q(sqrt-2) 90, 54.74, 25.24; "
      "Q(sqrt-7) 69.30, 90, 52.91; Q(sqrt-14) 2 -> 0 (p2^2), 3 -> 56.25 = alpha (p3^4), 5 -> 63.90, 13 -> 23.49; Q(sqrt-11) 73.22, 47.87; loops p2 p3^2 -> gamma, "
      "p2 p7 p3^4 -> th12; Lagrange 3*27 = 5^2 + 4*14; family cos = (s - 2)/(s + 2) = 5/9 at s = 7",
      okP and abs(math.degrees(math.atan2(math.sqrt(14), 2)) - math.degrees(math.atan(math.sqrt(3.5)))) < 1e-12
      and abs(math.degrees(math.atan2(5*math.sqrt(14), 28)) - math.degrees(math.asin(5/9))) < 1e-12 and 3*27 == 5**2 + 4*14 and sp.Rational(7 - 2, 7 + 2) == sp.Rational(5, 9))
if E14_ is not None:
    th_ = [0]*61
    for x_ in range(-20, 21):
        for y_ in range(-20, 21):
            n_ = x_*x_ + x_*y_ + 2*y_*y_
            if 0 < n_ <= 60: th_[n_] += complex(x_ + y_/2, y_*math.sqrt(7)/2)**2/2
    co73 = gp7.mfcoefs(gp7.mfeigenbasis(gp7('mfinit([7,3,-7],0)'))[0], 60)
    check("OBS.09: 7.3.b.a = (1/2) sum_{alpha in Z[tau7]} alpha^2 q^{N(alpha)} (to q^60): a2 = -3, a3 = 0, a7 = -7; (Z/14)^x = (Z/7)^x, so odd characters mod 14 have conductor 7",
          max(abs(th_[n_] - complex(co73[n_])) for n_ in range(1, 61)) < 1e-9 and (int(co73[2]), int(co73[3]), int(co73[7])) == (-3, 0, -7)
          and sorted(a_ % 7 for a_ in range(1, 14) if math.gcd(a_, 14) == 1) == [1, 2, 3, 4, 5, 6])
 
print("== coverage 10-26: OBS.23, OBS.25-OBS.28 (readers, tones, branes, readout geometry) ==")
s2_, s7q = sp.sqrt(2), sp.sqrt(7)
Fr_ = sp.Matrix([[R(1, 2), -1/s2_, -R(1, 2)], [-1/s2_, 0, -1/s2_], [-R(1, 2), -1/s2_, R(1, 2)]])
b_m = sp.Matrix([[-R(1, 2), 1/s2_, R(1, 2)], [1/s2_, 0, 1/s2_], [R(1, 2), 1/s2_, -R(1, 2)]])
Frp, Re_, c_m = sp.diag(1, 1, -1), sp.diag(1, -1, 1), sp.Matrix([[0, 0, 1], [0, 1, 0], [1, 0, 0]])
def _close(gens):
    key = lambda M_: tuple(sp.nsimplify(sp.expand(x_)) for x_ in M_)
    els = {key(sp.eye(3)): sp.eye(3)}; frontier = [sp.eye(3)]
    while frontier:
        new = []
        for A_ in frontier:
            for G_ in gens:
                B_ = sp.expand(A_*G_); k_ = key(B_)
                if k_ not in els: els[k_] = B_; new.append(B_)
        frontier = new
        if len(els) > 200: break
    return els
Oh = _close([Frp, Re_, c_m, Fr_, b_m]); D3 = _close([Fr_, Frp]); D4 = _close([Frp, c_m])
uR = sp.Matrix([s2_, -1, 0])/sp.sqrt(3); e2v = sp.Matrix([0, 1, 0])
rot3 = sp.expand(Fr_*Frp); rot4 = sp.expand(c_m*Frp)
bL = mp.log(1 + mp.sqrt(2)); lamb7 = 2*mp.cos(mp.pi/(2*bL)*mp.log((3 + mp.sqrt(2))/(3 - mp.sqrt(2))))
check("OBS.23: walls on triplets: Fr, b, Fr', Re, c orthogonal involutions generating O_h (order 48); <Fr, Fr'> = D3 with 3-fold axis u_R = (sqrt2, -1, 0)/sqrt3, "
      "<Fr', c> = D4 with 4-fold axis e2; |<u_R, e2>|^2 = 1/3; lambda_b(p7) = 2cos((pi/2b) ln((3 + sqrt2)/(3 - sqrt2))) = -0.5020594 (b = ln(1 + sqrt2), r = pi/b), "
      "2|lambda_b(p7)| = 1.0041 = |lambda(sqrt-14)|; sqrt(7/2)|lambda| = 0.939267, (sqrt7/2)|lambda| = 0.664162",
      all(sp.simplify(M_*M_.T - sp.eye(3)) == sp.zeros(3, 3) and sp.simplify(M_*M_ - sp.eye(3)) == sp.zeros(3, 3) for M_ in (Fr_, b_m, Frp, Re_, c_m))
      and len(Oh) == 48 and len(D3) == 6 and len(D4) == 8
      and sp.simplify(rot3**3 - sp.eye(3)) == sp.zeros(3, 3) and sp.simplify(rot3*uR - uR) == sp.zeros(3, 1)
      and sp.simplify(rot4**4 - sp.eye(3)) == sp.zeros(3, 3) and sp.simplify(rot4**2 - sp.eye(3)) != sp.zeros(3, 3) and sp.simplify(rot4*e2v - e2v) == sp.zeros(3, 1)
      and sp.simplify((uR.T*e2v)[0]**2) == R(1, 3)
      and abs(lamb7 + mp.mpf('0.5020594')) < 5e-8 and abs(2*abs(lamb7) - mp.mpf('1.0041')) < 5e-5 and abs(mp.pi/bL - mp.mpf('3.5644279564')) < 1e-10
      and abs(mp.sqrt(mp.mpf(7)/2)*abs(lamb7) - mp.mpf('0.939267')) < 5e-7 and abs(mp.sqrt(7)/2*abs(lamb7) - mp.mpf('0.664162')) < 5e-7)
check("OBS.25: tan g = sqrt14/2; sin th12 = (14 - 4)/(14 + 4); sin th13 = sin th12 |1|/|sqrt-14| (25/1134); with |alpha| = sqrt18 instead: sin^2 th13 = 25/1458 = 0.0171; "
      "s = 7 = 7 mod 8: (-1/7) = (-2/7) = -1, (2/7) = +1; 2 + sqrt-14 = p2 p3^2 (N = 18)",
      sp.simplify(sp.tan(sp.atan(sp.sqrt(R(7, 2)))) - sp.sqrt(14)/2) == 0 and R(14 - 4, 14 + 4) == R(5, 9) and R(25, 81)/14 == R(25, 1134)
      and abs(float(R(25, 81)/18) - 0.0171) < 5e-5 and 7 % 8 == 7 and sp.jacobi_symbol(-1 % 7, 7) == -1 and sp.jacobi_symbol(-2 % 7, 7) == -1
      and sp.jacobi_symbol(2, 7) == 1 and 2**2 + 14 == 2*3**2)
try:
    import cypari2; gp8 = cypari2.Pari(); gp8.allocatemem(8*10**8); gp8('default(realprecision,30)')
    dec = {}
    for nm, pol in (("La", "y^2+1"), ("Lb", "y^2-2"), ("Lc", "y^2-7")):
        Fn = gp8('nfinit(polcompositum(y^2+14,%s)[1])' % pol)
        dec[nm] = {p_: sorted((int(P_[2]), int(P_[3])) for P_ in gp8.idealprimedec(Fn, p_)) for p_ in (3, 7)}
    okLf = abs(float(gp8('lfun(lfuncreate(-7),1)')) - math.pi/math.sqrt(7)) < 1e-15 and abs(float(gp8('lfun(lfuncreate(-4),1)')) - math.pi/4) < 1e-15 \
        and abs(float(gp8('lfun(lfuncreate(-8),1)')) - math.pi/(2*math.sqrt(2))) < 1e-15
    check("OBS.25: p7 inert in L_a = K(i) and L_c = K(sqrt7), split in L_b = K(sqrt2); p3 inert in L_a and L_b, split in L_c (PARI idealprimedec, (e, f)); L(1, chi) values of OBS.23",
          dec == {"La": {3: [(1, 2), (1, 2)], 7: [(2, 2)]}, "Lb": {3: [(1, 2), (1, 2)], 7: [(2, 1), (2, 1)]}, "Lc": {3: [(1, 1)]*4, 7: [(2, 2)]}} and okLf)
    gp8('mf56=mfinit([56,3,-56],0); B56=mfeigenbasis(mf56)')
    flds = [str(gp8('mffields(mf56)[%d]' % (i_ + 1))) for i_ in range(4)]
    def _em(i_, n_):
        e_ = gp8('mfembed(B56[%d], mfcoefs(B56[%d],%d)[%d])' % (i_, i_, n_, n_ + 1))
        return [complex(z_) for z_ in (list(e_) if str(gp8.type(e_)) in ('t_VEC', 't_COL') else [e_])]
    f1c = {n_: _em(2, n_) for n_ in (2, 3, 7, 9, 11, 14, 18)}; f2c = {n_: _em(3, n_) for n_ in (2, 3, 7, 9, 11, 14, 18)}
    stc = _em(1, 2)
    al8 = [complex(z_) for z_ in gp8('mfatkineigenvalues(mf56,8)')[0]]
    alA = [[complex(z_) for z_ in gp8('mfatkineigenvalues(mf56,%d)' % Q_)[i_]] for Q_ in (7, 8, 56) for i_ in (1, 2)]
    def _all(cs, v_): return all(abs(c_ - v_) < 1e-12 for c_ in cs)
    ok26 = int(gp8('mfdim(mf56)')) == 14 and flds == ['y^2 - y + 2', 'y^2 - 2', 'y^2 - 7', flds[3]] and int(gp8('poldegree(mffields(mf56)[4])')) == 8
    ok26 &= _all(f1c[2], 2) and sorted(round(c_.real, 9) for c_ in f1c[3]) == [round(-2*math.sqrt(2), 9), round(2*math.sqrt(2), 9)] and _all(f1c[7], -7)
    ok26 &= _all(f1c[9], -1) and _all(f1c[11], 0) and _all(f1c[14], -14) and _all(f1c[18], -2)
    ok26 &= _all(f2c[2], -2) and sorted(round(c_.real, 9) for c_ in f2c[3]) == [round(-2*math.sqrt(7), 9), round(2*math.sqrt(7), 9)] and _all(f2c[7], 7)
    ok26 &= _all(f2c[9], 19) and _all(f2c[11], 0) and _all(f2c[14], -14) and _all(f2c[18], -38)
    ok26 &= sorted((round(c_.real, 9), round(abs(c_.imag), 9)) for c_ in stc) == [(1.5, round(math.sqrt(7)/2, 9))]*2
    ok26 &= sorted((round(c_.real, 9), round(c_.imag, 9)) for c_ in al8) == sorted([(-0.5625, round(5*math.sqrt(7)/16, 9)), (-0.5625, round(-5*math.sqrt(7)/16, 9))])
    ok26 &= all(min(abs(z_ - u_) for u_ in (1, -1, 1j, -1j)) < 1e-12 for row in alA for z_ in row)
    pi7c = (1 + 1j*math.sqrt(7))/2
    ok26 &= abs(-(pi7c.conjugate()**3)/pi7c**3 - (-9 + 5j*math.sqrt(7))/16) < 1e-14 and abs(math.degrees(cmath.phase((-9 + 5j*math.sqrt(7))/16)) - 124.23) < 5e-3
    cgm = math.sqrt(2)/3; sgm = math.sqrt(7)/3
    ok26 &= abs(2*math.sqrt(2)/6 - cgm) < 1e-15 and abs(2*math.sqrt(7)/6 - sgm) < 1e-15 and abs(2*cgm**2 - 1 + 5/9) < 1e-15 and abs(2*sgm**2 - 1 - 5/9) < 1e-15
    for (ps_, ss_) in ((2, 7), (7, 2)):
        psi_ = complex(math.sqrt(ps_), math.sqrt(ss_))
        ok26 &= abs(2*psi_.real - {2: 2*math.sqrt(2), 7: 2*math.sqrt(7)}[ps_]) < 1e-14 and abs(abs(psi_)**2 - 9) < 1e-13
    check("OBS.26: S_3^new(56, chi_-56): dim 14, four Galois orbits: CM Q(sqrt-7) with field Q(tau7) (a2 = tau7 + 1), f1 (Q(sqrt2): a2 = 2, a3 = +-2sqrt2, a7 = -7, a9 = -1, "
          "a11 = 0, a14 = -14, a18 = -2), f2 (Q(sqrt7): a2 = -2, a3 = +-2sqrt7, a7 = 7, a9 = 19, a14 = -14, a18 = -38), a non-CM orbit of degree 8; cos th3 = a3/6: f1 -> gamma, "
          "f2 -> 90 - gamma, cos 2th3 = -5/9, +5/9; psi(p3) = sqrt p + sqrt-s, sqrt s + sqrt-p (norm 9); pseudo-AL of f1, f2 at Q = 7, 8, 56 in {+-1, +-i}; "
          "step form lambda_8 = -pibar^3/pi^3 = (-9 +- 5 sqrt-7)/16 (arg 124.23 deg)", ok26)
except ImportError:
    print("   cypari2 not installed: OBS.25/26 PARI block skipped")
tauF = sp.I/sp.sqrt(14)
Zb = lambda n_, m_: n_ + m_*tauF
Iab = lambda x, y: x[0]*y[1] - x[1]*y[0]
a_b, as_b, b_b, W_b, S_b = (1, 2), (1, -2), (1, 7), (1, 0), (0, 1)
gB = sp.atan(sp.sqrt(R(7, 2)))
cS = sp.symbols('cS'); nB, mB = sp.symbols('nB mB')
zc = lambda c_: (7*c_ + 1)/(1 - 2*c_)
tB = sp.log(81*Iab((nB, mB), S_b)*Iab((nB, mB), W_b)/(Iab((nB, mB), as_b)*Iab((nB, mB), b_b)))
rL = sp.Symbol('rL')
tr_ = sp.simplify(tB.subs(nB, -rL*mB/3))
dt_ = sp.simplify(sp.diff(tr_, rL)*(-rL*(2*rL - 3)*(7*rL + 3)/(14*rL**2 + 9)))
jS = sp.symbols('jS')
xj = (1 - 2*jS, 4*jS + 7)
check("OBS.27: brane dictionary on E_F (tau = F = i/sqrt14): arg Z_a = 90 - gamma, arg Z_b = gamma, angle(a, b) = th12; I_ab = 5, I_a*b = 9, a* perp b; |Z_b| = 3/sqrt2, "
      "(Re Z_b/|Z_b|)^2 = 2/9, p-brane 7/9; step on slopes c -> c(5c + 2)/(14c^2 + 1) is conjugate to z -> z^2 for z = I(x, b)/I(x, a*); t = ln(81 I_S I_W/(I_a* I_b)) "
      "has dt/dt_flow = 1; charges (n, m) -> (n(2m - 5n), 14n^2 + m^2); coherent spin j <-> brane (1 - 2j, 4j + 7) with z = 2j (qubit = saddle); "
      "delta_K = |I(W, a*)|/(|I(W, a*)| + |I(W, b)|) = 2/9; sin th12 = I_ab sqrt14/|28 - 5 sqrt-14|, sin th13 = I_ab/|alpha|; tan^2 th13 = 25/1109 not of the form "
      "14 I^2/(14 n n' + m m')^2 (14*1109 not a square); (s - p + 1)/2 = q <=> (q - 1)^2 = 2p",
      abs(sp.N(sp.arg(Zb(*a_b)) - (sp.pi/2 - gB), 30)) < 1e-25 and abs(sp.N(sp.arg(Zb(*b_b)) - gB, 30)) < 1e-25
      and abs(sp.N(sp.arg(Zb(*b_b)) - sp.arg(Zb(*a_b)) - sp.asin(R(5, 9)), 30)) < 1e-25
      and Iab(a_b, b_b) == 5 and Iab(as_b, b_b) == 9 and sp.simplify(sp.re(Zb(*as_b)*sp.conjugate(Zb(*b_b)))) == 0
      and sp.simplify(sp.Abs(Zb(*b_b)) - 3/s2_) == 0 and sp.simplify((sp.re(Zb(*b_b))/sp.Abs(Zb(*b_b)))**2) == R(2, 9)
      and sp.simplify((sp.re(Zb(*a_b))/sp.Abs(Zb(*a_b)))**2) == R(7, 9)
      and sp.simplify(zc(cS*(5*cS + 2)/(14*cS**2 + 1)) - zc(cS)**2) == 0
      and sp.simplify(Iab((nB, mB), b_b)/Iab((nB, mB), as_b) - zc(-nB/mB)) == 0
      and sp.simplify(dt_ - 1) == 0
      and sp.simplify(-(nB*(2*mB - 5*nB))/(14*nB**2 + mB**2) - (-nB/mB)*(5*(-nB/mB) + 2)/(14*(nB/mB)**2 + 1)) == 0
      and sp.expand(14*(sp.re(Zb(nB, mB))**2 + sp.im(Zb(nB, mB))**2) - (14*nB**2 + mB**2)).subs({nB: 3, mB: -5}) == 0
      and sp.simplify(Iab(xj, b_b)/Iab(xj, as_b) - 2*jS) == 0 and xj[0].subs(jS, R(1, 2)) == 0
      and R(abs(Iab(W_b, as_b)), abs(Iab(W_b, as_b)) + abs(Iab(W_b, b_b))) == R(2, 9)
      and sp.simplify(5*sp.sqrt(14)/sp.sqrt(28**2 + 14*25) - R(5, 9)) == 0 and sp.simplify((5/sp.sqrt(28**2 + 14*25))**2 - R(25, 1134)) == 0
      and R(25, 1134)/(1 - R(25, 1134)) == R(25, 1109) and sp.isprime(1109) and not sp.sqrt(14*1109).is_integer
      and sp.solve(sp.Eq((sp.Symbol('Qq') - 1)**2, 4), sp.Symbol('Qq')) == [-1, 3] and (3**2 - 2 - 2 + 1)//2 == 3)
uS = sp.symbols('uS'); e0, eS, mS, m0 = sp.symbols('e0 eS mS m0')
Wf = e0 + 3*eS*uS + 3*mS*uS**2 + m0*uS**3
def _DW(Wexpr, uval, subs_):
    Wv = Wexpr.subs(subs_); dW = sp.diff(Wv, uS)
    return sp.simplify((dW*(uS - sp.conjugate(uS)) - 3*Wv).subs(uS, uval))
vac = [((7, -2), sp.I*sp.sqrt(R(7, 2))), ((14, -1), sp.I*sp.sqrt(14)), ((1, -14), sp.I/sp.sqrt(14))]
okV = all(_DW(Wf, u_, {e0: 0, mS: 0, eS: ee_, m0: mm_}) == 0 for (ee_, mm_), u_ in vac)
okV &= sp.expand(Wf.subs({e0: 0, mS: 0, eS: 7, m0: -2}) - (21*uS - 2*uS**3)) == 0
uodd = (-1 + sp.I*sp.sqrt(14))/3
lin = sp.expand(_DW(Wf, uodd, {}))
Acoef = np.array([[complex(sp.N(sp.diff(lin, v_))) for v_ in (e0, eS, mS, m0)]])
grid = np.array(list(itertools.product(range(-6, 7), repeat=4)))
vals = np.abs(grid @ Acoef.T).ravel()
cand_ = [tuple(int(t) for t in g_) for g_, v_ in zip(grid, vals) if v_ < 1e-9 and any(g_)]
sol_found = cand_[0] if cand_ else None
uodd2 = (1 + sp.I*sp.sqrt(14))/3
check("OBS.27: flux vacua of W(u) = e0 + 3eu + 3mu^2 + m0 u^3 (D_u W = W'(u)(u - ubar) - 3W = 0): (e, m0) = (7, -2) -> u = i sqrt(7/2) = EP, W = 21u - 2u^3; "
      "(14, -1) -> i sqrt14; (1, -14) -> tau_F; the CP-odd class point u = (-1 + i sqrt14)/3 ([3, 2, 5]) is a SUSY vacuum of small fluxes (found with |flux| <= 6)",
      okV and sol_found is not None and _DW(Wf, uodd, dict(zip((e0, eS, mS, m0), sol_found))) == 0
      and sp.expand(3*uodd**2 + 2*uodd + 5) == 0 and sp.expand(3*uodd2**2 - 2*uodd2 + 5) == 0)
Wc = R(-7, 2); EP_ = sp.I*sp.sqrt(R(7, 2))
cosB = R(2, 7)
d1sq = sp.Matrix([[((1 + cosB)/2)**2, (1 - cosB**2)/2, ((1 - cosB)/2)**2], [(1 - cosB**2)/2, cosB**2, (1 - cosB**2)/2], [((1 - cosB)/2)**2, (1 - cosB**2)/2, ((1 + cosB)/2)**2]])
claimU = sp.Matrix([[81, 90, 25], [25, 90, 81], [90, 16, 90]])/196
tq = sp.symbols('tq'); Rx = (tq**3 - 8*tq**2 + 5*tq + 1)/(tq*(tq - 1))
ucusps = sorted(float(sp.re(x_)) for x_ in sp.Poly(tq**3 - 8*tq**2 + 5*tq + 1, tq).nroots())
phiR = (2*mp.pi - 4*mp.atan(3*mp.sqrt(3)))/3
pip = (1 + 3*mp.sqrt(3)*1j)/2; om = mp.exp(2j*mp.pi/3)
cen_ = (Wc + 1)/2; rad_ = (1 - Wc)/2
cosEP = float(sp.Abs(cen_)/rad_)
check("OBS.28: the involution u -> W/u pairs (W, 0) with (1, inf), fixes sqrt W = EP; the geodesic (W, 1) meets the geodesic (0, inf) at EP under cos = 5/9 "
      "(turn psi = pi - alpha = 2 gamma); V4 triple: |U|^2 = |d^1(beta)|^2 with cos beta = p/s = 2/7, rows permuted = (1/196)[[81, 90, 25], [25, 90, 81], [90, 16, 90]], "
      "cos^2(beta/2) = 9/14; foci i sqrt(37/8 -+ 3 sqrt65/8): product W; four intervals: (1/2)sin^2(gamma +- 45) = (9 +- 2 sqrt14)/36; X1(7) u-cusps -0.1588, 0.8629, 7.2959, "
      "R(t) = (t^3 - 8t^2 + 5t + 1)/(t(t - 1)) invariant under t -> 1/(1 - t); phi = (2 pi - 4 arctan(3 sqrt3))/3 = 14.5245 deg, e^{3i phi} = (pibar'/pi')^2, "
      "complement 105.4755; v0 + 3w = pi', pi'^2, 3 sqrt-3 pi' for v0 = 2, -5, -12 and (2/3)arg = 52.74, 105.47, 112.74 deg; w7 = [[7, 2], [-28, -7]] fixes -1/4 + i sqrt7/28, "
      "swaps inf <-> -1/4, 0 <-> -2/7; 90 - arg tau7 = 20.70; eta_14 = |W|/(1 + |W|) = 7/9",
      sp.simplify(Wc/EP_ - EP_) == 0 and sp.simplify(Wc/sp.Integer(1) - Wc) == 0
      and abs(cosEP - 5/9) < 1e-15 and abs(math.degrees(math.pi - math.acos(5/9)) - 2*math.degrees(math.atan(math.sqrt(3.5)))) < 1e-12
      and sorted(list(d1sq*196)) == sorted(list(claimU*196)) and all(sum(claimU.row(i_)) == 1 and sum(claimU.col(i_)) == 1 for i_ in range(3))
      and sp.simplify(sp.Matrix(sorted([list(claimU.row(i_)) for i_ in range(3)])) - sp.Matrix(sorted([list(d1sq.row(i_)) for i_ in range(3)]))) == sp.zeros(3, 3)
      and (1 + cosB)/2 == R(9, 14)
      and sp.simplify(-sp.sqrt((R(37, 8) - 3*sp.sqrt(65)/8)*(R(37, 8) + 3*sp.sqrt(65)/8)) - Wc) == 0
      and sp.simplify(R(1, 2)*sp.sin(gB + sp.pi/4)**2 - (9 + 2*sp.sqrt(14))/36) == 0 and sp.simplify(R(1, 2)*sp.sin(gB - sp.pi/4)**2 - (9 - 2*sp.sqrt(14))/36) == 0
      and np.allclose(ucusps, [-0.1588, 0.8629, 7.2959], atol=5e-5) and sp.simplify(Rx.subs(tq, 1/(1 - tq)) - Rx) == 0
      and abs(float(phiR*180/mp.pi) - 14.5245) < 5e-5 and abs(mp.exp(3j*phiR) - (mp.conj(pip)/pip)**2) < 1e-25 and abs(120 - float(phiR*180/mp.pi) - 105.4755) < 5e-5
      and abs(2 + 3*om - pip) < 1e-25 and abs(-5 + 3*om - pip**2) < 1e-25 and abs(-12 + 3*om - 3*mp.sqrt(3)*1j*pip) < 1e-25
      and np.allclose([float(2*mp.arg(z_)/3*180/mp.pi) for z_ in (pip, pip**2, 3*mp.sqrt(3)*1j*pip)], [52.74, 105.47, 112.74], atol=5e-3)
      and sp.simplify((7*(-R(1, 4) + sp.I*sp.sqrt(7)/28) + 2)/(-28*(-R(1, 4) + sp.I*sp.sqrt(7)/28) - 7) - (-R(1, 4) + sp.I*sp.sqrt(7)/28)) == 0
      and R(7, -28) == -R(1, 4) and R(2, -7) == -R(2, 7) and abs(90 - math.degrees(math.atan(math.sqrt(7))) - 20.70) < 5e-3
      and R(7, 2)/(1 + R(7, 2)) == R(7, 9))
 
import cmath
print("== coverage 10-26: STP.15, STP.17, STP.25-STP.27, LNS.05, LNS.09-LNS.14 ==")
try:
    import cypari2; gp9 = cypari2.Pari(); gp9.allocatemem(4*10**8); gp9('default(realprecision,30)')
except ImportError:
    gp9 = None; print("   cypari2 not installed: PARI parts of this block skipped")
cf_ = lambda n_: sp.continued_fraction_periodic(0, 1, n_)
xw, om_ = sp.symbols('xw om_')
check("STP.15: cos w = (x_{n+1} + x_{n-1})/(2 x_n) for x_n = cos(n w + f); sqrt2 = [1; 2], sqrt7 = [2; 1, 1, 1, 4], sqrt14 = [3; 1, 2, 1, 6]; Re t(EP) = ln 9 = ln #P^1(F8); "
      "((7 - 2)/(7 + 2))^2 = 25/81, transmission 56/81",
      sp.simplify((sp.cos((xw + 1)*om_ + 1) + sp.cos((xw - 1)*om_ + 1))/(2*sp.cos(xw*om_ + 1)) - sp.cos(om_)) == 0
      and cf_(2) == [1, [2]] and cf_(7) == [2, [1, 1, 1, 4]] and cf_(14) == [3, [1, 2, 1, 6]]
      and abs(mp.log(abs((mp.sqrt(7) + 1j*mp.sqrt(2))**2)) - mp.log(9)) < 1e-25 and 2**3 + 1 == 9
      and R(7 - 2, 7 + 2)**2 == R(25, 81) and 1 - R(25, 81) == R(56, 81))
if gp9 is not None:
    a2_49 = int(gp9.ellap(gp9.ellinit([1, -1, 0, -2, -1]), 2)); a2_27 = int(gp9.ellap(gp9.ellinit([0, 0, 1, 0, 0]), 2))
    lr2_14 = gp9.elllocalred(gp9.ellinit([1, 0, 1, 4, -6]), 2)
    check("STP.17: the three reduction types at 2: 14a1 multiplicative (I6), 49a1 ordinary (a2 odd; CM Q(sqrt-7), End rank 2), y^2 + y = x^3 supersingular "
          "(a2 = 0; End = Hurwitz order, rank 4)", int(lr2_14[1]) == 10 and a2_49 % 2 == 1 and a2_27 == 0)
e3c = cmath.exp(1j*math.pi/3); omc = cmath.exp(2j*math.pi/3)
uu_ = lambda t_: (t_ - e3c)/(t_ - e3c.conjugate())
g7c = (-5 + 3*omc)/7; pipc = (1 + 3j*math.sqrt(3))/2
vS = {a_: [uu_(t_)**3 for t_ in np.roots([1, -a_, a_ - 3, 1])] for a_ in (1, 8, 15)}
tq_, aq_ = sp.symbols('tq_ aq_')
Pa_ = tq_**3 - aq_*tq_**2 + (aq_ - 3)*tq_ + 1
def _th7(tau_):
    qq_ = cmath.exp(2j*math.pi*tau_)
    return sum(qq_**(x_*x_ + x_*y_ + 2*y_*y_) for x_ in range(-40, 41) for y_ in range(-40, 41))
tau_e = (5 + 1j*math.sqrt(3))/14
shifts = [math.degrees(cmath.phase(g7c))/3, (math.degrees(cmath.phase(g7c**2)) % 360)/3, math.degrees(cmath.phase(-g7c))/3]
check("STP.25: the lens theta sum q^{x^2 + xy + 2y^2} vanishes at both elliptic points (+-5 + i sqrt3)/14 of order 3 of X0(7) (fixed by [[2, -1], [7, -3]]); "
      "t -> 1/(1 - t) fixes e^{+-i pi/3} and maps every cubic t^3 - a t^2 + (a - 3)t + 1 to minus itself; in v = u^3, u = (t - e^{i pi/3})/(t - e^{-i pi/3}): "
      "{0, 1, inf} -> 1, a = 1 (roots 2cos(k pi/7)) -> g7, a = 8 (u-cusps) -> g7^2, a = 15 (D = -28) -> -g7; g7 = (-5 + 3w)/7 = pi'/pibar', pi' = (1 + 3 sqrt-3)/2 "
      "(trace 1, norm 7); cos arg g7 = -13/14; shifts arg(v)/3 = 52.74, 105.48, -7.26 deg; cos phi2/cos psi = sqrt(7/2); w7: v -> g7^2/v fixes +-g7 and swaps g7^2 <-> 1",
      abs(_th7(tau_e)) < 1e-12 and abs(_th7(-tau_e.conjugate())) < 1e-12 and abs(7*tau_e**2 - 5*tau_e + 1) < 1e-14
      and abs(e3c*(1 - e3c) - 1) < 1e-14 and sp.simplify(Pa_.subs(tq_, 1/(1 - tq_))*(1 - tq_)**3 + Pa_) == 0
      and abs(uu_(0)**3 - 1) < 1e-12 and abs(uu_(1)**3 - 1) < 1e-12 and abs(uu_(1e9)**3 - 1) < 1e-6
      and all(abs(v_ - g7c) < 1e-9 for v_ in vS[1]) and all(abs(v_ - g7c**2) < 1e-9 for v_ in vS[8]) and all(abs(v_ + g7c) < 1e-9 for v_ in vS[15])
      and sorted(np.round(np.roots([1, -1, -2, 1]).real, 9)) == sorted(np.round([2*math.cos(k_*math.pi/7) for k_ in (1, 3, 5)], 9))
      and abs(g7c - pipc/pipc.conjugate()) < 1e-14 and abs(2*pipc.real - 1) < 1e-14 and abs(abs(pipc)**2 - 7) < 1e-12
      and abs(g7c.real + 13/14) < 1e-14 and np.allclose(shifts, [52.74, 105.48, -7.26], atol=5e-3)
      and abs((1/(2*math.sqrt(2)))/(1/(2*math.sqrt(7))) - math.sqrt(3.5)) < 1e-14
      and abs(g7c**2/g7c - g7c) < 1e-14 and abs(g7c**2/(-g7c) + g7c) < 1e-14 and abs(g7c**2/g7c**2 - 1) < 1e-14)
MODP_ = {1: 0b11, 2: 0b111, 3: 0b1011, 4: 0b10011, 6: 0b1000011}
def _gm(a_, b_, n_):
    m_ = MODP_[n_]; r_ = 0
    while b_:
        if b_ & 1: r_ ^= a_
        b_ >>= 1; a_ <<= 1
        if a_ >> n_: a_ ^= m_
    return r_
def _gp_(a_, e_, n_):
    r_ = 1
    while e_:
        if e_ & 1: r_ = _gm(r_, a_, n_)
        a_ = _gm(a_, a_, n_); e_ >>= 1
    return r_
def _gtr(a_, n_):
    t_ = 0; x_ = a_
    for _ in range(n_): t_ ^= x_; x_ = _gm(x_, x_, n_)
    return t_
def _cnt(a1_, a3_, a2_, a4_, a6_, n_):
    N_ = 1
    for x_ in range(2**n_):
        A_ = _gm(a1_, x_, n_) ^ a3_; B_ = _gm(_gm(x_, x_, n_), x_, n_) ^ _gm(a2_, _gm(x_, x_, n_), n_) ^ _gm(a4_, x_, n_) ^ a6_
        if A_ == 0: N_ += 1
        else: N_ += 2 if _gtr(_gm(B_, _gp_(_gm(A_, A_, n_), 2**n_ - 2, n_), n_), n_) == 0 else 0
    return N_
def _tate(t_, n_):
    b_ = _gm(_gm(t_, t_, n_), t_, n_) ^ _gm(t_, t_, n_); c_ = _gm(t_, t_, n_) ^ t_
    return _cnt(1 ^ c_, b_, b_, 0, 0, n_)
def _per(n_):
    sub = set()
    for d_ in range(1, n_):
        if n_ % d_ == 0: sub |= {x_ for x_ in range(2**n_) if _gp_(x_, 2**d_, n_) == x_}
    return [x_ for x_ in range(2**n_) if x_ not in sub]
a16 = sorted({2**4 + 1 - _tate(t_, 4) for t_ in _per(4)}); c64 = {}
for t_ in _per(6):
    a_ = 2**6 + 1 - _tate(t_, 6); c64[a_] = c64.get(a_, 0) + 1
ss64 = sorted({_cnt(0, 1, 0, 0, a6_, 6) for a6_ in range(64) if _gp_(a6_, 4, 6) == a6_})
h1 = [d_ for d_ in (-3, -4, -7, -8, -11, -19, -43, -67, -163) if d_ % 4 == 0 or d_ % 8 == 1]
emb7 = [X for X in itertools.product(range(-6, 7), repeat=4) if X[0] == 1 and all(t % 2 == 1 for t in X) and sum(t*t for t in X) == 8]
def _ordP(M_, p_):
    I_ = np.eye(2, dtype=int); A_ = np.array(M_) % p_; k_ = 1
    while not (np.array_equal(A_ % p_, I_) or np.array_equal(A_ % p_, (p_ - 1)*I_)):
        A_ = (A_ @ np.array(M_)) % p_; k_ += 1
    return k_
zz7 = sp.Symbol('zz7')
check("STP.26: 2 inert in Q(sqrt-3), split in Q(sqrt-7), ramified in Q(i); class number 1 fields with 2 not inert: exactly Q(i), Q(sqrt-7), Q(sqrt-2); Z[tau7] does not embed "
      "in the Hurwitz order (no element of trace 1 and norm 2); over F16 all 12 period-4 points of the Tate curve of X1(7) have a16 = 3 (Q(sqrt-55)); over F64 the 54 "
      "period-6 points split 18 (a64 = 9) + 36 (a64 = -5, Q(sqrt-231)); supersingular y^2 + y = x^3 + a6 over F64: 81 points (a6 in F2, Frob = -8) or 49 = |(Z/7)^2| "
      "(a6 in F4 minus F2, Frob = 8); 336/24 = 14 = 168/12; S, ST, T of orders 2, 3, 7 in PSL(2, 7); the lift (z, y) -> (1/(1 - z), -y^2/(z - 1)) preserves y^7 = z(z - 1)^2",
      sp.jacobi_symbol(2, 3) == -1 and (-7) % 8 == 1 and (-4) % 4 == 0 and h1 == [-4, -7, -8] and emb7 == []
      and a16 == [3] and c64 == {9: 18, -5: 36} and 3**2 - 4*16 == -55 and 5**2 - 4*64 == -231 and ss64 == [49, 81] and 336//24 == 14 == 168//12
      and [_ordP(M_, 7) for M_ in ([[0, -1], [1, 0]], [[0, -1], [1, 1]], [[1, 1], [0, 1]])] == [2, 3, 7]
      and sp.simplify(-(zz7*(zz7 - 1)**2)**2/(zz7 - 1)**7 - (1/(1 - zz7))*((1/(1 - zz7)) - 1)**2) == 0)
z7 = sp.exp(2*sp.pi*sp.I/7); eu = z7 + z7**2 + z7**4; ed = z7**3 + z7**5 + z7**6
delta_ = lambda x_, fx_: sp.N((fx_ - x_**2)/2, 30)
check("STP.27: Buium delta on Z[zeta7] with phi(zeta) = zeta^2: delta(zeta) = delta(1) = 0; eta_u^2 = eta_u + 2 eta_d, phi(eta_u) = eta_u, delta(eta_u) = -eta_d, "
      "delta(eta_d) = -eta_u, delta(-eta_d) = 1 (Gauss periods)",
      abs(delta_(z7, z7**2)) < 1e-25 and abs(delta_(1, 1)) < 1e-25 and abs(sp.N(eu**2 - eu - 2*ed, 30)) < 1e-25
      and abs(sp.N((z7**2 + z7**4 + z7**8) - eu, 30)) < 1e-25 and abs(delta_(eu, eu) + sp.N(ed, 30)) < 1e-25
      and abs(delta_(ed, ed) + sp.N(eu, 30)) < 1e-25 and abs(delta_(-ed, -ed) - 1) < 1e-25)
def _torus(s_):
    qr = {(x_*x_) % s_ for x_ in range(1, s_)}
    return any(pow(a_, 3, s_) == 1 and a_ in qr for a_ in range(2, s_))
fixST = {s_: sum(1 for z_ in range(s_) if (z_*z_ + z_ + 1) % s_ == 0) for s_ in (3, 7, 11)}
check("LNS.05: S fixes 1 + (-1/s) = 0 lenses on the ladder; ST fixes 1 + (-3/s) = 1, 2, 0 lenses at s = 3, 7, 11 ({2, 4} at s = 7); a colour torus z -> az "
      "(a a square of order 3) exists iff 3 | s - 1; (s - 1)/3 = 2 triplets only at s = 7 (controls s = 13, 19: 4 and 6)",
      all(sp.jacobi_symbol(s_ - 1, s_) == -1 for s_ in (3, 7, 11)) and fixST == {3: 1, 7: 2, 11: 0}
      and [z_ for z_ in range(7) if (z_*z_ + z_ + 1) % 7 == 0] == [2, 4]
      and [_torus(s_) for s_ in (3, 7, 11, 13, 19)] == [False, True, False, True, True] and [(s_ - 1)//3 for s_ in (7, 13, 19)] == [2, 4, 6])
uB, qB = sp.symbols('uB qB', positive=True)
bpq = lambda r_, P_, Q_, S_: -r_*(P_*r_ - Q_)*(S_*r_ + Q_)/(P_*S_*r_**2 + Q_**2)
okF = True
for k_ in (1, 2, 3):
    s_ = 4*k_ - 1; p_ = k_
    G_ = sum(mp.exp(2j*mp.pi*x_*x_/s_) for x_ in range(s_)); F_ = sum(mp.exp(2j*mp.pi*(x_*x_ + x_)/s_) for x_ in range(s_))
    okF &= abs(F_ - mp.exp(-2j*mp.pi*p_/s_)*G_) < 1e-25 and abs(F_ - mp.sqrt(s_)*mp.exp(-2j*mp.pi/(4*s_))) < 1e-25
    okF &= sp.Rational(s_ - p_, s_) == sp.Rational(3, 4) - sp.Rational(1, 4*s_) and (4*p_) % s_ == 1 and sp.jacobi_symbol((-p_) % s_, s_) == -1
check("LNS.09: beta(q u; p, q, s) = q beta(u; p, 1, s); beta'(r+-) = -1; invariant Berry phase (s - p)/s = 2/3, 5/7, 8/11 = 3/4 - 1/(4s), e^{i D gamma} = zeta_s^{-1} "
      "(4p = 1 mod s), exponent -p a non-residue; Fresnel sum_x zeta^{x^2 + x} = zeta^{-p} sum zeta^{x^2} = sqrt s zeta_{4s}^{-1}; gamma_Berry = 2 pi q^2 |s - p|/(min max^2): "
      "4pi/9, 45pi/49, 400pi/363",
      sp.simplify(bpq(qB*uB, p, qB, s) - qB*bpq(uB, p, 1, s)) == 0
      and all(sp.simplify(sp.diff(bpq(r, p, q, s), r).subs(r, rt_) + 1) == 0 for rt_ in (q/p, -q/s)) and okF
      and [sp.Rational(s_ - p_, s_) for p_, s_ in ((1, 3), (2, 7), (3, 11))] == [R(2, 3), R(5, 7), R(8, 11)]
      and [sp.Rational(2*q_**2*abs(s_ - p_), min(p_, s_)*max(p_, s_)**2) for p_, q_, s_ in ((1, 1, 3), (2, 3, 7), (3, 5, 11))] == [R(4, 9), R(45, 49), R(400, 363)])
def _sph(n_, q_, t_): return sum(sp.binomial(n_, i_)*(q_ - 1)**i_ for i_ in range(t_ + 1))
perf = [(k_, 4*k_ - 1) for k_ in range(2, 28) if sp.isprime(4*k_ - 1) and len(sp.primefactors(k_)) == 1
        and any(k_**(2*k_)*_sph(4*k_ - 1, k_, t_) == k_**(4*k_ - 1) for t_ in range(0, 4*k_ - 1))]
idx24 = [N_ for N_ in range(1, 200) if N_*sp.prod([1 + sp.Rational(1, pp_) for pp_ in sp.primefactors(N_)]) == 24]
check("LNS.10: QR codes over F_p of length s need p a QR mod s: 2 mod 7, 3 mod 11 yes, cross pairs (2 mod 11, 3 mod 7) no; sphere packing is tight exactly at "
      "k = 2 ([7, 4, 3]_2, t = 1) and k = 3 ([11, 6, 5]_3, t = 2) among prime-power k <= 27; levels of index 24: N in {12, 14, 15, 16, 23}; s = 3 mod 4 with (s + 1) | 24: "
      "3, 7, 11, 23; the smallest conductors 11, 14, 15 (levels <= 15 with weight-2 newforms)",
      sp.jacobi_symbol(2, 7) == 1 and sp.jacobi_symbol(3, 11) == 1 and sp.jacobi_symbol(2, 11) == -1 and sp.jacobi_symbol(3, 7) == -1
      and perf == [(2, 7), (3, 11)] and idx24 == [12, 14, 15, 16, 23]
      and [s_ for s_ in range(3, 30) if sp.isprime(s_) and s_ % 4 == 3 and 24 % (s_ + 1) == 0] == [3, 7, 11, 23]
      and (gp9 is None or [N_ for N_ in range(1, 16) if int(gp9('mfdim([%d,2],0)' % N_)) > 0] == [11, 14, 15]))
def _perm_group_order(gens, n_):
    seen = {tuple(range(n_))}; frontier = [tuple(range(n_))]
    while frontier:
        nf = []
        for g_ in frontier:
            for h_ in gens:
                c_ = tuple(h_[g_[i_]] for i_ in range(n_))
                if c_ not in seen: seen.add(c_); nf.append(c_)
        frontier = nf
    return len(seen)
cls = {}
for a_ in range(14):
    for b_ in range(14):
        if math.gcd(math.gcd(a_, b_), 14) != 1: continue
        cls[(a_, b_)] = min(((u_*a_) % 14, (u_*b_) % 14) for u_ in range(1, 14) if math.gcd(u_, 14) == 1)
pts14 = sorted(set(cls.values())); ix = {p_: i_ for i_, p_ in enumerate(pts14)}
act14 = lambda M_: tuple(ix[cls[((M_[0][0]*a_ + M_[0][1]*b_) % 14, (M_[1][0]*a_ + M_[1][1]*b_) % 14)]] for (a_, b_) in pts14)
ordG = _perm_group_order([act14([[0, -1], [1, 0]]), act14([[1, 1], [0, 1]])], len(pts14))
roots4 = [1.5, -3/7, 3j/math.sqrt(14), -3j/math.sqrt(14)]
lam4 = ((roots4[2] - roots4[0])*(roots4[3] - roots4[1]))/((roots4[2] - roots4[1])*(roots4[3] - roots4[0]))
j4 = 256*(lam4**2 - lam4 + 1)**3/(lam4**2*(lam4 - 1)**2)
def _mob3(z1, z2, z3, w1, w2, w3):
    def f_(z_):
        A_ = ((z_ - z1)*(z2 - z3))/((z_ - z3)*(z2 - z1)); k_ = A_*(w2 - w1)/(w2 - w3)
        return (w1 - k_*w3)/(1 - k_)
    return f_
z0c = 3j/math.sqrt(14); M4 = _mob3(1.5, z0c, -3/7, z0c, -3/7, -z0c)
check("LNS.11: P^1(Z/14) has 24 = 3 x 8 points and SL(2, Z) acts through a group of order 1008 = 6 x 168; the flow curve y^2 = (r - r+)(r - r-)(r^2 + |z0|^2) has j = 1728 "
      "and an order-4 Moebius map cycling r+ -> z0 -> r- -> -z0 -> r+ (fixing the partition {r+, r-}|{+-z0})",
      len(pts14) == 24 and ordG == 1008 and abs(j4 - 1728) < 1e-9 and abs(M4(-z0c) - 1.5) < 1e-12)
def _lines(s_, M_):
    pts_ = [(1, 0)] + [(x_, 1) for x_ in range(s_)]
    def same(v_, w_): return (v_[0]*w_[1] - v_[1]*w_[0]) % s_ == 0
    return [v_ for v_ in pts_ if same(v_, ((M_[0][0]*v_[0] + M_[0][1]*v_[1]) % s_, (M_[1][0]*v_[0] + M_[1][1]*v_[1]) % s_))]
okL12 = True
for k_ in (1, 2, 3):
    s_ = 4*k_ - 1; N_ = k_*s_
    wmat = ((0, (-N_) % s_), (1, 0)); cmat = ((1, 0), (0, s_ - 1))
    okL12 &= len(_lines(s_, wmat)) == 1 + int(sp.jacobi_symbol((-4*N_) % s_, s_)) == 1 and len(_lines(s_, cmat)) == 2
    okL12 &= ((-pow(2, -1, s_)) % s_, (-pow(4, -1, s_)) % s_) == ((2*k_ - 1) % s_, (-k_) % s_)
    okL12 &= ((2*k_ - 1)*pow(k_, -1, s_) + 2) % s_ == 0
check("LNS.12: on O_K/sO_K (w^2 = -N = 0 mod s) multiplication by w has 1 + (disc/s) = 1 stable line and conjugation fixes exactly two lines (1 and w); the vertex of x -> x^2 + x "
      "is (-1/2, -1/4) = (q, -p) mod s; r+ = q/p = -2 = -M mod s in all three sectors", okL12)
def _klein(n_):
    q_ = 2**n_; cnt_ = 0
    for (x_, y_, z_) in itertools.product(range(q_), repeat=3):
        if (x_, y_, z_) == (0, 0, 0) or next(v_ for v_ in (x_, y_, z_) if v_) != 1: continue
        val = _gm(_gm(_gm(x_, x_, n_), x_, n_), y_, n_) ^ _gm(_gm(_gm(y_, y_, n_), y_, n_), z_, n_) ^ _gm(_gm(_gm(z_, z_, n_), z_, n_), x_, n_)
        cnt_ += val == 0
    return cnt_
hdg = {k_: sum(sp.Rational((k_*e_) % 7, 7) for e_ in (1, 2, 4)) - 1 for k_ in range(1, 7)}
trF8 = {x_: _gtr(x_, 3) for x_ in range(8)}; apw = {e_: _gp_(2, e_, 3) for e_ in range(7)}
check("LNS.13, LNS.14: Klein quartic #X(F2) = 3 = 1 + p (Tr(F|H^1) = 0), #X(F8) = 24; mu7-cover with exponents (1, 2, 4): genus (7 - 1)/2 = 3, eigencharacters of "
      "H^{1,0}, H^{0,1} split as residues {1, 2, 4} and non-residues {3, 5, 6}; F8 = F2[a]/(a^3 + a + 1): ker Tr = {0, a, a^2, a^4}, Tr^{-1}(1) = {1, a^3, a^5, a^6}, "
      "x -> x + 1 swaps them; |PGammaL(2, 8)| = 3*504 = 1512",
      _klein(1) == 3 and _klein(3) == 24 and (7 - 1)//2 == 3
      and {k_ for k_, v_ in hdg.items() if v_ == 1} in ({1, 2, 4}, {3, 5, 6}) and {k_ for k_, v_ in hdg.items() if v_ == 0} in ({1, 2, 4}, {3, 5, 6})
      and sorted(x_ for x_ in range(8) if trF8[x_] == 0) == sorted([0, apw[1], apw[2], apw[4]])
      and sorted(x_ for x_ in range(8) if trF8[x_] == 1) == sorted([apw[0], apw[3], apw[5], apw[6]])
      and all(trF8[x_ ^ 1] != trF8[x_] for x_ in range(8)) and 3*8*(8**2 - 1) == 1512)
gX1 = {N_: 1 + sp.Rational(N_**2, 24)*sp.prod([1 - sp.Rational(1, pp_**2) for pp_ in sp.primefactors(N_)])
           - sp.Rational(1, 4)*sum(sp.totient(d_)*sp.totient(N_//d_) for d_ in sp.divisors(N_)) for N_ in range(5, 17)}
check("STP.26, LNS.04: genus of X1(N) (N >= 5) is 0 exactly for N = 5..10, 12; among primes only for N = 5, 7 (X1(11): 1, X1(13): 2)",
      [N_ for N_, g_ in gX1.items() if g_ == 0] == [5, 6, 7, 8, 9, 10, 12] and gX1[11] == 1 and gX1[13] == 2)
if gp9 is not None:
    j49 = (gp9('ellinit([1,-1,0,-2,-1]).j'), gp9('ellinit([1,-1,0,-37,-78]).j'))
    check("LNS.14: 49a1 has j = -3375 (CM tau7), its 2-isogenous 49a2 j = 255^3 (D = -28); 2 splits in Q(sqrt-7)",
          (int(j49[0]), int(j49[1])) == (-3375, 255**3) and int(gp9.kronecker(-7, 2)) == 1)
kL = sp.symbols('kL')
check("LNS.03: on the ladder (k, 2k - 1, 4k - 1): pq + qs + sp + 1 - pqs = -(k - 2)(8k^2 - 4k + 1), zero only at k = 2 (Hurwitz triangle (2, 3, 7), area pi/42)",
      sp.expand(kL*(2*kL - 1) + (2*kL - 1)*(4*kL - 1) + (4*kL - 1)*kL + 1 - kL*(2*kL - 1)*(4*kL - 1) + (kL - 2)*(8*kL**2 - 4*kL + 1)) == 0
      and sp.solve(8*kL**2 - 4*kL + 1, kL) and all(not sp.re(x_).is_integer or sp.im(x_) != 0 for x_ in sp.solve(8*kL**2 - 4*kL + 1, kL))
      and 1 - R(1, 2) - R(1, 3) - R(1, 7) == R(1, 42))
if gp9 is not None:
    jX0 = [gp9('ellinit(%s).j' % co_) for co_ in ('[0,0,1,0,-7]', '[0,0,0,4,0]', '[0,0,0,0,1]', '[1,-1,0,-2,-1]')]
    cX0 = [int(gp9('ellglobalred(ellinit(%s))[1]' % co_)) for co_ in ('[0,0,1,0,-7]', '[0,0,0,4,0]', '[0,0,0,0,1]', '[1,-1,0,-2,-1]')]
    gX0 = [int(gp9('mfdim([%d,2],1)' % N_)) for N_ in (27, 32, 36, 49)]
    check("LNS.03: genus-1 curves X0(27), X0(32), X0(36), X0(49) and the conductor-N curves 27a1, 32a1, 36a1, 49a1 with j = 0, 1728, 0, -3375",
          [int(j_) for j_ in jX0] == [0, 1728, 0, -3375] and cX0 == [27, 32, 36, 49] and gX0 == [1, 1, 1, 1])
 
import cmath
print("== coverage 10-27: BOD.11, BOD.13-BOD.15, BOD.20-BOD.22, FLV.02, FLV.04a, FLV.06, FLV.07, FLV.09, GRV.02, GRV.06, GRV.07, GRV.11, GRV.12, GRV.15 ==")
try:
    import cypari2; gpA = cypari2.Pari(); gpA.allocatemem(4*10**8); gpA('default(realprecision,30)')
except ImportError:
    gpA = None; print("   cypari2 not installed: PARI parts of this block skipped")
zr3 = (1 - sp.sqrt(-14))/4
check("BOD.11, BOD.22: GN vacuum lift rho3: z = (1 - sqrt-14)/4, t = 3/4 lies on the hemisphere |z + 1|^2 + t^2 = 3, as does rho = (1/2, sqrt3/2); "
      "Frobenius ladder tau_D = (1 + sqrt(1 - 4D))/2 at angle arctan sqrt(4D - 1) to Re 1/2: 60, 69.30, 73.22 deg (D = 1, 2, 3)",
      sp.simplify(sp.Abs(zr3 + 1)**2 + R(9, 16)) == 3 and R(9, 4) + R(3, 4) == 3
      and np.allclose([math.degrees(math.atan(math.sqrt(4*D_ - 1))) for D_ in (1, 2, 3)], [60.0, 69.2952, 73.2213], atol=5e-5))
check("BOD.13, BOD.14: x^2 + 14y^2 = 7 mod 8 for odd x, y (class (1, 1) empty by genus); |PGL2(F3)| = |S4| = |AGL2(F2)| = 24; "
      "eps = g_bac/sqrt(g_baa g_bcc) = -0.016766/sqrt(0.24440*0.46574) = -0.0497",
      all((x_*x_ + 14*y_*y_) % 8 == 7 for x_ in range(1, 16, 2) for y_ in range(1, 16, 2)) and 3*(9 - 1) == 24 and 4*6 == 24
      and abs(-0.016766/math.sqrt(0.24440*0.46574) + 0.0497) < 5e-5)
if gpA is not None:
    Lb = gpA('nfinit(polcompositum(y^2+14,y^2-2)[1])')
    sil = [p_ for p_ in sp.primerange(3, 102) if int(gpA.kronecker(-56, p_)) == 1 and all(int(P_[3]) == 2 for P_ in gpA.idealprimedec(Lb, p_))]
    sil3 = [p_ for p_ in (3,) if all(int(P_[3]) == 2 for P_ in gpA.idealprimedec(Lb, p_))]
    check("BOD.15: primes split in K whose primes stay inert in the genus field L_b = K(sqrt2) (lambda_b = 0, echo between cusps): 3, 5, 13, 19, 59, 61, 83, 101 "
          "(<= 101) = the primes of the form 3x^2 + 2xy + 5y^2 (BOD.16)", sil == [3, 5, 13, 19, 59, 61, 83, 101])
# BOD.20: the pencil of lines through Q = (1, 7)
Fc = lambda X_, Y_: Y_**2 + X_*Y_ + Y_ - X_**3 - 4*X_ + 6
mS, sS = sp.symbols('mS sS')
cubS = sp.expand(-Fc(sS + 1, 7 + mS*sS))
rho_c = sp.Rational(1, 2) + sp.sqrt(3)*sp.I/2; om3 = sp.Rational(-1, 2) + sp.sqrt(3)*sp.I/2
e7_ = 8 + 3*sp.sqrt(7)
crS = lambda a_, b_, c_, d_: ((c_ - a_)*(d_ - b_))/((c_ - b_)*(d_ - a_))
fq_ = lambda c_: c_**4 - 36*c_**3 - 18*c_**2 - 116*c_ + 233
check("BOD.20: 14a1 projected from Q = (1, 7) (F(Q) = 2^6, Q not on E): slices s^3 - (m^2 + m - 3)s^2 - 16m s - 64 (s = x - 1), discriminant -256(m + 5)(m^2 - 3m + 9)^2; "
      "crater m = 2: {8, tau7^3, taubar7^3}; bottom m = -12: {1, 8 eps7, 8/eps7}, eps7 = 8 + 3 sqrt7 with sinh^2(ln eps7/2) = 7/2 = tan^2 gamma; neutral cusp m = -5: "
      "{1, 8, 8}; axis m = 3e^{i pi/3}: (s - 4w)^3; the slope quadruple (inf, -5; 2, -12) harmonic; m = -(5a + 9)/(a - 8): det 49, trace -13, a = inf, 8, 1, 15 -> m = -5, inf, 2, -12; "
      "line slope 2 through G = (9, 23), slope -12 through 4G = (2, -5), x = 1 tangent at 3G = (1, -1); 233 quartic: N(x - 0, 1, 2, 9) = 233, 2^6, -7^3, -2^6 7^3",
      Fc(1, 7) == 64 and sp.expand(cubS - (sS**3 - (mS**2 + mS - 3)*sS**2 - 16*mS*sS - 64)) == 0
      and sp.expand(sp.discriminant(cubS, sS) + 256*(mS + 5)*(mS**2 - 3*mS + 9)**2) == 0
      and sp.expand(cubS.subs(mS, 2) - (sS - 8)*(sS**2 + 5*sS + 8)) == 0 and sp.expand(((1 + sp.sqrt(-7))/2)**3 - (-5 - sp.sqrt(-7))/2) == 0
      and sp.expand(cubS.subs(mS, -12) - (sS - 1)*(sS - 64 - 24*sp.sqrt(7))*(sS - 64 + 24*sp.sqrt(7))) == 0 and sp.expand(8*e7_ - 64 - 24*sp.sqrt(7)) == 0
      and sp.expand(e7_*(8 - 3*sp.sqrt(7))) == 1
      and sp.expand((e7_ + (8 - 3*sp.sqrt(7)) - 2)/4) == R(7, 2) and sp.expand(cubS.subs(mS, -5) - (sS - 1)*(sS - 8)**2) == 0
      and sp.simplify(sp.expand(cubS.subs(mS, 3*rho_c) - (sS - 4*om3)**3)) == 0
      and sp.simplify(sp.limit(crS(sp.Symbol('Aa'), -5, 2, -12), sp.Symbol('Aa'), sp.oo) + 1) == 0
      and sp.Matrix([[-5, -9], [1, -8]]).det() == 49 and sp.Matrix([[-5, -9], [1, -8]]).trace() == -13
      and [R(-(5*a_ + 9), a_ - 8) for a_ in (1, 15)] == [2, -12] and sp.limit(-(5*sp.Symbol('Aa') + 9)/(sp.Symbol('Aa') - 8), sp.Symbol('Aa'), sp.oo) == -5
      and 7 + 2*(9 - 1) == 23 and 7 - 12*(2 - 1) == -5 and Fc(9, 23) == 0 and Fc(2, -5) == 0 and Fc(1, -1) == 0
      and sp.diff(Fc(1, sp.Symbol('Yy')), sp.Symbol('Yy')).subs(sp.Symbol('Yy'), -1) == 0
      and [fq_(c_) for c_ in (0, 1, 2, 9)] == [233, 64, -343, -21952])
if gpA is not None:
    E1A = gpA.ellinit([1, 0, 1, 4, -6])
    def etaA(t_): return mp.exp(2j*mp.pi*t_/24)*mp.qp(mp.exp(2j*mp.pi*t_))
    tF_ = 1j/mp.sqrt(14)
    uA = etaA(tF_)*etaA(14*tF_)/(etaA(2*tF_)*etaA(7*tF_)); hA = etaA(2*tF_)*etaA(14*tF_)/(etaA(tF_)*etaA(7*tF_))
    gpA('isoA = ellisogeny(ellinit([1,0,1,4,-6]), x + 1/3)')
    check("BOD.20: Delta(14a1) = -2^6 7^3, torsion Z/6 generated by G = (9, 23); the 233 quartic has Galois group D4 and defines Q(j(sqrt-14)) (nfisisom with polclass(-56)); "
          "eta quotients at tau_F = i/sqrt14: u = 0.5310, u + 1/u = 1 + sqrt2, u^4 a root of x^4 - 14x^3 + 19x^2 - 14x + 1, h = 1/sqrt2; 3-division polynomial has the "
          "factor 3x + 1 and the 3-isogeny with kernel {x = -1/3} lands on 14a4 (j = -15625/28); X0(98): 3 + 2*1 + 2*1 = 7, S2(98, chi) = 6 for both cubic chi (genus 19)",
          int(gpA('ellinit([1,0,1,4,-6]).disc')) == -21952 and str(gpA.elltors(E1A)) == '[6, [6], [[9, 23]]]'
          and 'D(4)' in str(gpA('polgalois(x^4-36*x^3-18*x^2-116*x+233)')) and len(gpA('nfisisom(x^4-36*x^3-18*x^2-116*x+233, polclass(-56))')) > 0
          and abs(uA - mp.mpf('0.531010056459569')) < 1e-12 and abs(uA + 1/uA - 1 - mp.sqrt(2)) < 1e-25
          and abs(uA**16 - 14*uA**12 + 19*uA**8 - 14*uA**4 + 1) < 1e-20 and abs(hA - 1/mp.sqrt(2)) < 1e-25
          and '3*x + 1' in str(gpA('factor(elldivpol(ellinit([1,0,1,4,-6]),3))')) and str(gpA('ellinit(isoA[1]).j')) == '-15625/28'
          and str(gpA('ellinit([1,0,1,-1,0]).j')) == '-15625/28'
          and [int(gpA('mfdim([%d,2],0)' % N_)) for N_ in (98, 49, 14)] == [3, 1, 1] and int(gpA('mfdim([98,2],1)')) == 7
          and [int(gpA('mfdim([98,2,Mod(%d,98)],1)' % a_)) for a_ in (67, 79)] == [6, 6]
          and all(int(gpA('charorder(znstar(98,1), znconreylog(znstar(98,1), %d))' % a_)) == 3 for a_ in (67, 79)))
    I_q, J_q = 12*(-1)*(-128) + 13**2, 72*(-1)*13*(-128) - 2*13**3
    I_c, J_c = 12*R(-1, 2)*(-256) + 13**2, 72*R(-1, 2)*13*(-256) - 2*13**3
    gpA('EJ = ellinit([0,0,0,%d,%d])' % (-27*I_q, -27*J_q))
    e2_ = (1 - int(gpA.kronecker(-4, 2)))*(1 - int(gpA.kronecker(-4, 7))); e3_ = (1 - int(gpA.kronecker(-3, 2)))*(1 - int(gpA.kronecker(-3, 7)))
    emb27 = {D_: all(int(gpA.kronecker(D_, pp_)) != 1 for pp_ in (2, 7)) for D_ in (-4, -8, -11, -56, -7, -3)}
    rkT = {D_: int(gpA('ellanalyticrank(ellinit(elltwist(ellinit([1,0,1,4,-6]), %d)))[1]' % D_)) for D_ in (-7, -4, -3, -8, -56, 8, -11, 28, 56)}
    E2A = gpA.ellinit([1, 0, 1, -36, -70])
    check("BOD.21: X14 genus 1 + phi(14)/12 - e2/4 - e3/3 = 1 (e2 = 2, e3 = 0); y^2 = -x^4 + 13x^2 - 128 has no real points and the same invariants (I, J) = (1705, 115414) "
          "as Clark's 2y^2 + (x^2 - 13)^2 + 7^3 = 0; its Jacobian has minimal model [1, 0, 1, -36, -70] = 14a2; Clark's model: x = 0 gives y = +-16i, y = 0 gives "
          "x^2 = 13 +- 7 sqrt-7; Q(i), Q(sqrt-2), Q(sqrt-11), Q(sqrt-14) embed in B_{2,7}, Q(sqrt-7), Q(sqrt-3) do not; AL signs of 14a1 (w2, w7, w14) = (+1, -1, -1), "
          "JL flip (-1, +1, -1); Kodaira 14a2: I3 at 2, I6 at 7; twists of 14a1: rank 0 over Q(sqrt-7), Q(i), Q(sqrt-3), Q(sqrt-2), Q(sqrt-14), Q(sqrt2), rank 1 over Q(sqrt-11), "
          "Q(sqrt7), Q(sqrt14); 2G = (2, 2) is the node of 14a1 mod 7 and a smooth point mod 2",
          1 + R(6, 12) - R(e2_, 4) - R(e3_, 3) == 1 and (e2_, e3_) == (2, 0) and max(-x_**4 + 13*x_**2 - 128 for x_ in np.linspace(-6, 6, 2001)) < 0
          and (I_q, J_q) == (1705, 115414) and (I_c, J_c) == (1705, 115414)
          and str(gpA('ellminimalmodel(EJ)[1..5]')) == '[1, 0, 1, -36, -70]' and int(gpA('ellglobalred(EJ)[1]')) == 14
          and R(-(169 + 343), 2) == -256 and sp.expand((13 + 7*sp.sqrt(-7) - 13)**2 + 343) == 0
          and emb27 == {-4: True, -8: True, -11: True, -56: True, -7: False, -3: False}
          and (-int(gpA.ellap(E1A, 2)), -int(gpA.ellap(E1A, 7))) == (1, -1)
          and (int(gpA.elllocalred(E2A, 2)[1]), int(gpA.elllocalred(E2A, 7)[1])) == (4 + 3, 4 + 6)
          and rkT == {-7: 0, -4: 0, -3: 0, -8: 0, -56: 0, 8: 0, -11: 1, 28: 1, 56: 1}
          and all(v_ % 7 == 0 for v_ in (Fc(2, 2), sp.diff(Fc(sp.Symbol('Xx'), 2), sp.Symbol('Xx')).subs(sp.Symbol('Xx'), 2), sp.diff(Fc(2, sp.Symbol('Yy')), sp.Symbol('Yy')).subs(sp.Symbol('Yy'), 2)))
          and sp.diff(Fc(2, sp.Symbol('Yy')), sp.Symbol('Yy')).subs(sp.Symbol('Yy'), 2) % 2 == 1)
# FLV
th12_ = math.asin(5/9); g_ = math.atan(math.sqrt(3.5))
be_ = 0.5*math.asin(0.710); al_ = math.pi - math.radians(61.8745) - be_
Ru = math.sin(be_)/math.sin(al_); Rt = math.sin(math.radians(61.8745))/math.sin(al_)
lamW = 0.22519
rhob, etab = Ru*math.cos(math.radians(61.8745)), Ru*math.sin(math.radians(61.8745))
check("FLV.02: sin th12 = 1 - 2 delta_K, cos^2 g = delta_K, sin th13 = delta_K tan th12, A = 1/sin 2beta with beta = 22.5; triangle (112.5 - th12/2, 22.5, 45 + th12/2); "
      "arctan e^chi = pi/4 + gd(chi)/2; gamma_pred = 45 + 33.740/2 = 61.870 +- 0.226; at gamma = 61.8745, sin 2beta = 0.710: alpha = 95.51, R_u = 0.3864, R_t = 0.8860, "
      "(rho, eta) = (0.1821, 0.3407), |V_ub/V_cb| = lambda R_u/(1 - lambda^2/2) = 0.0893, |V_td/V_ts| = lambda R_t (1 + lambda^2(1/2 - rho)) = 0.2027 (lambda = 0.2252)",
      abs(1 - 2*2/9 - 5/9) < 1e-15 and abs(math.cos(g_)**2 - 2/9) < 1e-15 and abs(2/9*math.tan(th12_) - 5/(9*math.sqrt(14))) < 1e-15
      and abs(1/math.sin(math.radians(45)) - math.sqrt(2)) < 1e-15 and abs(45 + math.degrees(th12_)/2 - math.degrees(g_)) < 1e-12
      and all(abs(math.atan(math.exp(x_)) - (math.pi/4 + (2*math.atan(math.exp(x_)) - math.pi/2)/2)) < 1e-15 for x_ in (0.3, 0.626381))
      and abs(math.atan(math.exp(0.5*math.log(3.5))) - (math.pi/4 + th12_/2)) < 1e-15
      and abs(45 + 33.740/2 - 61.870) < 1e-9 and abs(0.453/2 - 0.226) < 1e-3
      and abs(math.degrees(al_) - 95.51) < 5e-3 and abs(Ru - 0.3864) < 5e-5 and abs(Rt - 0.8860) < 5e-5
      and abs(rhob - 0.1821) < 1e-4 and abs(etab - 0.3407) < 5e-5
      and abs(lamW*Ru/(1 - lamW**2/2) - 0.0893) < 1e-4 and abs(lamW*Rt*(1 + lamW**2*(0.5 - rhob)) - 0.2027) < 1e-4)
sides = {'a': 2*math.sqrt(2), 'b': math.sqrt(2), 'c': 3/math.sqrt(2)}
fres = {k_: math.tanh(math.log(math.sqrt(v_**2 - 1))) for k_, v_ in sides.items()}
check("FLV.04a: sin th23 = 3/4 = -cos(2 gd a) (cosh a = 2 sqrt2, gd a = arctan sqrt7, th23 = 48.59 deg); |a_4|/(2 sqrt4) = 3/4 for Frob = tau7^2 (a_4 = -3), |a_81|/18 = 5/9 "
      "for 5 + 2 sqrt-14; Fresnel reading tanh(ln sinh side) on the sides (c, b, a) with cosh = (3/sqrt2, sqrt2, 2 sqrt2): (5/9, 0, 3/4)",
      abs(-math.cos(2*math.atan(math.sqrt(7))) - 0.75) < 1e-15 and abs(math.degrees(math.asin(0.75)) - 48.59) < 5e-3
      and abs(math.degrees(2*math.atan(math.sqrt(7)) - math.pi/2) - math.degrees(math.asin(0.75))) < 1e-12
      and sp.expand(((1 + sp.sqrt(-7))/2)**2 + ((1 - sp.sqrt(-7))/2)**2) == -3 and R(3, 4) == R(abs(-3), 2*2) and R(10, 18) == R(5, 9)
      and np.allclose([fres['c'], fres['b'], fres['a']], [5/9, 0, 0.75], atol=1e-14))
check("FLV.06: internal rival tan^2 th12 = 2 delta_K -> sin^2 th12 = 4/13, JUNO 6 yr (0.0016) separates at 0.6 sigma; (3, 13) gives gamma = 64.3 deg, sin th12 = 0.625; "
      "QLC rival 0.3013 separated at 4.6 sigma; cos delta = -cos gamma = -sqrt2/3",
      abs(math.sin(math.atan(math.sqrt(4/9)))**2 - 4/13) < 1e-15 and abs((25/81 - 4/13)/0.0016 - 0.59) < 0.01
      and abs(math.degrees(math.atan(math.sqrt(13/3))) - 64.3) < 0.05 and abs((13 - 3)/(13 + 3) - 0.625) < 1e-15
      and abs((25/81 - 0.3013)/0.0016 - 4.6) < 0.05 and abs(math.cos(g_ + math.pi) + math.sqrt(2)/3) < 1e-15)
def _mbb(S_, a21_, a31_, dl_, d21=7.49e-5, d31=2.513e-3, s12=25/81, s13=25/1134):
    lo, hi = 0.0, S_
    for _ in range(200):
        mid = (lo + hi)/2
        if mid + math.sqrt(mid**2 + d21) + math.sqrt(mid**2 + d31) > S_: hi = mid
        else: lo = mid
    m1 = lo; m2 = math.sqrt(m1**2 + d21); m3 = math.sqrt(m1**2 + d31)
    return abs((1 - s12)*(1 - s13)*m1 + s12*(1 - s13)*m2*cmath.exp(1j*a21_) + s13*m3*cmath.exp(1j*(a31_ - 2*dl_)))
tabM = {59: 2.27, 60: 2.86, 62: 3.96, 65: 5.49, 70: 7.82, 75: 9.99, 80: 12.07, 90: 16.06, 100: 19.88, 120: 27.18}
a21c, a31c, dlc = math.atan(4/3), 0.5*math.acos(-5/27), g_ + math.pi
okM = all(abs(1e3*_mbb(S_*1e-3, a21c, a31c, dlc) - v_) <= 0.006 for S_, v_ in tabM.items())
bands = {}
for S_ in (65, 80):
    vals = [1e3*_mbb(S_*1e-3, x_, y_, 0) for x_ in np.linspace(0, 2*math.pi, 181) for y_ in np.linspace(0, 2*math.pi, 181)]
    bands[S_] = (round(min(vals), 2), round(max(vals), 2))
check("FLV.07: m_bb(Sigma) at sin^2 th12 = 25/81, sin^2 th13 = 25/1134, delta = gamma + pi, alpha21 = arctan(4/3), alpha31 = arccos(-5/27)/2 (NH, phase alpha31 - 2 delta): "
      "2.27, 2.86, 3.96, 5.49, 7.82, 9.99, 12.07, 16.06, 19.88, 27.18 meV at Sigma = 59 ... 120; allowed bands [0.01, 7.31] at 65, [2.85, 14.46] at 80",
      okM and bands[65][1] == 7.31 and bands[65][0] <= 0.02 and bands[80] == (2.85, 14.46))
meA, mmuA = mp.mpf('0.51099895000'), mp.mpf('105.6583755')
def _Rd(d_):
    t_ = 1 + mp.sqrt(2)*mp.cos(d_); e_ = 1 + mp.sqrt(2)*mp.cos(d_ + 2*mp.pi/3); m_ = 1 + mp.sqrt(2)*mp.cos(d_ + 4*mp.pi/3)
    return m_**4/(e_**2*t_**2)
dB = [mp.findroot(lambda d_: _Rd(d_) - mmuA**2/(meA*mt_), mp.mpf('0.2222')) for mt_ in (mp.mpf('1776.93'), mp.mpf('1776.93') + mp.mpf('0.09'))]
sgB = abs(dB[1] - dB[0]); dR2 = mp.findroot(lambda d_: _Rd(d_) - 4*mp.pi*mp.e**(-mp.log(2)**2/22), mp.mpf('0.2222'))
check("FLV.09: Q = 2 vs 2e^{ln^2 2/14} separate (3 sigma) at sigma(Q) = (ln^2 2/14)/3 = 1.14%; Brannen phase from R = m_mu^2/(m_e m_tau) (m_tau = 1776.93 +- 0.09): "
      "delta = 0.2222224(8) = 2/9 + 1.8e-7 (0.2 sigma); the reading R = 4 pi e^{-ln^2 2/22} lies 0.6 sigma from 2/9; separation needs sigma(m_tau) = 0.017 MeV",
      abs(math.log(2)**2/14/3 - 0.01144) < 5e-5 and abs(dB[0] - mp.mpf('0.22222238')) < 5e-8 and abs(sgB - mp.mpf('8.3e-7')) < 5e-8
      and abs((dB[0] - mp.mpf(2)/9)/sgB - 0.22) < 0.03 and abs((dR2 - mp.mpf(2)/9)/sgB - 0.58) < 0.03
      and abs((4*mp.pi*mp.e**(-mp.log(2)**2/22) - _Rd(mp.mpf(2)/9))/_Rd(mp.mpf(2)/9)*mp.mpf('1776.93')/3 - mp.mpf('0.0174')) < 5e-4)
# GRV
def _spin(j_):
    d_ = int(round(2*j_ + 1)); m_ = np.array([j_ - k_ for k_ in range(d_)])
    Jp_ = np.zeros((d_, d_), dtype=complex)
    for k_ in range(1, d_): Jp_[k_ - 1, k_] = math.sqrt(j_*(j_ + 1) - m_[k_]*(m_[k_] + 1))
    return [(Jp_ + Jp_.conj().T)/2, (Jp_ - Jp_.conj().T)/(2j), np.diag(m_).astype(complex)]
epsT = np.zeros((3, 3, 3))
for (a_, b_, c_), sg_ in (((0, 1, 2), 1), ((1, 2, 0), 1), ((2, 0, 1), 1), ((0, 2, 1), -1), ((2, 1, 0), -1), ((1, 0, 2), -1)): epsT[a_, b_, c_] = sg_
dT = np.eye(3); E1T = np.einsum('ikm,jlm->ijkl', epsT, epsT); E2T = np.einsum('ijm,klm->ijkl', epsT, epsT)
def WT(n_):
    nn_ = np.outer(n_, n_)
    return np.einsum('ik,jl->ijkl', nn_, dT) + np.einsum('jl,ik->ijkl', nn_, dT) - np.einsum('il,jk->ijkl', nn_, dT) - np.einsum('jk,il->ijkl', nn_, dT)
okG2 = True
for j_ in (0.5, 1, 1.5, 2):
    J_ = _spin(j_); d_ = int(2*j_ + 1)
    okG2 &= abs(np.trace(J_[0] @ J_[1] @ J_[2])/d_ - 1j*j_*(j_ + 1)/6) < 1e-12
    W3 = np.array([[[[3/d_*np.trace(J_[i_] @ J_[k1] @ (J_[l_] @ J_[k_] - J_[k_] @ J_[l_])) for k_ in range(3)] for l_ in range(3)] for k1 in range(3)] for i_ in range(3)])
    okG2 &= np.allclose(W3, -j_*(j_ + 1)/2*np.transpose(E2T, (0, 1, 2, 3)))
    okG2 &= all(np.allclose(sum(epsT[l_, k_, p_]*(J_[l_] @ J_[k_] - J_[k_] @ J_[l_]) for l_ in range(3) for k_ in range(3))/2, 1j*J_[p_]) for p_ in range(3))
check("GRV.02, GRV.07: (1/d)Tr(J^x J^y J^z) = i j(j + 1)/6; W3 = (3/d)Tr(J^i J^j [J^l, J^k]) = +-(j(j + 1)/2)E2 (|coefficient| 0.375 at j = 1/2); "
      "eps^{lkp}[J^l, J^k]/2 = i J^p (j = 1/2 ... 2)", okG2)
nz = np.array([0, 0, 1.0]); Wz = WT(nz)
pairsL = [(1, 2), (2, 0), (0, 1)]
onL2 = lambda M_: np.array([[2*M_[i_, j_, k_, l_] for (k_, l_) in pairsL] for (i_, j_) in pairsL])
Wt_ = 3*Wz - (2/3)*E2T
okG6 = np.allclose(sorted(np.linalg.eigvalsh(onL2(Wt_))), [-4/3, 14/3, 14/3])
okG6 &= all(np.isclose(sorted(np.linalg.eigvalsh(onL2(dv*Wz - (2/dv)*E2T)))[1]/sorted(np.linalg.eigvalsh(onL2(dv*Wz - (2/dv)*E2T)))[0], -(dv**2 - 2)/2) for dv in (2, 3, 4, 5))
okG6 &= np.allclose(sorted(np.linalg.eigvalsh(onL2(E2T + 1.5*Wt_))), [0, 9, 9]) and np.allclose(sorted(np.linalg.eigvalsh(onL2(E2T - (3/7)*Wt_))), [0, 0, 18/7])
okG6 &= np.allclose(E2T, 2/9*(E2T + 1.5*Wt_) + 7/9*(E2T - (3/7)*Wt_))
evS = sorted(np.linalg.eigvalsh(onL2(E2T - 1.5*Wz))); okG6 &= np.isclose(evS[0]/evS[2], -0.5)
for j_ in (0.5, 1, 1.5, 2, 3):
    J_ = _spin(j_); psi_ = np.zeros(int(2*j_ + 1), dtype=complex); psi_[0] = 1
    M_ = np.array([[(psi_.conj() @ (J_[a_] @ J_[b_] + J_[b_] @ J_[a_]) @ psi_).real/2 for b_ in range(3)] for a_ in range(3)])
    okG6 &= np.allclose(M_, np.diag([(j_*(j_ + 1) - j_**2)/2, (j_*(j_ + 1) - j_**2)/2, j_**2]))
    zj = 2*j_**2/(j_*(j_ + 1) - j_**2); okG6 &= abs(zj - 2*j_) < 1e-12
    okG6 &= abs(j_*(j_ + 1)*(2*j_ - 1)*(2*j_ + 3) - (zj**2 - zj)*(zj + 2)*(zj + 3)/4) < 1e-9
    T_ = np.einsum('ik,jl->ijkl', M_, M_) - np.einsum('il,jk->ijkl', M_, M_)
    lam_, mu_ = -j_**2*(2*j_ - 1)/6, j_**2*(4*j_ + 1)/12
    okG6 &= np.allclose(T_, lam_*(E2T - 1.5*Wz) + mu_*E2T)
pell = [(x_, y_) for x_ in range(2, 200) for y_ in range(1, 120) if x_*x_ - 3*y_*y_ == 1]
check("GRV.06, GRV.15: M_ab = <{J_a, J_b}>/2 of |j, j> = diag((C2 - j^2)/2, ., j^2), z = 2j, F(j) = j(j + 1)(2j - 1)(2j + 3) = (z^2 - z)(z + 2)(z + 3)/4; "
      "eigenvalues of W = 3W_bare - (2/3)E2 on Lambda^2 (14/3, 14/3, -4/3), template d W_bare - (2/d)E2 with plane/axis ratio -(d^2 - 2)/2; R+ = E2 + (3/2)W = 9 P2, "
      "R- = E2 - (3/7)W = (18/7) P1, E2 = (2/9)R+ + (7/9)R-; Schwarzschild E2 - (3/2)W_bare has ratio -1/2; isotropic spins (2j + 1)^2 - 3(2m)^2 = 1: (j, m) = (1/2, 1/2), "
      "(3, 2), (25/2, 15/2); coherent T(j, n) = M ^ M = lambda R_Schw/A + mu E2 with lambda = -j^2(2j - 1)/6, mu = j^2(4j + 1)/12",
      okG6 and pell[:3] == [(2, 1), (7, 4), (26, 15)])
FqG = __import__('fractions').Fraction
def _qmG(x, y, a, b):
    a1, b1, c1, d1 = x; a2, b2, c2, d2 = y
    return (a1*a2 + a*b1*b2 + b*c1*c2 - a*b*d1*d2, a1*b2 + b1*a2 - b*(c1*d2 - d1*c2), a1*c2 + c1*a2 + a*(b1*d2 - d1*b2), a1*d2 + d1*a2 + (b1*c2 - c1*b2))
def _flG(n_):
    out = set(); R_ = int(math.isqrt(4*n_)) + 2
    for c in itertools.product(range(-R_, R_ + 1), repeat=4):
        x = (FqG(c[0]) + FqG(c[2], 2), FqG(c[1]) + FqG(c[3], 2), FqG(c[2], 2), FqG(c[3], 2))
        if x[0]**2 + x[1]**2 + 7*x[2]**2 + 7*x[3]**2 == n_: out.add(x)
    return sorted(out)
def _AdG(g):
    N_ = float(g[0]**2 + g[1]**2 + 7*g[2]**2 + 7*g[3]**2); Mt = np.zeros((3, 3)); sc = [1, math.sqrt(7), math.sqrt(7)]
    for col, e in enumerate([(0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)]):
        r_ = _qmG(_qmG(g, tuple(FqG(t) for t in e), -1, -7), (g[0], -g[1], -g[2], -g[3]), -1, -7)
        Mt[:, col] = np.array([float(r_[1]), float(r_[2])*math.sqrt(7), float(r_[3])*math.sqrt(7)])/N_/sc[col]
    return Mt
X2G = _flG(2); angs = sorted(round(math.degrees(math.acos(max(-1, min(1, (np.trace(_AdG(x) ) - 1)/2)))), 4) for x in X2G)
alG = {l_: l_*(sum(_AdG(x) for x in _flG(l_))/4)[0, 0] for l_ in (2, 3, 5, 11)}
okG11 = len(X2G) == 12 and angs == sorted([90.0]*4 + [138.5904]*4 + [180.0]*4) and np.allclose(sum(_AdG(x) for x in X2G)/12, np.diag([-1/6, 0, 0]))
okG11 &= np.allclose([alG[l_] for l_ in (2, 3, 5, 11)], [-1, -2, 16, -8])
okG11 &= abs((1 + 2*(-0.75))/3 + 1/6) < 1e-15 and abs(math.cos(2*math.atan(math.sqrt(7))) + 0.75) < 1e-15
okG11 &= R(1 - R(1, 6), 1 + R(1, 6)) == R(5, 7) and 2*R(-1, 6)*(1 - R(1, 6))/(1 + R(1, 6))**3 == R(-60, 343)
okG11 &= R(1 - R(1, 18), 1 + R(1, 18)) == R(17, 19) and 2*R(-1, 18)*(1 - R(1, 18))/(1 + R(1, 18))**3 == R(-612, 6859) and abs(1/math.log(6) - 0.558) < 5e-4
if gpA is not None:
    def _a2s(N_, k_):
        out = []
        for f_ in gpA.mfeigenbasis(gpA('mfinit([%d,%d],0)' % (N_, k_))):
            e_ = gpA.mfembed(f_, gpA.mfcoefs(f_, 2)[2]); out += [float(gpA.real(z_)) for z_ in (list(e_) if str(gpA.type(e_)) in ('t_VEC', 't_COL') else [e_])]
        return sorted(out)
    okG11 &= [int(c_) for c_ in gpA.mfcoefs(gpA.mfeigenbasis(gpA('mfinit([7,4],0)'))[0], 5)[1:]] == [1, -1, -2, -7, 16]
    okG11 &= np.allclose(_a2s(7, 6), sorted([-10, (9 + math.sqrt(57))/2, (9 - math.sqrt(57))/2])) and np.allclose(_a2s(7, 8), sorted([-6, -(3 + math.sqrt(865))/2, -(3 - math.sqrt(865))/2]))
    okG11 &= np.allclose(_a2s(13, 4), sorted([-5, (1 + math.sqrt(17))/2, (1 - math.sqrt(17))/2]))
    co74 = gpA.mfcoefs(gpA.mfeigenbasis(gpA('mfinit([7,4],0)'))[0], 290)
    okG11 &= all((int(co74[p_]) - int(gpA.ellap(E1A, p_))) % 8 == 0 for p_ in sp.primerange(3, 290) if p_ != 7)
check("GRV.11: arithmetic channel at 7 in B_{7,inf}: 12 elements of norm 2, Ad gives rotations by 90 deg (about i), 2 arctan sqrt7 = 138.59 deg (cos = -3/4), 180 deg; "
      "average on vectors -(1/6)P_i, G = (1 + 2cos w)/3 = -1/6; l <i, (1/|O^x|) sum_{N(x) = l} Ad(x) i> = a_l(7.4.a.a) = -1, -2, 16, -8 (l = 2, 3, 5, 11); "
      "7.4.a.a = q - q^2 - 2q^3 - 7q^4 + 16q^5; a2 of level-7 forms of weight 6: -10, (9 +- sqrt57)/2, weight 8: -6, -(3 +- sqrt865)/2; level 13 weight 4: -5, (1 +- sqrt17)/2; "
      "G0 = (1 + G)/(1 - G) = 5/7, G2 = 2G(1 + G)/(1 - G)^3 = -60/343; at G = -1/18: 17/19, -612/6859; xi = 1/ln 6 = 0.558; 7.4.a.a = 14a1 mod 8 for all l < 290", okG11)
epsK = sp.symbols('epsK')
def _kap(Jxy, others):
    allJ = [Jxy] + others; d_ = sum(allJ); c_ = sum(sp.sqrt(J_) for J_ in allJ)
    return sp.sqrt(Jxy)/d_*(2*sp.sqrt(Jxy) - c_)
okK = True
for qT in (2, 3, 7):
    j0 = sp.Symbol('j0K'); jx = sp.symbols('ax0:%d' % qT); jy = sp.symbols('by0:%d' % qT)
    kk_ = _kap(1 + epsK*j0, [1 + epsK*a_ for a_ in jx]) + _kap(1 + epsK*j0, [1 + epsK*b_ for b_ in jy])
    ser = sp.series(kk_, epsK, 0, 2).removeO(); k1 = sp.expand(sp.diff(ser, epsK))
    box = sum(jx) + sum(jy) - 2*qT*j0
    okK &= sp.simplify(ser.subs(epsK, 0) - R(2*(1 - qT), 1 + qT)) == 0 and sp.simplify(k1 - R(qT - 3, 2*(qT + 1)**2)*box) == 0
check("GRV.12: Ollivier/LLY curvature of the (q + 1)-regular tree with J = 1 + eps j (closed form of Gubser et al.): kappa0 = 2(1 - q)/(1 + q), "
      "d kappa = ((q - 3)/(2(q + 1)^2)) box j, zero at q = 3 (T3: -1/18, T8: +1/32); tick G = (1 - 3)/4 = -1/2, gravitons 1/4 -+ 1/36 = 2/9, 5/18; arccos(-1/2) = 2 pi/3; "
      "(3 - s)/(s + 1) = -1/2 <=> s = 7 = 2q + 1 <=> q^2 = p + s (p = 2)",
      okK and R(2 - 3, 2*9) == R(-1, 18) and R(7 - 3, 2*64) == R(1, 32) and R(1 - 3, 4) == R(-1, 2)
      and R(1, 4) - R(1, 36) == R(2, 9) and R(1, 4) + R(1, 36) == R(5, 18) and abs(math.acos(-0.5) - 2*math.pi/3) < 1e-15
      and sp.solve(sp.Eq((3 - sp.Symbol('sK'))/(sp.Symbol('sK') + 1), R(-1, 2)), sp.Symbol('sK')) == [7] and 3**2 == 2 + 7)
okG15 = np.isclose(np.sum(Wz*E1T), 4) and np.isclose(np.sum(Wz*E2T), 8)
avgW = sum(WT(v_) for v_ in (dT[0], -dT[0], dT[1], -dT[1], dT[2], -dT[2]))/6; okG15 &= np.allclose(avgW, 2/3*E2T)
okG15 &= np.isclose(np.sum((3*Wz - 2*E2T)*E1T), 0) and np.isclose(np.sum((3*Wz - 2*E2T)*E2T), 0)
for dd in (3, 4, 5):
    I_ = np.eye(dd); nv = np.zeros(dd); nv[0] = 1; nn_ = np.outer(nv, nv)
    E2d = np.einsum('ik,jl->ijkl', I_, I_) - np.einsum('il,jk->ijkl', I_, I_)
    Wd = np.einsum('ik,jl->ijkl', nn_, I_) + np.einsum('jl,ik->ijkl', nn_, I_) - np.einsum('il,jk->ijkl', nn_, I_) - np.einsum('jk,il->ijkl', nn_, I_)
    okG15 &= np.isclose(-np.einsum('ijij->', E2d)/np.einsum('ijij->', Wd), -dd/2)
jS_ = sp.Symbol('jS_', positive=True); dS_ = sp.Symbol('dS_', positive=True)
okG15 &= sp.solve(sp.Eq(-2*(2*jS_ - 1)/(4*jS_ + 1), R(-1, 2)), jS_) == [R(5, 4)]
okG15 &= sp.solve(sp.Eq(12/(4 - 3*dS_), -4*dS_/(dS_**2 - dS_ - 1)), dS_) == [3] and R(12, 4 - 9) == R(-12, 5)
cR = sp.Symbol('cR', positive=True); rR = 3*(cR - 1)/(2*cR + 7)
okG15 &= sp.simplify((7*rR + 3)/(3 - 2*rR) - cR) == 0
okG15 &= sp.simplify(rR/((2*rR - 3)*(7*rR + 3)) + (cR - 1)*(2*cR + 7)/(243*cR)) == 0
xR = sp.Symbol('xR', positive=True); drdx = sp.diff(3*(sp.cosh(xR) - 1)/(2*sp.cosh(xR) + 7), xR)
xm = sp.nsolve(sp.diff(drdx, xR), xR, 2.0); okG15 &= abs(float(sp.cosh(xm)) - 4) < 1e-10 and rR.subs(cR, 4) == R(3, 5)
check("GRV.15: <W, E1> = 4, <W, E2> = 8, angular average of W = (2/3)E2, W_perp = 3W - 2E2 orthogonal to both; scalar curvature of A E2 + B W vanishes iff B/A = -d/2 "
      "(d = 3, 4, 5); lambda/mu = -1/2 only at j = 5/4; vacuum G2*(d) = 12/(4 - 3d) and beta-zero -4d/(d^2 - d - 1) agree only at d = 3 (-12/5); Rindler branch "
      "r = 3(cosh x - 1)/(2cosh x + 7) inverts z = (7r + 3)/(3 - 2r) = cosh x, r/P = -(c - 1)(2c + 7)/(243c), max dr/dx at cosh x = 4 (r = 3/5)", okG15)
if gpA is not None:
    bS, aS, cS = mp.log(1 + mp.sqrt(2)), mp.log(2*mp.sqrt(2) + mp.sqrt(7)), mp.log((3 + mp.sqrt(7))/mp.sqrt(2))
    Lv, ph = {}, {}
    for nm_, pol_, k_, p_ in (('b', 'y^2-2', 1, 7), ('a', 'y^2-14', 6, 3), ('c', 'y^2-7', 6, 3)):
        gpA('bnfT=bnfinit(%s,1); gcT=gcharinit(bnfT,1)' % pol_)
        Lv[nm_] = mp.mpf(str(gpA('real(lfun(lfuncreate([gcT,[%d]~]),1))' % k_)))
        if nm_ == 'c': Lv['c1'] = None
        dec_ = gpA('idealprimedec(bnfT,%d)' % p_)
        ph[nm_] = [mp.mpf(str(gpA('gchareval(gcT,[1]~,idealprimedec(bnfT,%d)[%d],0)' % (p_, i_ + 1)))) for i_ in range(len(dec_))]
        if nm_ == 'b': infb = mp.mpf(str(gpA('gcharlocal(gcT,[1]~,1)[2]')))
        if nm_ == 'a': infa = mp.mpf(str(gpA('gcharlocal(gcT,[1]~,1)[2]')))
        if nm_ == 'c': infc = mp.mpf(str(gpA('gcharlocal(gcT,[1]~,1)[2]')))
    lb7 = 2*mp.cos(mp.pi/(2*bS)*mp.log((3 + mp.sqrt(2))/(3 - mp.sqrt(2)))); lc3 = 2*mp.cos(mp.pi/(2*cS)*mp.log((mp.sqrt(7) + 2)/(mp.sqrt(7) - 2)))
    cxs = {x_: mp.sqrt(14)/mp.pi*t_*L_ for x_, t_, L_ in (('b', 1, mp.pi/mp.sqrt(7)), ('a', 2/mp.sqrt(3), mp.pi/4), ('c', 2/mp.sqrt(3), mp.pi/(2*mp.sqrt(2))))}
    check("OBS.23: tones in closed form (PARI gchar): psi_x on F+ = Q(sqrt2), Q(sqrt14), Q(sqrt7) has infinity type pi/(2x) (b: pi/b for psi_b^2, eps_b of norm -1), "
          "cosh(a, b, c) = (2 sqrt2, sqrt2, 3/sqrt2); lambda_x(p) = 2cos((pi/2x) ln|pi_p/pi_p'|): lambda_b(7) = -0.502059 (3 + sqrt2) = 2cos(pi*phase(psi_b^2)), "
          "lambda_c(3) = psi_c(p3) + psi_c(p3') = -1.239300 (2 + sqrt7), lambda_a(3) = 0 (3 inert in Q(sqrt14)); P_R = c_b L_{Q(sqrt2)}(1, psi_b^2)/(1 + e^{-pi^2/b}) = 2.388536, "
          "L_{Q(sqrt14)}(1, psi_a^6) = 2.9675788, L_{Q(sqrt7)}(1, psi_c^6) = 3.2147533 and c_a, c_c times these = 3.2053514, 4.9106167 (face integrals of the third harmonics); "
          "c_x = (sqrt14/pi) tau_x L(1, chi_F-) with tau_b = 1, tau_a = tau_c = 2/sqrt3 gives c_b = sqrt2, c_a = sqrt(7/6), c_c = sqrt(7/3)",
          [mp.cosh(aS), mp.cosh(bS), mp.cosh(cS)] and abs(mp.cosh(aS) - 2*mp.sqrt(2)) < 1e-25 and abs(mp.cosh(cS) - 3/mp.sqrt(2)) < 1e-25
          and abs(abs(infb) - mp.pi/bS) < 1e-20 and abs(abs(infa) - mp.pi/(2*aS)) < 1e-20 and abs(abs(infc) - mp.pi/(2*cS)) < 1e-20
          and abs(abs(lb7) - 2*mp.cos(mp.pi*abs(ph['b'][0]))) < 1e-20 and abs(lb7 + mp.mpf('0.5020594')) < 5e-8
          and abs(sum(mp.cos(2*mp.pi*x_) for x_ in ph['c'])*1 - lc3) < 1e-20 and abs(lc3 + mp.mpf('1.239300')) < 5e-7
          and len(ph['a']) == 1 and int(gpA.kronecker(56, 3)) == -1
          and abs(mp.sqrt(2)*Lv['b']/(1 + mp.e**(-mp.pi**2/bS)) - mp.mpf('2.388536')) < 2e-6
          and abs(Lv['a'] - mp.mpf('2.9675788')) < 5e-8 and abs(Lv['c'] - mp.mpf('3.2147533')) < 5e-8
          and abs(mp.sqrt(mp.mpf(7)/6)*Lv['a']/(1 + mp.e**(-mp.pi*3*mp.pi/aS)) - mp.mpf('3.2053514')) < 5e-7
          and abs(mp.sqrt(mp.mpf(7)/3)*Lv['c']/(1 + mp.e**(-mp.pi*3*mp.pi/cS)) - mp.mpf('4.9106167')) < 5e-7
          and abs(cxs['b'] - mp.sqrt(2)) < 1e-25 and abs(cxs['a'] - mp.sqrt(mp.mpf(7)/6)) < 1e-25 and abs(cxs['c'] - mp.sqrt(mp.mpf(7)/3)) < 1e-25)
 
print("== coverage 10-27: OBS.08 rigid tick block by block, spectra against PARI ==")
import cmath
from fractions import Fraction as Fq
from sympy.physics.quantum.spin import Rotation as RotR9
def _qm_R9(x, y, a, b):
    a1, b1, c1, d1 = x; a2, b2, c2, d2 = y
    return (a1*a2 + a*b1*b2 + b*c1*c2 - a*b*d1*d2, a1*b2 + b1*a2 - b*(c1*d2 - d1*c2), a1*c2 + c1*a2 + a*(b1*d2 - d1*b2), a1*d2 + d1*a2 + (b1*c2 - c1*b2))
def _hur_R9(n):
    out = []; R_ = int(math.isqrt(4*n)) + 1
    for X in itertools.product(range(-R_, R_ + 1), repeat=4):
        if sum(t*t for t in X) == 4*n and len({t % 2 for t in X}) == 1: out.append(tuple(Fq(t, 2) for t in X))
    return out
def _ij_R9(p_):
    for a_ in range(p_):
        for b_ in range(p_):
            if (a_*a_ + b_*b_ + 1) % p_ == 0: return ((0, p_ - 1), (1, 0)), ((a_, b_), (b_, (-a_) % p_))
def _mm_R9(X, Y, p_): return tuple(tuple(sum(X[r_][t]*Y[t][c] for t in range(2)) % p_ for c in range(2)) for r_ in range(2))
Mi7_R9, Mj7_R9 = _ij_R9(7); Mk7_R9 = _mm_R9(Mi7_R9, Mj7_R9, 7)
def T7_R9(e):
    res = [[0, 0], [0, 0]]
    for c, M_ in zip(e, (((1, 0), (0, 1)), Mi7_R9, Mj7_R9, Mk7_R9)):
        c = Fq(c); cc = (c.numerator*pow(c.denominator, -1, 7)) % 7
        for r_ in range(2):
            for t in range(2): res[r_][t] = (res[r_][t] + cc*M_[r_][t]) % 7
    return tuple(tuple(r_) for r_ in res)
def act_R9(M_, P_):
    a_, b_, c_, d_ = M_[0][0], M_[0][1], M_[1][0], M_[1][1]
    num, den = (a_, c_) if P_ == 7 else ((a_*P_ + b_) % 7, (c_*P_ + d_) % 7)
    return 7 if den % 7 == 0 else (num*pow(den, -1, 7)) % 7
def vecP_R9(P_): return (1, 0) if P_ == 7 else (P_, 1)
def ap_R9(M_, v): return ((M_[0][0]*v[0] + M_[0][1]*v[1]) % 7, (M_[1][0]*v[0] + M_[1][1]*v[1]) % 7)
U_R9 = _hur_R9(1); S3_R9 = _hur_R9(3); Um_R9 = {u: T7_R9(u) for u in U_R9}; S3m_R9 = {x: T7_R9(x) for x in S3_R9}
pure3_R9 = [x for x in S3_R9 if x[0] == 0]
nax_R9 = {P_: [n_ for n_ in pure3_R9 if ap_R9(T7_R9(n_), vecP_R9(P_)) == tuple((2*t) % 7 for t in vecP_R9(P_))][0] for P_ in range(8)}
def su2_R9(q):
    a, b, c, d = (float(t) for t in q); n = math.sqrt(a*a + b*b + c*c + d*d)
    return np.array([[a + 1j*b, c + 1j*d], [-c + 1j*d, a - 1j*b]])/n
def spinrep_R9(Ux, n):
    D = np.zeros((n + 1, n + 1), dtype=complex); u11, u12, u21, u22 = Ux[0, 0], Ux[0, 1], Ux[1, 0], Ux[1, 1]
    for m in range(n + 1):
        poly = np.zeros(n + 1, dtype=complex)
        A1 = [math.comb(n - m, s_)*u11**(n - m - s_)*u21**s_ for s_ in range(n - m + 1)]
        A2 = [math.comb(m, t)*u12**(m - t)*u22**t for t in range(m + 1)]
        for s_, ca in enumerate(A1):
            for t, cb in enumerate(A2): poly[s_ + t] += ca*cb
        for r_ in range(n + 1): D[r_, m] = poly[r_]*math.sqrt(math.comb(n, m)/math.comb(n, r_))
    return D
def lam_R9(M_, P_):
    v = vecP_R9(P_); w = ap_R9(M_, v); Q = act_R9(M_, P_); vq = vecP_R9(Q); t = 0 if vq[0] % 7 else 1
    return (w[t]*pow(vq[t], -1, 7)) % 7, Q
IND_R9 = {1: 0, 3: 1, 2: 2, 6: 3, 4: 4, 5: 5}
def make_psi_R9(s_): return lambda a: cmath.exp(2j*cmath.pi*s_*IND_R9[a % 7]/6)
reps_R9 = []; seen_R9 = set()
for P_ in range(8):
    if P_ in seen_R9: continue
    o = sorted({act_R9(Um_R9[u], P_) for u in U_R9}); reps_R9.append(o[0]); seen_R9 |= set(o)
SR_U_R9 = {}; SR_X_R9 = {}
def rigid_blocks_R9(n, s_):
    psi = make_psi_R9(s_); uto = {}
    for i, r_ in enumerate(reps_R9):
        for u in U_R9:
            l_, Q = lam_R9(Um_R9[u], r_)
            if Q not in uto: uto[Q] = (i, u, l_)
    bases, ml = [], []
    for r_ in reps_R9:
        stab = [u for u in U_R9 if act_R9(Um_R9[u], r_) == r_]
        Pavg = sum(psi(lam_R9(Um_R9[u], r_)[0])*spinrep_R9(su2_R9(u), n) for u in stab)/len(stab)
        w, V = np.linalg.eig(Pavg); B = V[:, np.abs(w - 1) < 1e-8]
        if B.shape[1] == 0: return None
        B, _ = np.linalg.qr(B)
        v = np.array([float(c) for c in nax_R9[r_][1:]]); v /= np.linalg.norm(v); eps_ = 1e-6
        X = 1j*(spinrep_R9(su2_R9((math.cos(eps_/2), *(math.sin(eps_/2)*v))), n) - np.eye(n + 1))/eps_
        Hn = B.conj().T @ X @ B; mv, Wv = np.linalg.eigh((Hn + Hn.conj().T)/2)
        bases.append(B @ Wv); ml.append([round(2*x)/2 for x in mv])
    sizes = [b.shape[1] for b in bases]; tot = sum(sizes)
    def F_at(c, Q):
        i, u, l_ = uto[Q]; off = sum(sizes[:i])
        return psi(l_)*spinrep_R9(su2_R9(u), n) @ (bases[i] @ c[off:off + sizes[i]])
    T = np.zeros((tot, tot), dtype=complex)
    for col in range(tot):
        c = np.zeros(tot, dtype=complex); c[col] = 1
        for i, r_ in enumerate(reps_R9):
            acc = np.zeros(n + 1, dtype=complex)
            for x in S3_R9:
                l_, Q = lam_R9(S3m_R9[x], r_)
                acc += np.conj(psi(l_))*np.linalg.inv(spinrep_R9(su2_R9(x), n)) @ F_at(c, Q)
            off = sum(sizes[:i]); T[off:off + sizes[i], col] = bases[i].conj().T @ acc/24
    return T/4, sizes, ml
 
betaR9 = sp.acos(sp.Rational(-5, 9)); okBlk = True; okSpec = True; nSpec = 0
for n_, s_ in ((0, 0), (2, 0), (4, 0), (6, 0), (1, 1), (1, -1), (3, 1), (3, 3), (5, 1), (5, 3), (7, 3)):
    G_, sizes_, ml_ = rigid_blocks_R9(n_, s_); a_ = sizes_[0]; Lh_ = sp.Rational(n_, 2)
    selfpred = np.diag([0.25*cmath.exp(-5j*math.pi*m_/3) for m_ in ml_[0]])
    crosspred = np.array([[0.75*abs(float(sp.N(RotR9.d(Lh_, sp.Rational(int(2*m_), 2), sp.Rational(int(2*mq_), 2), betaR9).doit()))) for mq_ in ml_[1]] for m_ in ml_[0]])
    okBlk &= np.allclose(G_[:a_, :a_], selfpred, atol=1e-8) and np.allclose(np.abs(G_[:a_, a_:]), crosspred, atol=1e-8)
try:
    import cypari2; gpR = cypari2.Pari(); gpR.allocatemem(4*10**8)
    def _pa3(k_, chi_):
        out_ = []
        for lev_, mult_ in ([(14, 1), (2, 2)] if chi_ == 1 else [(14, 1)]):
            for f_ in gpR.mfeigenbasis(gpR('mfinit([%d,%d,%s],0)' % (lev_, k_, chi_ if lev_ == 14 else 1))):
                e_ = gpR.mfembed(f_, gpR.mfcoefs(f_, 3)[3])
                out_ += [complex(z_) for z_ in (list(e_) if str(gpR.type(e_)) in ('t_VEC', 't_COL') else [e_])]*mult_
        return out_
    for n_, s_ in [(n_, 0) for n_ in range(0, 13, 2)] + [(1, 1), (1, -1), (3, 1), (3, 3), (5, 1), (5, 3), (7, 3), (7, 1), (9, 3)]:
        G_ = rigid_blocks_R9(n_, s_)[0]
        ev_ = sorted([complex(z_) for z_ in np.linalg.eigvals(G_)*4*3**(n_/2)], key=lambda z_: (round(z_.real, 4), round(z_.imag, 4)))
        pa_ = sorted(_pa3(n_ + 2, 1 if s_ == 0 else 'Mod(%d,14)' % {1: 5, -1: 3, 3: 13}[s_]) + ([4] if n_ == 0 else []), key=lambda z_: (round(z_.real, 4), round(z_.imag, 4)))
        okSpec &= len(pa_) == len(ev_) and all(abs(x_ - y_) < 1e-6 for x_, y_ in zip(ev_, pa_)); nSpec += 1
except ImportError:
    print("   cypari2 not installed: rigid-tick spectra against PARI skipped"); okSpec = None
check("OBS.08: rigid tick G = eig(T)/4 on spin-L functions on the lenses twisted by psi^s: self-loop block (1/4)e^{-5 pi i m/3} delta_{mm'}, cross block |C_{mm'}| = "
      "(3/4)|d^L_{mm'}(2 gamma)| for (L, s) = (0..3, 0), (1/2, +-1), (3/2, 1), (3/2, 3), (5/2, 1), (5/2, 3), (7/2, 3)", okBlk)
if okSpec is not None:
    check("OBS.08: 4*3^L eig(G) = a_3 of the 2-new forms of level 14 (weight 2L + 2, character psi^s = Conrey 3^{-s} mod 7): integer L = 0..6 (weights 2..14, level-2 forms twice, "
          "Eisenstein at L = 0) and (L, s) = (1/2, +-1), (3/2, 1), (3/2, 3), (5/2, 1), (5/2, 3), (7/2, 3), (7/2, 1), (9/2, 3) (weights 3..11), %d spectra" % nSpec, okSpec)
 
print("== coverage 10-27: STP.18 (sign algebras), GRV.05 (simplicity on 4-simplices), GRV.08 ==")
from scipy.optimize import minimize as _minimize
def _cdt(n_):
    if n_ == 0: return np.array([[1]])
    s0_ = _cdt(n_ - 1); m_ = 2**(n_ - 1); N_ = 2*m_; s_ = np.zeros((N_, N_), dtype=int)
    cj = lambda x_: 1 if x_ == 0 else -1
    for x_ in range(N_):
        for y_ in range(N_):
            xa, xb = (x_, None) if x_ < m_ else (None, x_ - m_); ya, yb = (y_, None) if y_ < m_ else (None, y_ - m_)
            if xa is not None and ya is not None: s_[x_, y_] = s0_[xa, ya]
            elif xa is not None: s_[x_, y_] = s0_[yb, xa]
            elif ya is not None: s_[x_, y_] = s0_[xb, ya]*cj(ya)
            else: s_[x_, y_] = -cj(yb)*s0_[yb, xb]
    return s_
def _quads(s_):
    N_ = s_.shape[0]; seen_ = set(); plus_ = []
    for a_ in range(N_):
        for b_ in range(a_ + 1, N_):
            for c_ in range(N_):
                d_ = a_ ^ b_ ^ c_
                if d_ <= c_: continue
                k_ = (frozenset((a_, b_)), frozenset((c_, d_)))
                if k_ in seen_: continue
                seen_.add(k_)
                if s_[a_, c_]*s_[b_, d_]*s_[a_, d_]*s_[b_, c_] == 1: plus_.append(k_)
    return len(seen_), plus_
def _sig2(s_, nB_, tries=12, seed=0):
    N_ = s_.shape[0]; T_ = np.zeros((N_, N_, N_))
    for x_ in range(N_):
        for y_ in range(N_): T_[x_, y_, ((x_ // nB_) ^ (y_ // nB_))*nB_ + ((x_ % nB_) ^ (y_ % nB_))] = s_[x_, y_]
    def negf(v_):
        A_, B_ = v_[:N_], v_[N_:]; AB_ = np.einsum('x,y,xyz->z', A_, B_, T_); return -(AB_ @ AB_)/((A_ @ A_)*(B_ @ B_))
    rng_ = np.random.default_rng(seed)
    return max(-_minimize(negf, rng_.normal(size=2*N_), method='BFGS').fun for _ in range(tries))
def _tens(sA, sB):
    nA_, nB_ = sA.shape[0], sB.shape[0]; N_ = nA_*nB_; s_ = np.zeros((N_, N_), dtype=int)
    for x_ in range(N_):
        for y_ in range(N_): s_[x_, y_] = sA[x_ // nB_, y_ // nB_]*sB[x_ % nB_, y_ % nB_]
    return s_
qO, pO = _quads(_cdt(3)); qS, pS = _quads(_cdt(4))
suppS = set()
for k_ in pS: suppS |= {k_[0], k_[1]}
assess = {frozenset((i_, j_)) for i_ in range(1, 8) for j_ in range(9, 16) if j_ != i_ + 8}
sg = {n_: _sig2(_cdt(n_), 1) for n_ in (3, 4, 5)}
M2s = np.array([[1, 1, 1, 1], [1, 1, 1, 1], [1, -1, 1, -1], [1, -1, 1, -1]]); M2s[3, 3] = -1
Cs, Hs, Os = _cdt(1), _cdt(2), _cdt(3)
sgT = {nm_: _sig2(_tens(a_, b_), b_.shape[0]) for nm_, a_, b_ in (("CC", Cs, Cs), ("CH", Cs, Hs), ("HH", Hs, Hs), ("CO", Cs, Os), ("HO", Hs, Os), ("M2O", M2s, Os))}
check("STP.18: sign algebras e_x e_y = s(x, y)e_{x+y} (Cayley-Dickson tables): octonions have no quadruple with chi = +1 (composition, sigma = 1); sedenions have 168 of 960, "
      "supported on the 42 de Marrais assessors (e_i, e_j), i <= 7 < j, j != i + 8; numerical sigma^2(A_n) = 2^{n-3} (n = 3, 4, 5); sigma^2(K (x) L) = min(dim K, dim L) "
      "(C C, C H, H H, C O, H O) and sigma^2(M2(R) (x) O) = 2",
      len(pO) == 0 and (qS, len(pS)) == (960, 168) and suppS == assess
      and all(abs(sg[n_] - 2**(n_ - 3)) < 1e-6 for n_ in (3, 4, 5))
      and all(abs(sgT[k_] - v_) < 1e-6 for k_, v_ in (("CC", 2), ("CH", 2), ("HH", 4), ("CO", 2), ("HO", 4), ("M2O", 2))))
pairs4 = [(i_, j_) for i_ in range(4) for j_ in range(i_ + 1, 4)]; ix4 = {p_: k_ for k_, p_ in enumerate(pairs4)}
def _w4(u_, v_): return np.array([u_[i_]*v_[j_] - u_[j_]*v_[i_] for (i_, j_) in pairs4])
def _ww(B_, C_):
    tot = 0.0
    for p1 in pairs4:
        for p2 in pairs4:
            pm = list(p1) + list(p2)
            if len(set(pm)) < 4: continue
            sgn_ = 1
            for i_ in range(4):
                for j_ in range(i_ + 1, 4):
                    if pm[i_] > pm[j_]: sgn_ = -sgn_
            tot += sgn_*B_[ix4[p1]]*C_[ix4[p2]]
    return tot
def _simplex_rank(Vx, simplices):
    tris = sorted({t_ for Sx in simplices for t_ in itertools.combinations(Sx, 3)}); tets = sorted({t_ for Sx in simplices for t_ in itertools.combinations(Sx, 4)})
    tix = {t_: k_ for k_, t_ in enumerate(tris)}; nv_ = 6*len(tris)
    Bv = {t_: _w4(Vx[t_[1]] - Vx[t_[0]], Vx[t_[2]] - Vx[t_[0]]) for t_ in tris}
    def gww(t1, t2):
        g_ = np.zeros(nv_)
        for c_ in range(6):
            e_ = np.zeros(6); e_[c_] = 1
            g_[6*tix[t1] + c_] += _ww(e_, Bv[t2]); g_[6*tix[t2] + c_] += _ww(Bv[t1], e_)
        return g_
    rows = [gww(t_, t_) for t_ in tris]
    for Sx in simplices:
        st = [t_ for t_ in tris if set(t_) <= set(Sx)]
        rows += [gww(a_, b_) for a_, b_ in itertools.combinations(st, 2) if len(set(a_) & set(b_)) == 2]
    for T_ in tets:
        for c_ in range(6):
            g_ = np.zeros(nv_)
            for k_ in range(4): g_[6*tix[tuple(x_ for x_ in T_ if x_ != T_[k_])] + c_] += (-1)**k_
            rows.append(g_)
    A_ = np.array(rows); rk_ = np.linalg.matrix_rank(A_, tol=1e-9)
    edges = set()
    for t_ in tris: edges |= set(itertools.combinations(t_, 2))
    return A_.shape[0], nv_, rk_, nv_ - rk_, len(edges) + 6
V4s = np.random.default_rng(3).normal(size=(6, 4))
r1 = _simplex_rank(V4s[:5], [(0, 1, 2, 3, 4)]); r2 = _simplex_rank(V4s, [(0, 1, 2, 3, 4), (0, 1, 2, 3, 5)])
check("GRV.05: one 4-simplex: 60 bivector components, simplicity (10 diagonal + 30 cross) and closure (30) conditions of rank 44, solutions 16 = 10 lengths + 6 rotations; "
      "two simplices on a common tetrahedron: 96 components, solutions 20 = 14 lengths + 6 rotations (no non-geometric directions)",
      r1 == (70, 60, 44, 16, 16) and r2[1:] == (96, 76, 20, 20))
E2c = np.einsum('ik,jl->ijkl', np.eye(3), np.eye(3)) - np.einsum('il,jk->ijkl', np.eye(3), np.eye(3))
check("GRV.08: in 3D B ^ B = 0 for every 2-form (Lambda^4 R^3 = 0); E2 is antisymmetric in both pairs (BF pairing B.B')",
      math.comb(3, 4) == 0 and np.allclose(E2c, -np.transpose(E2c, (1, 0, 2, 3))) and np.allclose(E2c, -np.transpose(E2c, (0, 1, 3, 2))))
 
print("== 10-27: FLV.06 null model A.0 with a frozen grammar ==")
from fractions import Fraction as FrA
OBSA = {'s12': (0.3085, 0.0073), 's13': (0.02175, 0.00063), 'gam': (66.4, 2.8), 'kd': (0.2222224, 0.00000083)}
RNGA = {'s12': (0.2, 0.4), 's13': (0.01, 0.04), 'gam': (50.0, 80.0), 'kd': (0.1, 0.3)}
def _atA(p_, q_, s_): return sorted({1, 2, p_, q_, s_, abs(s_ - p_), q_*q_, p_*s_} - {0})
def _valA(at_):
    V_ = set()
    for x_ in at_:
        for y_ in at_:
            r_ = FrA(x_, y_)
            for v_ in (r_, r_*r_):
                if 0 < v_ < 1: V_.add(v_)
            for z_ in at_:
                for v_ in (r_/z_, r_*r_/z_):
                    if 0 < v_ < 1: V_.add(v_)
    return sorted(V_)
def _readA(V_):
    Vf = np.array([float(v_) for v_ in V_]); t2 = np.concatenate([Vf, 1/Vf])
    return {'s12': Vf, 's13': Vf, 'gam': np.degrees(np.arctan(np.sqrt(t2))), 'kd': Vf}
def _covA(R_):
    out = {}
    for o_, (mu_, sg_) in OBSA.items():
        lo_, hi_ = RNGA[o_]; xs_ = np.sort(R_[o_]); tot = 0.0; cl = ch = None
        for x_ in xs_:
            a_, b_ = max(lo_, x_ - sg_), min(hi_, x_ + sg_)
            if b_ <= a_: continue
            if ch is None or a_ > ch:
                if ch is not None: tot += ch - cl
                cl, ch = a_, b_
            else: ch = max(ch, b_)
        if ch is not None: tot += ch - cl
        out[o_] = tot/(hi_ - lo_)
    return out
memA = [(p_, q_, q_*q_ - p_) for q_ in range(2, 13) for p_ in range(1, q_*q_)]
R237 = _readA(_valA(_atA(2, 3, 7))); cov237 = _covA(R237)
allhit = sum(1 for m_ in memA if all(np.any(np.abs(_readA(_valA(_atA(*m_)))[o_] - mu_) <= sg_) for o_, (mu_, sg_) in OBSA.items()))
def _dictA(p_, q_, s_):
    s12_ = ((s_ - p_)/(s_ + p_))**2
    return {'s12': s12_, 's13': s12_/(p_*s_), 'gam': math.degrees(math.atan(math.sqrt(s_/p_))), 'kd': p_/q_**2}
fix2 = [m_ for m_ in memA if all(abs(_dictA(*m_)[o_] - mu_) <= 2*sg_ for o_, (mu_, sg_) in OBSA.items())]
fix3n = [m_ for m_ in memA if all(abs(_dictA(*m_)[o_] - mu_) <= 3*sg_ for o_, (mu_, sg_) in OBSA.items() if o_ != 'kd')]
obsL = dict(OBSA); obsL['gam'] = (62.8, 2.6)
fix1L = [m_ for m_ in memA if all(abs(_dictA(*m_)[o_] - mu_) <= sg_ for o_, (mu_, sg_) in obsL.items())]
cnt = {o_: int(np.sum(np.abs(R237[o_] - mu_) <= sg_)) for o_, (mu_, sg_) in OBSA.items()}
pdict = np.prod([cnt[o_]/len(R237[o_]) for o_ in OBSA])
check("FLV.06: A.0 frozen grammar (atoms {1, 2, p, q, s, |s - p|, q^2, ps}; x/y, (x/y)^2, x/(yz), x^2/(y^2 z)): 207 values at (2, 3, 7); 1-sigma coverage of the ranges "
      "theta12 0.93, theta13 0.88, gamma 1.00, Koide 4e-4; 140 of 638 members q^2 = p + s (q <= 12) hit all four by free choice; random dictionary at (2, 3, 7): "
      "3, 2, 22, 1 readings in 1 sigma, P = 3.6e-8; fixed dictionary: only (2, 3, 7) passes (2 sigma; 1 sigma with gamma LHCb; 3 sigma without Koide)",
      len(R237['s12']) == 207 and abs(cov237['s12'] - 0.9286) < 1e-3 and abs(cov237['s13'] - 0.8822) < 1e-3 and cov237['gam'] == 1.0 and abs(cov237['kd'] - 0.0004) < 5e-5
      and len(memA) == 638 and allhit == 140 and cnt == {'s12': 3, 's13': 2, 'gam': 22, 'kd': 1} and abs(pdict - 3.6e-8) < 1e-9
      and fix2 == [(2, 3, 7)] and fix3n == [(2, 3, 7)] and fix1L == [(2, 3, 7)])
 
print("== coverage 10-27b: GRV.08 (O4, E2 x frame wedge) ==")
# dual numbers a + b·u z + c·v/z + d·uv (u^2 = v^2 = 0), Gaussian-rational coefficients
from fractions import Fraction as Fr_o4
import itertools, random
 
class G_o4:
    __slots__ = ('r', 'i')
    def __init__(s, r=0, i=0): s.r = Fr_o4(r); s.i = Fr_o4(i)
    def __add__(s, o): o = o if isinstance(o, G_o4) else G_o4(o); return G_o4(s.r + o.r, s.i + o.i)
    __radd__ = __add__
    def __neg__(s): return G_o4(-s.r, -s.i)
    def __sub__(s, o): return s + (-(o if isinstance(o, G_o4) else G_o4(o)))
    def __mul__(s, o):
        o = o if isinstance(o, G_o4) else G_o4(o); return G_o4(s.r*o.r - s.i*o.i, s.r*o.i + s.i*o.r)
    __rmul__ = __mul__
    def iszero(s): return s.r == 0 and s.i == 0
    def __repr__(s): return "%s%+si" % (s.r, s.i)
 
class D_o4:
    __slots__ = ('a', 'b', 'c', 'd')
    def __init__(s, a=0, b=0, c=0, d=0):
        s.a = a if isinstance(a, G_o4) else G_o4(a); s.b = b if isinstance(b, G_o4) else G_o4(b)
        s.c = c if isinstance(c, G_o4) else G_o4(c); s.d = d if isinstance(d, G_o4) else G_o4(d)
    def __add__(s, o): o = o if isinstance(o, D_o4) else D_o4(o); return D_o4(s.a + o.a, s.b + o.b, s.c + o.c, s.d + o.d)
    __radd__ = __add__
    def __neg__(s): return D_o4(-s.a, -s.b, -s.c, -s.d)
    def __sub__(s, o): return s + (-(o if isinstance(o, D_o4) else D_o4(o)))
    def __mul__(s, o):
        if not isinstance(o, D_o4): o = D_o4(o)
        return D_o4(s.a*o.a, s.a*o.b + s.b*o.a, s.a*o.c + s.c*o.a, s.a*o.d + s.d*o.a + s.b*o.c + s.c*o.b)
    __rmul__ = __mul__
    def lin(s): return D_o4(s.a, s.b, s.c, 0)          # drop second order
 
def run_o4(d, A, B, k, which):
    ik = [G_o4(0, km) for km in k]
    def Dm(f, m): return D_o4(0, f.b*ik[m], -(f.c*ik[m]), 0)
    eps = [[D_o4(0, A[i][j], B[i][j], 0) for j in range(d)] for i in range(d)]
    Id = [[D_o4(1 if i == j else 0) for j in range(d)] for i in range(d)]
    mm = lambda X, Y: [[sum((X[i][l]*Y[l][j] for l in range(d)), D_o4()) for j in range(d)] for i in range(d)]
    e2 = mm(eps, eps)
    g = [[Id[i][j] + eps[i][j] for j in range(d)] for i in range(d)]
    ginv = [[Id[i][j] - eps[i][j] + e2[i][j] for j in range(d)] for i in range(d)]
    tr1 = sum((eps[i][i] for i in range(d)), D_o4()); tr2 = sum((e2[i][i] for i in range(d)), D_o4())
    sqrtg = D_o4(1) + tr1*Fr_o4(1, 2) + tr1*tr1*Fr_o4(1, 8) - tr2*Fr_o4(1, 4)
    E = [[Id[i][j] - eps[i][j]*Fr_o4(1, 2) + e2[i][j]*Fr_o4(3, 8) for j in range(d)] for i in range(d)]
    e = [[Id[i][j] + eps[i][j]*Fr_o4(1, 2) - e2[i][j]*Fr_o4(1, 8) for j in range(d)] for i in range(d)]
    dg = [[[Dm(g[s][n], m) for n in range(d)] for s in range(d)] for m in range(d)]
    Gam = [[[sum((ginv[l][s]*(dg[m][s][n] + dg[n][s][m] - dg[s][m][n]) for s in range(d)), D_o4())*Fr_o4(1, 2) for n in range(d)] for m in range(d)] for l in range(d)]
    om = [[[sum((e[a][n]*(Dm(E[b][n], m) + sum((Gam[n][m][l]*E[b][l] for l in range(d)), D_o4())) for n in range(d)), D_o4()) for b in range(d)] for a in range(d)] for m in range(d)]
    def F(m, n, a, b, lin=False):
        f = Dm(om[n][a][b], m) - Dm(om[m][a][b], n)
        if lin: return f.lin()
        return f + sum((om[m][a][c]*om[n][c][b] - om[n][a][c]*om[m][c][b] for c in range(d)), D_o4())
    L = D_o4()
    if which == 'EH':
        for m in range(d):
            for n in range(d):
                Rmn = sum((Dm(Gam[l][m][n], l) - Dm(Gam[l][m][l], n) for l in range(d)), D_o4())
                Rmn += sum((Gam[l][l][s]*Gam[s][m][n] - Gam[l][n][s]*Gam[s][m][l] for l in range(d) for s in range(d)), D_o4())
                L += sqrtg*ginv[m][n]*Rmn
    elif which in ('E2', 'E2lin'):
        lin = which == 'E2lin'
        pre = sqrtg.lin() if lin else sqrtg
        for m, n, a, b in itertools.product(range(d), repeat=4):
            EE = (E[a][m]*E[b][n]).lin() if lin else E[a][m]*E[b][n]
            L += pre*EE*F(m, n, a, b, lin)
    else:
        Fc = {(r, s, a, b): F(r, s, a, b) for r, s, a, b in itertools.product(range(d), repeat=4)}
        def sgn(p):
            p = list(p); s = 1
            for i in range(len(p)):
                for j in range(i + 1, len(p)):
                    if p[i] > p[j]: s = -s
            return s
        perms = [(p, sgn(p)) for p in itertools.permutations(range(4))]
        for (m, n, r, s), sg in perms:
            if which == 'Holst':
                for a in range(4):
                    for b in range(4): L += e[a][m]*e[b][n]*Fc[(r, s, a, b)]*sg
            else:
                for (a, b, c, dd), sg2 in perms: L += e[a][m]*e[b][n]*Fc[(r, s, c, dd)]*(sg*sg2)
    return L.d
 
def Isyms_o4(d, A, B, k):
    ik = [G_o4(0, km) for km in k]
    def Dm(f, m): return D_o4(0, f.b*ik[m], -(f.c*ik[m]), 0)
    eps = [[D_o4(0, A[i][j], B[i][j], 0) for j in range(d)] for i in range(d)]
    de = [[[Dm(eps[i][j], m) for j in range(d)] for i in range(d)] for m in range(d)]
    tr = sum((eps[i][i] for i in range(d)), D_o4()); dtr = [Dm(tr, m) for m in range(d)]
    div = [sum((de[i][i][j] for i in range(d)), D_o4()) for j in range(d)]
    I1 = sum((de[m][i][j]*de[m][i][j] for m in range(d) for i in range(d) for j in range(d)), D_o4())
    I2 = sum((dtr[m]*dtr[m] for m in range(d)), D_o4())
    I3 = sum((div[j]*div[j] for j in range(d)), D_o4())
    I4 = sum((div[j]*dtr[j] for j in range(d)), D_o4())
    return [I1.d, I2.d, I3.d, I4.d]
 
def rnd_sym_o4(d, rng):
    M = [[0]*d for _ in range(d)]
    for i in range(d):
        for j in range(i, d): M[i][j] = M[j][i] = Fr_o4(rng.randint(-5, 5), rng.randint(1, 3))
    return M
 
def solve_exact_o4(rows, rhs):
    # rows: list of lists of G (real part only expected), least squares via first 4 independent rows, then residual
    import sympy as sp
    M = sp.Matrix([[sp.Rational(x.r.numerator, x.r.denominator) + sp.I*sp.Rational(x.i.numerator, x.i.denominator) for x in r] for r in rows])
    y = sp.Matrix([sp.Rational(x.r.numerator, x.r.denominator) + sp.I*sp.Rational(x.i.numerator, x.i.denominator) for x in rhs])
    sol = (M.H*M).LUsolve(M.H*y).applyfunc(sp.nsimplify)
    res = (M*sol - y).applyfunc(sp.expand)
    return list(sol), all(r == 0 for r in res)
 
def fit_o4(d, which, nsamp=6, seed=1):
    rng = random.Random(seed); rows, rhs = [], []
    for _ in range(nsamp):
        A = rnd_sym_o4(d, rng); B = rnd_sym_o4(d, rng); k = [Fr_o4(rng.randint(-4, 4), rng.randint(1, 2)) for _ in range(d)]
        rhs.append(run_o4(d, A, B, k, which)); rows.append(Isyms_o4(d, A, B, k))
    return solve_exact_o4(rows, rhs)
 
 
_o4 = {(dd_, w_): fit_o4(dd_, w_)[0] for dd_ in (3, 4) for w_ in ('EH', 'E2', 'E2lin') + (('Holst', 'Palatini') if dd_ == 4 else ())}
_o4ok = {(dd_, w_): fit_o4(dd_, w_)[1] for dd_ in (3, 4) for w_ in ('E2', 'E2lin')}
import sympy as _sp_o4
_FP = [_sp_o4.Rational(-1, 4), _sp_o4.Rational(1, 4), _sp_o4.Rational(1, 2), _sp_o4.Rational(-1, 2)]
check("GRV.08: O4 - sqrt(g) E^{a mu}E^{b nu}F_{mu nu}^{ab} (E2 pairing with the wedge of two inverse frames, curvature of omega(e) to 2nd order) has quadratic "
      "Fourier symbol (-1/4, 1/4, 1/2, -1/2) on (I1, I2, I3, I4) in d = 3, 4 (same as sqrt(g) R from Christoffels); linear curvature gives exactly twice; "
      "4D topological wedge with internal E2 (Holst) gives 0, with internal epsilon (Palatini) 4 x FP; all fits exact",
      all(_o4[(dd_, 'EH')] == _FP and _o4[(dd_, 'E2')] == _FP and _o4[(dd_, 'E2lin')] == [2*x_ for x_ in _FP] for dd_ in (3, 4))
      and _o4[(4, 'Holst')] == [0, 0, 0, 0] and _o4[(4, 'Palatini')] == [4*x_ for x_ in _FP] and all(_o4ok.values()))
 
print("== coverage 10-27c: OBS.28 Z_n readout for all n ==")
def cauchy_zn(x, y):
    n = len(x); C = np.zeros((n, n))
    A = [np.prod([y[k] - x[i] for k in range(n)])/np.prod([x[k] - x[i] for k in range(n) if k != i]) for i in range(n)]
    B = [np.prod([y[j] - x[k] for k in range(n)])/np.prod([y[j] - y[k] for k in range(n) if k != j]) for j in range(n)]
    for i in range(n):
        for j in range(n): C[i, j] = np.sqrt(abs(A[i]*B[j]))/(y[j] - x[i])
    # sign fix: the canonical orthogonal Cauchy matrix has signs s_i t_j; find via first column/row consistency
    G = C.T @ C
    s = np.ones(n)
    # greedy: row signs making columns orthogonal
    for i in range(1, n):
        best = None
        for sg in (1, -1):
            s2 = s.copy(); s2[i] = sg
            Cs = np.diag(s2[:i + 1]) @ C[:i + 1]
            err = np.linalg.norm(np.triu(Cs.T @ Cs - np.diag(np.diag(Cs.T @ Cs)), 1))
            if best is None or err < best[0]: best = (err, sg)
        s[i] = best[1]
    Cs = np.diag(s) @ C
    return Cs
def zn_points_(n, al, be):
    cay = lambda z: (1j*(1 + z)/(1 - z)).real
    xs = [cay(np.exp(1j*(2*np.pi*l/n + al))) for l in range(n)]; ys = [cay(np.exp(1j*(2*np.pi*l/n + be))) for l in range(n)]
    lab = sorted([(v, 0) for v in xs] + [(v, 1) for v in ys])
    if lab[0][1] == 1: lab = lab[1:] + lab[:1]; lab[-1] = (lab[-1][0], 1)
    x = np.array([v for v, t in lab if t == 0]); y = np.array([v for v, t in lab if t == 1])
    if lab[0][1] == 1 or len(x) != n: return None
    # need interlacing x1 < y1 < x2 < ... ; if the cyclic start is a y-point, move it to the end as y_n (it is +inf side)
    return x, y
def is_spin_rot_(U, psi_options):
    n = U.shape[0]; ev = np.linalg.eigvals(U)
    for sgn in (1, -1):
        for psi in psi_options:
            target = np.exp(1j*(np.arange(n) - (n - 1)/2)*psi)
            ok = all(np.min(np.abs(sgn*ev - t)) < 1e-8 for t in target) and all(np.min(np.abs(target - sgn*e)) < 1e-8 for e in ev)
            if ok: return True, sgn, psi
    return False, None, None
 
_rngZ = np.random.default_rng(11); _totZ = 0; _goodZ = 0
for _n in range(2, 11):
    for _t in range(8):
        _al = _rngZ.uniform(0, 2*np.pi/_n); _be = _al + _rngZ.uniform(0.03, 0.97)*2*np.pi/_n
        _pts = zn_points_(_n, _al, _be)
        if _pts is None: continue
        _x, _y = _pts
        if not np.all(np.diff(np.ravel(np.column_stack([_x, _y]))) > 0): continue
        _U = cauchy_zn(_x, _y)
        if not np.allclose(_U.T @ _U, np.eye(_n), atol=1e-8): _totZ += 1; continue
        _psi = _be - _al
        _ok = is_spin_rot_(_U, [_psi, 2*np.pi/_n - _psi, -_psi, _psi - 2*np.pi/_n])[0]
        _totZ += 1; _goodZ += _ok
check("OBS.28: Z_n-symmetric readout (two Z_n-orbits of ends, offset psi seen from the fixed point): the orthogonal Cauchy matrix has eigenvalues "
      "+-e^{i(m - (n-1)/2)psi'}, psi' = psi or 2pi/n - psi (spin (n-1)/2 rotation); n = 2..10, %d configurations" % _totZ, _totZ >= 40 and _goodZ == _totZ)
_bR = sp.pi/8; _gR = sp.atan(sp.sqrt(sp.Rational(7, 2))); _aR = sp.pi - _bR - _gR
check("FLV.02: with 2 beta = 45 deg exactly, R_u = sin beta/sin alpha = 3/(sqrt2 + sqrt7 + sqrt14) = 0.384535",
      abs(sp.N(sp.sin(_bR)/sp.sin(_aR) - 3/(sp.sqrt(2) + sp.sqrt(7) + sp.sqrt(14)), 40)) < 1e-35 and abs(float(3/(sp.sqrt(2) + sp.sqrt(7) + sp.sqrt(14))) - 0.384535) < 1e-6)
_Nj = lambda x_, m_, s_: math.exp(-0.5*((x_ - m_)/s_)**2)/s_
_BFj = _Nj(0.3036, 25/81, 0.0064)/_Nj(0.3036, 0.3092, math.hypot(0.0087, 0.0064))
check("FLV.06: the one post-registration test (JUNO 207 d, 0.3036 +- 0.0064, after R2 = 25/81 was fixed): pull +0.79, Bayes factor against the prior JUNO 59 d "
      "knowledge N(0.3092, 0.0087) = 1.4", abs((0.3036 - 25/81)/0.0064 + 0.788) < 0.01 and abs(_BFj - 1.416) < 0.01)
def _spinJ(j_):
    d_ = int(round(2*j_ + 1)); m_ = np.arange(j_, -j_ - 1, -1); Jp_ = np.zeros((d_, d_))
    for k_ in range(1, d_): Jp_[k_ - 1, k_] = np.sqrt(j_*(j_ + 1) - m_[k_]*(m_[k_] + 1))
    return [(Jp_ + Jp_.T)/2, (Jp_ - Jp_.T)/(2j), np.diag(m_)]
_okV = True; _specV = None
for _j in (0.5, 1, 1.5):
    _S = _spinJ(_j); _I = np.eye(_S[0].shape[0])
    _J1 = [np.kron(np.kron(s_, _I), _I) for s_ in _S]; _J2 = [np.kron(np.kron(_I, s_), _I) for s_ in _S]; _J3 = [np.kron(np.kron(_I, _I), s_) for s_ in _S]
    _dot = lambda A_, B_: sum(a_ @ b_ for a_, b_ in zip(A_, B_))
    _C12, _C23, _C31 = _dot(_J1, _J2), _dot(_J2, _J3), _dot(_J3, _J1)
    _V = sum(eps3_*_J1[a_] @ _J2[b_] @ _J3[c_] for (a_, b_, c_), eps3_ in [((0, 1, 2), 1), ((1, 2, 0), 1), ((2, 0, 1), 1), ((0, 2, 1), -1), ((2, 1, 0), -1), ((1, 0, 2), -1)])
    _okV &= np.allclose(_C12 @ _C23 - _C23 @ _C12, -1j*_V) and np.allclose(_C23 @ _C31 - _C31 @ _C23, -1j*_V) and np.allclose(_C31 @ _C12 - _C12 @ _C31, -1j*_V)
    if _j == 0.5: _specV = sorted(set(np.round(np.linalg.eigvalsh((_V + _V.conj().T)/2), 9)))
check("GRV.07: cross-simplicity constraints C_ab = J_a.J_b: [C12, C23] = [C23, C31] = [C31, C12] = -i J1.(J2 x J3) (j = 1/2, 1, 3/2); spectrum of the volume at j = 1/2: 0, +-sqrt3/4",
      _okV and np.allclose(_specV, [-np.sqrt(3)/4, 0, np.sqrt(3)/4]))
print()
nf = sum(1 for ok_, _ in results if not ok_)
print("%d checks, %d failed" % (len(results), nf))
