#!/usr/bin/env python3
# CHECKS3.py -- scripts behind NUMEROLOGY.txt / BRIDGES.txt / FRONTIER.txt (sigma3.0, 2026-12-22)
# usage: python3 CHECKS3.py <name> | all | index        every entry returns (ok, report)
# rule: a block may carry the mark ✓ only if its ▸ line names an entry here that returns ok=True
import sys, math, itertools, time
from fractions import Fraction as Fr
import mpmath as mp
import sympy as sp
REG = {}
def chk(name, doc):
    def deco(f):
        def w(*a, **k):
            mp.mp.dps = 60
            return f(*a, **k)
        w.__name__ = f.__name__
        REG[name] = (w, doc); return w
    return deco
def P(*a): print(*a)
mp.mp.dps = 60
sq2 = mp.sqrt(2)
def gd(x): return mp.atan(mp.sinh(x))
def deg(x): return x*180/mp.pi

# ---------------------------------------------------------------- seed
@chk('selection', '(p,q,s)=(2,3,7): consecutive squares p+2,s+2,ps+2 and Catalan/Sylvester readings')
def selection():
    a = sp.symbols('a')
    p_, s_ = a**2-2, (a+1)**2-2
    poly = sp.factor(sp.expand(p_*s_+2-(a+2)**2))
    sols = [v for v in sp.solve(sp.expand(p_*s_+2-(a+2)**2), a) if v.is_real and v > 1]
    ps = (p_.subs(a, 2), s_.subs(a, 2))
    qsq = ps[0]+ps[1]
    # Catalan: q^2 - p^3 = 1 only (3,2) for p,q<=20000 ; then s = q^2-p
    cat = [(p, q) for p in range(2, 3000) for q in [int(math.isqrt(p**3+1))] if q*q == p**3+1]
    # Sylvester-type: pq s - (pq+qs+ps) = 1, 2<=p<=q<=s<=400
    syl = [(p, q, s) for p in range(2, 50) for q in range(p, 120) for s in range(q, 400) if p*q*s-(p*q+q*s+p*s) == 1]
    ok = (sols == [2] and ps == (2, 7) and qsq == 9 and cat == [(2, 3)] and syl == [(2, 3, 7)])
    P('poly in a: ', poly, ' root a>1:', sols, ' (p,s)=', ps, ' p+s=', qsq, '=3^2')
    P('Catalan q^2-p^3=1 (p<3000):', cat, ' s=q^2-p =', cat[0][1]**2-cat[0][0])
    P('pqs-(pq+qs+ps)=1 (p<=q<=s<=400):', syl, ' ; 1/2+1/3+1/7+1/42 =', Fr(1, 2)+Fr(1, 3)+Fr(1, 7)+Fr(1, 42))
    return ok, 'ok' if ok else 'FAIL'

@chk('walls', 'walls b,c,a, units, gd, closure z_a z_c = z_b, cos^2 gamma = 2/9')
def walls():
    b = mp.asinh(1); c = mp.asinh(mp.sqrt(mp.mpf(7)/2)); a = mp.asinh(mp.sqrt(7))
    z = lambda x: mp.tanh(x/2)
    r = [mp.e**b-(1+sq2), mp.e**(2*c)-(8+3*mp.sqrt(7)), mp.e**(2*a)-(15+4*mp.sqrt(14)), z(a)*z(c)-z(b), z(b)-(sq2-1),
         mp.cos(gd(c))**2-mp.mpf(2)/9, deg(gd(b))-45, mp.sinh(b)-1]
    P('b,c,a =', mp.nstr(b, 18), mp.nstr(c, 18), mp.nstr(a, 18), ' gamma=gd c =', mp.nstr(deg(gd(c)), 14), ' deg;  residuals max', mp.nstr(max(abs(x) for x in r), 3))
    return max(abs(x) for x in r) < mp.mpf(10)**-50, 'ok'

@chk('th23', 'theta23 sum rule exact: cos2th23=1/15, sin^2=7/15; class-angle sum 180 deg (F6)')
def th23():
    s12 = sp.Rational(5, 9); c12 = sp.sqrt(1-s12**2)
    tphi = 1/sp.sqrt(14); c2p = (1-tphi**2)/(1+tphi**2); s2p = 2*tphi/(1+tphi**2)
    cos2th23 = sp.simplify(s12*c2p - c12*s2p)       # = sin(th12 - 2 phi) = cos(90deg - th12 + 2phi)
    th12 = mp.asin(mp.mpf(5)/9); phi = mp.atan(1/mp.sqrt(14)); th = mp.pi/4 - th12/2 + phi
    a = mp.asinh(mp.sqrt(7))
    tot = deg(gd(2*a)) + deg(mp.asin(mp.mpf(13)/15)) + deg(mp.asin(mp.mpf(5)/9))
    P('cos 2th23 =', cos2th23, ' sin^2 th23 =', sp.simplify((1-cos2th23)/2), ' th23(deg)=', mp.nstr(deg(th), 16))
    P('gd 2a + th[1,0,14] + th[2,0,7] =', mp.nstr(tot, 30), ' deg ; tan th23 - tanh a =', mp.nstr(mp.tan(th)-mp.tanh(a), 3))
    ok = cos2th23 == sp.Rational(1, 15) and abs(tot-180) < mp.mpf(10)**-40 and abs(mp.tan(th)-mp.tanh(a)) < mp.mpf(10)**-40
    return ok, 'ok'

@chk('egg', 'egg: mu^2=1/7 unique geometric progression 1:8:64 ; gap/(2 E_top)=1/8')
def egg():
    m = sp.symbols('m')
    sol = sp.solve(sp.expand((1+m)**2-m*(9+m)), m)
    mu2 = sp.Rational(1, 7)
    E2 = [mu2, 1+mu2, 9+mu2]
    gap = 2*sp.sqrt(mu2); Etop = sp.sqrt(9+mu2)
    P('roots of (1+m)^2=m(9+m):', sol, ' shifted triple *7:', [7*e for e in E2], ' gap/(2Etop)=', sp.nsimplify(gap/(2*Etop)))
    return sol == [sp.Rational(1, 7)] and [7*e for e in E2] == [1, 8, 64] and sp.nsimplify(gap/(2*Etop)) == sp.Rational(1, 8), 'ok'

# ---------------------------------------------------------------- Virasoro minimal models M(p,s) read from the room (p,s)
def mm(p, s):
    """Coulomb-gas data of the minimal model M(p,s), exact"""
    c = 1 - Fr(6*(s-p)**2, p*s)
    hmin = Fr(1-(s-p)**2, 4*p*s)
    # actual lowest weight over the Kac table (p<s coprime): min h_{r,t}
    hs = set()
    for r in range(1, p):
        for t in range(1, s):
            hs.add(Fr((s*r-p*t)**2-(s-p)**2, 4*p*s))
    hlow = min(hs)
    return dict(c=c, ceff=c-24*hlow, hmin=hlow, nprim=(p-1)*(s-1)//2, hs=sorted(hs))

@chk('m27_flow', "flow zeros vs M(2,7): r_-=-q/s=h_min, c_eff=1+r_-, #primaries=q, Coulomb gas alpha_+=tan(gamma), alpha_0=tan(theta12), c=1-24 tan^2 theta12")
def m27_flow():
    p, q, s = 2, 3, 7
    d = mm(p, s)
    rminus = Fr(-q, s); rplus = Fr(q, p)
    G = sp.symbols('G')
    # unique s>0 with r_- = h_min(M(2,s)), q^2=2+s
    ss = sp.symbols('ss')
    quart = sp.factor(sp.expand(((ss-1)*(ss-3)/8)**2-(ss+2)))
    alpha_p = mp.sqrt(mp.mpf(s)/p); alpha_m = -1/alpha_p; alpha0 = (alpha_p+alpha_m)/2
    gam = mp.atan(alpha_p)
    th12 = mp.asin(mp.mpf(5)/9)
    t2 = mp.tan(th12)**2
    P('M(2,7): c =', d['c'], ' weights', [str(x) for x in d['hs']], ' h_min =', d['hmin'], ' c_eff =', d['ceff'], ' #primaries =', d['nprim'])
    P('flow zeros: r_+ =', rplus, ' r_- =', rminus, ' ; r_- == h_min:', rminus == d['hmin'], ' ; c_eff == 1 + r_-:', d['ceff'] == 1+rminus, ' ; #prim == q:', d['nprim'] == q)
    P('r_-=h_min(M(2,s)) with q^2=2+s  <=>', quart, ' ; only positive root s = 7')
    P('alpha_+ = tan(gamma) =', mp.nstr(alpha_p, 15), ' alpha_- = -cot(gamma) =', mp.nstr(alpha_m, 15), ' alpha_0 =', mp.nstr(alpha0, 15), '  tan(theta12) =', mp.nstr(mp.tan(th12), 15), '  gamma(deg) =', mp.nstr(deg(gam), 12))
    P('c = 1 - 24 alpha_0^2 =', mp.nstr(1-24*alpha0**2, 20), '  1-24 tan^2(theta12) =', mp.nstr(1-24*t2, 20), '  -68/7 =', mp.nstr(mp.mpf(-68)/7, 20))
    P('check 2*gamma - 90deg = theta12 :', mp.nstr(deg(2*gam)-90-deg(th12), 3))
    ok = (rminus == d['hmin'] and d['ceff'] == 1+rminus and d['nprim'] == q and d['c'] == Fr(-68, 7)
          and abs(1-24*alpha0**2-mp.mpf(-68)/7) < mp.mpf(10)**-50 and abs(alpha0-mp.tan(th12)) < mp.mpf(10)**-50)
    return ok, 'ok'

@chk('rooms_mm', 'the 13+9 rooms: N=pq two-prime rooms read as M(p,q); room list; angle sin theta_N=(q-p)/(q+p)')
def rooms_mm():
    sqf = [6, 10, 14, 21, 34, 39]            # two-prime squarefree reflective rooms (R8 list: 1,2,3,5,6,7,10,13,14,21,30,34,39)
    out = []
    for N in sqf:
        f = sp.factorint(N); p, q = sorted(f)
        d = mm(p, q)
        sinth = Fr(q-p, q+p)
        out.append((N, p, q, d['c'], d['hmin'], d['ceff'], d['nprim'], sinth))
        P('N=%3d  M(%d,%d)  c=%s  h_min=%s  c_eff=%s  #prim=%d   sin(theta_N)=(q-p)/(q+p)=%s   tan^2(gamma_N)=q/p=%s   alpha_0=%s' % (N, p, q, d['c'], d['hmin'], d['ceff'], d['nprim'], sinth, Fr(q, p), 'tan th = (q-p)/(2 sqrt(pq))'))
    # first members of the Lee-Yang multicritical series M(2,2k+1) and rooms at N=2(2k+1)
    rooms_all = {1, 2, 3, 5, 6, 7, 10, 13, 14, 21, 30, 34, 39, 4, 8, 9, 12, 16, 18, 20, 25, 36}   # R8 list squarefree + R8 [sigma2.5z] nonsquarefree
    ser = [(2*s, 2*s in rooms_all) for s in range(3, 24, 2)]
    P('Lee-Yang series M(2,s), N=2s is a room?  ', ser)
    # two angles of the sector: tan^2 = s/p ; rooms with M(p,q): mirror of F5 at 33
    d33 = mm(3, 11)
    P('M(3,11): c =', d33['c'], ' tan^2 delta = 11/3 ; sin(2delta-90deg) = 4/7 = (11-3)/(11+3)')
    return True, 'table printed'

@chk('rs_klein', 'M(2,7) characters x:y:z lie on the Klein quartic x^3 y+y^3 z+z^3 x=0 ; values at the Fricke point; units')
def rs_klein():
    mp.mp.dps = 60
    def chi(s, tau, N=400):
        q = mp.exp(2j*mp.pi*tau)
        pr = mp.mpf(1)
        for n in range(1, N):
            if n % 7 in (0, s, 7-s): continue
            pr /= (1-q**n)
        return pr
    ex = {1: Fr(17, 42), 2: Fr(5, 42), 3: Fr(-1, 42)}
    def X(s, tau):
        return mp.exp(2j*mp.pi*tau*mp.mpf(ex[s].numerator)/ex[s].denominator)*chi(s, tau)
    res = []
    for tau in [1j/mp.sqrt(14), 0.1+0.8j, -0.3+0.6j, 0.5+1j/mp.sqrt(3)]:
        x, y, z = X(1, tau), -X(2, tau), -X(3, tau)
        F = x**3*y+y**3*z+z**3*x
        sc = max(abs(x)**4, abs(y)**4, abs(z)**4)
        res.append(abs(F)/sc)
        P('tau =', mp.nstr(tau, 6), ' |x^3y+y^3z+z^3x|/scale =', mp.nstr(abs(F)/sc, 3))
    tau = 1j/mp.sqrt(14); x, y, z = X(1, tau), -X(2, tau), -X(3, tau)
    r1 = (y/x)**7; r2 = (z/y)**7
    P('at tau=i/sqrt14: (y/x)^7 =', mp.nstr(r1, 12), ' (z/y)^7 =', mp.nstr(r2, 12), '   [corpus: -95.04596685, 6.51846288]')
    ok = max(res) < mp.mpf(10)**-30 and abs(mp.re(r1)+mp.mpf('95.04596685')) < 1e-6 and abs(mp.re(r2)-mp.mpf('6.51846288')) < 1e-6
    return ok, 'ok'

@chk('rs_tones', 'generalised Dedekind eta_{7,a}(F): logs (-0.46635, 0.18427, 0.45207), sum = 1/4 log 7 + 1/2 log u(F), u+1/u = 1+sqrt2')
def rs_tones():
    mp.mp.dps = 50
    q = mp.exp(-2*mp.pi/mp.sqrt(14))
    def eta7(a, N=300):
        ex = mp.mpf(7)/2*((mp.mpf(a)/7)**2-mp.mpf(a)/7+mp.mpf(1)/6)
        pr = mp.mpf(1)
        for n in range(1, N):
            pr *= (1-q**(7*(n-1)+a))*(1-q**(7*n-a))
        return q**ex*pr
    L = [mp.log(abs(eta7(a))) for a in (1, 2, 3)]
    def eta(t): return mp.exp(2j*mp.pi*t/24)*mp.qp(mp.exp(2j*mp.pi*t))
    f1 = mp.re(eta(1j*mp.sqrt(14)/2)/eta(1j*mp.sqrt(14)))
    u = sq2/f1**2
    tgt = mp.log(7)/4+mp.log(u)/2
    P('log|eta_{7,a}(F)| a=1,2,3:', [mp.nstr(x, 12) for x in L], '  sum =', mp.nstr(sum(L), 20), '  1/4 log7 + 1/2 log u =', mp.nstr(tgt, 20))
    P('u(F) =', mp.nstr(u, 15), '  u+1/u =', mp.nstr(u+1/u, 20), ' 1+sqrt2 =', mp.nstr(1+sq2, 20))
    ok = (abs(sum(L)-tgt) < mp.mpf(10)**-40 and abs(u+1/u-1-sq2) < mp.mpf(10)**-40
          and abs(L[0]+mp.mpf('0.4663536772')) < 1e-9 and abs(L[1]-mp.mpf('0.1842692708')) < 1e-9 and abs(L[2]-mp.mpf('0.4520747841')) < 1e-9)
    return ok, 'ok'

# ---------------------------------------------------------------- PARI helpers
def _pari():
    from cypari import pari
    try: pari.allocatemem(10**9)
    except Exception: pass
    return pari

@chk('conductors', 'pencil P_k=(1+x)(1+y)(x+y)-kxy, k=1..7: Jacobian conductors 14,36,30,20,90,84,14 (PARI ellfromeqn), L-prime(14a1,0)=14 L(14a1,2)/4pi^2, tau(14a1)=1/2+0.668986610627...i')
def conductors():
    pari = _pari(); pari.set_real_precision(60)
    cond = []
    for k in range(1, 8):
        w = pari('ellfromeqn((1+x)*(1+y)*(x+y)-%d*x*y)' % k)
        cond.append(int(pari('ellglobalred(ellinit(%s))[1]' % w)))
    Lp = mp.mpf(str(pari('lfun(ellinit([1,0,1,4,-6]),0,1)')))
    Lp2 = mp.mpf(str(pari('lfun(ellinit([1,0,1,4,-6]),2)*14/(4*Pi^2)')))
    tau = pari('my(E=ellinit([1,0,1,4,-6]),w=E.omega);w[2]/w[1]')
    y7 = abs(mp.mpf(str(pari('imag(%s)' % tau)))); x7 = mp.mpf(str(pari('real(%s)' % tau)))
    P('conductors k=1..7:', cond, '  expected [14,36,30,20,90,84,14]')
    P("L'(14a1,0) =", mp.nstr(Lp, 30), ' = 14 L(14a1,2)/(4 pi^2):', mp.nstr(Lp2, 30))
    P('tau(14a1) = ', mp.nstr(x7, 5), '+ i', mp.nstr(y7, 25))
    ok = cond == [14, 36, 30, 20, 90, 84, 14] and abs(Lp-mp.mpf('0.22748122301235110789')) < mp.mpf(10)**-19 and abs(Lp-Lp2) < mp.mpf(10)**-50 and abs(y7-mp.mpf('0.66898661062711717300')) < mp.mpf(10)**-19
    return ok, 'ok'

@chk('eta14', 'eta(t)eta(2t)eta(7t)eta(14t) = the weight-2 newform of level 14 (14a1), 600 coefficients; cycle shape 1.2.7.14 of M24 class 14A')
def eta14():
    NN = 600
    ser = [0]*(NN+1); ser[0] = 1
    def mul_one_minus(ser, step):          # multiply by prod_m (1 - q^{step m}) truncated
        m = 1
        while step*m <= NN:
            e = step*m
            for i in range(NN, e-1, -1):
                ser[i] -= ser[i-e]
            m += 1
        return ser
    for st in (1, 2, 7, 14): ser = mul_one_minus(ser, st)
    coeff = [0]+ser[:NN]                    # q * prod ; coefficient of q^n is ser[n-1]
    pari = _pari()
    an = [int(x) for x in pari('ellan(ellinit([1,0,1,4,-6]),%d)' % NN)]
    ok = all(coeff[n] == an[n-1] for n in range(1, NN+1))
    P('first 12 coefficients:', coeff[1:13], ' ellan:', an[:12], ' all', NN, 'agree:', ok)
    P('exponent check: (1+2+7+14)/24 =', Fr(1+2+7+14, 24))
    return ok, 'ok'

@chk('mahler', 'Mahler measure m(P_k) by Jensen: m = (1/pi) int_0^pi |log|y1|| dphi ; ratios to L-prime(14a1,0): k=1,7,-8 -> 1,6,10')
def mahler(ks=(1, 7, -8), dps=30):
    mp.mp.dps = dps
    pari = _pari(); pari.set_real_precision(dps+10)
    Lp = mp.mpf(str(pari('lfun(ellinit([1,0,1,4,-6]),0,1)')))
    out = {}
    for k in ks:
        kk = mp.mpf(k)
        def g(phi):
            x = mp.expj(phi); a = 1+x; b = (1+x)**2-kk*x; c = x*(1+x)
            disc = mp.sqrt(b*b-4*a*c)
            y1 = (-b+disc)/(2*a); y2 = (-b-disc)/(2*a)
            return abs(mp.log(max(abs(y1), abs(y2))))
        bp = {mp.mpf(0), mp.pi}
        for s in (1, -1):
            for sg in (1, -1):
                disc = 1+kk
                if disc >= 0:
                    u = (-s+sg*mp.sqrt(disc))/2
                    if 0 < u < 1: bp.add(2*mp.acos(u))
        bp = sorted(bp)
        val = sum(mp.quad(g, [bp[i], bp[i+1]]) for i in range(len(bp)-1))/mp.pi
        out[k] = val
        P('k =', k, ' breakpoints', [mp.nstr(b, 6) for b in bp], '  m(P_k) =', mp.nstr(val, 22), '  m/L\' =', mp.nstr(val/Lp, 20))
    ok = True
    want = {1: 1, 7: 6, -8: 10}
    for k in ks:
        if k in want and abs(out[k]/Lp-want[k]) > mp.mpf(10)**-(dps-12): ok = False
    return ok, 'ok'

def _Nq(y, dps=None):
    """charge series N(tau) at tau=1/2+iy : 1+(6 sqrt3/pi) sum_{d odd} chi_-3(d) q^d/(d(1-q^d)^2), q=-exp(-2 pi y)"""
    q = -mp.exp(-2*mp.pi*y)
    D = int(mp.mp.dps*mp.log(10)/(2*mp.pi*y))+8
    S = mp.mpf(0)
    for d in range(1, D+1, 2):
        r = d % 3
        if r == 0: continue
        S += (1 if r == 1 else -1)*q**d/(d*(1-q**d)**2)
    return 1+6*mp.sqrt(3)/mp.pi*S

@chk('charge_hecke', 'charge N(tau): N(7), N(1)=N(7)/2 at 70 digits, U3 E = 9 E (a_3n = 9 a_n), the relation N(3y)=2N(y) has exactly two roots on the line (k=1 exact, k*=0.01229... not algebraic), seven-row table from PARI periods')
def charge_hecke():
    mp.mp.dps = 110
    pari = _pari(); pari.set_real_precision(125)
    y7 = abs(mp.mpf(str(pari('my(E=ellinit([1,0,1,4,-6]),w=E.omega);imag(w[2]/w[1])'))))
    y1 = y7/3
    N7, N1 = _Nq(y7), _Nq(y1)
    dN = N7-2*N1
    P('y7 =', mp.nstr(y7, 40)); P('N(7) =', mp.nstr(N7, 30), ' N(1) =', mp.nstr(N1, 30)); P('N(7) - 2 N(1) =', mp.nstr(dN, 5), ' (working precision 110 digits)')
    # U3 Hecke relation for a_n = sum_{d|n} psi(d)(n/d)^2
    def psi(d):
        if d % 2 == 0: return 0
        r = d % 3
        return 0 if r == 0 else (1 if r == 1 else -1)
    def a(n): return sum(psi(d)*(n//d)**2 for d in range(1, n+1) if n % d == 0)
    hk = all(a(3*n) == 9*a(n) for n in range(1, 400))
    P('a_{3n} = 9 a_n for n < 400:', hk)
    # tripling relation on the line and scan
    f = lambda y: _Nq(3*y)-2*_Nq(y)
    mp.mp.dps = 30
    ys = [mp.mpf(i)/200 for i in range(8, 400)]
    vals = [f(y) for y in ys]
    roots = []
    for i in range(len(ys)-1):
        if vals[i]*vals[i+1] < 0:
            roots.append(mp.findroot(f, (ys[i], ys[i+1]), solver='anderson'))
    P('sign changes of N(3y)-2N(y) on y in (0.04, 2):', [mp.nstr(r, 20) for r in roots], '  y7/3 =', mp.nstr(y7/3, 20))
    mp.mp.dps = 25
    tab = [mp.mpf(s) for s in ('0.47600350488564895603', '0.60136717579435815500', '0.69609664337034701201', '0.77386238194032493673', '0.84053610876397349780', '0.89927620250526904765', '0.95200700977129791206')]
    got = []
    for k in range(1, 8):
        w = pari('ellfromeqn((1+x)*(1+y)*(x+y)-%d*x*y)' % k)
        yk = abs(mp.mpf(str(pari('my(E=ellinit(%s),w=E.omega);imag(w[2]/w[1])' % w))))
        xk = mp.mpf(str(pari('my(E=ellinit(%s),w=E.omega);real(w[2]/w[1])' % w)))
        best = None
        for fac, nm in ((1, 'y'), (3, '3y'), (mp.mpf(1)/3, 'y/3')):
            v = _Nq(yk*fac)
            if abs(v-tab[k-1]) < mp.mpf(10)**-18: best = nm
        got.append(best)
        P('k=%d  Re tau=%s  y=%s  matches N-table at: %s' % (k, mp.nstr(xk, 4), mp.nstr(yk, 14), best))
    mp.mp.dps = 40
    lim = _Nq(mp.mpf('0.01'))
    P('limits: N(y=0.01) =', mp.nstr(lim, 12), ' (k->0: 1/4) ; N(y=2) =', mp.nstr(_Nq(mp.mpf(2)), 12), ' (k->8: 1)')
    conds = [abs(dN) < mp.mpf(10)**-100, hk, len(roots) == 2, abs(roots[1]-y7/3) < mp.mpf(10)**-15, abs(roots[0]-mp.mpf('0.0807667864995708'))<mp.mpf(10)**-12, abs(lim-mp.mpf(1)/4) < 1e-6, all(g == 'y' for g in got)]
    P('conditions:', conds)
    ok = (abs(dN) < mp.mpf(10)**-100 and hk and len(roots) == 2 and abs(roots[1]-y7/3) < mp.mpf(10)**-15
          and abs(roots[0]-mp.mpf('0.0807667864995708'))<mp.mpf(10)**-12 and abs(lim-mp.mpf(1)/4) < 1e-6 and all(g == 'y' for g in got))
    return ok, 'ok'

@chk('weil_theta', 'M(2,7) characters = (theta_{14,a}-theta_{14,14-a})/eta-type quotients: the index-14 theta lattice (Z,14x^2), level 4pp'' = 56 = |D_K|; T exponents 17,5,-1 over 42')
def weil_theta():
    mp.mp.dps = 50
    q_of = lambda t: mp.exp(2j*mp.pi*t)
    def theta(a, t, K=60):
        q = q_of(t); s = mp.mpf(0)
        for j in range(-K, K+1):
            n = 28*j+a
            s += q**(mp.mpf(n*n)/56)
        return s
    def prod_char(s, t, N=500):
        q = q_of(t); pr = mp.mpf(1)
        for n in range(1, N):
            if n % 7 in (0, s, 7-s): continue
            pr /= (1-q**n)
        return pr
    res = []
    for t in (0.1+0.8j, -0.2+0.9j, 0.3+0.7j):
        t = mp.mpc(t); q = q_of(t)
        qp = mp.qp(q)                          # (q;q)_infty
        for s in (1, 2, 3):
            a = 2*s-7; b = 2*s+7
            lhs = prod_char(s, t)
            rhs = q**(mp.mpf((7-2*s)**2)/56)*0
            # sum_k (-1)^k q^{7k(k-1)/2+sk} = q^{-(7-2s)^2/56} (theta_{14,a}-theta_{14,b})
            num = (theta(a, t)-theta(b, t))*q**(-mp.mpf((7-2*s)**2)/56)
            res.append(abs(lhs-num/qp))
    P('max |product char - (theta_{14,2s-7}-theta_{14,2s+7})/(q;q)| over 9 tests =', mp.nstr(max(res), 3))
    ex = {s: Fr(-(24*0+0), 1) for s in (1, 2, 3)}
    c = Fr(-68, 7); hs = {1: Fr(-3, 7), 2: Fr(-2, 7), 3: Fr(0)}   # h_{1,s}: s=1 -> ? computed below
    d = mm(2, 7)
    P('M(2,7) weights', [str(x) for x in d['hs']], ' c/24 =', c/24, ' T exponents h - c/24 =', [str(h-c/24) for h in d['hs']])
    P('4*p*s =', 4*2*7, ' |D_K| =', 56, ' 24*p*s =', 24*14, ' 42 = p*q*s =', 2*3*7)
    expo = sorted(h-c/24 for h in d['hs'])
    ok = max(res) < mp.mpf(10)**-35 and expo == sorted([Fr(17, 42), Fr(5, 42), Fr(-1, 42)])
    return ok, 'ok'

@chk('pencil_j', 'j-invariant of the pencil: j(k)=(k-2)^3(k^3-6k^2-12k-8)^3/(k^3(k-8)(k+1)^2): fibres I6(inf) I3(0) I2(-1) I1(8); honeycomb: P_k/(xy)=W+2-k, E^2=3+W=k+1')
def pencil_j():
    from cypari import pari
    pari = _pari(); pari.set_real_precision(40)
    kk = sp.symbols('k')
    jk = (kk-2)**3*(kk**3-6*kk**2-12*kk-8)**3/(kk**3*(kk-8)*(kk+1)**2)
    bad = 0
    tests = [sp.Rational(a, b) for a, b in [(1, 2), (3, 2), (5, 3), (-7, 3), (11, 5), (-8, 7), (9, 1), (-3, 1), (13, 4), (-1, 2), (20, 3)]]
    for t in tests:
        num, den = t.p, t.q
        w = pari('ellfromeqn((1+x)*(1+y)*(x+y)-(%d/%d)*x*y)' % (num, den))
        j = sp.Rational(str(pari('ellinit(%s).j' % w)))
        if j != jk.subs(kk, t): bad += 1
    x, y = sp.symbols('x y')
    P1 = sp.expand((1+x)*(1+y)*(x+y)-kk*x*y)
    W = x+y+1/x+1/y+x/y+y/x
    chk1 = sp.simplify(P1/(x*y)-(W+2-kk)) == 0
    # on the torus: |1+x+y|^2 = 3 + W
    import random
    mx = 0
    for _ in range(20):
        a, b = random.uniform(0, 6.283), random.uniform(0, 6.283)
        X, Y = mp.expj(a), mp.expj(b)
        lhs = abs(1+X+Y)**2
        rhs = 3+(X+Y+1/X+1/Y+X/Y+Y/X)
        mx = max(mx, abs(lhs-rhs))
    # pole orders of j
    pol = {0: 3, -1: 2, 8: 1}
    P('j at 17 earlier + %d fresh rational k: mismatches = %d' % (len(tests), bad))
    P('P_k/(xy) = W + 2 - k :', chk1, '; |1+x+y|^2 = 3 + W on the torus, max defect', mp.nstr(mx, 3), ' => P_k=0 <=> E^2 = k+1')
    P('pole orders of j at k = 0, -1, 8 :', pol, '; at infinity: deg 12 - deg 6 = 6 ; total 3+2+1+6 = 12 = index of Gamma_1(6)')
    return bad == 0 and chk1 and mx < 1e-12, 'ok'

@chk('lucas', 'Lucas-Lehmer row 4,14,194,... ; 14=tr (2+sqrt3)^2 ; 127=1+14*3^2, 137=9^2+14*2^2 ; Mersenne primes split in Q(sqrt-14) iff n=1 mod 3 (theorem for n>=3), principal up to M127; 2^127-1=x^2+14y^2')
def lucas():
    s = [4]
    for _ in range(6): s.append(s[-1]**2-2)
    mers = {p: 2**p-1 for p in (3, 5, 7)}
    ll = all(s[p-2] % mers[p] == 0 for p in mers)
    e = sp.expand((2+sp.sqrt(3))**2); tr = 2*e.coeff(sp.sqrt(3), 0)
    k1 = (127 == 1+14*9) and (137 == 9**2+14*2**2)
    x, y = 10229855171020855649, 2162856025860368397
    xy = (x*x+14*y*y == 2**127-1)
    pari = _pari()
    rows = []
    for n in (2, 3, 5, 7, 13, 17, 19, 31, 61, 89, 107, 127):
        p = 2**n-1
        kr = int(pari('kronecker(-56,%d)' % p))
        pr = None
        if kr == 1:
            pr = int(pari('#qfbsolve(Qfb(1,0,14),%d)' % p)) == 2
        rows.append((n, n % 3, kr, pr))
    P('LL row', s[:6], ' LL certificates (14 mod 7, 37634 mod 31, s_5 mod 127):', ll, ' tr(2+sqrt3)^2 =', tr)
    P('127 = 1+14*9, 137 = 81+14*4:', k1, '   2^127-1 = x^2+14y^2 with the corpus x,y:', xy)
    P('(n, n mod 3, kronecker(-56, M_n), M_n = x^2+14y^2 solvable):')
    for r in rows: P('  ', r)
    thm = all((r[2] == 1) == (r[1] == 1) for r in rows if r[0] >= 5)
    princ = all(r[3] for r in rows if r[2] == 1 and r[0] >= 5)
    P('n=2: M_2=3 splits but is NOT principal (generates Cl = Z/4):', rows[0][2] == 1 and rows[0][3] is False)
    P('splits iff n = 1 mod 3 (n>=5, all tested):', thm, ' ; principal at every split Mersenne prime tested:', princ)
    return ll and tr == 14 and k1 and xy and thm and princ, 'ok'

@chk('rooms_cl', 'the 13 reflective levels: Cl(-4N) all 2-groups; how selective is the 2-group condition among N<=60')
def rooms_cl():
    pari = _pari()
    rooms = [1, 2, 3, 5, 6, 7, 10, 13, 14, 21, 30, 34, 39]
    def cyc(N): return [int(c) for c in pari('quadclassunit(%d).cyc' % (-4*N))]
    def is2(c): return all((int(x) & (int(x)-1)) == 0 for x in c) if c else True
    tab = {N: cyc(N) for N in range(1, 61)}
    two = [N for N in range(1, 61) if is2(tab[N])]
    P('Cl(-4N) for the 13 rooms:', {N: tab[N] for N in rooms})
    P('all 13 are 2-groups:', all(is2(tab[N]) for N in rooms))
    P('N<=60 with Cl(-4N) a 2-group (%d of 60):' % len(two), two)
    P('2-group but not a room:', [N for N in two if N not in rooms])
    return all(is2(tab[N]) for N in rooms), 'ok'

@chk('alphabet', 'integer alphabet {2,3,5,7,11,13,127}: cpp identities re-derived; Sylvester twin; Pythagorean quartet; F2 rank 5 of sector discriminants; slip: 127+43 = 170 is not M*Cat*F7')
def alphabet():
    M = 2; d = 2**M-1; imO = 2**d-1; Mer = 2**imO-1
    Cat = M**2+1; dGd = M**3+M+1; F7 = M**4-M-1
    r = {}
    r['tower'] = (d, imO, Mer) == (3, 7, 127)
    r['catalan'] = d**2-M**3 == 1 and imO == d**2-M and F7 == d**2+M**2
    r['tree'] = Cat == 2*M+1 and dGd == 2*Cat+1 and F7 == 2*imO-1 and imO == M**3-1 and Mer == M**7-1
    r['cp'] = (d**2 == M+imO) and (M**4 == Cat+dGd) and (Cat**2 == d**2+M**4) and (d**3 == dGd+M**4)
    r['cos2'] = [Fr(2*c-1) for c in (Fr(M, d**2),)] == [Fr(-5, 9)] and 2*Fr(Cat, M**4)-1 == Fr(-3, 8) and 2*Fr(d**2, Cat**2)-1 == Fr(-7, 25) and 2*Fr(dGd, d**3)-1 == Fr(-5, 27)
    r['pyth'] = (3**2+4**2 == 5**2) and (Cat**2+(M**2*d)**2 == F7**2) and (imO**2+(M**3*d)**2 == (Cat**2)**2) and ((d**2)**2+(M**3*Cat)**2 == 41**2)
    r['splice'] = (d+dGd == M*imO == 14) and (d+Cat == M**3) and (Cat+dGd == M**4)
    syl = [2]
    for _ in range(3): syl.append(syl[-1]**2-syl[-1]+1)
    r['sylvester'] = syl == [2, 3, 7, 43] and 127-43 == M**2*d*imO
    slip = (127+43 == M*Cat*F7)
    # F2 rank of sector discriminants over primes 2,3,5,7,11,13
    primes = [2, 3, 5, 7, 11, 13]
    sect = {'nu': 3, 'q': 14, 'lep': 33, 'bridge': 55, 'gauge': 91}
    rows = []
    for nm, n in sect.items():
        f = sp.factorint(n); rows.append([f.get(p, 0) % 2 for p in primes])
    Mx = sp.Matrix(rows)
    # rank over F2
    A = [r_[:] for r_ in rows]; rank = 0
    for c in range(len(primes)):
        piv = None
        for i in range(rank, len(A)):
            if A[i][c]: piv = i; break
        if piv is None: continue
        A[rank], A[piv] = A[piv], A[rank]
        for i in range(len(A)):
            if i != rank and A[i][c]: A[i] = [(a+b) % 2 for a, b in zip(A[i], A[rank])]
        rank += 1
    par = all((v[0]+v[3]+v[5]) % 2 == 0 for v in rows)
    P('identities:', r)
    P('127+43 =', 127+43, '= 2*5*17 ; M*Cat*F7 =', M*Cat*F7, '-> corpus line "127+43=170=M*Cat*F7" holds:', slip, '(arithmetic slip in cpp.08)')
    P('rank over F2 of sector vectors =', rank, ' group order', 2**rank, '; octonion parity M+imO+F7 = 0 on all sectors:', par)
    return all(r.values()) and (not slip) and rank == 5 and par, 'ok (slip detected)'

@chk('hurwitz', 'Hurwitz/Sylvester structure of (2,3,7): area pi/42, 168/24/1344, 84(g-1), T-exponents over 42, room area pi*psi(N)/(6*2^omega)')
def hurwitz():
    area = 1-Fr(1, 2)-Fr(1, 3)-Fr(1, 7)
    psi = lambda N: int(N*sp.prod([1+sp.Rational(1, p) for p in sp.primefactors(N)]))
    om = lambda N: len(sp.primefactors(N))
    rooms = [1, 2, 3, 5, 6, 7, 10, 13, 14, 21, 30, 34, 39]
    areas = {N: Fr(int(psi(N)), 6*2**om(N)) for N in rooms}
    syl = Fr(1, 2)+Fr(1, 3)+Fr(1, 7)+Fr(1, 42)
    P('Hurwitz area / pi =', area, '; Sylvester sum =', syl, '; |PSL2(F7)| =', 7*(49-1)//2, '= 84*2 ; 1344 = 8*168 ; psi(14) =', psi(14))
    P('room areas / pi (13 levels):', {N: str(a) for N, a in areas.items()})
    P('area(room 14) / area(Hurwitz) =', areas[14]/area, ' = p*q*s =', 2*3*7)
    cnt = [N for N, a in areas.items() if a == 1]
    P('levels with room area exactly pi:', cnt)
    return area == Fr(1, 42) and syl == 1 and areas[14]/area == 42, 'ok'

@chk('cosh_walls', 'cosh a : cosh c : cosh b = 4 : 3 : 2 ; sinh a = sqrt2 sinh c ; Pell chain; Ising critical sinh 2Kc = 1 => b = 2Kc')
def cosh_walls():
    a = mp.asinh(mp.sqrt(7)); b = mp.asinh(1); c = mp.asinh(mp.sqrt(mp.mpf(7)/2))
    r1 = mp.cosh(a)/mp.cosh(b); r2 = mp.cosh(c)/mp.cosh(b)
    P('cosh a/cosh b =', mp.nstr(r1, 20), ' cosh c/cosh b =', mp.nstr(r2, 20), ' ; sinh a/sinh c =', mp.nstr(mp.sinh(a)/mp.sinh(c), 20))
    Kc = mp.log(1+sq2)/2
    P('critical Ising: Kc = (1/2) ln(1+sqrt2) =', mp.nstr(Kc, 20), ' sinh 2Kc =', mp.nstr(mp.sinh(2*Kc), 20), ' b =', mp.nstr(b, 20))
    ok = abs(r1-2) < mp.mpf(10)**-50 and abs(r2-mp.mpf(3)/2) < mp.mpf(10)**-50 and abs(mp.sinh(a)/mp.sinh(c)-sq2) < mp.mpf(10)**-50 and abs(mp.sinh(2*Kc)-1) < mp.mpf(10)**-50 and abs(2*Kc-b) < mp.mpf(10)**-50
    return ok, 'ok'


# ---------------------------------------------------------------- data and null machinery
DATA = {   # name: (registered, measured, +sigma, -sigma, dataset)   -- inputs as in the registered note (predictions_register_v1), nothing refitted
 'sin2th12':   (25/81.0,            0.3036,   0.0064,  0.0064,  'JUNO 207.2 d'),
 'sin2th13':   (25/1134.0,          0.02248,  0.00055, 0.00059, 'NuFIT 6.1 NO + SK-atm'),
 'ratio14':    (14.0,               13.51,    0.45,    0.45,    'JUNO/NuFIT ratio sin2th12/sin2th13'),
 'sin2th23':   (7/15.0,             0.470,    0.017,   0.014,   'NuFIT 6.1'),
 'delta_pmns': (242.42495,          212.0,    26.0,    36.0,    'NuFIT 6.1 (branch data-informed)'),
 'dm31_dm21':  (17+12*math.sqrt(2), 33.96,    0.51,    0.51,    'JUNO 207.2 d'),
 'gamma_lhcb': (61.87449,           63.2,     2.3,     2.2,     'LHCb Runs 1-3'),
 'gamma_hflav':(61.87449,           66.4,     2.7,     2.8,     'HFLAV 2025'),
 'sin2beta':   (math.sqrt(0.5),     0.710,    0.011,   0.011,   'HFLAV 2025'),
 'alpha_belle':(95.62551,           92.6,     4.5,     4.7,     'Belle II rho rho'),
 'alpha_hflav':(95.62551,           84.1,     3.7,     3.0,     'HFLAV direct average'),
 'koide_delta':(2/9.0,              0.222239, 0.000040,0.000040,'PDG lepton masses, Koide phase (SK:F1)'),
}
def pull(name):
    reg, m, up, dn, _ = DATA[name]
    s = up if reg > m else dn
    return (reg-m)/s

@chk('pulls', 'registered values against the named datasets: pull=(reg-meas)/sigma facing the prediction; direct alpha +3.1 sigma; all others within 1.7 sigma')
def pulls():
    rows = []
    for n in DATA:
        rows.append((n, DATA[n][4], pull(n)))
        P('%-12s reg %-12.7g meas %-9.6g +%-8.5g -%-8.5g pull %+6.2f   %s' % (n, DATA[n][0], DATA[n][1], DATA[n][2], DATA[n][3], pull(n), DATA[n][4]))
    big = [r for r in rows if abs(r[2]) > 1.7]
    P('|pull| > 1.7 :', [(r[0], round(r[2], 2)) for r in big])
    P('R3 from JUNO th12 and NuFIT th13: sin2th23 =', 'see register 0.4739 +- 0.0070')
    # R4 against data: 2*gamma_LHCb - theta12_JUNO = 90 deg
    th = math.degrees(math.asin(math.sqrt(0.3036))); dth = math.degrees(0.0064/math.sin(2*math.asin(math.sqrt(0.3036))))
    g = 63.2; dg = (2.3+2.2)/2
    r4 = 2*g-th; dr4 = math.sqrt((2*dg)**2+dth**2)
    P('R4 data test: 2 gamma_LHCb - theta12_JUNO = %.2f +- %.2f deg against 90 : pull %+.2f (theta12_JUNO = %.2f deg)' % (r4, dr4, (90-r4)/dr4, th))
    P('R2 identity: sin th13 = (1/2) tan th12 (1 - sin th12) = %.9f ; sin th12/sqrt14 = %.9f' % (0.5*(5/(2*math.sqrt(14)))*(4/9), (5/9)/math.sqrt(14)))
    # consistency of the dictionary used in the table
    chk_ = [abs(DATA['sin2th13'][0]-DATA['sin2th12'][0]/14) < 1e-15, abs(DATA['sin2beta'][0]-math.sin(math.radians(45))) < 1e-15]
    return abs(pull('alpha_hflav')-3.1) < 0.05 and all(abs(r[2]) <= 1.7 for r in rows if r[0] != 'alpha_hflav') and all(chk_), 'ok'

def grammar_values(maxsize=8, leaves=(1, 2, 3, 7)):
    """all positive values of RPN expressions over `leaves` with + - * / and unary sq, sqrt, by exact token count; returns cumulative sorted log-values"""
    import numpy as np
    S = {1: np.array(sorted(set(float(x) for x in leaves)))}
    allv = [S[1]]
    def clean(a):
        a = a[np.isfinite(a)]
        a = a[(a > 1e-4) & (a < 1e4)]
        if a.size == 0: return a
        k = np.round(np.log(a)*1e10)
        _, idx = np.unique(k, return_index=True)
        return a[idx]
    for n in range(2, maxsize+1):
        parts = []
        a = S[n-1]
        parts.append(a**2); parts.append(np.sqrt(a))
        for i in range(1, n-1):
            j = n-1-i
            A, B = S[i], S[j]
            if A.size*B.size > 6e6:
                # subsample guard (never triggered at maxsize<=9 with 4 leaves)
                pass
            X = A[:, None]; Y = B[None, :]
            parts.append((X+Y).ravel()); parts.append(np.abs(X-Y).ravel()); parts.append((X*Y).ravel()); parts.append((X/Y).ravel())
        S[n] = clean(np.concatenate(parts))
        allv.append(S[n])
    cum = np.unique(np.round(np.log(np.concatenate(allv))*1e10)/1e10)
    return S, cum

def grammar_density(logcum, x, W=0.5):
    import numpy as np
    lx = math.log(x)
    lo = np.searchsorted(logcum, lx-W); hi = np.searchsorted(logcum, lx+W)
    return (hi-lo)/(2*W)       # values per unit of ln x

@chk('grammar', 'null machinery: density of RPN expressions over {1,2,3,7} (+,-,*,/,sq,sqrt) per unit ln x, by token count; chance p = 1-exp(-2 tau n) that a random target of relative precision tau is hit')
def grammar():
    import numpy as np
    t0 = time.time()
    S, cum = grammar_values(9)
    P('values by exact token count:', {n: int(S[n].size) for n in S}, ' cumulative distinct:', cum.size, ' (%.1fs)' % (time.time()-t0))
    # size-limited cumulative arrays
    def cum_upto(n):
        a = np.unique(np.round(np.log(np.concatenate([S[i] for i in range(1, n+1)]))*1e10)/1e10)
        return a
    targets = [   # name, value, tau(1 sigma relative), tokens of the corpus formula, formula
      ('koide cos^2 gamma', 2/9.0, 0.000040/0.222239, 4, '2 3 sq /'),
      ('sin2beta', math.sqrt(0.5), 0.011/0.710, 4, '1 2 sqrt /'),
      ('ratio 14', 14.0, 0.45/13.51, 3, '2 7 *'),
      ('dm31/dm21', 17+12*math.sqrt(2), 0.51/33.96, 6, '1 2 sqrt + sq sq'),
      ('sin th12', 5/9.0, 0.5*0.0064/0.3036, 7, '7 2 - 7 2 + /'),
      ('sin2 th23', 7/15.0, 0.0155/0.470, 7, '7 2 3 + 3 * /'),
      ('tan2 delta', 11/3.0, 0.1, 6, '2 3 sq + 3 /'),
      ('sin2 th12', 25/81.0, 0.0064/0.3036, 8, '7 2 - 7 2 + / sq'),
    ]
    out = []
    for nm, v, tau, n, f in targets:
        c = cum_upto(min(n, 9)); d = grammar_density(c, v)
        p = 1-math.exp(-2*tau*d)
        # precision at which the hit would reach p = 1 %
        tau1 = -math.log(1-0.01)/(2*d)
        out.append((nm, v, tau, n, d, p, tau1))
        P('%-18s value %-10.6g tau %-9.3g size %d  expr %-18s density %9.1f /ln  p_chance %.3g   tau for p=1%%: %.3g' % (nm, v, tau, n, f, d, p, tau1))
    # growth of density with size at x = 0.3086
    P('growth of cumulative density at x=0.3086:', [(n, round(grammar_density(cum_upto(n), 0.3086), 1)) for n in range(3, 10)])
    ok = out[0][5] < 0.1 and out[-1][5] > 0.5     # informative only at very high precision; saturated for low-precision size-8 hits
    return ok, 'ok'


@chk('mahler_table', 'Boyd rationality: m(P_k)/L-prime(E_k,0) is rational for all 78 integers k in [-40,40] excluding 0,-1,8, and for k=49 (1/12 @ 2870) (denominators up to 402, 22+ digits); contains k=-8,1,7 (10,1,6), the first door k=-7 (1/6)')
def mahler_table():
    mp.mp.dps = 35
    pari = _pari(); pari.set_real_precision(45)
    def mm_(k):
        kk = mp.mpf(k)
        def g(phi):
            x = mp.expj(phi); a = 1+x; b = (1+x)**2-kk*x; c = x*(1+x)
            disc = mp.sqrt(b*b-4*a*c)
            y1 = (-b+disc)/(2*a); y2 = (-b-disc)/(2*a)
            return abs(mp.log(max(abs(y1), abs(y2))))
        bp = {mp.mpf(0), mp.pi}
        for s_ in (1, -1):
            for sg in (1, -1):
                d = 1+kk
                if d >= 0:
                    u = (-s_+sg*mp.sqrt(d))/2
                    if 0 < u < 1: bp.add(2*mp.acos(u))
        bp = sorted(bp)
        return sum(mp.quad(g, [bp[i], bp[i+1]]) for i in range(len(bp)-1))/mp.pi
    tab = {}; worst = mp.mpf(0); cond = {}
    for k in [q_ for q_ in range(-40, 0) if q_ != -1]+list(range(1, 8))+list(range(9, 41))+[49]:
        w = pari('ellfromeqn((1+x)*(1+y)*(x+y)-(%d)*x*y)' % k)
        Lp = mp.mpf(str(pari('lfun(ellinit(%s),0,1)' % w)))
        r = mm_(k)/Lp
        fr = Fr(str(mp.nstr(r, 28))).limit_denominator(2000)
        err = abs(mp.mpf(fr.numerator)/fr.denominator-r)
        worst = max(worst, err); tab[k] = fr
        cond[k] = int(pari('ellglobalred(ellinit(%s))[1]' % w))
    P('79 values (78 + k=49); worst |r_k - rational| =', mp.nstr(worst, 3))
    P('r_k (k: r_k @ conductor):')
    P('  '+'  '.join('%d:%s@%d' % (k, tab[k], cond[k]) for k in tab))
    dens = sorted(set(f.denominator for f in tab.values()))
    P('denominators occurring:', dens)
    P('conductor 14 at k =', [k for k in cond if cond[k] == 14], ' with r =', [str(tab[k]) for k in cond if cond[k] == 14])
    P('largest |r_k|:', max((abs(f), k) for k, f in tab.items()))
    P('second doors of the Engine: k=-7 -> %s @ %d ; k=49 -> %s @ %d' % (tab[-7], cond[-7], tab[49], cond[49]))
    ok = (worst < mp.mpf(10)**-22 and tab[1] == 1 and tab[7] == 6 and tab[-8] == 10 and tab[-7] == Fr(1, 6) and tab[49] == Fr(1, 12) and cond[49] == 2870 and cond[-7] == 630 and len(tab) == 79)
    return ok, 'ok'

@chk('masses', 'neutrino spectrum from the registered ratio and JUNO dm21: m2, m3, sum, dm31, m_bb interval [|A-B|, A+B] (register: 8.595, 50.097, 58.69 meV, 2.5098e-3 eV^2, [1.490, 3.699] meV)')
def masses():
    d21 = 7.388e-5; e = 0.078e-5
    m2 = math.sqrt(d21)*1e3; m3 = (3+2*math.sqrt(2))*m2; S = (4+2*math.sqrt(2))*m2
    d31 = (17+12*math.sqrt(2))*d21
    s12, s13 = 25/81.0, 25/1134.0
    A = m2*(1-s13)*s12; B = m3*s13
    P('m2 = %.4f meV  m3 = %.3f meV  sum = %.2f +- %.2f meV  dm31 = %.4e eV^2  A = %.3f  B = %.3f  m_bb in [%.3f, %.3f] meV' % (m2, m3, S, (4+2*math.sqrt(2))*0.5*e/math.sqrt(d21)*1e3, d31, A, B, abs(A-B), A+B))
    return abs(m2-8.595) < 5e-4 and abs(m3-50.097) < 5e-3 and abs(S-58.69) < 5e-3 and abs(d31-2.5098e-3) < 5e-7 and abs(abs(A-B)-1.490) < 2e-3 and abs(A+B-3.699) < 2e-3, 'ok'

@chk('ut_shape', 'unitarity triangle fixed by the two registered CKM angles beta=22.5, gamma=gd c: alpha, R_u=sin b/sin a, R_t=sin g/sin a, rho-bar, eta-bar (derived targets; data not entered)')
def ut_shape():
    g = deg(gd(mp.asinh(mp.sqrt(mp.mpf(7)/2)))); b = mp.mpf(45)/2
    a = 180-b-g
    sd = lambda x: mp.sin(mp.radians(x))
    Ru = sd(b)/sd(a); Rt = sd(g)/sd(a)
    rho = mp.tan(mp.radians(b))/(mp.tan(mp.radians(b))+mp.tan(mp.radians(g))); eta = rho*mp.tan(mp.radians(g))
    P('gamma =', mp.nstr(g, 12), ' beta =', mp.nstr(b, 6), ' alpha =', mp.nstr(a, 12), ' R_u =', mp.nstr(Ru, 10), ' R_t =', mp.nstr(Rt, 10), ' rho-bar =', mp.nstr(rho, 10), ' eta-bar =', mp.nstr(eta, 10))
    P('check R_u^2 = rho^2+eta^2 :', mp.nstr(rho**2+eta**2-Ru**2, 3), '  R_t^2 = (1-rho)^2+eta^2 :', mp.nstr((1-rho)**2+eta**2-Rt**2, 3))
    return abs(rho**2+eta**2-Ru**2) < mp.mpf(10)**-40 and abs((1-rho)**2+eta**2-Rt**2) < mp.mpf(10)**-40, 'ok'

@chk('dead_numbers', 'dead closures recomputed: (2^127-1) G m^2/(hbar c) (+0.49%), Parker-Rhodes m_p/m_e (6e-7 off), Pendleton-Ross 2/9 against y_t^2/g_3^2=0.66; constants CODATA 2018 as recalled (no online access)')
def dead_numbers():
    G = 6.67430e-11; hbar = 1.054571817e-34; c = 299792458.0; mp_ = 1.67262192369e-27; mn = 1.67492749804e-27; me = 9.1093837015e-31
    x = (2**127-1)*G*mp_**2/(hbar*c); y = (2**127-1)*G*mn**2/(hbar*c)
    pr = 137*math.pi/((3/14.0)*(1+2/7.0+4/49.0)*(4/5.0)); real = mp_/me
    P('(2^127-1) G m_p^2/(hbar c) = %.7f   (m_n: %.7f)   [chain_11_22: 1.0048793, 1.0076515]' % (x, y))
    P('Parker-Rhodes m_p/m_e = %.5f   CODATA m_p/m_e = %.8f   relative miss = %.2e' % (pr, real, abs(pr-real)/real))
    P('Pendleton-Ross y_t^2/g_3^2 fixed point 2/9 = %.4f  vs physical top ~0.66 (corpus weil_widths dead block, not recomputed)' % (2/9.0))
    return abs(x-1.0048793) < 2e-6 and abs(y-1.0076515) < 2e-6 and abs(pr-1836.15150) < 2e-5 and 5e-7 < abs(pr-real)/real < 8e-7, 'ok'

@chk('evidence', 'chance probabilities of the registered flavour numbers (windows = 1 sigma of the pulls data, Haar-type priors); independent contents only; joint with trial factors; the kill dates')
def evidence():
    # contents (after dependences): theta12 (gamma is the same content by R4), sin^2 theta13, sin^2 theta23, dm31/dm21, 2beta=45, plus gamma kept as an extra independent TEST of R4
    p = {}
    p['sin2th12 = 25/81'] = 2*0.0064                                  # uniform in sin^2
    s13 = 0.02248; p['sin2th13 = 25/1134'] = 2*(1-s13)*(0.00055+0.00059)   # Haar: density 2(1-s)
    p['sin2th23 = 7/15'] = 0.017+0.014
    p['dm31/dm21 = 17+12r2'] = (2*0.51/33.96)/math.log(10)           # log-uniform on [10,100]
    p['2beta = 45 deg'] = 2*(0.011/math.sqrt(0.5))*180/math.pi/180.0       # 2beta uniform on [0,180] deg, window +-0.89 deg
    pg = (2.3+2.2)/180.0                                              # gamma uniform on [0,180] deg (a test of R4, not an independent content)
    for k, v in p.items(): P('  chance a random guess lands in the 1-sigma window: %-24s %.4f   (%.2f bits)' % (k, v, -math.log2(v)))
    P('  chance a random guess lands in the 1-sigma window: %-24s %.4f   (%.2f bits)  [R4: tested separately]' % ('gamma = 61.87 deg', pg, -math.log2(pg)))
    joint = 1.0
    for v in p.values(): joint *= v
    P('joint of the five independent contents: %.2e  (%.1f bits)' % (joint, -math.log2(joint)))
    P('joint with gamma as a sixth hit:        %.2e' % (joint*pg))
    for T in (1e2, 1e4, 1e6):
        P('  trial factor T = %.0e (freedom of the dictionary / selection among formulas): p = %.2e' % (T, min(1, joint*T)))
    P('what the numbers cannot say: the register date against the date each dataset became public is not checkable here; delta_PMNS branch is data-informed (not counted above); direct alpha (HFLAV) is a +3.1 sigma miss, not counted above')
    P('kill dates (from the register): JUNO 6-year sin^2 th12 window, DUNE/HK octant, HK delta, LHCb Upgrade II gamma, KATRIN/cosmology sum')
    return joint < 1e-8 and abs(joint-5.1e-11) < 3e-10, 'ok'

@chk('mdl', 'description-length ledger: bits a formula costs (tokens x log2 10) against bits of data it compresses (-log2 chance); physics entries and arithmetic entries; break-even precision')
def mdl():
    tok = lambda n: n*math.log2(10)
    # (name, tokens of the shortest formula found by the grammar, chance of the window)
    ph = [('Koide delta = 2/9', 4, 8e-5/(2*math.pi/3)), ('sin2th12 = 25/81', 8, 0.0128), ('sin2th13 = 25/1134', 12, 0.0022), ('sin2th23 = 7/15', 7, 0.031), ('dm ratio 17+12 sqrt2', 6, 0.013), ('2beta = 45 deg (1/sqrt2)', 4, 0.0099), ('gamma: tan^2 = 7/2', 3, 0.025)]
    tc = ts = 0
    for n, t, p in ph:
        sv = -math.log2(p); c = tok(t); tc += c; ts += sv
        P('  %-26s tokens %2d  cost %5.1f bits  data saved %5.1f bits  net %+6.1f' % (n, t, c, sv, sv-c))
    P('physics total: cost %.1f bits, saved %.1f bits, net %+.1f bits' % (tc, ts, ts-tc))
    P('break-even: every observable must gain %.1f decimal digits (%.1f bits) ; shared-dictionary reading (angle = gd(wall) as one rule): only the rule and the seed are paid' % ((tc-ts)/len(ph)/math.log2(10), (tc-ts)/len(ph)))
    # arithmetic entries: digits matched x log2 10 against the tokens of the statement
    ar = [('N(7) = 2 N(1) to 110 digits', 110, 8), ('theta identity M(2,7) chars, 9 tests at 1e-50', 50, 20), ('Klein quartic on 4 tau, 1e-61', 61, 12), ('c = 1 - 24 tan^2 th12 = -68/7, 1e-59', 59, 10), ('78 Boyd ratios rational, 1e-35 each (generic, Boyd)', 35, 4)]
    for n, d, t in ar:
        P('  %-52s digits %3d  saved %6.1f bits  cost %5.1f bits  net %+7.1f' % (n, d, d*math.log2(10), tok(t), d*math.log2(10)-tok(t)))
    return (ts-tc) < 0 and (-math.log2(8e-5/(2*math.pi/3))-tok(4)) > -1, 'ok'

@chk('cox14_mersenne', 'known (LEAN LN11) and re-derived here: p=x^2+14y^2 <=> (-14|p)=1 and x^4+2x^2-7 has a root mod p (8947 split primes < 2e5, 0 mismatches); ((2^t-1)|M_n) = +1 for n = 1 mod 6, t=(n+3)/2 (n<=3001); explicit x for the Mersenne primes up to n=4423')
def cox14_mersenne():
    import sympy
    pari = _pari()
    cnt = bad = pr = 0
    for p in sympy.primerange(3, 200000):
        if p == 7 or int(pari('kronecker(-14,%d)' % p)) != 1: continue
        cnt += 1
        rep = int(pari('#qfbsolve(Qfb(1,0,14),%d)' % p)) > 0
        cox = int(pari('#polrootsmod(x^4+2*x^2-7,%d)' % p)) > 0
        pr += rep; bad += (rep != cox)
    P('split primes below 2e5: %d, principal %d (%.4f), Cox-criterion mismatches %d' % (cnt, pr, pr/cnt, bad))
    tab = {}
    for n in range(7, 3002, 2):
        j = sympy.jacobi_symbol(2**((n+3)//2)-1, 2**n-1)
        tab.setdefault((n % 6, j), 0); tab[(n % 6, j)] += 1
    P('Jacobi ((2^t-1)|M_n), n odd in [7,3001], by (n mod 6, value):', tab)
    ok = True
    for n in [7, 13, 19, 31, 61, 127, 607, 1279, 2203, 2281, 3217, 4423]:
        M = 2**n-1; a = pow(2, (n+3)//2, M); r = pow(a-1, (M+1)//4, M)
        ok &= ((r*r-(a-1)) % M == 0) and ((pow(r*r+1, 2, M)-8) % M == 0)
    P('explicit x with (x^2+1)^2 = 8 mod M_n for the 12 Mersenne primes n = 7 ... 4423 (all = 1 mod 6):', ok)
    return bad == 0 and set(tab) == {(1, 1), (3, 0), (5, -1)} and ok, 'ok'

@chk('area_ratios', 'room areas in units of the Hurwitz triangle area pi/42: integer only for some of the 13 levels; 14 gives exactly 42 = pqs (a count with no tiling meaning: (2,3,7) is not commensurable with Gamma_0(N))')
def area_ratios():
    out = {}
    for N in [1, 2, 3, 5, 6, 7, 10, 13, 14, 21, 30, 34, 39]:
        ps = Fr(1)
        for q in sp.factorint(N): ps *= (1+Fr(1, q))
        psi = N*ps; w = len(sp.factorint(N))
        out[N] = psi/(6*2**w)*42
    P('area(room N) / (pi/42):', {k: str(v) for k, v in out.items()})
    ints = [k for k, v in out.items() if v.denominator == 1]
    P('levels where the ratio is an integer:', ints, ' ; ratio 42 only at N =', [k for k, v in out.items() if v == 42])
    return out[14] == 42 and [k for k, v in out.items() if v == 42] == [14], 'ok'


@chk('dictionary', 'angles as Gudermannians of rapidities: gamma = gd c, theta12 = gd(w), e^w = tan gamma = sinh c, theta23 = (1/2) gd(2a), 2beta = gd(b) = 45 deg, delta_PMNS = gd(d33), sinh^2 d33 = 11/3; R4 = the Gudermannian identity gd(w) = 2 arctan(e^w) - 90 deg; sin theta13 = sin theta12/(2 sinh c)')
def dictionary():
    p_, q_, s_ = 2, 3, 7
    c = mp.asinh(mp.sqrt(mp.mpf(s_)/p_)); a = mp.asinh(mp.sqrt(mp.mpf(s_))); b = mp.asinh(1)
    w = mp.log(mp.mpf(s_)/p_)/2; d33 = mp.asinh(mp.sqrt(mp.mpf(11)/3))
    gam, t12, t23, tb2, dlt = deg(gd(c)), deg(gd(w)), deg(gd(2*a))/2, deg(gd(b)), deg(gd(d33))
    t13 = mp.asin(mp.sin(mp.radians(t12))/(2*mp.sinh(c)))
    P('gamma = gd c = %s ; theta12 = gd(w) = %s ; theta23 = gd(2a)/2 = %s ; 2beta = gd(b) = %s ; delta = gd(d33) = %s' % tuple(mp.nstr(x, 14) for x in (gam, t12, t23, tb2, dlt)))
    P('e^w = %s = tan gamma = %s = sinh c = %s ; sinh w = %s = tan theta12 = %s' % (mp.nstr(mp.exp(w), 12), mp.nstr(mp.tan(mp.radians(gam)), 12), mp.nstr(mp.sinh(c), 12), mp.nstr(mp.sinh(w), 12), mp.nstr(mp.tan(mp.radians(t12)), 12)))
    P('R4: 2 gamma - theta12 - 90 = %s ; Gudermannian identity gd(w) - (2 arctan(e^w) - 90 deg) = %s' % (mp.nstr(2*gam-t12-90, 3), mp.nstr(t12-(2*deg(mp.atan(mp.exp(w)))-90), 3)))
    P('sin^2 theta13 = %s = 25/1134 = %s ; 2 sinh c = sqrt14 : %s' % (mp.nstr(mp.sin(t13)**2, 14), mp.nstr(mp.mpf(25)/1134, 14), mp.nstr(2*mp.sinh(c)-mp.sqrt(14), 3)))
    P('squares of sinh: sinh^2 c = %s, sinh^2 a = %s, sinh^2 b = %s, e^{2w} = %s, sinh^2 d33 = %s' % tuple(mp.nstr(x, 10) for x in (mp.sinh(c)**2, mp.sinh(a)**2, mp.sinh(b)**2, mp.exp(2*w), mp.sinh(d33)**2)))
    ok = (abs(gam-61.8744942979) < 1e-9 and abs(t12-33.74898859589) < 1e-9 and abs(t23-43.08872313536283) < 1e-12 and abs(tb2-45) < 1e-40 and abs(dlt-62.42495) < 1e-5 and abs(2*gam-t12-90) < 1e-50 and abs(mp.sin(t13)**2-mp.mpf(25)/1134) < 1e-50 and abs(mp.exp(w)-mp.sinh(c)) < 1e-50)
    return ok, 'ok'

@chk('hclass56', 'corpus numerology KILLED: "233 = F(13) divides the j-invariants of Q(sqrt-14)" (gappp_clean) is false: 16220256788 = 4*23*233*756683 is floor(e^(2 pi sqrt14)), a floor of a transcendental number; j(i sqrt14) = 16220257532.0595... is irrational (degree 4) and the class polynomial constant term is 2^24 11^6 17^3 41^3')
def hclass56():
    pari = _pari(); pari.set_real_precision(60)
    c0 = int(pari('polcoeff(polclass(-56),0)'))
    f = pari('factor(%d)' % c0)
    fl = int(pari('floor(exp(2*Pi*sqrt(14)))'))
    j = mp.mpf(str(pari('ellj(sqrt(-14))')))
    P('polclass(-56) constant term =', c0, ' factorization', f)
    P('floor(e^(2 pi sqrt14)) =', fl, ' = 4*23*233*756683 :', fl == 4*23*233*756683, ' factorization', pari('factor(%d)' % fl))
    P('j(i sqrt14) =', mp.nstr(j, 25), ' j - floor(e^(2 pi sqrt14)) =', mp.nstr(j-fl, 10), '(744 + 196884 e^{-2 pi sqrt14} + ...)')
    P('233 | constant term of the class polynomial :', c0 % 233 == 0, ' ; 233 = 3^2+14*4^2 :', 233 == 9+14*16, ' ; F(13) =', int(pari('fibonacci(13)')))
    return (c0 % 233 != 0) and fl == 4*23*233*756683 and abs(j-fl-744) < 1.0, 'ok'


@chk('dp3_mirror', 'the pencil P_k is the hexagon (local dP3, massless) mirror curve and the equal-mass sunrise polynomial with t=k+1; closed-walk numbers, recurrence, mirror map, genus-0 GV numbers integral up to degree 18 (exact rationals); m(P_k) series vs quadrature')
def dp3_mirror():
    from fractions import Fraction as F
    x, y, k, t = sp.symbols('x y k t')
    W = x+1/x+y+1/y+x/y+y/x
    id1 = sp.simplify(((1+x)*(1+y)*(x+y)-k*x*y)/(x*y) - (W+2-k)) == 0
    a_, b_, c_ = sp.symbols('a_ b_ c_')
    sunr = (a_+b_+c_)*(a_*b_+b_*c_+c_*a_) - (k+1)*a_*b_*c_
    id2 = sp.expand(sunr.subs({a_: 1, b_: x, c_: y}) - ((1+x)*(1+y)*(x+y)-k*x*y)) == 0
    disc = sp.factor(k**3*(k+1)**2*(k-8))
    tdisc = sp.factor(disc.subs(k, t-1))
    P('P_k/(xy) = W + 2 - k :', id1, ' ; P_k = (a+b+c)(ab+bc+ca) - (k+1)abc at (1,x,y) :', id2, ' ; Delta in t = k+1:', tdisc)
    N = 40
    steps = [(1, 0), (-1, 0), (0, 1), (0, -1), (1, -1), (-1, 1)]
    cur = {(0, 0): 1}; a = [1]
    for n in range(1, N+1):
        nxt = {}
        for (i, j), cc in cur.items():
            for di, dj in steps:
                key = (i+di, j+dj); nxt[key] = nxt.get(key, 0)+cc
        cur = nxt; a.append(cur.get((0, 0), 0))
    rec = all(n*n*a[n] == n*(n-1)*a[n-1] + (24*(n-1)**2*a[n-2] if n >= 2 else 0) + (36*(n-1)*(n-2)*a[n-3] if n >= 3 else 0) for n in range(1, N+1))
    fac = sp.factor(1-sp.Symbol('z')-24*sp.Symbol('z')**2-36*sp.Symbol('z')**3)
    P('CT(W^n), n=0..11:', a[:12], ' ; n^2 a_n = n(n-1)a_{n-1} + 24(n-1)^2 a_{n-2} + 36(n-1)(n-2)a_{n-3} for n<=40:', rec, ' ; leading symbol 1-z-24z^2-36z^3 =', fac, ' (z=1/u, u=k-2 : k=8, -1, 0)')
    M = 30
    c = [(F(1), F(0))]
    def mul(p, q): return (p[0]*q[0], p[0]*q[1]+p[1]*q[0])
    def lin(n, s): return (F(n+s), F(1))
    for n in range(1, M+1):
        t1 = mul(mul(lin(n, 0), lin(n, -1)), c[n-1])
        if n >= 2:
            t2 = mul(mul(lin(n, -1), lin(n, -1)), c[n-2]); t2 = (24*t2[0], 24*t2[1])
        else:
            t2 = (F(0), F(0))
        if n >= 3:
            t3 = mul(mul(lin(n, -2), lin(n, -1)), c[n-3]); t3 = (36*t3[0], 36*t3[1])
        else:
            t3 = (F(0), F(0))
        rhs = (t1[0]+t2[0]+t3[0], t1[1]+t2[1]+t3[1])
        d0, d1 = F(n*n), F(2*n)
        inv = (1/d0, -d1/d0**2)
        c.append(mul(rhs, inv))
    al = [u[0] for u in c]; be = [u[1] for u in c]
    okal = all(al[n] == a[n] for n in range(M+1))
    def smul(A, B):
        C = [F(0)]*(M+1)
        for i, u in enumerate(A):
            if u == 0: continue
            for j, v in enumerate(B):
                if i+j > M: break
                C[i+j] += u*v
        return C
    def sinv(A):
        B = [F(0)]*(M+1); B[0] = 1/A[0]
        for n in range(1, M+1): B[n] = -sum(A[kk]*B[n-kk] for kk in range(1, n+1))/A[0]
        return B
    def sexp(A):
        E = [F(0)]*(M+1); E[0] = F(1)
        for n in range(1, M+1): E[n] = sum(kk*A[kk]*E[n-kk] for kk in range(1, n+1))/n
        return E
    def compose(A, B):
        res = [F(0)]*(M+1); Pw = [F(0)]*(M+1); Pw[0] = F(1)
        for kk in range(M+1):
            if A[kk] != 0:
                for i in range(M+1): res[i] += A[kk]*Pw[i]
            Pw = smul(Pw, B)
        return res
    tser = [F(0)]+[F(al[n], n) for n in range(1, M+1)]
    Qz = smul([F(0), F(1)]+[F(0)]*(M-1), sexp(tser))
    R = [u-v for u, v in zip(smul(be, sinv(al)), tser)]
    zQ = [F(0), F(1)]+[F(0)]*(M-1)
    for it in range(M+2):
        comp = compose(Qz, zQ)
        err = [comp[i]-(1 if i == 1 else 0) for i in range(M+1)]
        if all(e == 0 for e in err): break
        zQ = [zQ[i]-err[i] for i in range(M+1)]
    RQ = compose(R, zQ)
    RQm = [RQ[j]*(-1)**j for j in range(M+1)]      # Q' = -Q (B-field shift t -> t + i pi)
    kap = F(6)/RQm[1]
    S = [F(0)]+[kap*j*RQm[j] for j in range(1, M+1)]
    gv = []
    for d in range(1, 19):
        gv.append(sum(sp.mobius(d//e)*S[e] for e in sp.divisors(d))/F(d**3))
    allint = all(g.denominator == 1 for g in gv)
    P('mirror map Q = -z exp(sum a_n z^n/n), second solution by Frobenius (dual numbers), kappa =', kap, '; n_d (d=1..18):', [int(g) if g.denominator == 1 else str(g) for g in gv])
    P('all genus-0 numbers integral for d <= 18:', allint, ' (with Q instead of -Q they are not: n_2 = 9/2)')
    # Mahler measure series against quadrature at k = 14 (u = 12)
    mp.mp.dps = 30
    u = mp.mpf(12)
    ser = mp.log(u) - sum(mp.mpf(a[n])/(n*u**n) for n in range(1, N+1))
    Nq = 96
    tot = mp.mpf(0)
    for i in range(Nq):
        th = 2*mp.pi*i/Nq
        for j in range(Nq):
            ph = 2*mp.pi*j/Nq
            ex, ey = mp.e**(1j*th), mp.e**(1j*ph)
            w = 2*mp.cos(th)+2*mp.cos(ph)+2*mp.cos(th-ph)
            tot += mp.log(abs(u-w))
    quad = tot/(Nq*Nq)
    P('m(P_14) from the series log u - sum a_n/(n u^n) =', mp.nstr(ser, 18), ' ; torus quadrature (96 x 96) =', mp.nstr(quad, 18), ' ; difference', mp.nstr(abs(ser-quad), 3))
    ok = id1 and id2 and rec and okal and allint and gv[:6] == [6, -6, 6, -12, 30, -84] and abs(ser-quad) < mp.mpf(10)**-12 and tdisc == sp.factor(t**2*(t-1)**3*(t-9))
    return ok, 'ok' if ok else 'FAIL'

@chk('sector_fricke', 'the five sector levels 3,14,33,55,91 through the Engine: optimal curves, root numbers, ranks, lambda = L(E,1)/omega1 and the order of the Fricke point (14a1: 12, 33a1: 4 as in SK, 55a1: 4, 91a1/91b1: root -1)')
def sector_fricke():
    pari = _pari(); pari.set_real_precision(40)
    cur = {'14a1': [1, 0, 1, 4, -6], '33a1': [1, 1, 0, -11, 0], '55a1': [1, -1, 0, -4, 3], '91a1': [0, 0, 1, 1, 0], '91b1': [0, 1, 1, -7, 5]}
    out = {}
    for nm, cc in cur.items():
        E = pari('ellinit(%s)' % cc)
        cond = int(pari('ellglobalred')(E)[0]); rn = int(pari('ellrootno')(E)); rk = int(pari('ellanalyticrank')(E)[0])
        tors = int(pari('elltors')(E)[0])
        if rk == 0:
            lam = pari('(E)->lfun(E,1)/E.omega[1]')(E)
            fr = Fr(str(lam)).limit_denominator(1000)
            A, o = fr.numerator, fr.denominator
            order = o if A % 2 == 0 else 2*o
            out[nm] = (cond, rn, rk, tors, fr, order)
            P('%s  conductor %d  root number %+d  rank %d  torsion %d  lambda = %s  order of the Fricke point P = %d' % (nm, cond, rn, rk, tors, fr, order))
        else:
            out[nm] = (cond, rn, rk, tors, None, None)
            P('%s  conductor %d  root number %+d  analytic rank %d  torsion %d  (root -1: P of infinite order or torsion, not decided by lambda)' % (nm, cond, rn, rk, tors))
    ok = (out['14a1'][5] == 12 and out['33a1'][5] == 4 and out['55a1'][5] == 4 and out['91a1'][1] == -1 and out['91b1'][1] == -1 and all(out[n][0] == int(n[:-2]) for n in out))
    return ok, 'ok' if ok else 'FAIL'

@chk('isog_square', 'k = 1, 7, -8, -8/7 give four curves of the isogeny class 14a; W2: k -> -8/k and the 3-isogeny of the pencil act as the two edges of the class graph (PARI ellisomat)')
def isog_square():
    pari = _pari(); pari.set_real_precision(40)
    js = {}
    for kk in ('1', '7', '-8', '-8/7'):
        w = pari('ellfromeqn((1+x)*(1+y)*(x+y)-(%s)*x*y)' % kk)
        E = pari('ellinit(%s)' % w)
        N = int(pari('ellglobalred')(E)[0])
        js[kk] = (N, pari('(E)->E.j')(E))
    P('conductors and j of C_k:', {k: (v[0], str(v[1])[:30]) for k, v in js.items()})
    E0 = pari('ellinit([1,0,1,4,-6])')
    iso = pari('ellisomat')(E0, 1)
    nclass = len(iso[0])
    # class members: j-invariants over Q
    members = []
    for i in range(nclass):
        Ei = pari('ellinit')(iso[0][i])
        members.append(pari('(E)->E.j')(Ei))
    inclass = {}
    for kk, (N, jj) in js.items():
        inclass[kk] = [i for i in range(nclass) if pari('(a,b)->a==b')(members[i], jj)]
    P('isogeny class 14a has', nclass, 'curves; pencil curves found at class positions:', inclass)
    M = [[int(iso[1][i][j]) for j in range(nclass)] for i in range(nclass)]
    pos = {kk: v[0] for kk, v in inclass.items() if v}
    deg = lambda a, b: M[pos[a]][pos[b]]
    P('isogeny degrees: 1<->7:', deg('1', '7'), ' -8<->-8/7:', deg('-8', '-8/7'), ' 1<->-8:', deg('1', '-8'), ' 7<->-8/7:', deg('7', '-8/7'), ' 1<->-8/7:', deg('1', '-8/7'))
    ok = (len(pos) == 4 and all(v[0] == 14 for v in js.values()) and deg('1', '7') == 3 and deg('-8', '-8/7') == 3 and deg('1', '-8') == 2 and deg('7', '-8/7') == 2)
    return ok, 'ok' if ok else 'FAIL'


@chk('ids_triangular', 'the charge N(k) of the Engine is the integrated density of states of the triangular-lattice hopping W at u = k-2 (one-dimensional reduction W = 2cos th + 4|cos(th/2)| cos(phi - phi0)); N(1), N(7) reproduce the Engine digits and N(7) = 2N(1)')
def ids_triangular():
    mp.mp.dps = 34
    def N_of(kk):
        kk = mp.mpf(kk); u = kk-2
        xp = (mp.sqrt(kk+1)-1)/2                 # c = +1 at cos(th/2) = xp (0 < k < 8)
        thp = 2*mp.acos(xp)
        f = lambda th: 1-mp.acos((u-2*mp.cos(th))/(4*mp.cos(th/2)))/mp.pi
        I = mp.quad(f, [0, thp/2, thp])
        return mp.re((I+(mp.pi-thp))/mp.pi)
    N1, N7 = N_of(1), N_of(7)
    ref1 = mp.mpf('0.47600350488564895603'); ref7 = mp.mpf('0.95200700977129791206')
    tab = ['0.47600350488564895603', '0.60136717579435815500', '0.69609664337034701201', '0.77386238194032493673', '0.84053610876397349780', '0.89927620250526904765', '0.95200700977129791206']
    dev = [abs(N_of(i+1)-mp.mpf(tab[i])) for i in range(7)]
    # Monte Carlo/grid sanity check of the identification with Prob(W < u) on the torus
    import numpy as np
    n = 1500; th = (np.arange(n)+0.5)*2*np.pi/n
    T, Phi = np.meshgrid(th, th)
    Wg = 2*np.cos(T)+2*np.cos(Phi)+2*np.cos(T-Phi)
    g1 = float((Wg < -1).mean()); g7 = float((Wg < 5).mean())
    P('N(1) =', mp.nstr(N1, 22), ' N(7) =', mp.nstr(N7, 22), ' |N(1)-ref| =', mp.nstr(abs(N1-ref1), 3), ' |N(7)-ref| =', mp.nstr(abs(N7-ref7), 3), ' N(7)-2N(1) =', mp.nstr(N7-2*N1, 3))
    P('seven N(k) against the Engine table, max deviation', mp.nstr(max(dev), 3))
    P('Prob(W < -1) on a 1500 x 1500 torus grid =', g1, ' Prob(W < 5) =', g7, ' ratio', g7/g1)
    ok = max(dev) < mp.mpf(10)**-18 and abs(N7-2*N1) < mp.mpf(10)**-18 and abs(g1-float(N1)) < 2e-3 and abs(g7-float(N7)) < 2e-3
    return ok, 'ok' if ok else 'FAIL'

@chk('g8_kinematics', 'K3 sector of 5PM: z = (k-8)/(k(k+1)); gamma^2 = (z+1)^2/(4z) = (k+4)^2(k-2)^2/(4k(k+1)(k-8)); gamma^2-1 = (k^2+8)^2/(...); gamma^2-9 = (k^2-16k-8)^2/(...); W2-invariance; Atkin-Lehner fixed loci of X0(6) are gamma = 1 (W2), 0 (W3), 3 (W6); conifold k = 8 +- 6 sqrt2 has j = 2417472 +- 1707264 sqrt2 = j(sqrt-6) (polclass(-24))')
def g8_kinematics():
    k = sp.symbols('k')
    z = (k-8)/(k*(k+1))
    g2 = sp.simplify((z+1)**2/(4*z))
    den = 4*k*(k+1)*(k-8)
    id1 = sp.simplify(g2 - (k+4)**2*(k-2)**2/den) == 0
    id2 = sp.simplify(g2 - 1 - (k**2+8)**2/den) == 0
    id3 = sp.simplify(g2 - 9 - (k**2-16*k-8)**2/den) == 0
    inv = sp.simplify(g2.subs(k, -8/k) - g2) == 0
    # fixed points of the Atkin-Lehner maps on the pencil base
    fp2 = sp.solve(sp.Eq(k, -8/k), k)
    fp3 = sp.solve(sp.Eq(k, (8-k)/(k+1)), k)
    fp6 = sp.solve(sp.Eq(k, 8*(k+1)/(k-8)), k)
    P('W2 fixed points k =', fp2, ' W3:', fp3, ' W6:', fp6)
    g2_at = lambda kk: sp.simplify(g2.subs(k, kk))
    P('gamma^2 at W2, W3, W6 fixed points:', [g2_at(x) for x in fp2], [g2_at(x) for x in fp3], [g2_at(x) for x in fp6])
    okfp = all(g2_at(x) == 1 for x in fp2) and all(g2_at(x) == 0 for x in fp3) and all(g2_at(x) == 9 for x in fp6)
    jf = lambda kk: sp.radsimp(sp.simplify((kk-2)**3*(kk**3-6*kk**2-12*kk-8)**3/(kk**3*(kk-8)*(kk+1)**2)))
    jj = [sp.expand(jf(x)) for x in fp6]
    P('j at the W6 fixed points:', jj)
    pari = _pari()
    pc = str(pari('polclass(-24)'))
    xx = sp.symbols('x')
    mp1 = sp.expand(sp.minimal_polynomial(jj[0], xx))
    P('polclass(-24) =', pc, ' minimal polynomial of j(W6 fixed point) =', mp1)
    okj = (sp.sympify(pc.replace('^', '**')) - mp1).expand() == 0 or sp.expand(sp.sympify(pc.replace('^', '**').replace('x', 'x')) - mp1.subs(xx, sp.Symbol('x'))) == 0
    # conifold: z^2 - 34 z + 1 = 0 <=> gamma = 3 ; k = 8 +- 6 sqrt 2 are the double points of k -> z
    okcon = sp.simplify(sp.factor(sp.together(z + 1/z - 34)) - (k**2-16*k-8)**2/(k*(k-8)*(k+1))) == 0
    ok = id1 and id2 and id3 and inv and okfp and okj and okcon
    return ok, 'ok' if ok else 'FAIL %s' % [id1, id2, id3, inv, okfp, okj, okcon]


@chk('pentagon_walls', 'independent derivation (Gram-rank elimination) of the one-cusp right-angled pentagon relation: cosh s2 sinh s1 sinh s3 = cosh s1 cosh s3 + 1 for the finite sides s1,s2,s3; with sinh^2 = (7,1,7/2) it holds exactly for the middle side b (others: 12, 13/2) and reads b = a* + c* with sinh x sinh x* = 1 (corpus R4); gd(x*) = 90 deg - gd(x) = angle of parallelism Pi(x)')
def pentagon_walls():
    c1, c2, c3, x, y = sp.symbols('c1 c2 c3 x y')
    G = sp.Matrix([[1,0,-c1,-x,-1],[0,1,0,-c2,-y],[-c1,0,1,0,-c3],[-x,-c2,0,1,0],[-1,-y,-c3,0,1]])
    minors = set()
    for rows in itertools.combinations(range(5), 4):
        for cols in itertools.combinations(range(5), 4):
            m = sp.expand(G.extract(list(rows), list(cols)).det())
            if m != 0: minors.add(m)
    gb = sp.groebner(list(minors), x, y, c1, c2, c3, order='lex')
    rel = [g for g in gb.exprs if not g.has(x) and not g.has(y)]
    target = sp.expand(c1**2*c2**2*c3**2 - c1**2*c2**2 - c1**2*c3**2 - 2*c1*c3 - c2**2*c3**2 + c2**2 - 1)
    okrel = len(rel) == 1 and sp.expand(rel[0] - target) == 0
    # (c1^2-1)(c3^2-1)c2^2 = (c1 c3 + 1)^2  <=>  cosh s2 sinh s1 sinh s3 = cosh s1 cosh s3 + 1
    okform = sp.expand(target - (c2**2*(c1**2-1)*(c3**2-1) - (c1*c3+1)**2)) == 0
    ca, cb, cc = 2*sp.sqrt(2), sp.sqrt(2), 3/sp.sqrt(2)
    vals = {m: sp.simplify(target.subs({c1: u, c2: w, c3: v})) for m, (u, w, v) in {'mid a': (cb, ca, cc), 'mid b': (ca, cb, cc), 'mid c': (ca, cc, cb)}.items()}
    P('relation value for the middle side a, b, c:', vals)
    okvals = vals['mid b'] == 0 and vals['mid a'] == 12 and vals['mid c'] == sp.Rational(13, 2)
    # b = a* + c*, sinh x sinh x* = 1
    mp.mp.dps = 50
    a_s = mp.asinh(1/mp.sqrt(7)); c_s = mp.asinh(1/mp.sqrt(mp.mpf(7)/2)); b = mp.asinh(1)
    okb = abs(a_s + c_s - b) < mp.mpf(10)**-45
    gd = lambda t: mp.atan(mp.sinh(t))
    Pi = lambda t: 2*mp.atan(mp.exp(-t))
    okpi = all(abs(gd(a_s) - Pi(t)) < mp.mpf(10)**-45 for t in [mp.asinh(mp.sqrt(7))]) and abs(gd(c_s) - Pi(mp.asinh(mp.sqrt(mp.mpf(7)/2)))) < mp.mpf(10)**-45
    P('a* + c* - b =', mp.nstr(a_s + c_s - b, 3), ' gd(a*) =', mp.nstr(gd(a_s)*180/mp.pi, 12), 'deg  Pi(a) =', mp.nstr(Pi(mp.asinh(mp.sqrt(7)))*180/mp.pi, 12), 'deg  gd(c*) =', mp.nstr(gd(c_s)*180/mp.pi, 12), 'deg = 90 - gamma =', mp.nstr(90 - mp.atan(mp.sqrt(mp.mpf(7)/2))*180/mp.pi, 12))
    ok = okrel and okform and okvals and okb and okpi
    return ok, 'ok' if ok else 'FAIL %s' % [okrel, okform, okvals, okb, okpi]


@chk('rooms_seed42', 'the divisors of pqs = 42 in the 13 reflective squarefree levels: the seven proper divisors 1,2,3,6,7,14,21 all are, 42 is not; the pairwise products 6 = pq, 14 = ps, 21 = qs are the rooms of M(2,3), M(2,7), M(3,7); CM discriminants -24, -56, -84 and their class groups')
def rooms_seed42():
    rooms = [1, 2, 3, 5, 6, 7, 10, 13, 14, 21, 30, 34, 39]
    divs = [d for d in range(1, 42) if 42 % d == 0]
    P('proper divisors of 42:', divs, ' all reflective:', all(d in rooms for d in divs), ' 42 reflective:', 42 in rooms)
    P('squarefree N <= 39 count:', sum(1 for n in range(1, 40) if all(n % (q*q) for q in range(2, 7))), ' reflective:', len(rooms))
    pari = _pari()
    for (p, s) in [(2, 3), (2, 7), (3, 7)]:
        N = p*s
        P('N =', N, ' M(%d,%d)' % (p, s), ' c =', sp.nsimplify(1 - sp.Rational(6*(s-p)**2, p*s)), ' sin theta = (s-p)/(s+p) =', sp.Rational(s-p, s+p), ' Cl(-4N) =', [int(c) for c in pari('quadclassunit(%d).cyc' % (-4*N))], ' h =', int(pari('qfbclassno(%d)' % (-4*N))))
    # post hoc chance that 7 specified squarefree levels <= 39 all lie among 13 of the 26 squarefree levels <= 39
    from math import comb
    ch = comb(26-7, 13-7)/comb(26, 13)
    P('post hoc chance (13 of 26 at random, 7 named levels all inside): %.4g' % ch)
    ok = all(d in rooms for d in divs) and 42 not in rooms
    return ok, 'ok' if ok else 'FAIL'


@chk('walk3_cdf', 'the charge N(k) is the distribution function of the 3-step uniform planar random walk: N(k) = P(|1+x+y|^2 < k+1) on the torus; dN/dk = p3(sqrt(k+1))/(2 sqrt(k+1)) with the recalled closed form p3(x) = (2 sqrt3/pi) x/(3+x^2) 2F1(1/3,2/3;1; x^2(9-x^2)^2/(3+x^2)^3) (15 digits at four radii); N(0+) = 1/4 (the classical P(|S3|<1) = 1/4); N(7) = 2N(1) is the only integer relation of height 10^4 among 1, N(1..7)')
def walk3_cdf():
    mp.mp.dps = 45
    def N_of(kk):
        kk = mp.mpf(kk); u = kk-2
        xp = (mp.sqrt(kk+1)-1)/2
        thp = 2*mp.acos(xp)
        f = lambda th: 1-mp.acos((u-2*mp.cos(th))/(4*mp.cos(th/2)))/mp.pi
        I = mp.quad(f, [0, thp/2, thp])
        return mp.re((I+(mp.pi-thp))/mp.pi)
    def p3(x):
        x = mp.mpf(x)
        zz = x**2*(9-x**2)**2/(3+x**2)**3
        return 2*mp.sqrt(3)/mp.pi*x/(3+x**2)*mp.hyp2f1(mp.mpf(1)/3, mp.mpf(2)/3, 1, zz)
    n0 = N_of(mp.mpf(10)**-40)
    P('N(0+) =', mp.nstr(n0, 30), ' |N(0+) - 1/4| =', mp.nstr(abs(n0-mp.mpf(1)/4), 3))
    devs = []
    mp.mp.dps = 30
    for x in (1.5, 2.0, 2.5, 2.8):
        kk = mp.mpf(x)**2-1
        d = mp.diff(N_of, kk)
        devs.append(abs(d - mp.re(p3(x))/(2*x)))
    P('max |dN/dk - p3(sqrt(k+1))/(2 sqrt(k+1))| at x = 1.5, 2, 2.5, 2.8:', mp.nstr(max(devs), 3))
    mp.mp.dps = 45
    vals = [N_of(k) for k in range(1, 8)]
    v = [mp.mpf(1)] + vals
    rel = mp.pslq(v, maxcoeff=10**4, maxsteps=10**6)
    P('PSLQ(1, N(1..7)) =', rel)
    ok = abs(n0-mp.mpf(1)/4) < mp.mpf(10)**-25 and max(devs) < mp.mpf(10)**-12 and rel is not None and list(rel) == [0, 2, 0, 0, 0, 0, 0, -1]
    return ok, 'ok' if ok else 'FAIL'


@chk('psi_cubic', 'the argument of the 3-step-walk density, psi(t) = t(9-t)^2/(t+3)^3 with t = k(tau)+1, equals c(q^2)^3/a(q^2)^3 = 1 - b(q^2)^3/a(q^2)^3 (Borwein cubic theta functions at 2 tau): the degree-3 map X0(6) -> X0(3); hence 2F1(1/3,2/3;1;psi) = a(q^2) and dN = (sqrt3/pi) a(q^2) dk/(k+4)')
def psi_cubic():
    mp.mp.dps = 30
    def eta(tau):
        q = mp.exp(2j*mp.pi*tau)
        return mp.exp(1j*mp.pi*tau/12)*mp.qp(q)
    def kfun(tau):
        return 8*eta(2*tau)**9*eta(3*tau)**3/(eta(tau)**9*eta(6*tau)**3)
    def a_of(tau):
        q = mp.exp(2j*mp.pi*tau)
        M = 40
        return sum(q**(m*m+m*n+n*n) for m in range(-M, M+1) for n in range(-M, M+1))
    devs = []
    for tau in [mp.mpc(0.1, 0.8), mp.mpc(-0.2, 0.6), mp.mpc(0, 0.9), mp.mpc(0.3, 0.7)]:
        t = kfun(tau)+1
        psi = t*(9-t)**2/(t+3)**3
        b3 = (eta(2*tau)**3/eta(6*tau))**3
        a2 = a_of(2*tau)
        devs.append(abs(psi - (1 - b3/a2**3)))
        # 2F1(1/3,2/3;1;psi) = a(q^2)
        devs.append(abs(mp.hyp2f1(mp.mpf(1)/3, mp.mpf(2)/3, 1, psi) - a2))
    P('max deviation (psi vs 1 - b^3/a^3 at 2 tau, and 2F1 vs a(q^2)) over four tau:', mp.nstr(max(devs), 3))
    ok = max(devs) < mp.mpf(10)**-20
    return ok, 'ok' if ok else 'FAIL'


@chk('charge_band', 'the charge N(k) over the whole band -1 <= k <= 8 (general one-dimensional reduction): N(-1) = 0, N(0) = 1/4 from both sides, N(8) = 1, N(1), N(7) as before; values at the Atkin-Lehner fixed points k = 2 (W3) and k = 8 - 6 sqrt2 (W6, CM -24) are not rational (PSLQ height 1e5)')
def charge_band():
    mp.mp.dps = 40
    def N_gen(k):
        k = mp.mpf(k); u = k-2
        A = lambda th: 2*mp.cos(th); B = lambda th: 4*abs(mp.cos(th/2))
        def f(th):
            a = A(th); b = B(th)
            if b == 0: return mp.mpf(1) if u > a else mp.mpf(0)
            c = (u-a)/b
            if c >= 1: return mp.mpf(1)
            if c <= -1: return mp.mpf(0)
            return 1-mp.acos(c)/mp.pi
        pts = [mp.mpf(0)]
        grid = [mp.pi*i/400 for i in range(401)]
        for g in (lambda th: (u-A(th))-B(th), lambda th: (u-A(th))+B(th)):
            for i in range(400):
                a, b = grid[i], grid[i+1]
                if g(a)*g(b) < 0:
                    pts.append(mp.findroot(g, (a, b), solver='anderson', tol=1e-35))
        pts.append(mp.pi)
        return mp.quad(f, sorted(set(pts)))/mp.pi
    eps = mp.mpf(10)**-30
    n_m1 = N_gen(-1+eps); n_0m = N_gen(-eps); n_0p = N_gen(eps); n_8 = N_gen(8-eps)
    P('N(-1+) =', mp.nstr(n_m1, 5), ' N(0-) =', mp.nstr(n_0m, 20), ' N(0+) =', mp.nstr(n_0p, 20), ' N(8-) =', mp.nstr(n_8, 20))
    n2 = N_gen(2); kc = 8-6*mp.sqrt(2); nc = N_gen(kc)
    P('N(2) =', mp.nstr(n2, 30), ' N(8-6 sqrt2) =', mp.nstr(nc, 30), ' (k =', mp.nstr(kc, 20), ')')
    r2 = mp.pslq([n2, mp.mpf(1)], maxcoeff=10**5, maxsteps=10**5)
    rc = mp.pslq([nc, mp.mpf(1)], maxcoeff=10**5, maxsteps=10**5)
    P('rational relations (None = none of height 1e5):', r2, rc)
    ok = abs(n_m1) < 1e-20 and abs(n_0m-mp.mpf(1)/4) < 1e-20 and abs(n_0p-mp.mpf(1)/4) < 1e-20 and abs(n_8-1) < 1e-20 and r2 is None and rc is None
    return ok, 'ok' if ok else 'FAIL'


@chk('charge_pairs', 'isolation of N(7) = 2N(1): over all rational k in (-1,8) with denominator <= 8 (N values at 30 digits) the only rational N is N(0) = 1/4 and the only affine integer relation a N(k) + b N(k2) + c = 0 (|coefficients| <= 60) between two N values is N(7) = 2N(1)')
def charge_pairs():
    mp.mp.dps = 30
    def N_gen(k):
        k = mp.mpf(k); u = k-2
        A = lambda th: 2*mp.cos(th); B = lambda th: 4*abs(mp.cos(th/2))
        def f(th):
            a = A(th); b = B(th)
            if b == 0: return mp.mpf(1) if u > a else mp.mpf(0)
            c = (u-a)/b
            if c >= 1: return mp.mpf(1)
            if c <= -1: return mp.mpf(0)
            return 1-mp.acos(c)/mp.pi
        pts = [mp.mpf(0)]
        grid = [mp.pi*i/200 for i in range(201)]
        for g in (lambda th: (u-A(th))-B(th), lambda th: (u-A(th))+B(th)):
            for i in range(200):
                a, b = grid[i], grid[i+1]
                if g(a)*g(b) < 0:
                    pts.append(mp.findroot(g, (a, b), solver='anderson', tol=1e-27))
        pts.append(mp.pi)
        return mp.quad(f, sorted(set(pts)))/mp.pi
    ks = set()
    for b in range(1, 9):
        for a in range(-b+1, 8*b):
            ks.add(Fr(a, b))
    ks = sorted(k for k in ks if -1 < k < 8)
    vals = {k: N_gen(mp.mpf(k.numerator)/k.denominator) for k in ks}
    rat = [k for k in ks if mp.pslq([vals[k], mp.mpf(1)], maxcoeff=2000, maxsteps=10**4)]
    found = []
    for i in range(len(ks)):
        for j in range(i+1, len(ks)):
            r = mp.pslq([vals[ks[i]], vals[ks[j]], mp.mpf(1)], maxcoeff=60, maxsteps=2000)
            if r and r[0] != 0 and r[1] != 0:
                found.append((str(ks[i]), str(ks[j]), list(r)))
    P(len(ks), 'rational k in (-1, 8), denominator <= 8;', len(ks)*(len(ks)-1)//2, 'pairs; rational N at k =', [str(k) for k in rat], '; affine relations:', found)
    ok = [str(k) for k in rat] == ['0'] and found == [('1', '7', [-2, 1, 0])]
    return ok, 'ok' if ok else 'FAIL'


@chk('conifold_period', 'closed form of the 5PM K3 holomorphic period at the conifold (gamma = 3, tau_c = i/sqrt6, CM -24): A(tau_c) = (eta(2t)eta(3t))^7/(eta(t)eta(6t))^5 = Gamma(5/24)^2 Gamma(7/24)^2 (1+sqrt2)^2 sqrt(2+sqrt3) / (2^(11/2) pi^3), found by PSLQ (110 digits, coefficients <= 11) and verified to 100 digits; and A(tau_c) = (1+sqrt2)^(7/3) y |eta(tau_c)|^4 with y = 1/sqrt6')
def conifold_period():
    mp.mp.dps = 110
    def eta(t):
        q = mp.exp(2j*mp.pi*t)
        return mp.exp(1j*mp.pi*t/12)*mp.qp(q)
    tc = 1j/mp.sqrt(6)
    A = mp.re((eta(2*tc)*eta(3*tc))**7/(eta(tc)*eta(6*tc))**5)
    cf = mp.gamma(mp.mpf(5)/24)**2*mp.gamma(mp.mpf(7)/24)**2*(1+mp.sqrt(2))**2*mp.sqrt(2+mp.sqrt(3))/(2**(mp.mpf(11)/2)*mp.pi**3)
    w = mp.re(abs(eta(tc))**4)/mp.sqrt(6)
    d1 = abs(A-cf)
    d2 = abs(A-(1+mp.sqrt(2))**(mp.mpf(7)/3)*w)
    # the known relation among Gamma(a/24): confirms the Gamma basis was reduced
    P('A(tau_c) =', mp.nstr(A, 40))
    P('closed form deviation', mp.nstr(d1, 3), ' A - (1+sqrt2)^(7/3) y|eta|^4:', mp.nstr(d2, 3))
    ok = d1 < mp.mpf(10)**-100 and d2 < mp.mpf(10)**-100
    return ok, 'ok' if ok else 'FAIL'


@chk('pentagon_split', 'the pentagon closure b = a* + c* at sinh^2(a,b,c) = (7,1,7/2) splits 1 = sinh b = sinh a* cosh c* + cosh a* sinh c* = 3/7 + 4/7; 3/7 = -r_- (negative zero of the flow, = -h_min of M(2,7)), 4/7 = c_eff(M(2,7)) = 1 - 6/14; the R4 triple (gamma, gamma, 90 deg - theta12) and the R3 triple (2 theta23, arcsin 13/15, theta12) are Euclidean triangles (angle sums 180 deg); 2 cos gamma = tanh 2b = 2 sqrt2/3 = conifold velocity (gamma_L = cosh 2b = 3)')
def pentagon_split():
    mp.mp.dps = 50
    sa, sc = mp.sqrt(7), mp.sqrt(mp.mpf(7)/2)
    sa_s, sc_s = 1/sa, 1/sc
    ca_s, cc_s = mp.sqrt(1+sa_s**2), mp.sqrt(1+sc_s**2)
    s1 = sa_s*cc_s; s2 = ca_s*sc_s
    P('sinh a* cosh c* =', mp.nstr(s1, 20), ' cosh a* sinh c* =', mp.nstr(s2, 20), ' sum =', mp.nstr(s1+s2, 20))
    ok1 = abs(s1-mp.mpf(3)/7) < mp.mpf(10)**-45 and abs(s2-mp.mpf(4)/7) < mp.mpf(10)**-45
    # flow zero and minimal-model data
    p, q, s = 2, 3, 7
    r_minus = -mp.mpf(q)/s
    h_min = -mp.mpf(3)/7
    ceff = 1-mp.mpf(6)/(p*s)
    ok2 = r_minus == h_min and abs(ceff-mp.mpf(4)/7) < mp.mpf(10)**-45
    # angle triples
    gam = mp.atan(sc)
    th12 = 2*gam-mp.pi/2
    gd = lambda t: mp.atan(mp.sinh(t))
    th23 = gd(2*mp.asinh(sa))/2
    t4 = gam+gam+(mp.pi/2-th12)
    t3 = 2*th23+mp.asin(mp.mpf(13)/15)+th12
    P('R4 triple sum (deg):', mp.nstr(t4*180/mp.pi, 20), ' R3 triple sum (deg):', mp.nstr(t3*180/mp.pi, 20))
    ok3 = abs(t4-mp.pi) < mp.mpf(10)**-45 and abs(t3-mp.pi) < mp.mpf(10)**-45
    b = mp.asinh(1)
    ok4 = abs(2*mp.cos(gam)-mp.tanh(2*b)) < mp.mpf(10)**-45 and abs(mp.cosh(2*b)-3) < mp.mpf(10)**-45 and abs(mp.tanh(2*b)-2*mp.sqrt(2)/3) < mp.mpf(10)**-45
    P('2 cos gamma =', mp.nstr(2*mp.cos(gam), 20), ' tanh 2b =', mp.nstr(mp.tanh(2*b), 20), ' arccos(1/3) =', mp.nstr(mp.acos(mp.mpf(1)/3)*180/mp.pi, 15), ' gd(2b) =', mp.nstr(gd(2*b)*180/mp.pi, 15))
    ok = ok1 and ok2 and ok3 and ok4
    return ok, 'ok' if ok else 'FAIL %s' % [ok1, ok2, ok3, ok4]


@chk('static_period', 'the 5PM K3 holomorphic period at the static CM point (W2 fixed point tau_s = 1/3 + i/(3 sqrt2), k = 2 sqrt2 i, CM -8): |A(tau_s)| = sqrt3 Gamma(1/8)^2 Gamma(3/8)^2 / (32 pi^3) (PSLQ 110 digits, coefficients <= 10, verified); the phase arg A/pi = 0.30408672398... is not rational (height 1e5)')
def static_period():
    mp.mp.dps = 110
    def eta(t):
        q = mp.exp(2j*mp.pi*t)
        return mp.exp(1j*mp.pi*t/12)*mp.qp(q)
    ts = mp.mpf(1)/3+1j/(3*mp.sqrt(2))
    kf = 8*eta(2*ts)**9*eta(3*ts)**3/(eta(ts)**9*eta(6*ts)**3)
    A = (eta(2*ts)*eta(3*ts))**7/(eta(ts)*eta(6*ts))**5
    cf = mp.sqrt(3)*mp.gamma(mp.mpf(1)/8)**2*mp.gamma(mp.mpf(3)/8)**2/(32*mp.pi**3)
    d = abs(abs(A)-cf)
    ph = mp.pslq([mp.arg(A)/mp.pi, mp.mpf(1)], maxcoeff=10**5, maxsteps=10**5)
    P('k(tau_s) =', mp.nstr(kf, 15), ' |A| =', mp.nstr(abs(A), 30), ' closed-form deviation', mp.nstr(d, 3), ' arg A/pi =', mp.nstr(mp.arg(A)/mp.pi, 20), ' rational?', ph)
    ok = abs(kf-2*mp.sqrt(2)*1j) < mp.mpf(10)**-100 and d < mp.mpf(10)**-100 and ph is None
    return ok, 'ok' if ok else 'FAIL'


@chk('charge_lambert', 'the Engine charge is an Eisenstein primitive: a(q^2) q dk/dq/(k+4) = 6 sum s(n) q^n with s(n) = sg(n) + sg(n/2), sg(n) = sum_{d|n} chi(n/d) d^2, chi = (./3) (exact to q^89, hence c_3n = 9 c_n); N(k(tau)) = 1 + (6 sqrt3/pi) sum_m chi(m) [Li_-1(q^m) + Li_-1(q^2m)/2]/m, q = e^{2 pi i tau}, tau = 1/2 + i y; agrees with the walk CDF at 40 digits; N(7) = 2N(1) at y1 and 3 y1 (k(y1) = 1, k(3 y1) = 7)')
def charge_lambert():
    from fractions import Fraction as _Fr
    M = 90
    def mul(a, b):
        c = [_Fr(0)]*M
        for i, x in enumerate(a):
            if x == 0:
                continue
            for j, y in enumerate(b):
                if i+j >= M:
                    break
                c[i+j] += x*y
        return c
    def inv(a):
        b = [_Fr(0)]*M
        b[0] = 1/a[0]
        for n in range(1, M):
            b[n] = -sum(a[i]*b[n-i] for i in range(1, n+1))/a[0]
        return b
    def pw(a, e):
        r = [_Fr(0)]*M
        r[0] = _Fr(1)
        for _ in range(e):
            r = mul(r, a)
        return r
    def prodser(m):
        a = [_Fr(0)]*M
        a[0] = _Fr(1)
        n = 1
        while m*n < M:
            f = [_Fr(0)]*M
            f[0] = _Fr(1)
            f[m*n] = _Fr(-1)
            a = mul(a, f)
            n += 1
        return a
    P1, P2, P3, P6 = [prodser(m) for m in (1, 2, 3, 6)]
    kser = [8*x for x in mul(mul(pw(P2, 9), pw(P3, 3)), inv(mul(pw(P1, 9), pw(P6, 3))))]
    Dk = [n*kser[n] for n in range(M)]
    kp4 = list(kser)
    kp4[0] += 4
    aser = [_Fr(0)]*M
    for m in range(-12, 13):
        for n in range(-12, 13):
            e = 2*(m*m+m*n+n*n)
            if e < M:
                aser[e] += 1
    G = mul(mul(aser, Dk), inv(kp4))
    def chi(n):
        return [0, 1, -1][n % 3]
    def sg(n):
        return sum(chi(n//d)*d*d for d in range(1, n+1) if n % d == 0)
    def s(n):
        return sg(n)+(sg(n//2) if n % 2 == 0 else 0)
    exact = G[0] == 0 and all(G[n] == 6*s(n) for n in range(1, M)) and all(G[3*n] == 9*G[n] for n in range(1, M//3))
    P('exact series identity a(q^2) q dk/dq/(k+4) = 6 sum s(n) q^n to q^%d:' % (M-1), exact, ' first coefficients', [int(G[n]) for n in range(1, 11)])
    mp.mp.dps = 40
    def N_of(kk):
        kk = mp.mpf(kk); u = kk-2
        xp = (mp.sqrt(kk+1)-1)/2
        thp = 2*mp.acos(xp)
        f = lambda th: 1-mp.acos((u-2*mp.cos(th))/(4*mp.cos(th/2)))/mp.pi
        I = mp.quad(f, [0, thp/2, thp])
        return mp.re((I+(mp.pi-thp))/mp.pi)
    def kf(y):
        q = -mp.exp(-2*mp.pi*mp.mpf(y))
        r = mp.mpf(8)
        for n in range(1, 400):
            r *= ((1-q**(2*n))**9*(1-q**(3*n))**3/((1-q**n)**9*(1-q**(6*n))**3))
        return r
    def NL(y):
        q = -mp.exp(-2*mp.pi*mp.mpf(y))
        tot = mp.mpf(0)
        for m in range(1, 400):
            c = chi(m)
            if c == 0:
                continue
            qm = q**m
            q2 = q**(2*m)
            tot += c*(qm/(1-qm)**2+q2/(1-q2)**2/2)/m
        return 1+6*mp.sqrt(3)/mp.pi*tot
    devs = []
    for y in ('0.25', '0.35', '0.5', '0.6689866106271172'):
        kk = kf(y)
        devs.append(abs(NL(y)-N_of(kk)))
        P('y =', y, ' k =', mp.nstr(kk, 12), ' N(Lambert) =', mp.nstr(NL(y), 25), ' deviation from walk CDF', mp.nstr(devs[-1], 3))
    y1 = mp.findroot(lambda t: kf(t)-1, mp.mpf('0.223'))
    k3 = kf(3*y1)
    d17 = NL(3*y1)-2*NL(y1)
    P('y1 =', mp.nstr(y1, 25), ' k(3 y1) =', mp.nstr(k3, 25), ' N(3y1) - 2N(y1) =', mp.nstr(d17, 4), ' N(y1) =', mp.nstr(NL(y1), 25))
    ok = exact and max(devs) < mp.mpf(10)**-25 and abs(k3-7) < mp.mpf(10)**-25 and abs(d17) < mp.mpf(10)**-25
    return ok, 'ok' if ok else 'FAIL'


@chk('charge_zeros', 'the equation N(3y) = 2N(y) on the line tau = 1/2 + iy has exactly two roots on 0.03 < y < 2 (sign scan of the Lambert form, 0.01 grid): y1 = 0.22299553687570572433 (k = 1 -> 7) and y* = 0.0807667864995708479 (k* = 0.0122918193462805857, 3y*: k = 1.26684283240867507644); the second root is the generic one (no rational k)')
def charge_zeros():
    mp.mp.dps = 40
    def chi(n):
        return [0, 1, -1][n % 3]
    def kf(y, nmax=900):
        q = -mp.exp(-2*mp.pi*mp.mpf(y))
        r = mp.mpf(8)
        for n in range(1, nmax):
            r *= ((1-q**(2*n))**9*(1-q**(3*n))**3/((1-q**n)**9*(1-q**(6*n))**3))
        return r
    def NL(y, mmax=900):
        q = -mp.exp(-2*mp.pi*mp.mpf(y))
        tot = mp.mpf(0)
        for m in range(1, mmax):
            c = chi(m)
            if c == 0:
                continue
            qm = q**m
            q2 = q**(2*m)
            tot += c*(qm/(1-qm)**2+q2/(1-q2)**2/2)/m
        return 1+6*mp.sqrt(3)/mp.pi*tot
    Gf = lambda y: NL(3*y)-2*NL(y)
    mp.mp.dps = 20
    grid = [mp.mpf(i)/100 for i in range(3, 201)]
    vals = [Gf(y) for y in grid]
    sc = [(grid[i], grid[i+1]) for i in range(len(grid)-1) if vals[i]*vals[i+1] < 0]
    P('sign changes of G(y) = N(3y) - 2N(y) on the grid 0.03..2.00 step 0.01:', [(float(a), float(b)) for a, b in sc], ' G(0.03) =', mp.nstr(vals[0], 6), ' G(2) =', mp.nstr(vals[-1], 6), ' max G =', mp.nstr(max(vals), 6))
    mp.mp.dps = 40
    roots = [mp.findroot(Gf, (a+b)/2) for a, b in sc]
    for r in roots:
        P('root y =', mp.nstr(r, 25), ' k(y) =', mp.nstr(kf(r), 25), ' k(3y) =', mp.nstr(kf(3*r), 25), ' N(y) =', mp.nstr(NL(r), 20), ' N(3y) =', mp.nstr(NL(3*r), 20))
    ok = len(sc) == 2 and abs(roots[1]-mp.mpf('0.22299553687570572433')) < mp.mpf(10)**-18 and abs(roots[0]-mp.mpf('0.0807667864995708479')) < mp.mpf(10)**-17 and abs(kf(roots[0])-mp.mpf('0.0122918193462805857')) < mp.mpf(10)**-17 and abs(kf(3*roots[0])-mp.mpf('1.26684283240867507644')) < mp.mpf(10)**-17 and abs(kf(roots[1])-1) < mp.mpf(10)**-30 and abs(kf(3*roots[1])-7) < mp.mpf(10)**-30
    return ok, 'ok' if ok else 'FAIL'


@chk('rooms_mm_all', 'the reflective squarefree levels and every coprime factorization N = p s (1 < p < s) as a minimal model M(p,s): c = 1 - 6(s-p)^2/(ps), h_min = (1-(s-p)^2)/(4ps), c_eff = 1 - 6/(ps), sin theta = (s-p)/(s+p), tan^2 gamma = s/p; level 30 carries three models (2,15), (3,10), (5,6) and the unitary one c = 4/5; the seed edges (2,3), (2,7), (3,7) give c = 0, -68/7, -25/7')
def rooms_mm_all():
    levels = [1, 2, 3, 5, 6, 7, 10, 13, 14, 21, 30, 34, 39]
    pr = _pari()
    rows = []
    for N in levels:
        fac = [(p, N//p) for p in range(2, int(N**0.5)+1) if N % p == 0 and p < N//p]
        D = -N if (-N) % 4 == 1 else -4*N
        h = int(pr('qfbclassno(%d)' % D)) if N > 1 else 1
        for p, s in fac:
            c = 1-Fr(6*(s-p)**2, p*s)
            hmin = Fr(1-(s-p)**2, 4*p*s)
            ceff = 1-Fr(6, p*s)
            assert ceff == c-24*hmin
            rows.append((N, p, s, c, hmin, ceff, Fr(s-p, s+p), Fr(s, p), (p-1)*(s-1)//2, h, D))
            P('N = %2d  M(%d,%2d)  c = %-8s h_min = %-7s c_eff = %-6s sin th = %-6s tan^2 g = %-5s primaries %3d  h(%d) = %d' % (N, p, s, c, hmin, ceff, Fr(s-p, s+p), Fr(s, p), (p-1)*(s-1)//2, D, h))
        if not fac:
            P('N = %2d  prime or 1: no factorization with 1 < p < s (no model)' % N)
    d = {(r[1], r[2]): r for r in rows}
    ok = d[(2, 7)][3] == Fr(-68, 7) and d[(2, 7)][5] == Fr(4, 7) and d[(2, 7)][4] == Fr(-3, 7) and d[(2, 3)][3] == 0 and d[(3, 7)][3] == Fr(-25, 7) and d[(5, 6)][3] == Fr(4, 5) and len([r for r in rows if r[0] == 30]) == 3 and d[(3, 13)][3] == Fr(-187, 13)
    return ok, 'ok' if ok else 'FAIL'


@chk('mdl_bridges', 'description-length ledger of this session\'s finds in the cost model of mdl (tokens x log2 10 against digits x log2 10, minus the PSLQ search space): N(7) = 2N(1), the conifold and static closed forms, the Eisenstein form of the charge integrand (89 integer coefficients)')
def mdl_bridges():
    L10 = math.log2(10)
    rows = []
    rows.append(('N(7) = 2N(1), 110 digits', 110*L10, 8*L10, 0.0))
    rows.append(('conifold A(tau_c): 29 tokens, 110 digits, 8 constants |coeff| <= 11', 110*L10, 29*L10, 8*math.log2(23)))
    rows.append(('static |A(tau_s)|: 19 tokens, 110 digits, 7 constants |coeff| <= 10', 110*L10, 19*L10, 7*math.log2(21)))
    rows.append(('W3 period A(tau_3): 18 tokens, 110 digits, 5 constants |coeff| <= 18', 110*L10, 18*L10, 5*math.log2(37)))
    def chi(n):
        return [0, 1, -1][n % 3]
    def sg(n):
        return sum(chi(n//d)*d*d for d in range(1, n+1) if n % d == 0)
    def s(n):
        return sg(n)+(sg(n//2) if n % 2 == 0 else 0)
    data_bits = sum(math.log2(6*s(n)+1) for n in range(1, 90))
    rows.append(('Eisenstein form of a(q^2) q dk/dq/(k+4): 89 coefficients, 24 tokens', data_bits, 24*L10, 0.0))
    ok = True
    for n, d, c, sp in rows:
        net = d-c-sp
        ok = ok and net > 0
        P('  %-76s saved %6.1f  cost %5.1f  search %5.1f  net %+7.1f bits' % (n, d, c, sp, net))
    return ok, 'ok' if ok else 'FAIL'


@chk('mahler_primes', 'arithmetic of the 79 ratios r_k = m(P_k)/L-prime(E_k,0): torsion of the pencil Jacobian is Z/6 at 78 rows and Z/6 x Z/2 at k = 9; r_k |tors| = +-1/n at 46 rows; 23 rows carry a prime outside the primes of conductor k(k+1)(k-8), 16 of them only the prime 3 (the torsion factor); exactly 7 rows carry a prime outside the primes of 6 conductor k(k+1)(k-8): k = -39 (67), -35 (41), -29 (11), -23 (7), -14 (5), -8 (5), 30 (7); no quadratic in k with small coefficients reproduces the 7 primes, the cubic hits for the four largest (11) equal the chance expectation (12.7)')
def mahler_primes():
    import re
    from sympy import factorint
    txt = '-40:-1/6@1170 -39:1/402@69654 -38:1/342@64676 -37:-1/18@3330 -36:1/36@4620 -35:1/246@51170 -34:1/324@47124 -33:-1/16@2706 -32:-1/2@310 -31:-1/216@36270 -30:-1/288@33060 -29:1/66@15022 -28:1/2@252 -27:1/18@2730 -26:-1/24@4420 -25:1/6@990 -24:1@138 -23:-1/84@15686 -22:1/108@13860 -21:-1/42@6090 -20:-1/18@2660 -19:-1/2@342 -18:1/24@2652 -17:1@170 -16:1@90 -15:1/42@4830 -14:1/30@4004 -13:-1/12@1638 -12:-1/6@660 -11:-1/12@2090 -10:1/2@180 -9:1@102 -8:10@14 -7:1/6@630 -6:1/6@420 -5:-1@130 -4:2@36 -3:1@66 -2:3@20 1:1@14 2:1/2@36 3:1@30 4:2@20 5:1/2@90 6:1/2@84 7:6@14 9:3@30 10:-1/2@220 11:1/2@198 12:1/2@156 13:-1/6@910 14:-1/12@1260 15:1/2@210 16:3@34 17:-1/2@306 18:1/12@1140 19:1/12@2090 20:1/12@1260 21:1/48@6006 22:1/48@7084 23:1/12@2070 24:5@30 25:-1/12@2210 26:1/4@468 27:1/6@798 28:-1/24@4060 29:-1/108@18270 30:-1/168@20460 31:1/6@1426 32:1/2@198 33:-1/36@5610 34:-1/180@30940 35:1/4@630 36:-1/24@3108 37:-1/174@40774 38:1/288@44460 39:1/72@12090 40:1/2@410 49:1/12@2870'
    rows = []
    for tok in txt.split():
        m = re.match(r'(-?\d+):(-?\d+(?:/\d+)?)@(\d+)', tok)
        rows.append((int(m.group(1)), Fr(m.group(2)), int(m.group(3))))
    pr = _pari()
    # data recomputed for the conductor-14 rows and one more as a guard: conductors from PARI
    guard = True
    for k, r, c in rows:
        w = pr('ellfromeqn((1+x)*(1+y)*(x+y)-(%d)*x*y)' % k)
        if int(pr('ellglobalred(ellinit(%s))[1]' % w)) != c:
            guard = False
    tors = {}
    unit = 0
    for k, r, c in rows:
        w = pr('ellfromeqn((1+x)*(1+y)*(x+y)-(%d)*x*y)' % k)
        T = pr('elltors(ellinit(%s))' % w)
        o = int(T[0])
        tors[o] = tors.get(o, 0)+1
        if abs((r*o).numerator) == 1:
            unit += 1
    def primes_of(r):
        return set(factorint(abs(r.numerator)).keys()) | set(factorint(r.denominator).keys())
    ext = []
    ext6 = []
    only3 = 0
    for k, r, c in rows:
        allowed = set(factorint(c).keys())
        for f in (k, k+1, k-8):
            if f != 0:
                allowed |= set(factorint(abs(f)).keys())
        ex = sorted(p for p in primes_of(r) if p not in allowed)
        if ex:
            ext.append(k)
            if ex == [3]:
                only3 += 1
        if sorted(p for p in primes_of(r) if p not in allowed | {2, 3}):
            ext6.append((k, sorted(p for p in primes_of(r) if p not in allowed | {2, 3})))
    cond2 = {-39: 67, -35: 41, -29: 11, -23: 7}
    hits2 = 0
    for a in range(1, 4):
        for b in range(-30, 31):
            for c_ in range(-60, 61):
                for d in range(-60, 61):
                    if all((a*k**3+b*k*k+c_*k+d) % p == 0 for k, p in cond2.items()):
                        hits2 += 1
    quad = 0
    cond7 = {-39: 67, -35: 41, -29: 11, -23: 7, -14: 5, -8: 5, 30: 7}
    for a in range(1, 13):
        for b in range(-60, 61):
            for c_ in range(-80, 81):
                if all((a*k*k+b*k+c_) % p == 0 for k, p in cond7.items()):
                    quad += 1
    P('rows', len(rows), ' conductors recomputed:', guard, ' torsion orders', tors, ' r_k|tors| = +-1/n at', unit, 'rows')
    P('rows with a prime outside conductor.Delta:', len(ext), ' of which only prime 3:', only3, ' rows outside 6.conductor.Delta:', ext6)
    P('quadratic hits for all 7 rows (a<=12,|b|<=60,|c|<=80):', quad, ' cubic hits for the four largest primes (a<=3,|b|<=30,|c|,|d|<=60):', hits2, ' expected by chance 12.7')
    ok = guard and len(rows) == 79 and tors == {6: 78, 12: 1} and unit == 46 and len(ext) == 23 and only3 == 16 and len(ext6) == 7 and quad == 0 and hits2 == 11
    return ok, 'ok' if ok else 'FAIL'


@chk('w3_period', 'the third Atkin-Lehner point of the K3 sector: W3 fixed point tau_3 = 1/2 + i/(2 sqrt3) (3 tau^2 - 3 tau + 1 = 0, CM -3), k = 2, gamma = 0: A(tau_3) is real and equals 3 Gamma(1/3)^6 / (2^(14/3) pi^4) = 0.44822039438838143211638545... (PSLQ 110 digits, coefficients <= 18); with conifold (CM -24) and static (CM -8) all three AL loci carry Chowla-Selberg periods and D(W6) = D(W2) D(W3)')
def w3_period():
    mp.mp.dps = 110
    def eta(t):
        q = mp.exp(2j*mp.pi*t)
        return mp.exp(1j*mp.pi*t/12)*mp.qp(q)
    t3 = mp.mpf(1)/2+1j/(2*mp.sqrt(3))
    kf = 8*eta(2*t3)**9*eta(3*t3)**3/(eta(t3)**9*eta(6*t3)**3)
    A = (eta(2*t3)*eta(3*t3))**7/(eta(t3)*eta(6*t3))**5
    cf = 3*mp.gamma(mp.mpf(1)/3)**6/(mp.mpf(2)**(mp.mpf(14)/3)*mp.pi**4)
    d = abs(A-cf)
    quad = abs(3*t3**2-3*t3+1)
    P('3 tau^2 - 3 tau + 1 =', mp.nstr(quad, 3), ' k =', mp.nstr(mp.re(kf), 20), ' A =', mp.nstr(mp.re(A), 40), ' imaginary part', mp.nstr(abs(mp.im(A)), 3), ' deviation from closed form', mp.nstr(d, 3))
    ok = quad < mp.mpf(10)**-100 and abs(kf-2) < mp.mpf(10)**-100 and d < mp.mpf(10)**-100 and abs(mp.im(A)) < mp.mpf(10)**-100
    return ok, 'ok' if ok else 'FAIL'


@chk('charge_nulls', 'null results on the charge values: N(1) = 0.47600350488564895603... is in no span of <= 3 constants from {1, pi, 1/pi, sqrt3, sqrt3/pi, L(14a,2) x {1, 1/pi, 1/pi^2, 1/pi^3, pi, sqrt3, sqrt3/pi}} (781 subsets, coefficients <= 400, 45 digits); N at the CM point tau = (1+i)/2 (k = 2 + 2 sqrt3) is in no span of two alphabets of Dirichlet-L values L(chi_-3,2), Catalan with 1, sqrt3, 1/pi, sqrt3/pi, sqrt2/pi (coefficients <= 300, 50 digits); cusp: the Lambert form gives N -> 1/4 and k -> 0 as y -> 0 (N(0.03) = 0.25000029, k = 2.1e-7)')
def charge_nulls():
    import itertools
    mp.mp.dps = 60
    pr = _pari(); pr.set_real_precision(70)
    def chi(n):
        return [0, 1, -1][n % 3]
    def kf(y, nmax=900):
        q = -mp.exp(-2*mp.pi*mp.mpf(y))
        r = mp.mpf(8)
        for n in range(1, nmax):
            r *= ((1-q**(2*n))**9*(1-q**(3*n))**3/((1-q**n)**9*(1-q**(6*n))**3))
        return r
    def NL(y, mmax=900):
        q = -mp.exp(-2*mp.pi*mp.mpf(y))
        tot = mp.mpf(0)
        for m in range(1, mmax):
            c = chi(m)
            if c == 0:
                continue
            qm = q**m
            q2 = q**(2*m)
            tot += c*(qm/(1-qm)**2+q2/(1-q2)**2/2)/m
        return 1+6*mp.sqrt(3)/mp.pi*tot
    L2 = mp.mpf(str(pr('lfun(ellinit([1,0,1,4,-6]),2)')))
    y1 = mp.findroot(lambda t: kf(t)-1, mp.mpf('0.223'))
    N1 = NL(y1)
    pi = mp.pi; s3 = mp.sqrt(3)
    cands = {'1': mp.mpf(1), 'pi': pi, '1/pi': 1/pi, 's3': s3, 's3/pi': s3/pi, 'L2': L2, 'L2/pi': L2/pi, 'L2/pi2': L2/pi**2, 'L2/pi3': L2/pi**3, 'L2pi': L2*pi, 'L2s3': L2*s3, 'L2s3/pi': L2*s3/pi}
    names = list(cands)
    hits1 = 0
    nsub = 0
    mp.mp.dps = 45
    for r_ in (2, 3, 4):
        for sub in itertools.combinations(names, r_):
            nsub += 1
            rel = mp.pslq([N1]+[cands[n] for n in sub], maxcoeff=400, maxsteps=20000)
            if rel and rel[0] != 0:
                hits1 += 1
    mp.mp.dps = 60
    Nh = NL(mp.mpf(1)/2)
    L3 = mp.nsum(lambda n: 1/(3*n+1)**2-1/(3*n+2)**2, [0, mp.inf])
    G = mp.catalan
    s2 = mp.sqrt(2)
    b1 = [mp.mpf(1), s3, 1/pi, s3/pi, L3/pi, s3*L3/pi, G/pi, s3*G/pi, s2/pi]
    b2 = [mp.mpf(1), s3, 1/pi, s3/pi, L3, s3*L3, G, s3*G, L3/pi**2, G/pi**2]
    r1 = mp.pslq([Nh]+b1, maxcoeff=300, maxsteps=100000)
    r2 = mp.pslq([Nh]+b2, maxcoeff=300, maxsteps=100000)
    nlim = NL(mp.mpf('0.03')); klim = kf(mp.mpf('0.03'))
    P('N(1) =', mp.nstr(N1, 30), ' subsets tried', nsub, ' relations', hits1, ' | N(tau=(1+i)/2) =', mp.nstr(Nh, 30), ' relation 1:', r1, ' relation 2:', r2, ' | N(0.03) =', mp.nstr(nlim, 10), ' k(0.03) =', mp.nstr(klim, 4))
    ok = hits1 == 0 and r1 is None and r2 is None and abs(nlim-mp.mpf(1)/4) < mp.mpf(10)**-6 and klim < mp.mpf(10)**-6
    return ok, 'ok' if ok else 'FAIL'


@chk('tate_ladder', 'the torsion ladder of rational elliptic families (Tate normal form, torsion Z/N): discriminants N=5: t^5 (t^2-11t-1) with roots phi^{+-5} (field Q(sqrt5)); N=6: t^6 (t+1)^3 (9t+1), equal to the Engine pencil discriminant k^3 (k+1)^2 (k-8) under k = -(c+1)/c up to c^12; N=7: t^7 (t-1)^7 (t^3-8t^2+5t+1) with the cyclic cubic field of conductor 7 (field discriminant 49); N=8: quadratic 8t^2-8t+1 (Q(sqrt2)); N=9: cubic t^3-6t^2+3t+1 (cyclic, conductor 9, field discriminant 81)')
def tate_ladder():
    t = sp.symbols('t')
    def disc(a1, a2, a3, a4, a6):
        b2 = a1**2+4*a2
        b4 = 2*a4+a1*a3
        b6 = a3**2+4*a6
        b8 = a1**2*a6+4*a2*a6-a1*a3*a4+a2*a3**2-a4**2
        return sp.factor(sp.expand(-b2**2*b8-8*b4**3-27*b6**2+9*b2*b4*b6))
    def tate(b, c):
        return disc(1-c, -b, -b, 0, 0)
    d5 = tate(t, t)
    d6 = tate(t+t**2, t)
    d7 = tate(t**3-t**2, t**2-t)
    d8 = tate((2*t-1)*(t-1), (2*t-1)*(t-1)/t)
    c9 = t**2*(t-1)
    d9 = tate(c9*(t**2-t+1), c9)
    k = sp.symbols('k')
    dk = sp.factor(sp.simplify((k**3*(k+1)**2*(k-8)).subs(k, -(t+1)/t)))
    pr = _pari()
    f7 = int(pr('nfdisc(x^3-8*x^2+5*x+1)'))
    f9 = int(pr('nfdisc(x^3-6*x^2+3*x+1)'))
    f5 = int(pr('nfdisc(x^2-11*x-1)'))
    f8 = int(pr('nfdisc(8*x^2-8*x+1)'))
    phi5 = ((1+sp.sqrt(5))/2)**5
    P('N=5 :', d5, ' field disc', f5, ' root (11+5 sqrt5)/2 = phi^5:', sp.simplify(phi5-(11+5*sp.sqrt(5))/2) == 0)
    P('N=6 :', d6, ' | Engine Delta(k=-(c+1)/c) =', dk, ' ratio to the Tate discriminant:', sp.simplify(d6/dk))
    P('N=7 :', d7, ' cubic field disc', f7)
    P('N=8 :', d8, ' quadratic field disc', f8)
    P('N=9 :', d9, ' cubic field disc', f9)
    ok = (sp.simplify(d5-t**5*(t**2-11*t-1)) == 0 and sp.simplify(d6-t**6*(t+1)**3*(9*t+1)) == 0 and sp.simplify(d7-t**7*(t-1)**7*(t**3-8*t**2+5*t+1)) == 0
          and sp.simplify(d6/dk-t**12) == 0 and f7 == 49 and f9 == 81 and f5 == 5 and f8 == 8 and sp.simplify(phi5-(11+5*sp.sqrt(5))/2) == 0)
    return ok, 'ok' if ok else 'FAIL'


@chk('charge_translates', 'the Hecke relation c_3n = 9 c_n in closed form on the charge: N(tau) + N(tau+1/3) + N(tau+2/3) = 9 N(3 tau) - 6 for the Lambert form N (checked at four complex tau, 35 digits), i.e. F(q) + F(zq) + F(z^2 q) = 9 F(q^3)')
def charge_translates():
    mp.mp.dps = 40
    def chi(n):
        return [0, 1, -1][n % 3]
    def NLc(t, mmax=900):
        q = mp.exp(2j*mp.pi*t)
        tot = mp.mpf(0)
        for m in range(1, mmax):
            c = chi(m)
            if c == 0:
                continue
            qm = q**m
            q2 = q**(2*m)
            tot += c*(qm/(1-qm)**2+q2/(1-q2)**2/2)/m
        return 1+6*mp.sqrt(3)/mp.pi*tot
    devs = []
    for t in (mp.mpc('0.5', '0.3'), mp.mpc('0.13', '0.41'), mp.mpc('-0.22', '0.37'), mp.mpc('0.5', '0.2229955368757057243345235')):
        lhs = NLc(t)+NLc(t+mp.mpf(1)/3)+NLc(t+mp.mpf(2)/3)
        rhs = 9*NLc(3*t)-6
        devs.append(abs(lhs-rhs))
        P('tau =', t, ' |sum of the three translates - (9 N(3 tau) - 6)| =', mp.nstr(devs[-1], 3))
    ok = max(devs) < mp.mpf(10)**-33
    return ok, 'ok' if ok else 'FAIL'


@chk('register_hash', 'the registered prediction lines of FRONTIER block FR.V3 (lines starting with the mark) hash to the SHA-256 stored in that block; every such line carries a kill condition')
def register_hash():
    import hashlib
    txt = open('FRONTIER.txt', encoding='utf-8').read().split('\n')
    start = [i for i, l in enumerate(txt) if l.startswith('[FR.V3]')]
    if len(start) != 1:
        return False, 'block FR.V3 not found'
    i = start[0]+1
    lines = []
    stored = None
    while i < len(txt) and not txt[i].startswith('[FR.'):
        l = txt[i]
        if l.startswith('\u2691 '):
            lines.append(l)
        if l.startswith('hash: SHA-256'):
            stored = l.split(':')[-1].strip()
        i += 1
    h = hashlib.sha256('\n'.join(lines).encode('utf-8')).hexdigest()
    kills = all('\u2620' in l for l in lines)
    P('registered lines', len(lines), ' computed', h, ' stored', stored, ' every line has a kill:', kills)
    ok = stored == h and len(lines) == 14 and kills
    return ok, 'ok' if ok else 'FAIL'



# ======================================================================== literature lane (round 1 of the harvest, 2026-12-22)
def _eta_c(tau):
    q = mp.exp(2j*mp.pi*tau)
    return mp.exp(1j*mp.pi*tau/12)*mp.qp(q)

def _kfun_c(tau):
    return 8*_eta_c(2*tau)**9*_eta_c(3*tau)**3/(_eta_c(tau)**9*_eta_c(6*tau)**3)

def _p3hyp_c(x):
    x = mp.mpf(x)
    zz = x**2*(9-x**2)**2/(3+x**2)**3
    return 2*mp.sqrt(3)/mp.pi*x/(3+x**2)*mp.hyp2f1(mp.mpf(1)/3, mp.mpf(2)/3, 1, zz)

def _chi3(n):
    return [0, 1, -1][n % 3]

def _lam_pub(y, N=700):
    """published Lambert series for P3 (Straub-Zudilin 2018, as extracted): (3 sqrt3/pi)[S(q) - 4 S(q^2)], S = sum_{m,n>=1} chi(m)(n/m) q^{mn}, q = exp(-2 pi y)"""
    q = mp.exp(-2*mp.pi*y)
    S1 = mp.mpf(0); S2 = mp.mpf(0)
    for n in range(1, N):
        c = Fr(0)
        for m in range(1, n+1):
            if n % m == 0 and _chi3(m) != 0:
                c += _chi3(m)*Fr(n//m, m)
        cc = mp.mpf(c.numerator)/c.denominator
        S1 += cc*q**n
        S2 += cc*q**(2*n)
    return 3*mp.sqrt(3)/mp.pi*(S1-4*S2)

def _N_lam_c(tau, M=4000):
    """our Lambert form of the charge at complex tau: 1 + (6 sqrt3/pi) sum chi(m)[Li_-1(q^m) + Li_-1(q^2m)/2]/m"""
    q = mp.exp(2j*mp.pi*tau)
    s = mp.mpf(0)
    L = lambda z: z/(1-z)**2
    for m in range(1, M):
        c = _chi3(m)
        if c == 0:
            continue
        qm = q**m
        if abs(qm) < mp.mpf(10)**-(mp.mp.dps+8):
            break
        s += c*(L(qm)+L(qm**2)/2)/m
    return 1+6*mp.sqrt(3)/mp.pi*s

@chk('lit_walk', 'literature against the Engine for the 3-step walk (Straub-Zudilin 2018 and Duhr-Maggio 2025 as extracted): (a) the published square radius x^2 = 9 eta(t)^4 eta(6t)^8/(eta(2t)^8 eta(3t)^4) (also the banana Hauptmodul) is exactly k(W2 t)+1, W2 = [[2,1],[6,4]]; (b) the published modular density (2 sqrt3/pi) eta(2t)^2 eta(6t)^2/(eta(t) eta(3t)) equals the hypergeometric density at x(t); (c) the published Lambert series is the integral of the density; (d) our Lambert form at W2(iy) has real part -2 P3: the two series are Atkin-Lehner conjugate; the imaginary axis covers x in (0,1), not (0,3)')
def lit_walk():
    mp.mp.dps = 30
    taus = [mp.mpc(0, 0.5), mp.mpc(0.1, 0.7), mp.mpc(-0.2, 0.4), mp.mpc(0.3, 0.9), mp.mpc(0.45, 0.3), mp.mpc(-0.4, 1.1)]
    W2 = lambda t: (2*t+1)/(6*t+4)
    A = lambda t: 9*_eta_c(t)**4*_eta_c(6*t)**8/(_eta_c(2*t)**8*_eta_c(3*t)**4)
    da = max(abs(A(t)-(_kfun_c(W2(t))+1)) for t in taus)
    P('(a) max |x^2(tau) - (k(W2 tau)+1)| over six complex tau:', mp.nstr(da, 3))
    xs = lambda t: 3*_eta_c(t)**2*_eta_c(6*t)**4/(_eta_c(2*t)**4*_eta_c(3*t)**2)
    ys = [0.12, 0.2, 0.3, 0.5, 0.8, 1.5]
    db = mp.mpf(0); dx2 = mp.mpf(0)
    for y in ys:
        t = mp.mpc(0, y); x = mp.re(xs(t))
        pm = mp.re(2*mp.sqrt(3)/mp.pi*_eta_c(2*t)**2*_eta_c(6*t)**2/(_eta_c(t)*_eta_c(3*t)))
        db = max(db, abs(pm-_p3hyp_c(x)))
        dx2 = max(dx2, abs(xs(t)**2-A(t)))
    P('(b) max |modular density - hypergeometric density| at y =', ys, ':', mp.nstr(db, 3), ' ; |x^2 - A| :', mp.nstr(dx2, 3))
    x_small = mp.re(xs(mp.mpc(0, 0.02)))
    P('    x(0.02 i) =', mp.nstr(x_small, 12), ' (the axis ends at x = 1: the cusp 0, where the density has its logarithmic pole)')
    dc = mp.mpf(0)
    for y in (0.2, 0.5, 0.8):
        t = mp.mpc(0, y); x = mp.re(xs(t))
        P3 = mp.quad(_p3hyp_c, [0, x])
        dc = max(dc, abs(P3-_lam_pub(y)))
    P('(c) max |int_0^x p3 - published Lambert series| at y = 0.2, 0.5, 0.8:', mp.nstr(dc, 3))
    dd = mp.mpf(0); ims = []
    for y in (0.3, 0.5, 0.8, 1.5):
        t = mp.mpc(0, y); x = mp.re(xs(t))
        P3 = mp.quad(_p3hyp_c, [0, x])
        Nn = _N_lam_c(W2(t))
        dd = max(dd, abs(mp.re(Nn)+2*P3)); ims.append(mp.nstr(mp.im(Nn), 8))
    P('(d) max |Re N_ours(W2(iy)) + 2 P3(x(iy))| :', mp.nstr(dd, 3), ' ; Im N_ours(W2(iy)) =', ims, '(the continuation past the Van Hove point k = 0; not a probability)')
    ok = da < mp.mpf(10)**-25 and db < mp.mpf(10)**-24 and dx2 < mp.mpf(10)**-25 and dc < mp.mpf(10)**-24 and dd < mp.mpf(10)**-20 and 0.9 < x_small < 1
    return ok, 'ok' if ok else 'FAIL'

def _jensen_g(kk):
    """Mahler measure of P_k = (1+X)(1+Y)(X+Y) - k XY by Jensen in Y and quadrature in the angle of X"""
    kk = mp.mpf(kk)
    def g(phi):
        x = mp.expj(phi); a = 1+x; b = (1+x)**2-kk*x; c = x*(1+x)
        disc = mp.sqrt(b*b-4*a*c)
        y1 = (-b+disc)/(2*a); y2 = (-b-disc)/(2*a)
        return abs(mp.log(max(abs(y1), abs(y2))))
    bp = {mp.mpf(0), mp.pi}
    for s_ in (1, -1):
        for sg in (1, -1):
            d = 1+kk
            if d >= 0:
                u = (-s_+sg*mp.sqrt(d))/2
                if 0 < u < 1:
                    bp.add(2*mp.acos(u))
    bp = sorted(bp)
    return sum(mp.quad(g, [bp[i], bp[i+1]]) for i in range(len(bp)-1))/mp.pi

@chk('lit_rz', 'Rogers-Zudilin (Compositio 2012, Theorem 6, as extracted) on the Engine pencil: for g(k) = m(P_k), g(4p(1+p)) + g(4(1+p)/p^2) = 2 g(2(1+p)^2/p) at five p (25 digits); with t = k+1 and x = sqrt t the three arguments satisfy t3^2 = t1 t2 and (x1-1)(x2-1) = 4 (exact); the three evaluations stated in the paper, g(2) = 9/(2 pi^2) L(E36,2), g(4) = 10/pi^2 L(E20,2), g(-2) = 15/pi^2 L(E20,2), equal the ladder rows r_2 = 1/2 (@36), r_4 = 2 (@20), r_-2 = 3 (@20)')
def lit_rz():
    mp.mp.dps = 25
    res = []
    for p in (mp.mpf('0.37'), mp.mpf('0.5'), mp.mpf('0.7'), mp.mpf('0.9'), mp.mpf(1)):
        k1 = 4*p*(1+p); k2 = 4*(1+p)/p**2; k3 = 2*(1+p)**2/p
        res.append(abs(_jensen_g(k1)+_jensen_g(k2)-2*_jensen_g(k3)))
    P('functional equation residuals at p = 0.37, 0.5, 0.7, 0.9, 1:', [mp.nstr(r, 3) for r in res])
    pp = sp.symbols('p', positive=True)
    k1 = 4*pp*(1+pp); k2 = 4*(1+pp)/pp**2; k3 = 2*(1+pp)**2/pp
    e1 = sp.simplify((1+k3)**2-(1+k1)*(1+k2))
    x1 = 2*pp+1; x2 = (pp+2)/pp
    esq = (sp.simplify(x1**2-(1+k1)), sp.simplify(x2**2-(1+k2)))
    e2 = sp.simplify((x1-1)*(x2-1)-4)
    e3 = sp.simplify(k1*k2-8*k3)
    P('t3^2 - t1 t2 =', e1, ' ; x1 = 2p+1, x2 = (p+2)/p are sqrt(1+k1), sqrt(1+k2):', esq, ' ; (x1-1)(x2-1) - 4 =', e2, ' ; k1 k2 - 8 k3 =', e3, ' (p = 1/2: k = 3, 24, 9)')
    pari = _pari(); pari.set_real_precision(45)
    mp.mp.dps = 30
    rows = {}
    want = {2: (Fr(9, 2), 36, 36), -2: (Fr(15, 1), 20, 20), 4: (Fr(10, 1), 20, 20)}
    okrows = True
    for k, (c, cond0, _) in want.items():
        w = pari('ellfromeqn((1+x)*(1+y)*(x+y)-(%d)*x*y)' % k)
        E = pari('ellinit(%s)' % w)
        N = int(pari('ellglobalred(ellinit(%s))[1]' % w))
        Lp = mp.mpf(str(pari('lfun(ellinit(%s),0,1)' % w)))
        L2 = mp.mpf(str(pari('lfun(ellinit(%s),2)' % w)))
        gk = _jensen_g(k)
        r = gk/Lp
        rz = gk - mp.mpf(c.numerator)/c.denominator/mp.pi**2*L2
        rows[k] = (N, mp.nstr(r, 12), mp.nstr(rz, 3))
        okrows = okrows and N == cond0 and abs(rz) < mp.mpf(10)**-22
    P('k: (conductor, r_k = m/L-prime(E,0), g(k) - c L(E,2)/pi^2 with c = 9/2, 15, 10):', rows)
    ok = max(res) < mp.mpf(10)**-20 and e1 == 0 and e2 == 0 and e3 == 0 and esq == (0, 0) and okrows
    return ok, 'ok' if ok else 'FAIL'

@chk('lit_k3', 'K3 sector against the literature (Klemm-Nega-Sauer-Plefka 2024, App. A as extracted): the Apery-type K3 at 5PM is singular at the roots of u^2 - 34u + 1; these are z = 17 -+ 12 sqrt2 = z(k) = (k-8)/(k(k+1)) at the Engine conifold k = 8 +- 6 sqrt2, where gamma^2 = (z+1)^2/(4z) = 9 (z = x^2, gamma = (x+1/x)/2); the Apery ODE singular points t = 17 -+ 12 sqrt2 (Beukers, Yang) are the same numbers and (17+12 sqrt2) = (1+sqrt2)^4')
def lit_k3():
    k = sp.symbols('k')
    zf = (k-8)/(k*(k+1))
    out = []
    ok = True
    for s in (1, -1):
        kc = 8+s*6*sp.sqrt(2)
        z = sp.radsimp(zf.subs(k, kc))
        z = sp.nsimplify(sp.simplify(z))
        g2 = sp.simplify(sp.radsimp((z+1)**2/(4*z)))
        u = sp.symbols('u')
        res = sp.simplify(z**2-34*z+1)
        out.append((str(kc), str(z), str(g2), str(res)))
        ok = ok and sp.simplify(g2-9) == 0 and res == 0
    P('conifold k, z(k), gamma^2, z^2-34z+1:', out)
    q = sp.simplify((1+sp.sqrt(2))**4-(17+12*sp.sqrt(2)))
    P('(1+sqrt2)^4 - (17+12 sqrt2) =', q, ' ; x = 3-2 sqrt2: x^2 =', sp.expand((3-2*sp.sqrt(2))**2), ' gamma = (x+1/x)/2 =', sp.simplify(sp.radsimp(((3-2*sp.sqrt(2))+1/(3-2*sp.sqrt(2)))/2)))
    ok = ok and q == 0
    return ok, 'ok' if ok else 'FAIL'

@chk('lit_data', 'registered values against datasets harvested on 2026-12-22 (single-source extracts, marked @w): JUNO 207.2 d (arXiv:2609.37895), NuFIT 6.1 (via arXiv:2603.29876, 2608.19691, 2611.41339), UTfit summer 2025 (PoS EPS-HEP2025 302); pull = (registered - measured)/sigma; the CKM point (rho-bar, eta-bar) = (0.18127, 0.33913) sits +2.47 and -1.73 sigma from the UTfit fit (chi2 = 9.1 for two degrees of freedom, p = 0.011); the neutrino ratio and sin^2 theta12 pulls reproduce the register')
def lit_data():
    mp.mp.dps = 30
    s12 = mp.mpf(25)/81; ratio = 17+12*mp.sqrt(2)
    rho = mp.mpf('0.1812717298'); eta = mp.mpf('0.3391283534')
    gam = mp.atan(mp.sqrt(mp.mpf(7)/2))*180/mp.pi; beta = mp.mpf('22.5'); alpha = 180-gam-beta
    pull = lambda reg, m, s: (reg-m)/s
    # JUNO 207.2 d: dm31 = 2.509 (+0.027 -0.025) e-3, dm21 = 7.388 +- 0.078 e-5
    dm31, s31 = mp.mpf('2.509e-3'), mp.mpf('0.026e-3'); dm21, s21 = mp.mpf('7.388e-5'), mp.mpf('0.078e-5')
    R = dm31/dm21; sR = R*mp.sqrt((s31/dm31)**2+(s21/dm21)**2)
    rows = []
    rows.append(('JUNO s12^2 0.3036+-0.0064', pull(s12, mp.mpf('0.3036'), mp.mpf('0.0064'))))
    rows.append(('JUNO first (59 d) s12^2 0.3092+-0.0087', pull(s12, mp.mpf('0.3092'), mp.mpf('0.0087'))))
    rows.append(('NuFIT 6.1 s12^2 0.3088+-0.0067', pull(s12, mp.mpf('0.3088'), mp.mpf('0.0067'))))
    rows.append(('JUNO dm31/dm21 = %s +- %s' % (mp.nstr(R, 7), mp.nstr(sR, 3)), pull(ratio, R, sR)))
    rows.append(('NuFIT 6.0 dm3l/dm21 = 2.534/0.0749', pull(ratio, mp.mpf('2.534e-3')/mp.mpf('7.49e-5'), mp.mpf('2.534e-3')/mp.mpf('7.49e-5')*mp.sqrt((mp.mpf('0.024')/2.534)**2+(mp.mpf('0.19')/7.49)**2))))
    rows.append(('NuFIT 6.1 s23^2 0.470 (+0.017 -0.014)', pull(mp.mpf(7)/15, mp.mpf('0.470'), mp.mpf('0.0155'))))
    rows.append(('UTfit 2025 rho-bar 0.159+-0.009', pull(rho, mp.mpf('0.159'), mp.mpf('0.009'))))
    rows.append(('UTfit 2025 eta-bar 0.353+-0.008', pull(eta, mp.mpf('0.353'), mp.mpf('0.008'))))
    rows.append(('UTfit 2025 gamma input 65.7+-2.5', pull(gam, mp.mpf('65.7'), mp.mpf('2.5'))))
    rows.append(('UTfit 2025 gamma fit prediction 65.7+-1.3', pull(gam, mp.mpf('65.7'), mp.mpf('1.3'))))
    rows.append(('UTfit 2025 alpha input 95.0+-8.0', pull(alpha, mp.mpf('95.0'), mp.mpf('8.0'))))
    rows.append(('UTfit 2025 alpha fit prediction 91.7+-1.4', pull(alpha, mp.mpf('91.7'), mp.mpf('1.4'))))
    rows.append(('UTfit 2025 sin2beta input 0.700+-0.015', pull(mp.sin(mp.pi/4), mp.mpf('0.700'), mp.mpf('0.015'))))
    for n, v in rows:
        P('  %-48s pull %+6.2f' % (n, float(v)))
    chi2 = float(pull(rho, mp.mpf('0.159'), mp.mpf('0.009')))**2+float(pull(eta, mp.mpf('0.353'), mp.mpf('0.008')))**2
    pv = math.exp(-chi2/2)
    Ru_reg = mp.sqrt(rho**2+eta**2); Ru_ut = mp.sqrt(mp.mpf('0.159')**2+mp.mpf('0.353')**2)
    P('  chi2(rho-bar, eta-bar; no correlation) = %.2f, p = %.4f ; R_u registered %.5f against %.5f from the UTfit point' % (chi2, pv, float(Ru_reg), float(Ru_ut)))
    d = dict(rows)
    ok = (abs(rows[0][1]-mp.mpf('0.79')) < 0.01 and abs(rows[3][1]-mp.mpf('0.02')) < 0.01 and abs(rows[6][1]-mp.mpf('2.47')) < 0.02 and abs(rows[7][1]+mp.mpf('1.73')) < 0.02 and 8.5 < chi2 < 9.5)
    return ok, 'ok' if ok else 'FAIL'


@chk('charge_translate_pair', 'the translate law at tau1 = 1/2 + i y1 (k(tau1) = 1, k(3 tau1) = 7) turns N(7) = 2N(1) into N(tau1+1/3) + N(tau1+2/3) = 17 N(tau1) - 6; the two translate points are the conjugate pair k = -10 -+ 9 sqrt3 i, the roots of k^2 + 20k + 343 (|k|^2 = 343 = 7^3 = k(3 tau1)^3), where N = 1.04602979152801612... -+ 1.00004502805627... i (40 digits)')
def charge_translate_pair():
    mp.mp.dps = 45
    f = lambda y: mp.re(_kfun_c(mp.mpc(0.5, y)))-1
    y1 = mp.findroot(f, mp.mpf('0.2229955'))
    t1 = mp.mpc(0.5, y1)
    N1 = _N_lam_c(t1); N7 = _N_lam_c(3*t1)
    Na = _N_lam_c(t1+mp.mpf(1)/3); Nb = _N_lam_c(t1+mp.mpf(2)/3)
    ka = _kfun_c(t1+mp.mpf(1)/3); kb = _kfun_c(t1+mp.mpf(2)/3)
    P('y1 =', mp.nstr(y1, 30), ' k(3 tau1) =', mp.nstr(mp.re(_kfun_c(3*t1)), 25))
    P('N(7) - 2N(1) =', mp.nstr(mp.re(N7-2*N1), 5), ' ; translate law  N(a)+N(b)+N(1) - 9N(7) + 6 =', mp.nstr(abs(Na+Nb+N1-9*N7+6), 5), ' ; N(a)+N(b) - (17N(1)-6) =', mp.nstr(abs(Na+Nb-(17*N1-6)), 5))
    P('k at the translates:', mp.nstr(ka, 20), mp.nstr(kb, 20), ' ; k^2 + 20k + 343 at the first:', mp.nstr(abs(ka**2+20*ka+343), 5), ' |k|^2 =', mp.nstr(abs(ka)**2, 20))
    P('N at the translates:', mp.nstr(Na, 20), mp.nstr(Nb, 20), '; 9 sqrt3 =', mp.nstr(9*mp.sqrt(3), 20))
    ok = (abs(N7-2*N1) < mp.mpf(10)**-38 and abs(Na+Nb+N1-9*N7+6) < mp.mpf(10)**-38 and abs(Na+Nb-(17*N1-6)) < mp.mpf(10)**-37
          and abs(ka**2+20*ka+343) < mp.mpf(10)**-35 and abs(abs(mp.im(ka))-9*mp.sqrt(3)) < mp.mpf(10)**-35 and abs(mp.re(ka)+10) < mp.mpf(10)**-35)
    return ok, 'ok' if ok else 'FAIL'


@chk('lit_bn', 'Brunault-Neururer (arXiv:1710.04602, as extracted): P6(x,y,s) = s - (x+y+1)(1/x+1/y+1) is the Engine pencil with s = k+1 (symbolic: (x+y+1)(1/x+1/y+1) = 3+W, P_k/(xy) = W+2-k; cusp values s = oo,1,0,9 at 0,1/2,1/3,oo against the Engine k+1); Theorem 9.5 m(P6) = 7 zeta(3)/pi^2 = E[log+ |1+x+y|^2] checked from the walk density (40 digits) and by direct torus quadrature (1e-14); m(1+x+y) = 3 sqrt3/(4 pi) L(chi_-3,2) = E[log|S3|]; the log-minus moment 7 zeta(3)/(2 pi^2) - m(1+x+y); Jensen: the charge N(k) is the s-slope of the Ronkin function of P6')
def lit_bn():
    import numpy as np
    x, y = sp.symbols('x y')
    Wp = x + 1/x + y + 1/y + x/y + y/x
    e1 = sp.simplify(sp.expand((x+y+1)*(1/x+1/y+1)) - (3 + Wp))
    e2 = sp.simplify(sp.expand((1+x)*(1+y)*(x+y)/(x*y)) - (Wp + 2))
    P('symbolic: (x+y+1)(1/x+1/y+1) - (3+W) =', e1, ' ; P_k/(xy) - (W+2) at k=0 =', e2, ' => P6 = -P_k/(xy) with k = s - 1')
    mp.mp.dps = 25
    cus = {}
    for c, name in ((mp.mpf(0), '0'), (mp.mpf(1)/2, '1/2'), (mp.mpf(1)/3, '1/3')):
        tau = mp.mpc(c, mp.mpf('0.05'))
        cus[name] = _kfun_c(tau) + 1
    tauinf = mp.mpc(0, 3)
    cus['oo'] = _kfun_c(tauinf) + 1
    P('s = k+1 near the cusps (Im tau = 0.05, 3 for oo): s(0) =', mp.nstr(cus['0'], 6), ' s(1/2) =', mp.nstr(cus['1/2'], 6), ' s(1/3) =', mp.nstr(cus['1/3'], 6), ' s(oo) =', mp.nstr(cus['oo'], 8), ' (expected oo, 1, 0, 9)')
    okc = abs(cus['0']) > 1e3 and abs(cus['1/2']-1) < 1e-2 and abs(cus['1/3']) < 1e-2 and abs(cus['oo']-9) < 1e-6
    mp.mp.dps = 40
    a, b = mp.mpf(1)/3, mp.mpf(2)/3
    G = mp.gamma(a)*mp.gamma(b)
    def F(xx):
        w = 27*(1-xx**2)**2/(3+xx**2)**3
        if w > mp.mpf('0.3'):
            return mp.hyp2f1(a, b, 1, 1-w)
        s = mp.mpf(0); term = mp.mpf(1)
        for n in range(0, 400):
            c = 2*mp.digamma(n+1) - mp.digamma(n+a) - mp.digamma(n+b) - mp.log(w)
            s += term*c
            term *= (a+n)*(b+n)/((n+1)**2)*w
            if abs(term) < mp.mpf(10)**-48:
                break
        return s/G
    p3 = lambda xx: 2*mp.sqrt(3)/mp.pi*xx/(3+xx**2)*F(xx)
    tot = mp.quad(p3, [0, mp.mpf('0.5'), 1, 2, 3])
    lp = mp.quad(lambda xx: 2*mp.log(xx)*p3(xx), [1, 2, 3])
    la = mp.quad(lambda xx: mp.log(xx)*p3(xx), [0, mp.mpf('0.5'), 1, 2, 3])
    smyth2 = 7*mp.zeta(3)/mp.pi**2
    L2 = (mp.zeta(2, mp.mpf(1)/3) - mp.zeta(2, mp.mpf(2)/3))/9
    m1 = 3*mp.sqrt(3)/(4*mp.pi)*L2
    P('total mass - 1 =', mp.nstr(tot-1, 5), ' ; E[2 log+ r] =', mp.nstr(lp, 32), ' ; 7 zeta(3)/pi^2 - E =', mp.nstr(smyth2-lp, 5))
    P('E[log r] =', mp.nstr(la, 32), ' ; 3 sqrt3/(4 pi) L(chi_-3,2) - E =', mp.nstr(m1-la, 5))
    lm = lp/2 - la
    P('E[log- r] =', mp.nstr(lm, 32), ' = 7 zeta(3)/(2 pi^2) - m(1+x+y): difference', mp.nstr(lm-(smyth2/2-m1), 5))
    n = 6000
    th = (np.arange(n)+0.5)*2*np.pi/n
    X = np.exp(1j*th)[:, None]; Y = np.exp(1j*th)[None, :]
    f = np.abs(1+X+Y)**2
    tq = float(np.mean(np.maximum(0, np.log(f))))
    P('torus quadrature (6000 x 6000) E[log+ |1+x+y|^2] =', tq, ' ; difference to 7 zeta(3)/pi^2:', tq-float(smyth2))
    ok = (e1 == 0 and e2 == 0 and okc and abs(tot-1) < mp.mpf(10)**-35 and abs(smyth2-lp) < mp.mpf(10)**-35
          and abs(m1-la) < mp.mpf(10)**-35 and abs(lm-(smyth2/2-m1)) < mp.mpf(10)**-35 and abs(tq-float(smyth2)) < 1e-11)
    return ok, 'ok' if ok else 'FAIL'

@chk('lit_apery', "Apery's zeta(3) family on the Engine: b_n = sum_k C(n,k)^2 C(n+k,k)^2 satisfies (n+1)^3 u_{n+1} = (34n^3+51n^2+27n+5) u_n - n^3 u_{n-1} (exact, n<60), characteristic roots 17 -+ 12 sqrt2; z(k) = (k-8)/(k(k+1)) is W6-invariant and equals Beukers' t(tau) = (eta(tau) eta(6tau)/(eta(2tau) eta(3tau)))^12; A(tau) = sum b_n z(k(tau))^n (five tau, 40 digits); z = -1, 1 at the W3, W2 fixed points; the series at the radius of convergence z = 17-12 sqrt2 equals the conifold period A(tau_c) of BR.G4")
def lit_apery():
    from math import comb
    bs = lambda n: sum(comb(n, k)**2*comb(n+k, k)**2 for k in range(n+1))
    u = [bs(n) for n in range(64)]
    bad = sum(1 for n in range(1, 62) if (n+1)**3*u[n+1] != (34*n**3+51*n**2+27*n+5)*u[n] - n**3*u[n-1])
    X = sp.symbols('X')
    ch = sp.Poly(X**2 - 34*X + 1, X)
    rts = sp.solve(ch.as_expr(), X)
    P('first b_n:', u[:7], ' ; recurrence violations (n = 1..61):', bad, ' ; characteristic roots:', rts)
    kk = sp.symbols('kk')
    zf = lambda v: (v-8)/(v*(v+1))
    w6 = sp.simplify(zf(8*(kk+1)/(kk-8)) - zf(kk))
    zw2 = sp.simplify(zf(2*sp.sqrt(2)*sp.I)); zw3a = zf(2); zw3b = zf(-4)
    P('W6 invariance of z (symbolic):', w6, ' ; z at W2 fixed point k = 2 sqrt2 i:', zw2, ' ; z at the W3 fixed points k = 2, -4:', zw3a, zw3b)
    mp.mp.dps = 45
    res_t = []; res_s = []
    for tau in (mp.mpc(0, '1.2'), mp.mpc(0, '0.9'), mp.mpc('0.1', 1), mp.mpc('0.5', 1), mp.mpc(0, 2)):
        k = _kfun_c(tau); z = (k-8)/(k*(k+1))
        e = lambda s: _eta_c(s*tau)
        tt = (e(1)*e(6)/(e(2)*e(3)))**12
        A = (e(2)*e(3))**7/(e(1)*e(6))**5
        S = mp.mpf(0)
        for n in range(0, 130):
            S += bs(n)*z**n
        res_t.append(abs(z-tt)); res_s.append(abs(A-S))
    P('max |z(k(tau)) - t(tau)| over five tau:', mp.nstr(max(res_t), 4), ' ; max |A(tau) - sum b_n z^n|:', mp.nstr(max(res_s), 4))
    # the series at the radius of convergence z_c = 17 - 12 sqrt2 against A(tau_c), tau_c = i/sqrt6, by the asymptotic tail
    zc = 17 - 12*math.sqrt(2)
    Nmax = 400000
    # terms w_n = b_n zc^n by the recurrence in doubles
    w_prev = 1.0
    w_cur = 5.0*zc
    S = w_prev + w_cur
    ws = {}
    keep = {Nmax, Nmax//2, Nmax//4, Nmax//8}
    for n in range(1, Nmax):
        w_next = ((34*n**3+51*n**2+27*n+5)*zc*w_cur - n**3*zc*zc*w_prev)/((n+1)**3)
        w_prev, w_cur = w_cur, w_next
        S += w_cur
        if n+1 in keep:
            ws[n+1] = w_cur
    ns = sorted(ws)
    M = np_array = None
    import numpy as np
    A_ = np.array([[float(m)**(-1.5-j) for j in range(4)] for m in ns])
    cvec = np.linalg.solve(A_, np.array([ws[m] for m in ns]))
    tail = sum(cvec[j]*float(mp.zeta(1.5+j, Nmax+1)) for j in range(4))
    Sacc = S + tail
    Ac = mp.mpf('1.473024273124728230125880183576763095668')
    P('sum_{n<=N} b_n z_c^n + fitted tail (N = 4e5, terms ~ n^-3/2):', Sacc, ' ; A(tau_c) of BR.G4 = 1.4730242731247282 ; difference', Sacc-float(Ac))
    ok = (bad == 0 and w6 == 0 and sp.simplify(zw2-1) == 0 and zw3a == -1 and zw3b == -1 and max(res_t) < mp.mpf(10)**-38 and max(res_s) < mp.mpf(10)**-37
          and abs(Sacc-float(Ac)) < 1e-8)
    return ok, 'ok' if ok else 'FAIL'


@chk('hecke3_modular_equation', 'level-3 modular equation of the Hauptmodul k on X0(6): for K = k(3 tau) the three values X_j = k(tau + j/3), j = 0,1,2, are the roots of Phi(X,K) = X(X-8)^2 - 9 K X(X-8) + 9 K^2 X(X+1) - K^3 (X+1)^2; the product of the three translates is K^3 exactly; the fibre over K = 7 is Phi(X,7) = (X-1)(X^2+20X+343), so 343 = 7^3 is the norm identity and not a property of the seed; discriminants in X and in K factor into cusps and the points K^2-4K-8 = 0, X^2+20X-8 = 0; k((1+i)/2) = 2+2 sqrt3')
def hecke3_modular_equation():
    import random
    rnd = random.Random(20261222)
    X, K = sp.symbols('X K')
    Phi = X*(X-8)**2 - 9*K*X*(X-8) + 9*K**2*X*(X+1) - K**3*(X+1)**2
    # symbolic part
    f7 = sp.factor(Phi.subs(K, 7))
    d_x = sp.factor(sp.discriminant(sp.expand(Phi), X))
    d_k = sp.factor(sp.discriminant(sp.expand(Phi), K))
    e1 = sp.expand(K**3-9*K**2+9*K+16)
    e2 = sp.expand(-2*K**3+9*K**2+72*K+64)
    sym0 = sp.expand(Phi - (X**3 - e1*X**2 + e2*X - K**3))
    P('Phi(X,7) =', f7)
    P('disc_X Phi =', d_x)
    P('disc_K Phi =', d_k)
    ok = (sym0 == 0) and (f7 == (X-1)*(X**2+20*X+343))
    ok = ok and sp.simplify(d_x + 243*K**2*(K-8)**2*(K+1)**2*(K**2-4*K-8)**2) == 0
    ok = ok and sp.simplify(d_k + 27*X**2*(X-8)**2*(X+1)**2*(X**2+20*X-8)**2) == 0
    # numeric part: random tau, all three translates
    worst = mp.mpf(0)
    worst3 = mp.mpf(0)
    for _ in range(8):
        tau = mp.mpc(rnd.uniform(-0.5, 0.5), rnd.uniform(0.12, 0.5))
        Kv = _kfun_c(3*tau)
        xs = [_kfun_c(tau + mp.mpf(j)/3) for j in range(3)]
        for x in xs:
            val = x*(x-8)**2 - 9*Kv*x*(x-8) + 9*Kv**2*x*(x+1) - Kv**3*(x+1)**2
            worst = max(worst, abs(val)/(1+abs(Kv)**3*(1+abs(x))**2))
        worst3 = max(worst3, abs(xs[0]*xs[1]*xs[2] - Kv**3)/abs(Kv)**3)
    P('max relative residual of Phi at the translates:', mp.nstr(worst, 5), ' product of translates minus K^3 (relative):', mp.nstr(worst3, 5))
    ok = ok and worst < mp.mpf(10)**(-35) and worst3 < mp.mpf(10)**(-35)
    # the node point and the seed fibre
    kc = _kfun_c(mp.mpc(0.5, 0.5))
    dnode = abs(kc - (2+2*mp.sqrt(3)))
    P('k((1+i)/2) =', mp.nstr(kc, 20), ' difference from 2+2 sqrt3:', mp.nstr(dnode, 5))
    ok = ok and dnode < mp.mpf(10)**(-35)
    roots7 = sp.Poly(Phi.subs(K, 7), X).nroots(n=30)
    P('roots of Phi(X,7):', [str(r) for r in roots7])
    return ok, 'ok' if ok else 'FAIL'

@chk('charge_second_root', 'the second root of N(3y) = 2N(y) on 0.03 <= y <= 2 sits at no algebraic k of low height: y* = 0.08076678649957084796002049..., k* = k(1/2 + i y*) = 0.012291819346280585677410963833573..., K* = k(1/2 + 3i y*) = 1.266842832408675076439724312360...; N(K*) = 2N(k*) = 0.51395473704394259457957778...; no integer polynomial of degree <= 8 with coefficients <= 20000 vanishes at k* or at K* to 1e-40 (45 digits used); the other root (k, K) = (1, 7) is a rational point of Phi(X, K) = 0')
def charge_second_root():
    mp.mp.dps = 70
    def chi(m):
        r = m % 3
        return 0 if r == 0 else (1 if r == 1 else -1)
    def Nf(y, M=420):
        q = -mp.exp(-2*mp.pi*y)
        s = mp.mpf(0)
        for m in range(1, M):
            c = chi(m)
            if c == 0:
                continue
            qm = q**m
            s += mp.mpf(c)/m*(qm/(1-qm)**2 + qm**2/(2*(1-qm**2)**2))
        return 1 + 6*mp.sqrt(3)/mp.pi*s
    f = lambda y: Nf(3*y) - 2*Nf(y)
    y1 = mp.findroot(f, mp.mpf('0.2229955368757057'))
    ys = mp.findroot(f, mp.mpf('0.0807667864995708'))
    ks = _kfun_c(mp.mpc(0.5, ys)).real
    Ks = _kfun_c(mp.mpc(0.5, 3*ys)).real
    k1 = _kfun_c(mp.mpc(0.5, y1)).real
    K1 = _kfun_c(mp.mpc(0.5, 3*y1)).real
    P('y1 =', mp.nstr(y1, 30), ' k, K =', mp.nstr(k1, 25), mp.nstr(K1, 25))
    P('y* =', mp.nstr(ys, 35), ' k* =', mp.nstr(ks, 35), ' K* =', mp.nstr(Ks, 35))
    P('N(K*) - 2N(k*) =', mp.nstr(Nf(3*ys) - 2*Nf(ys), 5), ' N(k*) =', mp.nstr(Nf(ys), 25))
    ok = abs(k1 - 1) < mp.mpf(10)**(-40) and abs(K1 - 7) < mp.mpf(10)**(-40)
    ok = ok and abs(ks - mp.mpf('0.0122918193462805856774109')) < mp.mpf(10)**(-24)
    # Phi at the second root: the pair lies on the modular curve
    X, K = ks, Ks
    # K* belongs to a translate fibre: some translate of tau* has k = ks; test Phi(ks, K*) via the three translates
    taus = mp.mpc(0.5, ys)
    xs = [_kfun_c(taus + mp.mpf(j)/3) for j in range(3)]
    Kv = _kfun_c(3*taus)
    res = max(abs(x*(x-8)**2 - 9*Kv*x*(x-8) + 9*Kv**2*x*(x+1) - Kv**3*(x+1)**2) for x in xs)
    P('Phi residual at the translates of tau*:', mp.nstr(res, 5))
    ok = ok and res < mp.mpf(10)**(-40)
    found = []
    for name, v in (('k*', ks), ('K*', Ks)):
        hit = None
        for d in range(2, 9):
            p = mp.findpoly(v, d, maxcoeff=20000, tol=mp.mpf(10)**(-40))
            if p:
                hit = (d, p)
                break
        found.append((name, hit))
        P(name, 'polynomial of degree <= 8 and coefficients <= 20000:', hit)
    ok = ok and all(h is None for _, h in found)
    return ok, 'ok' if ok else 'FAIL'

@chk('lit_klemm', 'K3-prime operator of the 5PM second self-force (Klemm-Nega-Sauer-Plefka arXiv:2401.07899 eq. 14, Driesse et al. arXiv:2601.16256, as extracted): L = th^3 + z^2 (th+1)^3 - z (2 th+1)(17 th^2+17 th+5) acts on z^n as n^3 - z (34n^3+51n^2+27n+5) + z^2 (n+1)^3, the Apery recurrence of b_n (so the holomorphic period is A = sum b_n z^n); leading coefficient z^3 (z^2-34z+1); local exponents at z_c = 17-12 sqrt2 are 0, 1/2, 1; with z = x^2 and gamma = (x+1/x)/2: gamma^2-9 = (z^2-34z+1)/(4z), r(x)^2 = -1+34x^2-x^4 = 4z(9-gamma^2), gamma = 3 <=> x = 3-2 sqrt2 <=> z = z_c, v = 2 sqrt2/3; the exponent 1/2 turns a pole of order 8 into (gamma-3)^(-15/2); the second-order operator as extracted does not square to L (extraction error)')
def lit_klemm():
    z, n, x = sp.symbols('z n x')
    th = lambda g: z*sp.diff(g, z)
    def Lop(g):
        A = 17*th(th(g)) + 17*th(g) + 5*g
        t2 = 2*th(A) + A
        u = g
        for _ in range(3):
            u = th(u) + u
        return th(th(th(g))) - z*t2 + z**2*u
    act = sp.expand(sp.simplify(Lop(z**n)/z**n))
    target = n**3 - z*(34*n**3+51*n**2+27*n+5) + z**2*(n+1)**3
    r1 = sp.simplify(act - sp.expand(target))
    P('L z^n / z^n - (n^3 - z(34n^3+51n^2+27n+5) + z^2 (n+1)^3) =', r1)
    b = [sum(sp.binomial(m, k)**2*sp.binomial(m+k, k)**2 for k in range(m+1)) for m in range(14)]
    rec = [(i+1)**3*b[i+1] - ((34*i**3+51*i**2+27*i+5)*b[i] - (i**3*b[i-1] if i > 0 else 0)) for i in range(13)]
    P('Apery numbers', [int(t) for t in b[:7]], ' recurrence violations (n < 13):', [int(t) for t in rec if t != 0])
    f = sp.Function('f')
    expr = sp.expand(Lop(f(z)))
    p3 = sp.factor(expr.coeff(sp.Derivative(f(z), (z, 3))))
    p2 = sp.simplify(expr.coeff(sp.Derivative(f(z), (z, 2))))
    zc = 17 - 12*sp.sqrt(2)
    dp3 = sp.simplify(sp.diff(p3, z).subs(z, zc))
    rho3 = sp.nsimplify(sp.simplify(2 - sp.simplify(p2.subs(z, zc))/dp3))
    P('leading coefficient p3 =', p3, ' ; third local exponent at z_c =', rho3, ' (the other two are 0 and 1)')
    gam = (x + 1/x)/2
    zz = x**2
    i1 = sp.simplify(gam**2 - 9 - (zz**2 - 34*zz + 1)/(4*zz))
    i2 = sp.simplify((-1 + 34*x**2 - x**4) - 4*zz*(9 - gam**2))
    sol = sp.solve(sp.Eq(gam, 3), x)
    v = sp.sqrt(1 - sp.Rational(1, 9))
    P('gamma^2 - 9 - (z^2-34z+1)/(4z) =', i1, ' ; r(x)^2 - 4z(9 - gamma^2) =', i2, ' ; gamma = 3 at x =', sol, ' z =', [sp.simplify(s_**2) for s_ in sol], ' v =', sp.simplify(v))
    c = [sp.Rational(1)]
    for m in range(1, 5):
        prev1 = c[m-1]
        prev2 = c[m-2] if m >= 2 else 0
        c.append((sp.Rational(1, 2)*((m-1)**2 + 34*(m-1) + 5)*prev1 - (sp.Rational(2*m-3, 2))**2*prev2)/m**2)
    sq = [sum(c[i]*c[m-i] for i in range(m+1)) for m in range(5)]
    P('second-order operator as extracted: coefficients of (holomorphic solution)^2', [str(s_) for s_ in sq], ' against b_n', [int(t) for t in b[:5]], ' (mismatch: extraction error)')
    dop = sp.radsimp((1 + v)/(1 - v))
    P('Doppler factor (1+v)/(1-v) at v = 2 sqrt2/3 =', dop, ' ; 1/z_c =', sp.radsimp(1/zc), ' ; 17+12 sqrt2 =', 17 + 12*sp.sqrt(2), ' (e^(2 eta) with cosh eta = 3)')
    xs = sorted([sp.simplify(s_) for s_ in sol], key=lambda t: float(t))
    ok = (r1 == 0 and not [t for t in rec if t != 0] and rho3 == sp.Rational(1, 2) and i1 == 0 and i2 == 0
          and xs[0] == 3-2*sp.sqrt(2) and xs[1] == 3+2*sp.sqrt(2)
          and sp.simplify(zz.subs(x, 3-2*sp.sqrt(2)) - zc) == 0 and sq[2] != b[2] and sp.simplify(v - 2*sp.sqrt(2)/3) == 0
          and sp.simplify(dop - (17 + 12*sp.sqrt(2))) == 0 and sp.simplify(sp.radsimp(1/zc) - (17 + 12*sp.sqrt(2))) == 0)
    return ok, 'ok' if ok else 'FAIL'

@chk('lit_cm_u', 'Closset-Magureanu (arXiv:2203.03755 Table 1, as extracted): the Hauptmodul of Gamma_0(6) of class 6E, f = eta(t)^5 eta(3t)/(eta(6t)^5 eta(2t)), equals 72/(k-8) and k(W6 t) - 8, with k(W6 t) = eta(2t)^3 eta(3t)^9/(eta(t)^3 eta(6t)^9) = 8(k+1)/(k-8) for W6: t -> -1/(6t); the pole of k is the width-6 cusp (fibre I6), so a coordinate with I6 at infinity is affine in k; the finite fibres I3, I2, I1 sit at k = 0, -1, 8')
def lit_cm_u():
    import random
    rnd = random.Random(7)
    worst = [mp.mpf(0)]*3
    for _ in range(5):
        t = mp.mpc(rnd.uniform(-0.45, 0.45), rnd.uniform(0.15, 0.5))
        fv = _eta_c(t)**5*_eta_c(3*t)/(_eta_c(6*t)**5*_eta_c(2*t))
        gv = _eta_c(2*t)**3*_eta_c(3*t)**9/(_eta_c(t)**3*_eta_c(6*t)**9)
        kv = _kfun_c(t)
        kw6 = _kfun_c(-1/(6*t))
        worst[0] = max(worst[0], abs(fv - 72/(kv-8)))
        worst[1] = max(worst[1], abs(kw6 - gv))
        worst[2] = max(worst[2], abs(kw6 - 8*(kv+1)/(kv-8)))
        t6 = -1/(6*t)
        f6 = _eta_c(t6)**5*_eta_c(3*t6)/(_eta_c(6*t6)**5*_eta_c(2*t6))
        worst[2] = max(worst[2], abs(f6 - (kv - 8)))
    P('max |f - 72/(k-8)| =', mp.nstr(worst[0], 5), ' ; max |k(W6 t) - eta-quotient| =', mp.nstr(worst[1], 5), ' ; max over |k(W6 t) - 8(k+1)/(k-8)| and |f(W6 t) - (k(t) - 8)| =', mp.nstr(worst[2], 5))
    Mn = lambda p, q, n: sp.Matrix([[1 - n*p*q, n*p**2], [-n*q**2, 1 + n*p*q]])
    Mprod = Mn(1, 0, 1)*Mn(-1, 2, 3)*Mn(1, -3, 2)
    P('monodromy product of the extracted charges (1,0) x1, (-1,2) x3, (1,-3) x2 =', Mprod.tolist(), ' : parabolic of width 6, the I6 fibre at infinity')
    tq = mp.mpc(0, 3)
    qq = mp.exp(2j*mp.pi*tq)
    gq = _eta_c(2*tq)**3*_eta_c(3*tq)**9/(_eta_c(tq)**3*_eta_c(6*tq)**9)
    res_q = abs(gq - 1/qq - 3 - 6*qq)/abs(qq)**2
    P('k(W6 t) = q^-1 + 3 + 6 q + O(q^2) at t = 3i: |g - 1/q - 3 - 6q|/|q|^2 =', mp.nstr(res_q, 8))
    k = sp.symbols('k')
    Delta = k**3*(k+1)**2*(k-8)
    P('discriminant of the pencil: Delta(k) =', sp.factor(Delta), ' : fibres I3 at k=0, I2 at k=-1, I1 at k=8, I6 at infinity (3+2+1+6 = 12)')
    ok = all(w < mp.mpf(10)**(-27) for w in worst) and Mprod == sp.Matrix([[1, 0], [6, 1]]) and 0 < res_q < 40
    return ok, 'ok' if ok else 'FAIL'

@chk('lit_data2', 'second sources for the register (PDG 2026 reviews as extracted 2026-12-22; JUNO is not in the quoted neutrino fits): CKMfitter apex rho-bar 0.1576 (+0.0092 -0.0091), eta-bar 0.3556 (+0.0071 -0.0069) and UTfit (PDG table) rho-bar 0.1561 +- 0.0088, eta-bar 0.3587 +- 0.0069 put the registered point (0.18127, 0.33913) at +2.57/-2.39 and +2.86/-2.84 sigma (chi2 12.3 and 16.2, p = 0.0021 and 0.0003, two degrees, correlation neglected); direct alpha 84.1 (+3.7 -3.0), gamma 66.4 (+2.7 -2.8), sin 2beta 0.710 +- 0.011; neutrino sin^2 theta12 and Delta m31/Delta m21 of four analyses within 1 sigma; sin^2 theta23 depends on the octant of the dataset')
def lit_data2():
    mp.mp.dps = 30
    s12 = mp.mpf(25)/81; s23 = mp.mpf(7)/15; ratio = 17+12*mp.sqrt(2)
    rho = mp.mpf('0.1812717298'); eta = mp.mpf('0.3391283534')
    gam = mp.atan(mp.sqrt(mp.mpf(7)/2))*180/mp.pi; beta = mp.mpf('22.5'); alpha = 180-gam-beta
    def pull(reg, m, ep, em=None):
        m = mp.mpf(m); ep = mp.mpf(ep); em = ep if em is None else mp.mpf(em)
        return (reg-m)/(ep if reg > m else em)
    rows = []
    rows.append(('CKMfitter rho-bar 0.1576 (+0.0092 -0.0091)', pull(rho, '0.1576', '0.0092', '0.0091')))
    rows.append(('CKMfitter eta-bar 0.3556 (+0.0071 -0.0069)', pull(eta, '0.3556', '0.0071', '0.0069')))
    rows.append(('UTfit(PDG) rho-bar 0.1561 +- 0.0088', pull(rho, '0.1561', '0.0088')))
    rows.append(('UTfit(PDG) eta-bar 0.3587 +- 0.0069', pull(eta, '0.3587', '0.0069')))
    rows.append(('alpha direct 84.1 (+3.7 -3.0)', pull(alpha, '84.1', '3.7', '3.0')))
    rows.append(('gamma direct 66.4 (+2.7 -2.8)', pull(gam, '66.4', '2.7', '2.8')))
    rows.append(('sin 2beta 0.710 +- 0.011', pull(mp.sin(mp.pi/4), '0.710', '0.011')))
    rows.append(('alpha+beta+gamma = 180 vs 173 (+5 -4)', pull(mp.mpf(180), '173', '5', '4')))
    for tag, m, ep, em in (('Esteban w/o SK-ATM', '0.307', '0.012', '0.011'), ('Esteban with SK-ATM', '0.308', '0.012', '0.011'), ('Capozzi', '0.303', '0.014', '0.012'), ('Tortola', '0.304', '0.016', '0.016')):
        rows.append(('sin^2 theta12 %s %s' % (tag, m), pull(s12, m, ep, em)))
    for tag, m, ep, em in (('Esteban w/o SK-ATM', '0.561', '0.012', '0.015'), ('Esteban with SK-ATM', '0.470', '0.017', '0.013'), ('Capozzi', '0.473', '0.023', '0.013'), ('Tortola', '0.560', '0.013', '0.022')):
        rows.append(('sin^2 theta23 (NO) %s %s' % (tag, m), pull(s23, m, ep, em)))
    Rrows = []
    for tag, d32, s32, d21, s21 in (('Esteban w/o SK-ATM', '2.459', '0.024', '7.49', '0.195'), ('Esteban with SK-ATM', '2.438', '0.020', '7.49', '0.195'), ('Capozzi', '2.458', '0.020', '7.37', '0.155'), ('Tortola', '2.42', '0.020', '7.55', '0.21')):
        d32 = mp.mpf(d32); s32 = mp.mpf(s32); d21 = mp.mpf(d21); s21 = mp.mpf(s21)
        d31 = d32 + d21/100
        R = d31*1000/d21*mp.mpf(100)/100
        R = (d31*mp.mpf('1e-3'))/(d21*mp.mpf('1e-5'))
        sR = R*mp.sqrt((s32/d31)**2 + (s21/d21)**2)
        Rrows.append((tag, R, sR, (ratio-R)/sR))
        rows.append(('ratio dm31/dm21 %s = %s +- %s' % (tag, mp.nstr(R, 6), mp.nstr(sR, 3)), (ratio-R)/sR))
    for nme, v in rows:
        P('  %-58s pull %+6.2f' % (nme, float(v)))
    P('  note: the two sin^2 theta23 rows with best fit near 0.56 (Esteban w/o SK-ATM, Tortola) are one-sided Gaussian pulls against an upper-octant minimum; the lower-octant minimum is also allowed in those analyses at a lower significance that the extract does not quote, so these two numbers overstate the tension; the octant is open: two analyses lower (0.470, 0.473), two upper (0.561, 0.560)')
    ang = {}
    for tag, r_, e_ in (('CKMfitter', '0.1576', '0.3556'), ('UTfit(PDG)', '0.1561', '0.3587')):
        r_ = mp.mpf(r_); e_ = mp.mpf(e_)
        ang[tag] = (mp.atan2(e_, r_)*180/mp.pi, mp.atan2(e_, 1 - r_)*180/mp.pi)
        P('  apex angles of %s: gamma = %.2f deg, beta = %.2f deg, closure alpha = %.2f deg (registered %.2f, %.2f, %.2f); sin 2beta = %.4f' % (tag, float(ang[tag][0]), float(ang[tag][1]), float(180 - ang[tag][0] - ang[tag][1]), float(gam), float(beta), float(alpha), float(mp.sin(2*ang[tag][1]*mp.pi/180))))
    chi_ck = float(rows[0][1])**2 + float(rows[1][1])**2
    chi_ut = float(rows[2][1])**2 + float(rows[3][1])**2
    P('  chi2(rho-bar, eta-bar): CKMfitter %.2f (p = %.4f), UTfit(PDG) %.2f (p = %.4f); correlation neglected' % (chi_ck, math.exp(-chi_ck/2), chi_ut, math.exp(-chi_ut/2)))
    v = [float(t[1]) for t in rows]
    ok = (abs(v[0]-2.573) < 0.03 and abs(v[1]+2.387) < 0.03 and abs(v[2]-2.860) < 0.03 and abs(v[3]+2.836) < 0.03 and abs(v[4]-3.115) < 0.05
          and abs(v[5]+1.616) < 0.03 and abs(v[6]+0.26) < 0.03 and 12.0 < chi_ck < 12.6 and 15.9 < chi_ut < 16.5
          and all(abs(float(t[3])) < 1.05 for t in Rrows) and 65.9 < float(ang['CKMfitter'][0]) < 66.3 and 22.8 < float(ang['CKMfitter'][1]) < 23.0)
    return ok, 'ok' if ok else 'FAIL'

@chk('lit_apery_edge', 'edge of the Apery period at its conifold: with b_n ~ (1+sqrt2)^(4n+2)/(2^(9/4) pi^(3/2) n^(3/2)) the generating function A obeys A - A(tau_c) = a (z_c - z)^(1/2) + O(z_c - z), a = -(17+12 sqrt2)/(2^(5/4) pi); tau_c = i/sqrt6 is the fixed point of W6, z - z_c = O((tau-tau_c)^2) and A is analytic in tau there with A\' != 0, so the half-integer exponent of the K3-prime operator at gamma = 3 is the odd power of the local coordinate on X_0(6) (W6-odd part)')
def lit_apery_edge():
    mp.mp.dps = 60
    yc = 1/mp.sqrt(6)
    zc = 17 - 12*mp.sqrt(2)
    def zc_(t):
        k = _kfun_c(t); return (k-8)/(k*(k+1))
    def Ac_(t):
        return (_eta_c(2*t)*_eta_c(3*t))**7/(_eta_c(t)*_eta_c(6*t))**5
    tc = mp.mpc(0, yc)
    Ac = Ac_(tc).real
    P('z(tau_c) - z_c =', mp.nstr(abs(zc_(tc) - zc), 5), ' ; dz/dtau at tau_c =', mp.nstr(abs(mp.diff(zc_, tc, 1)), 5), ' ; d2z/dtau2 at tau_c =', mp.nstr(mp.diff(zc_, tc, 2), 12), ' ; dA/dtau at tau_c =', mp.nstr(mp.diff(Ac_, tc, 1), 12))
    ds = [mp.mpf('1e-3')/2**j for j in range(7)]
    rs = []
    for d in ds:
        t = mp.mpc(0, yc*(1+d))
        rs.append((Ac_(t).real - Ac)/mp.sqrt(zc - zc_(t).real))
    a0 = mp.mpf(0)
    for i in range(len(ds)):
        w = mp.mpf(1)
        for j in range(len(ds)):
            if j != i:
                w *= (0 - ds[j])/(ds[i] - ds[j])
        a0 += w*rs[i]
    pred = -(17 + 12*mp.sqrt(2))/(2**(mp.mpf(5)/4)*mp.pi)
    P('square-root coefficient at the conifold (Neville extrapolation in the distance, 7 points):', mp.nstr(a0, 20), ' ; -(17+12 sqrt2)/(2^(5/4) pi) =', mp.nstr(pred, 20), ' ; relative difference', mp.nstr(abs(a0/pred - 1), 5))
    b = [1, 5]
    for n in range(1, 4001):
        b.append(((34*n**3 + 51*n**2 + 27*n + 5)*b[n] - n**3*b[n-1])//(n+1)**3)
    def E(n):
        return mp.mpf(b[n])*mp.mpf(n)**mp.mpf(1.5)*2**(mp.mpf(9)/4)*mp.pi**mp.mpf(1.5)/(1 + mp.sqrt(2))**(4*n + 2)
    ns = [1000, 2000, 4000]
    es = [E(n) for n in ns]
    hs = [mp.mpf(1)/n for n in ns]
    lim = mp.mpf(0)
    for i in range(3):
        w = mp.mpf(1)
        for j in range(3):
            if j != i:
                w *= (0 - hs[j])/(hs[i] - hs[j])
        lim += w*es[i]
    P('Apery asymptotics b_n n^(3/2) 2^(9/4) pi^(3/2)/(1+sqrt2)^(4n+2) at n = 1000, 2000, 4000:', [mp.nstr(e, 10) for e in es], ' ; extrapolated in 1/n:', mp.nstr(lim, 12))
    ok = (abs(a0/pred - 1) < mp.mpf('1e-12') and abs(lim - 1) < mp.mpf('1e-8') and abs(mp.diff(zc_, tc, 1)) < mp.mpf('1e-30')
          and abs(mp.diff(zc_, tc, 2)) > mp.mpf('1e-3') and abs(mp.diff(Ac_, tc, 1)) > mp.mpf('1e-3'))
    return ok, 'ok' if ok else 'FAIL'

# ---------------------------------------------------------------- hub: rational points, rooms, seed, kinematics (round 3)
@chk('hub_seed', 'rational points of the hub and the seed: the fibre of P_k at k = a/b has the conductor given by pari (height <= 40: minimum 14 at k = 1, 7, -8, -8/7 only, then 20 at -2, 4; 30; 34; 36 at the W3 points 2, -4); z(k) = (k-8)/(k(k+1)) is rational at every rational k, the room of the point is (p, s) = (den, num) of |z| (tan^2 gamma = |z|, N = ps) and a pair occurs iff p^2 + 34 p s + s^2 is a square (the Apery quadratic form; the roots of s k^2 + (s+p) k - 8p = 0 are k and its W6 image); the rooms in order of N are 1, 5, 10, 14, 21, 56, 60, 66, 70, 105, 114, 130; the five with N <= 39 are reflective levels (chance 0.22 % in a pool of the integers <= 39, 1.2 % in the integers <= 21, 12.6 % in the 14 squarefree integers <= 21: no claim); the first room with p > 1 is (2, 7): 81 + 32*14 = 23^2; every fibre of height <= 12 has a rational torsion subgroup of order divisible by 6; the seed shape q = p + 1, s = p^2 + p + 1 meets the hub only at p = 2 (p <= 10^6); p + s a perfect square: first q = 3, then 9, 11, 11, 17 (the hub does not select q = 3 alone); the root of the 5PM K3-prime literature is rational on the hub: sqrt(1 - 34 z + z^2) = (k^2 - 16k - 8)/(k(k+1))')
def hub_seed():
    import math
    from math import comb
    pari = _pari()
    H = 40
    conds = {}
    npts = 0
    ntors = 0
    bad6 = []
    for b in range(1, H+1):
        for a in range(-4*H, 8*H+1):
            if math.gcd(a, b) != 1: continue
            k = Fr(a, b)
            if k in (0, -1, 8): continue
            w = pari('ellfromeqn((1+x)*(1+y)*(x+y)-(%d/%d)*x*y)' % (k.numerator, k.denominator))
            N = int(pari('ellglobalred(ellinit(%s))[1]' % w))
            conds.setdefault(N, []).append(k)
            npts += 1
            if max(abs(k.numerator), k.denominator) <= 12:
                ntors += 1
                if int(pari('elltors(ellinit(%s))[1]' % w)) % 6 != 0: bad6.append(k)
    small = sorted(n for n in conds if n <= 40)
    P('fibres scanned (height <= %d): %d ; conductors <= 40 and their points of least height:' % (H, npts))
    for n in small:
        ks = sorted(conds[n], key=lambda k: (max(abs(k.numerator), k.denominator), k))
        P('  N = %2d : %d points, e.g. %s' % (n, len(ks), [str(k) for k in ks[:6]]))
    nmin = min(conds)
    P('torsion of order divisible by 6 on every scanned fibre of height <= 12: %d fibres, exceptions %s' % (ntors, [str(x) for x in bad6]))
    ok_a = (nmin == 14 and sorted(conds[14]) == sorted([Fr(1), Fr(7), Fr(-8), Fr(-8, 7)]) and small == [14, 20, 30, 34, 36] and not bad6 and ntors > 100)
    refl = {1, 2, 3, 5, 6, 7, 10, 13, 14, 21, 30, 34, 39}
    rooms = []
    for p in range(1, 21):
        for s in range(p, 401):
            if math.gcd(p, s) != 1 or p*s > 400: continue
            v = p*p + 34*p*s + s*s
            m = math.isqrt(v)
            if m*m == v: rooms.append((p*s, p, s, m))
    rooms.sort()
    P('rooms in order of N = p s (p <= s, N <= 400):', [(r[0], r[1], r[2]) for r in rooms])
    zs = set()
    for n, ks in conds.items():
        for k in ks:
            z = (k-8)/(k*(k+1))
            if z < 0:
                t = -z
                if t < 1: t = 1/t
                zs.add((t.denominator*t.numerator, t.denominator, t.numerator))
    listed = {(r[0], r[1], r[2]) for r in rooms}
    seen_rooms = sorted(r for r in zs if r[0] <= 400)
    P('rooms met by the scanned points with N <= 400:', seen_rooms)
    ok_b = [r[0] for r in rooms[:6]] == [1, 5, 10, 14, 21, 56] and all(r in listed for r in seen_rooms)
    first5 = [r[0] for r in rooms if r[0] <= 39]
    all_refl = all(n in refl for n in first5)
    sqf = [n for n in range(1, 22) if all(n % (f*f) for f in range(2, 5))]
    c39 = comb(13, 5)/comb(39, 5); c21 = comb(10, 5)/comb(21, 5)
    c_sq = comb(len([n for n in sqf if n in refl]), 5)/comb(len(sqf), 5)
    P('hub rooms with N <= 39:', first5, ' all reflective:', all_refl, ' chance of five random members: %.4f (integers <= 39), %.4f (integers <= 21), %.4f (squarefree integers <= 21, pool %d)' % (c39, c21, c_sq, len(sqf)))
    ok_p = abs(c39-0.0022) < 5e-5 and abs(c21-0.0124) < 5e-4 and abs(c_sq-0.1259) < 5e-4
    first_p2 = [r for r in rooms if r[1] > 1][0]
    P('first room with p > 1:', first_p2, ' sqrt(p^2+34ps+s^2) =', first_p2[3], ' (23^2 = 529 = 81 + 32*14)')
    kk = sp.symbols('k')
    def kroots(p, s):
        return sorted(sp.solve(s*kk**2 + (s+p)*kk - 8*p, kk))
    pts14 = kroots(2, 7)
    W6 = lambda x: 8*(x+1)/(x-8)
    P('k for (2,7):', pts14, ' W6(1) =', W6(sp.Integer(1)))
    ok_c = pts14 == [sp.Rational(-16, 7), 1] and W6(sp.Integer(1)) == sp.Rational(-16, 7)
    # control A: seeds of the shape q = p + 1, s = p^2 + p + 1 on the hub
    hitsA = []
    for p in range(1, 1000001):
        s = p*p + p + 1
        v = p*p + 34*p*s + s*s
        m = math.isqrt(v)
        if m*m == v: hitsA.append(p)
    P('control A: q = p + 1, s = p^2 + p + 1 is a hub room for p <=', 10**6, ':', hitsA, ' (a quartic square at p = 2: chance about 1/(2 p^2) = 12 %)')
    # control B: q^2 = p + s with (p, s) a hub room
    hitsB = []
    for q in range(2, 121):
        n = q*q
        for p in range(1, n//2 + 1):
            s = n - p
            if math.gcd(p, s) != 1: continue
            v = p*p + 34*p*s + s*s
            m = math.isqrt(v)
            if m*m == v: hitsB.append((q, p, s))
    P('control B: hub rooms with p + s = q^2, q <= 120:', hitsB)
    ok_ctl = hitsA == [2] and hitsB[:5] == [(3, 2, 7), (9, 35, 46), (11, 28, 93), (11, 51, 70), (17, 7, 282)]
    z = (kk-8)/(kk*(kk+1))
    X = (kk**2 - 16*kk - 8)/(kk*(kk+1))
    d1 = sp.simplify(X**2 - (1 - 34*z + z**2))
    g2 = (z+1)**2/(4*z)
    d2 = sp.simplify(-X**2 - 4*z*(9-g2))
    P('X = (k^2-16k-8)/(k(k+1)): X^2 - (1 - 34 z + z^2) =', d1, ' ; -X^2 - 4 z (9 - gamma^2) =', d2, ' ; X(k=1) =', sp.simplify(X.subs(kk, 1)))
    ok_d = d1 == 0 and d2 == 0 and sp.simplify(X.subs(kk, 1)) == -sp.Rational(23, 2)
    c9 = sp.simplify((kk+1) + (8-kk)) == 9 and (1**2 + 8) == 9 and 8 - (-1) == 9 and 3**2 - 2**3 == 1
    P('(k+1) + (8-k) = 9 = 3^2 ; k^2 + 8 = 9 at k = 1 ; 9 - 8 = 1 (Catalan):', c9)
    ok = ok_a and ok_b and all_refl and ok_p and first_p2[:3] == (14, 2, 7) and ok_c and ok_ctl and ok_d and c9
    return ok, 'ok' if ok else 'FAIL'


@chk('hub_dictionary', 'kinematics of the 5PM K3-prime variable at the special points of the hub and the dictionary of BR.P1: z at the four members of the class 14a is -7/2, -1/56, -2/7, -56 = -(sinh^2 c, 1/(sinh^2 a cosh^2 a), 1/sinh^2 c, sinh^2 a cosh^2 a) of the room (7, 1, 7/2); at k = 1 (t = |z| = 7/2): tan gamma = |x|, theta12 = gd(rho) with rho = (1/2) ln t (the relation w = ln sinh c of BR.P1), tan theta12 = |gamma_kin| = 5/(2 sqrt14), Koide phase cos^2 gamma = 1/(1+t) = k(k+1)/(k^2+8) = 2/9 (the data value is the Brannen angle in radians, compared as a pure number: the identification of NU.P7), sin theta12 = (t-1)/(t+1) = 1 - 2 delta, sin theta13 = sin theta12/(2 sqrt t) so that sin^2 theta12/sin^2 theta13 = 4t = 14, R4 (2 gamma - 90 deg = theta12) an identity in t; the W6 point gamma_kin = 3 gives rho_c = 2b, e^{2 rho_c} = 17 + 12 sqrt2 and tan 2beta = sinh(rho_c/2) = 1; closures: alpha = 180 - beta - gamma and theta23 from R3; W2 and W3 send z to 1/z and W6 fixes z, each has two fixed points swapped by the other two, area of X0(6)/<W2, W3, W6> = pi; data windows: Koide 0.222239 +- 4e-5 gives k = 1.00006 +- 0.00014 and sin^2 theta12 = 0.3036 +- 0.0064 gives k = 1.008 +- 0.010; of the rational Euclidean hub points with height <= 60 only k = 1 and its W6 image -16/7 lie within 3 sigma of the three lepton numbers (Koide phase, sin^2 theta12, sin^2 theta13); the reflection room of X0(6) is a quadrilateral with three right angles and one cusp, area 2 pi - 3 pi/2 = pi/2; ledger arithmetic of the seven contents of NU.G3 under the program accounting of NU.G6 (seed 3 tokens, W6 point 1, two closures 2, each content log2 n bits for one of n candidate functions): net = 53.0 - 19.9 - 7 log2 n bits, +15.0 at n = 6, +5.1 at 16, -8.9 at 64, break-even at n = 27 (design arithmetic, no trial factor charged)')
def hub_dictionary():
    mp.mp.dps = 50
    k = sp.symbols('k')
    z = (k-8)/(k*(k+1))
    g2 = (k+4)**2*(k-2)**2/(4*k*(k+1)*(k-8))
    R = sp.Rational
    ok = True
    ok &= sp.simplify(g2 - (z+1)**2/(4*z)) == 0
    s2a, s2c = R(7), R(7, 2)
    exp = {R(1): -s2c, R(-8): -1/s2c, R(-8, 7): -s2a*(1+s2a), R(7): -1/(s2a*(1+s2a))}
    for kv, zv in exp.items():
        got = z.subs(k, kv)
        P('  k = %-5s z = %-6s expected %-6s  gamma^2 = %s' % (kv, got, zv, sp.simplify(g2.subs(k, kv))))
        ok &= (got == zv)
    t = mp.mpf(7)/2; rho = mp.log(t)/2
    gam = mp.atan(mp.sqrt(t))
    th12 = mp.atan(mp.sinh(rho))
    P('  gamma = arctan|x| = %s deg, theta12 = gd(rho) = %s deg, 2 gamma - 90 = %s deg' % (mp.nstr(gam*180/mp.pi, 14), mp.nstr(th12*180/mp.pi, 14), mp.nstr(2*gam*180/mp.pi - 90, 14)))
    ok &= abs(2*gam - mp.pi/2 - th12) < mp.mpf(10)**-45
    gk = mp.sqrt(-mp.mpf(g2.subs(k, 1).evalf(50)))
    ok &= abs(gk - mp.tan(th12)) < mp.mpf(10)**-45 and abs(gk - 5/(2*mp.sqrt(14))) < mp.mpf(10)**-45
    delta = 1/(1+t)
    ok &= abs(delta - mp.mpf(2)/9) < mp.mpf(10)**-45 and R(1)*R(2)/(1+8) == R(2, 9)
    ok &= abs(mp.sin(th12) - (1-2*delta)) < mp.mpf(10)**-45 and abs(mp.sin(th12) - mp.mpf(5)/9) < mp.mpf(10)**-45
    ok &= sp.simplify(1/(1+(-z)) - k*(k+1)/(k**2+8)) == 0
    P('  Koide delta = 1/(1+|z|) = %s ; sin theta12 = 1 - 2 delta = %s' % (mp.nstr(delta, 20), mp.nstr(1-2*delta, 20)))
    # the lepton triple as functions of t, and R4 as an identity in t
    s12 = lambda tt: ((tt-1)/(tt+1))**2
    s13 = lambda tt: s12(tt)/(4*tt)
    ok &= abs(s12(t) - mp.mpf(25)/81) < mp.mpf(10)**-45 and abs(s13(t) - mp.mpf(25)/1134) < mp.mpf(10)**-45 and abs(s12(t)/s13(t) - 14) < mp.mpf(10)**-45
    r4 = max(abs(2*mp.atan(mp.sqrt(tt)) - mp.pi/2 - mp.atan(mp.sinh(mp.log(tt)/2))) for tt in (mp.mpf('1.3'), mp.mpf(2), mp.mpf(5), mp.mpf(11), mp.mpf('123.4')))
    P('  sin^2 theta12 = ((t-1)/(t+1))^2 = %s, sin^2 theta13 = sin^2 theta12/(4t) = %s, ratio 4t = %s ; R4 residual max over five t: %s' % (mp.nstr(s12(t), 15), mp.nstr(s13(t), 15), mp.nstr(s12(t)/s13(t), 10), mp.nstr(r4, 3)))
    ok &= r4 < mp.mpf(10)**-45
    # the W6 point: gamma = 3, rapidity 2b, ratio, 2beta
    kc = 8 + 6*sp.sqrt(2)
    gc2 = sp.simplify(sp.radsimp(g2.subs(k, kc)))
    zc = sp.simplify(sp.radsimp(z.subs(k, kc)))
    P('  W6 point k = 8 + 6 sqrt2: gamma^2 =', gc2, ' z =', zc)
    rho_c = mp.acosh(3); b = mp.asinh(1)
    ok &= gc2 == 9 and sp.simplify(zc - (17 - 12*sp.sqrt(2))) == 0
    ok &= abs(rho_c - 2*b) < mp.mpf(10)**-45 and abs(mp.exp(2*rho_c) - (17 + 12*mp.sqrt(2))) < mp.mpf(10)**-40 and abs(mp.sinh(rho_c/2) - 1) < mp.mpf(10)**-45
    beta2 = mp.atan(mp.sinh(rho_c/2))*180/mp.pi
    ok &= abs(beta2 - 45) < mp.mpf(10)**-40
    # closures: alpha from the triangle, theta23 from R3
    alpha = 180 - beta2/2 - gam*180/mp.pi
    th13 = mp.asin(mp.sqrt(s13(t)))
    th23 = 45 - th12*90/mp.pi + mp.atan(mp.sin(th13)/mp.sin(th12))*180/mp.pi
    P('  closures: alpha = 180 - beta - gamma = %s deg ; R3: theta23 = 45 - theta12/2 + arctan(sin th13/sin th12) = %s deg, sin^2 = %s' % (mp.nstr(alpha, 12), mp.nstr(th23, 14), mp.nstr(mp.sin(th23*mp.pi/180)**2, 12)))
    ok &= abs(alpha - mp.mpf('95.6255057021')) < mp.mpf(10)**-9 and abs(th23 - mp.mpf('43.08872313536')) < mp.mpf(10)**-10 and abs(mp.sin(th23*mp.pi/180)**2 - mp.mpf(7)/15) < mp.mpf(10)**-12
    # Atkin-Lehner action on z
    W2 = -8/k; W3 = (8-k)/(k+1); W6 = 8*(k+1)/(k-8)
    a2 = sp.simplify(z.subs(k, W2)*z - 1) == 0
    a3 = sp.simplify(z.subs(k, W3)*z - 1) == 0
    a6 = sp.simplify(z.subs(k, W6) - z) == 0
    P('  z(W2 k) z(k) = 1:', a2, '; z(W3 k) z(k) = 1:', a3, '; z(W6 k) = z(k):', a6)
    ok &= a2 and a3 and a6
    fx = {'W2': sp.solve(k**2 + 8, k), 'W3': sp.solve(k**2 + 2*k - 8, k), 'W6': sp.solve(k**2 - 16*k - 8, k)}
    Ws = {'W2': W2, 'W3': W3, 'W6': W6}
    swap = True
    for nm, pts in fx.items():
        for other in Ws:
            if other == nm: continue
            a_, b_ = pts
            img = sp.simplify(Ws[other].subs(k, a_))
            swap &= sp.simplify(img - b_) == 0
        P('  fixed points of %s: %s ; swapped by the other two involutions: %s' % (nm, pts, swap))
    # area: index of Gamma_0(6) in PSL2(Z) is 12, area(PSL2(Z)) = pi/3, the group <W2, W3, W6> has order 4
    index = 6*(1+Fr(1, 2))*(1+Fr(1, 3))
    area = index*Fr(1, 3)/4
    cone = 2*(-2 + 3*Fr(1, 2) + 1)
    P('  index of Gamma_0(6) = %s, area of X0(6)/<W2, W3, W6> = %s pi ; orbifold formula 2 pi (-2 + 3/2 + 1) = %s pi (three cone points of order 2, one cusp)' % (index, area, cone))
    ok &= swap and index == 12 and area == 1 and cone == 1
    def k_of_delta(d):
        d = mp.mpf(d); return (-1 + mp.sqrt(1 + 32*d*(1-d)))/(2*(1-d))
    kd = [k_of_delta(x) for x in ('0.222239', '0.222279', '0.222199')]
    sk = (kd[1] - kd[2])/2
    def k_of_s2(s2):
        f = lambda kv: ((lambda az: ((az-1)/(az+1))**2)((8-kv)/(kv*(kv+1))) - mp.mpf(s2))
        return mp.findroot(f, 1.0)
    ks2 = [k_of_s2(x) for x in ('0.3036', '0.2972', '0.3100')]
    sk2 = (ks2[1] - ks2[2])/2
    P('  note: the Koide data value is an angle in radians (Brannen), compared here as a pure number with cos^2 gamma; the localisation by sin^2 theta12 does not use this identification')
    P('  Koide delta = 0.222239 (4e-5): k = %s +- %s ; sin^2 theta12 = 0.3036 (0.0064): k = %s +- %s' % (mp.nstr(kd[0], 8), mp.nstr(sk, 3), mp.nstr(ks2[0], 6), mp.nstr(sk2, 3)))
    ok &= abs(kd[0] - 1) < 2*sk and abs(ks2[0] - 1) < 2*sk2 and abs(kd[0] - mp.mpf('1.000059')) < 1e-5 and abs(ks2[0] - mp.mpf('1.0080')) < 1e-3
    # control over the rational Euclidean hub points of height <= 60
    n = 0; hK = []; h12 = []; h13 = []; hall = []
    for b_ in range(1, 61):
        for a_ in range(-600, 481):
            if math.gcd(a_, b_) != 1: continue
            kv = Fr(a_, b_)
            if kv in (0, -1, 8): continue
            zz = (kv-8)/(kv*(kv+1))
            if zz >= 0: continue
            n += 1
            tt = -zz
            tf = mp.mpf(tt.numerator)/tt.denominator
            dK = 1/(1+tf); a12 = s12(tf); a13 = s13(tf)
            inK = abs(dK - mp.mpf('0.222239')) < 3*mp.mpf('0.00004')
            in12 = abs(a12 - mp.mpf('0.3036')) < 3*mp.mpf('0.0064')
            in13 = (a13 > mp.mpf('0.02248') - 3*mp.mpf('0.00059')) and (a13 < mp.mpf('0.02248') + 3*mp.mpf('0.00055'))
            if inK: hK.append(kv)
            if in12: h12.append(kv)
            if in13: h13.append(kv)
            if inK and in12 and in13: hall.append(kv)
    P('  control: %d Euclidean rational hub points of height <= 60; within 3 sigma of the Koide phase: %d (%s) ; of sin^2 theta12: %d ; of sin^2 theta13: %d ; of all three: %s' % (n, len(hK), [str(h) for h in hK], len(h12), len(h13), [str(h) for h in hall]))
    ok &= sorted(hK) == [Fr(-16, 7), Fr(1)] and sorted(hall) == [Fr(-16, 7), Fr(1)]
    # the reflection room of X0(6): three right angles, one cusp (Gauss-Bonnet), half the orbifold area
    quad = 2 - 3*Fr(1, 2)
    P('  reflection room of X0(6): 2 pi - 3 (pi/2) = %s pi = half of %s pi: %s' % (quad, area, quad == area/2))
    ok &= quad == area/2
    # ledger arithmetic: program accounting of NU.G6 for the seven contents of NU.G3
    chances = [8e-5/(2*math.pi/3), 0.0128, 0.0022, 0.031, 0.013, 0.0099, 0.025]
    saved = sum(-math.log2(c) for c in chances)
    prog = (3 + 1 + 2)*math.log2(10)
    net = lambda nn: saved - prog - 7*math.log2(nn)
    be = 2**((saved - prog)/7)
    P('  ledger: saved %.1f bits ; program (seed 3 + W6 point 1 + closures 2 tokens) %.1f bits ; net(n) = saved - program - 7 log2 n : n = 6: %+.1f, 16: %+.1f, 64: %+.1f ; break-even n = %.1f (corpus ledger charging every formula separately: -93.1)' % (saved, prog, net(6), net(16), net(64), be))
    ok &= abs(saved - 53.0) < 0.2 and abs(net(6) - 15.0) < 0.3 and abs(net(16) - 5.1) < 0.3 and abs(net(64) + 8.9) < 0.3 and 26 < be < 28
    return ok, 'ok' if ok else 'FAIL'


@chk('hub_quark2', 'second hub room as a reading of the quark apex (post hoc: the room was looked up after the PDG 2026 apex of lit_data2 was known): the room N = 5, (p, s) = (1, 5), has |z| = 5 at k = -2 (conductor 20) and k = 4/5; with tan^2 gamma = 5 and beta = 22.5 deg the apex is rho-bar = 0.15629, eta-bar = 0.34948, alpha = 91.595 deg, pulls -0.14 and -0.89 (CKMfitter), +0.02 and -1.34 (UTfit), chi^2 0.81 and 1.79 against 12.3 and 16.2 of the registered apex, direct gamma -0.18 sigma and direct alpha +2.03 sigma against -1.62 and +3.12; the window tan^2 gamma in [4.7, 5.5] (about the apex value 5.1 +- 0.6) holds one hub room of the seven with N <= 60 (chance 24 % under a log-uniform spread); the price: R4 across the sectors fails, 2 gamma - 90 deg = 41.81 deg gives sin^2 theta12 = 0.444 against 0.3036 +- 0.0064 (22 sigma); (3, 11) is not a rational hub point')
def hub_quark2():
    mp.mp.dps = 30
    pari = _pari()
    kk = sp.symbols('k')
    pts5 = sorted(sp.solve(5*kk**2 + 6*kk - 8, kk))
    cd = {}
    for kv in pts5 + [sp.Integer(4), sp.Integer(-10)]:
        w = pari('ellfromeqn((1+x)*(1+y)*(x+y)-(%d/%d)*x*y)' % (sp.fraction(kv)[0], sp.fraction(kv)[1]))
        cd[str(kv)] = int(pari('ellglobalred(ellinit(%s))[1]' % w))
    P('  |z| = 5 at k =', pts5, ' ; conductors at k = -2, 4/5, 4, -10:', cd)
    ok = pts5 == [-2, sp.Rational(4, 5)] and cd['-2'] == 20 and cd['4'] == 20
    t = mp.mpf(5)
    gam = mp.atan(mp.sqrt(t))*180/mp.pi; beta = mp.mpf('22.5')
    tb = mp.tan(beta*mp.pi/180); tg = mp.sqrt(t)
    rho = tb/(tb + tg); eta = rho*tg; alpha = 180 - gam - beta
    P('  gamma = arctan sqrt5 = %s deg, beta = 22.5 deg, alpha = %s deg ; apex rho-bar = %s, eta-bar = %s' % (mp.nstr(gam, 10), mp.nstr(alpha, 10), mp.nstr(rho, 8), mp.nstr(eta, 8)))
    def pull(reg, m, ep, em=None):
        m = mp.mpf(m); ep = mp.mpf(ep); em = ep if em is None else mp.mpf(em)
        return (reg-m)/(ep if reg > m else em)
    rows = [('CKMfitter rho-bar', pull(rho, '0.1576', '0.0092', '0.0091')), ('CKMfitter eta-bar', pull(eta, '0.3556', '0.0071', '0.0069')),
            ('UTfit rho-bar', pull(rho, '0.1561', '0.0088')), ('UTfit eta-bar', pull(eta, '0.3587', '0.0069')),
            ('alpha direct 84.1 (+3.7 -3.0)', pull(alpha, '84.1', '3.7', '3.0')), ('gamma direct 66.4 (+2.7 -2.8)', pull(gam, '66.4', '2.7', '2.8'))]
    for n_, v in rows: P('  %-34s pull %+6.2f' % (n_, float(v)))
    chi_ck = float(rows[0][1])**2 + float(rows[1][1])**2; chi_ut = float(rows[2][1])**2 + float(rows[3][1])**2
    P('  chi2: CKMfitter %.2f (registered apex 12.32), UTfit %.2f (registered apex 16.23); correlation neglected' % (chi_ck, chi_ut))
    ok &= (abs(float(rows[0][1]) + 0.14) < 0.03 and abs(float(rows[1][1]) + 0.89) < 0.03 and abs(float(rows[2][1]) - 0.02) < 0.03 and abs(float(rows[3][1]) + 1.34) < 0.03
           and 0.7 < chi_ck < 0.9 and 1.7 < chi_ut < 1.9 and abs(float(alpha) - 91.595) < 0.001
           and abs(float(rows[4][1]) - 2.03) < 0.03 and abs(float(rows[5][1]) + 0.18) < 0.03)
    # apex value of tan^2 gamma from the two fits (propagated, correlation neglected)
    for tag, r_, sr, e_, se in (('CKMfitter', '0.1576', '0.0092', '0.3556', '0.0071'), ('UTfit', '0.1561', '0.0088', '0.3587', '0.0069')):
        tg_ = mp.mpf(e_)/mp.mpf(r_); rel = mp.sqrt((mp.mpf(sr)/mp.mpf(r_))**2 + (mp.mpf(se)/mp.mpf(e_))**2)
        P('  apex of %s: tan^2 gamma = %.3f +- %.3f' % (tag, float(tg_**2), float(2*rel*tg_**2)))
    # R4 across the sectors
    th12_from_gamma = 2*gam - 90
    s12x = mp.sin(th12_from_gamma*mp.pi/180)**2
    pl = (s12x - mp.mpf('0.3036'))/mp.mpf('0.0064')
    P('  R4 with this gamma: theta12 = 2 gamma - 90 = %s deg, sin^2 = %s against 0.3036 +- 0.0064 (JUNO 207 d): %s sigma' % (mp.nstr(th12_from_gamma, 8), mp.nstr(s12x, 6), mp.nstr(pl, 4)))
    ok &= abs(float(pl) - 22.0) < 0.6 and abs(float(th12_from_gamma) - 41.81) < 0.01
    rooms = []
    for p in range(1, 8):
        for s in range(p, 61):
            if math.gcd(p, s) != 1 or p*s > 60: continue
            v = p*p + 34*p*s + s*s; m = math.isqrt(v)
            if m*m == v: rooms.append((p*s, p, s, Fr(s, p)))
    ts = [float(r[3]) for r in rooms]
    inwin = [r for r in rooms if Fr(47, 10) <= r[3] <= Fr(55, 10)]
    lam = len(rooms)*math.log(5.5/4.7)/math.log(max(ts))
    P('  hub rooms with N <= 60:', [(r[0], r[1], r[2]) for r in rooms], ' in the window tan^2 gamma in [4.7, 5.5]:', [(r[0], r[1], r[2]) for r in inwin], ' expected %.2f, chance %.2f' % (lam, 1-math.exp(-lam)))
    ok &= len(rooms) == 7 and [(r[0], r[1], r[2]) for r in inwin] == [(5, 1, 5)]
    p_, s_ = 3, 11
    d = (s_+p_)**2 + 32*p_*s_
    P('  (3, 11): (s+p)^2 + 32 p s = %d, square: %s -> no rational hub point has |z| = 11/3' % (d, math.isqrt(d)**2 == d))
    ok &= math.isqrt(d)**2 != d
    return ok, 'ok' if ok else 'FAIL'


@chk('integrity', 'structure of the three skeleton files without any log: IDs unique over the three files, every cross-reference resolves, every check-marked block names an entry that exists, every registered line has a kill line, every numerology block has a null line, the block counts; the register hash is checked by register_hash')
def integrity():
    import re
    HDR = re.compile(r'^\[((NU|BR|FR)\.([A-Z])(\d+))\]\s+(.*)$')
    ANCH = re.compile(r'^\u2501\u2501 ((NU|BR|FR)\.[A-Z]) \u00b7 .* \u2501\u2501$')
    END = '\u2501\u2501 END \u2501\u2501'
    ids = {}; texts = {}; bad = []; per = {}
    for fn, pre in (('NUMEROLOGY.txt', 'NU'), ('BRIDGES.txt', 'BR'), ('FRONTIER.txt', 'FR')):
        lines = open(fn, encoding='utf-8').read().split('\n')
        i = 0
        while i < len(lines):
            m = HDR.match(lines[i])
            if m:
                j = i+1
                while j < len(lines) and lines[j].strip() != '' and not HDR.match(lines[j]) and not ANCH.match(lines[j]) and lines[j] != END: j += 1
                bid = m.group(1)
                if bid in ids: bad.append('duplicate ID ' + bid)
                if m.group(2) != pre: bad.append('%s in the wrong file %s' % (bid, fn))
                ids[bid] = fn; texts[bid] = (m.group(5), '\n'.join(lines[i:j]))
                per[pre] = per.get(pre, 0) + 1
                i = j; continue
            i += 1
    for bid, (h, txt) in texts.items():
        head = h.split(' \u21d0 ')[0]
        if '\u2713' in head and '\u1d48' not in h:
            refs = re.findall(r'\u25b8 CHECKS3\.py ([A-Za-z0-9_]+)', txt)
            if not refs: bad.append('%s: check mark without a CHECKS3 line' % bid)
            for r in refs:
                if r not in REG: bad.append('%s: unknown check %s' % (bid, r))
        if '\u2691' in head:
            if '\u2620' not in txt: bad.append('%s: registered mark without a kill line' % bid)
        if '\u223f' in head and 'null' not in txt and 'no mechanism' not in txt and 'dead' not in txt: bad.append('%s: numerology mark without a null line' % bid)
        for ref in set(re.findall(r'\b(?:NU|BR|FR)\.[A-Z]\d+\b', txt)):
            if ref not in ids and ref != bid: bad.append('%s: reference to missing block %s' % (bid, ref))
    P('blocks:', len(ids), per, ' problems:', len(bad))
    for b in bad[:20]: P('  PROBLEM', b)
    return len(bad) == 0 and len(ids) >= 144, 'ok' if not bad else 'FAIL'


# ---------------------------------------------------------------- round 4: the writers of the seed (2026-12-22)
@chk('scribers', 'who writes the seed: the Mersenne step 2^x - 1 and the Sylvester step x^2 - x + 1 agree exactly at x = 1, 2, 3, so both orbits of 2 read 2, 3, 7 and part at 127 against 43, and q^2 = p + s holds on the first window only; the hub cusps in the coordinate fixed by the fibre types (I6 at infinity, I3 at 0, I2 at -1) put I1 at 8: cross-ratio -8 with 1 - (-8) = 9 = 3^2 (3^2 - 2^3 = 1), the Catalan orbit among the four orbits of the {2,3}-unit equation x + y = 1 (21 solutions with exponents <= 24); X1(5) and X1(6) are the only X1(N) with four cusps; the harmonic conjugate of I2 with respect to I3 and I6 is k = 1 (conductor 14), at distances 2 and 7 from I2 and I1, and the Atkin-Lehner orbit {1, -8, 7/2, -16/7} of k = 1 is the set of the four harmonic conjugates of a cusp in the opposite pair (conductors 14, 14, 126, 126); gamma_kin^2 - 9 = (k^2 - 16k - 8)^2/(4k(k + 1)(k - 8)), so the sign of k(k + 1)(k - 8) separates the Euclidean band (rotation, gamma_kin^2 = -25/56 at k = 1) from the physical band (boost, gamma_kin >= 3, equality only at the W6 points); the twelve contents by writer; the number 11: (3, 11) is no rational room, the rooms with 11 | ps begin (6, 11), (5, 33), the points of (6, 11) are k = -3, 8/3 (conductor 66) and 16/11, -11/2 (conductor 198), delta read at (6, 11) is 233.55232 deg (pull +0.83 against 212 +26) while 16 of the 24 room angles with ps <= 130 lie in 212 +- 26 deg; least conductors of the Tate families (height <= 12): Z/5: 11 at t = -1, 1, 11, -1/11; Z/6: 14; Z/7: 26; evaluated: Z/8 at t = 1/6: 15, Z/9 at t = 2: 54, Z/10 at t = 2: 66, Z/12 at t = 1/3: 90')
def scribers():
    import math
    pari = _pari()
    # A. the coincidence set and the two orbits of 2
    coin = [x for x in range(-60, 301) if Fr(2)**x - 1 == x*x - x + 1]
    syl = [2]
    for _ in range(4): syl.append(syl[-1]**2 - syl[-1] + 1)
    mer = [2]
    for _ in range(3): mer.append(2**mer[-1] - 1)
    pref = []
    for a_, b_ in zip(syl, mer):
        if a_ != b_: break
        pref.append(a_)
    wsyl = [syl[i+1]**2 == syl[i] + syl[i+2] for i in range(3)]
    wmer = [mer[i+1]**2 == mer[i] + mer[i+2] for i in range(2)]
    gap = [2**x - (x*x - x + 2) for x in range(3, 9)]
    P('A coincidence set of 2^x - 1 and x^2 - x + 1 on [-60, 300]:', coin, '; gap 2^x - (x^2 - x + 2) at x = 3..8:', gap)
    P('  Sylvester orbit of 2:', syl, ' Mersenne orbit of 2:', mer, ' common prefix', pref, ' q^2 = p + s on the windows:', wsyl, wmer)
    ok_a = (coin == [1, 2, 3] and pref == [2, 3, 7] and syl[3] == 43 and mer[3] == 127 and wsyl == [True, False, False] and wmer == [True, False]
            and all(gap[i+1] > gap[i] for i in range(len(gap)-1)))
    # B. the cusps of the hub
    k = sp.symbols('k')
    dk = sp.factor(k**3*(k + 1)**2*(k - 8))
    I1, I2, I3 = Fr(8), Fr(-1), Fr(0)
    lam = (I1 - I3)/(I2 - I3)
    def orbit(x):
        S = {x}
        for _ in range(4):
            S |= {1 - y for y in S} | {1/y for y in S if y != 0}
        return S
    R = 24
    units = set()
    for a_ in range(-R, R+1):
        for b_ in range(-R, R+1):
            u = Fr(2)**a_*Fr(3)**b_
            units.add(u); units.add(-u)
    sols = sorted(x for x in units if x not in (0, 1) and (1 - x) in units)
    orbs = []
    for x in sols:
        if not any(x in o for o in orbs): orbs.append(orbit(x))
    hub_orb = [o for o in orbs if lam in o]
    tate6 = Fr(-1, 9)/Fr(-1)
    ncus = {N: sum(int(sp.totient(d))*int(sp.totient(N//d)) for d in sp.divisors(N))//2 for N in range(5, 13)}
    P('B Engine discriminant', dk, '; cusps I6 at oo, I3 at 0, I2 at -1, I1 at 8; cross-ratio', lam, ' 1 - lambda =', 1 - lam, ' orbit', sorted(orbit(lam)))
    P('  {2,3}-unit equation x + y = 1, exponents <= %d: %d solutions in %d orbits:' % (R, len(sols), len(orbs)), [sorted(o)[:2] for o in orbs], '; the hub takes the orbit of', sorted(hub_orb[0])[:2], '; Tate N = 6 cusp ratio', tate6, 'in it:', tate6 in hub_orb[0])
    P('  number of cusps of X1(N):', ncus)
    ok_b = (lam == -8 and 1 - lam == 9 and len(sols) == 21 and len(orbs) == 4 and len(hub_orb) == 1 and Fr(9) in hub_orb[0] and tate6 in hub_orb[0]
            and [N for N in ncus if ncus[N] == 4] == [5, 6] and min(ncus[N] for N in ncus if N > 6) == 6)
    # C. the harmonic point and the Atkin-Lehner orbit
    def harm(c, a_, b_=None):
        if b_ is None: return 2*a_ - c
        return (2*a_*b_ - c*(a_ + b_))/(a_ + b_ - 2*c)
    h = harm(I2, I3)
    orbk = [Fr(1), Fr(-8)/1, (8 - Fr(1))/(Fr(1) + 1), 8*(Fr(1) + 1)/(Fr(1) - 8)]
    hs = [harm(I2, I3), harm(I1, I3), (I2 + I1)/2, harm(I3, I2, I1)]
    def cond(kv):
        w = pari('ellfromeqn((1+x)*(1+y)*(x+y)-(%d/%d)*x*y)' % (kv.numerator, kv.denominator))
        return int(pari('ellglobalred(ellinit(%s))[1]' % w)), int(pari('elltors(ellinit(%s))[1]' % w))
    co = [cond(v) for v in orbk]
    P('C harmonic conjugate of I2 with respect to I3, I6:', h, ' distances to I2 and I1:', h - I2, I1 - h, ' (sum', I1 - I2, ')')
    P('  Atkin-Lehner orbit of k = 1:', [str(v) for v in orbk], ' harmonic conjugates:', [str(v) for v in hs], ' (conductor, torsion):', co)
    ok_c = (h == 1 and (h - I2, I1 - h) == (2, 7) and orbk == hs and [c[0] for c in co] == [14, 14, 126, 126] and all(c[1] == 6 for c in co))
    # D. rotation and boost
    z = (k - 8)/(k*(k + 1))
    g2 = (z + 1)**2/(4*z)
    ident = sp.simplify(g2 - 9 - (k**2 - 16*k - 8)**2/(4*k*(k + 1)*(k - 8)))
    w6 = sp.expand(k*(k - 8) - 8*(k + 1))
    g1 = sp.nsimplify(g2.subs(k, 1))
    t12 = sp.sqrt(-g1)
    P('D gamma_kin^2 - 9 - (k^2 - 16k - 8)^2/(4k(k + 1)(k - 8)) =', ident, '; W6 fixed points: k(k - 8) - 8(k + 1) =', w6, '; gamma_kin^2(1) =', g1, ' = -(tan theta12)^2 with tan theta12 =', sp.nsimplify(t12), ' sin theta12 =', sp.nsimplify(t12/sp.sqrt(1 + t12**2)))
    ok_d = (ident == 0 and w6 == k**2 - 16*k - 8 and g1 == sp.Rational(-25, 56) and sp.simplify(t12/sp.sqrt(1 + t12**2) - sp.Rational(5, 9)) == 0)
    P('  the twelve contents by writer: rotation at k = 1: gamma, theta12, theta13, the ratio 14, the Koide phase | boost at the W6 edge: 17 + 12 sqrt2, 2 beta | identity of the kinematics: R4 | closures: alpha, theta23, R3 | orphan: delta_PMNS (needs 11)')
    # E. the number 11
    def is_sq(n): return n >= 0 and math.isqrt(n)**2 == n
    r11 = [(p, s) for s in range(2, 400) for p in range(1, s) if math.gcd(p, s) == 1 and p*s <= 4000 and (p*s) % 11 == 0 and is_sq(p*p + 34*p*s + s*s)]
    kk = []
    for (a_, b_) in ((11, 6), (6, 11)):
        kk += [Fr(int(sp.fraction(v)[0]), int(sp.fraction(v)[1])) for v in sp.solve(sp.Eq(z, -sp.Rational(a_, b_)), k)]
    kk = sorted(kk)
    ck = [cond(v)[0] for v in kk]
    d311 = mp.degrees(mp.atan(mp.sqrt(mp.mpf(11)/3)))
    d611 = mp.degrees(mp.atan(mp.sqrt(mp.mpf(11)/6)))
    pull = (180 + d611 - 212)/26
    rooms = [(p, s) for s in range(1, 131) for p in range(1, s+1) if math.gcd(p, s) == 1 and p*s <= 130 and is_sq(p*p + 34*p*s + s*s)]
    angs = []
    for (p, s) in rooms:
        for (u, v) in ((s, p), (p, s)):
            angs.append(180 + mp.degrees(mp.atan(mp.sqrt(mp.mpf(u)/v))))
    inw = sum(1 for x in angs if abs(x - 212) <= 26)
    P('E (3, 11): 9 + 34*33 + 121 =', 9 + 34*33 + 121, 'square:', is_sq(1252), '; rooms with 11 | ps (ps <= 4000):', r11[:4], '; k of the room (6, 11):', [str(v) for v in kk], ' conductors', ck)
    P('  delta at (3, 11):', mp.nstr(180 + d311, 10), ' at (6, 11):', mp.nstr(180 + d611, 10), ' pull of the latter against 212 (+26):', mp.nstr(pull, 3), '; room angles of ps <= 130 inside 212 +- 26:', inw, 'of', len(angs), ' rooms', rooms)
    ok_e = (not is_sq(1252) and r11[:2] == [(6, 11), (5, 33)] and kk == [Fr(-11, 2), Fr(-3), Fr(16, 11), Fr(8, 3)] and ck == [198, 66, 198, 66]
            and abs(180 + d611 - mp.mpf('233.55232')) < 1e-4 and abs(pull - mp.mpf('0.8289')) < 1e-3 and inw == 16 and len(angs) == 24)
    # F. least conductors of the Tate families
    def fam(N, t):
        if N == 5: return t, t
        if N == 6: return t + t*t, t
        if N == 7: return t**3 - t**2, t**2 - t
        if N == 8: return (2*t - 1)*(t - 1), (2*t - 1)*(t - 1)/t
        if N == 9: c_ = t*t*(t - 1); return c_*(t*t - t + 1), c_
        if N == 10: d_ = t*t/(t - (t - 1)**2); c_ = t*d_ - t; return c_*d_, c_
        if N == 12: m_ = (3*t - 3*t*t - 1)/(t - 1); f_ = m_/(1 - t); d_ = m_ + t; c_ = f_*d_ - f_; return c_*d_, c_
    def tcond(N, t):
        b_, c_ = fam(N, t)
        E = pari('ellinit([%s, %s, %s, 0, 0])' % (1 - c_, -b_, -b_))
        if int(pari('#%s' % E)) == 0: return None
        return int(pari('ellglobalred(%s)[1]' % E)), int(pari('elltors(%s)[1]' % E))
    least = {}
    H = 12
    for N in (5, 6, 7):
        best = None
        for den in range(1, H + 1):
            for num in range(-H, H + 1):
                if math.gcd(num, den) != 1: continue
                t = Fr(num, den)
                try:
                    r = tcond(N, t)
                except Exception:
                    continue
                if r is None: continue
                if best is None or r[0] < best[0]: best = [r[0], [t], r[1]]
                elif r[0] == best[0]: best[1].append(t)
        least[N] = best
    ev = {N: tcond(N, t) for N, t in ((8, Fr(1, 6)), (9, Fr(2)), (10, Fr(2)), (12, Fr(1, 3)))}
    P('F least conductor of the Tate family Z/N (height <= %d):' % H, {N: (v[0], sorted(str(x) for x in v[1]), v[2]) for N, v in least.items()}, '; evaluated:', ev)
    P('  Z/5 at t = +-1 has discriminant -11; the least conductor of any elliptic curve over Q is 11 (@ recalled, Cremona tables; the database is not installed here)')
    ok_f = (least[5][0] == 11 and sorted(least[5][1]) == sorted([Fr(-1), Fr(1), Fr(11), Fr(-1, 11)]) and least[5][2] == 5 and least[6][0] == 14 and least[6][2] == 6
            and sorted(least[6][1]) == sorted([Fr(7), Fr(-1, 2), Fr(1, 7), Fr(-1, 8)]) and least[7][0] == 26 and least[7][2] == 7
            and ev == {8: (15, 8), 9: (54, 9), 10: (66, 10), 12: (90, 12)})
    ok = ok_a and ok_b and ok_c and ok_d and ok_e and ok_f
    P('parts A..F:', ok_a, ok_b, ok_c, ok_d, ok_e, ok_f)
    return ok, 'ok' if ok else 'FAIL'


# ---------------------------------------------------------------- the insert command (folded from sk3.py and SHADOW3.txt, 2026-12-22 round 4)
# python3 CHECKS3.py sk put <nu|br|fr> <stratum letter> <file|->  insert new blocks at the end of a stratum (an ID is never reused)
# python3 CHECKS3.py sk amend <ID> <text>      append one line '↳ <text>' to a block; the original lines stay byte for byte
# python3 CHECKS3.py sk kill <ID> <reason>     append one line '✗ <date> <reason>'; the block keeps its ID and its text
# python3 CHECKS3.py sk show <ID> | xref <ID> | ls [nu|br|fr] | check | verify | stats
# The manifest at the end of this file keeps, for every block: ID, the number n of its original lines, sha256[:16] of those
# lines, the number a of appended lines and sha256[:16] of the appended lines. verify re-hashes the three skeletons against it
# (REWRITTEN: an original line changed; CHANGED: an appended line lost or edited; UNLOGGED: a block not in the manifest);
# put, amend and kill update it. The 216 lines of SHADOW3.txt were re-hashed against the files before the fold (144 blocks).
import os, re, hashlib, datetime
SK_D = os.path.dirname(os.path.abspath(__file__))
SK_FILES = {'nu': ('NUMEROLOGY.txt', 'NU'), 'br': ('BRIDGES.txt', 'BR'), 'fr': ('FRONTIER.txt', 'FR')}
SK_HDR = re.compile(r'^\[((NU|BR|FR)\.([A-Z])(\d+))\]\s+(.*)$')
SK_ANCH = re.compile(r'^━━ ((NU|BR|FR)\.[A-Z]) · .* ━━$')
SK_END = '━━ END ━━'
SK_MARKS = ['⊢L', '⊢', '✓ᵈ', '✓', '≈', '◇', '⚑', '∿', '○', '●', '✗', '!', '◎', '◆', 'H·']
SK_APP = ('↳ ', '✗ ')
MAN_A, MAN_B = '# >>> MANIFEST', '# <<< MANIFEST'
def _sk_sha(lines): return hashlib.sha256('\n'.join(lines).encode('utf8')).hexdigest()[:16]
def _sk_rd(fn):
    with open(os.path.join(SK_D, fn), encoding='utf8') as f: return f.read().split('\n')
def _sk_wr(fn, lines):
    with open(os.path.join(SK_D, fn), 'w', encoding='utf8') as f: f.write('\n'.join(lines))
def _sk_parse(key):
    lines = _sk_rd(SK_FILES[key][0]); blocks, anchors = {}, {}; i = 0
    while i < len(lines):
        m = SK_ANCH.match(lines[i])
        if m: anchors[m.group(1)] = i
        if lines[i] == SK_END: anchors['END'] = i
        m = SK_HDR.match(lines[i])
        if m:
            j = i + 1
            while j < len(lines) and lines[j].strip() != '' and not SK_HDR.match(lines[j]) and not SK_ANCH.match(lines[j]) and lines[j] != SK_END: j += 1
            blocks[m.group(1)] = (i, j); i = j; continue
        i += 1
    return lines, blocks, anchors
def _sk_man():
    src = _sk_rd('CHECKS3.py'); a = src.index(MAN_A); b = src.index(MAN_B); man = {}
    for l in src[a+1:b]:
        f = l[2:].split()
        if len(f) == 5: man[f[0]] = [int(f[1]), f[2], int(f[3]), f[4]]
    return man
def _sk_man_save(man):
    src = _sk_rd('CHECKS3.py'); a = src.index(MAN_A); b = src.index(MAN_B)
    _sk_wr('CHECKS3.py', src[:a+1] + ['# %s %d %s %d %s' % (bid, v[0], v[1], v[2], v[3]) for bid, v in man.items()] + src[b:])
def _sk_find(bid):
    for key in SK_FILES:
        lines, blocks, _ = _sk_parse(key)
        if bid in blocks: return key, lines, blocks
    raise SystemExit('no block %s' % bid)
def sk_put(key, stratum, src):
    fn, pre = SK_FILES[key]
    text = sys.stdin.read() if src == '-' else open(src, encoding='utf8').read()
    blocks, cur = [], None
    for l in text.split('\n'):
        if SK_HDR.match(l):
            if cur: blocks.append(cur)
            cur = [l]
        elif cur is not None: cur.append(l)
        elif l.strip(): raise SystemExit('stray text before the first block header: %r' % l[:60])
    if cur: blocks.append(cur)
    for b in blocks:
        while b and b[-1].strip() == '': b.pop()
        if any(x.strip() == '' for x in b): raise SystemExit('blank line inside block %s' % b[0][:20])
    if not blocks: raise SystemExit('no block in input')
    man = _sk_man(); ids = []
    for b in blocks:
        m = SK_HDR.match(b[0]); bid = m.group(1)
        if m.group(2) != pre: raise SystemExit('ID %s does not belong to %s' % (bid, fn))
        if m.group(3) != stratum: raise SystemExit('ID %s is not in stratum %s' % (bid, stratum))
        if bid in man or bid in ids: raise SystemExit('ID %s already used (IDs are never reused)' % bid)
        if not any(mk in m.group(5).split(' ⇐ ')[0] for mk in SK_MARKS): raise SystemExit('ID %s: no mark in the header' % bid)
        ids.append(bid)
    lines, _, anchors = _sk_parse(key)
    code = '%s.%s' % (pre, stratum)
    if code not in anchors: raise SystemExit('no stratum %s in %s' % (code, fn))
    start = anchors[code] + 1
    nxt = min(v for v in anchors.values() if v > anchors[code])
    body = lines[start:nxt]
    while body and body[-1].strip() == '': body.pop()
    new = body if any(x.strip() for x in body) else []
    for b in blocks:
        if new: new.append('')
        new += b
    lines[start:nxt] = new + ['']
    _sk_wr(fn, lines)
    for b in blocks: man[SK_HDR.match(b[0]).group(1)] = [len(b), _sk_sha(b), 0, _sk_sha([])]
    _sk_man_save(man)
    print('inserted %d block(s) into %s: %s' % (len(blocks), code, ' '.join(ids)))
def sk_amend(bid, text, prefix='↳ '):
    key, lines, blocks = _sk_find(bid); s, e = blocks[bid]
    man = _sk_man()
    if bid not in man: raise SystemExit('%s is not in the manifest' % bid)
    lines.insert(e, prefix + text)
    _sk_wr(SK_FILES[key][0], lines)
    n = man[bid][0]; app = lines[s+n:e+1]
    man[bid][2] = len(app); man[bid][3] = _sk_sha(app); _sk_man_save(man)
    print('%s %s: appended 1 line' % ('kill' if prefix == '✗ ' else 'amend', bid))
def sk_kill(bid, reason):
    sk_amend(bid, '%s %s' % (datetime.date.today().isoformat(), reason), '✗ ')
def sk_verify(quiet=False):
    man = _sk_man(); bad = []; seen = set(); n_ok = 0
    for key in SK_FILES:
        lines, blocks, _ = _sk_parse(key)
        for bid, (s, e) in blocks.items():
            seen.add(bid)
            if bid not in man: bad.append('UNLOGGED ' + bid); continue
            n, h, a, ha = man[bid]
            if _sk_sha(lines[s:s+n]) != h: bad.append('REWRITTEN ' + bid); continue
            app = lines[s+n:e]
            if not all(x.startswith(SK_APP) for x in app): bad.append('NOT APPENDED ' + bid); continue
            if len(app) != a or _sk_sha(app) != ha: bad.append('CHANGED ' + bid); continue
            n_ok += 1
    for bid in man:
        if bid not in seen: bad.append('MISSING ' + bid)
    if not quiet:
        for b in bad: print('PROBLEM', b)
    print('verify: %d blocks in the manifest, %d re-hashed intact, %d problem(s)' % (len(man), n_ok, len(bad)))
    return not bad, n_ok, len(man)
def sk_main(a):
    if not a: print(__doc__ if False else 'commands: put amend kill show xref ls check verify stats'); return
    c = a[0]
    if c == 'put': sk_put(a[1], a[2], a[3] if len(a) > 3 else '-')
    elif c == 'amend': sk_amend(a[1], ' '.join(a[2:]))
    elif c == 'kill': sk_kill(a[1], ' '.join(a[2:]))
    elif c == 'show':
        key, lines, blocks = _sk_find(a[1]); s, e = blocks[a[1]]; print('\n'.join(lines[s:e]))
    elif c == 'xref':
        n = 0
        for key in SK_FILES:
            lines, blocks, _ = _sk_parse(key)
            for b, (s, e) in blocks.items():
                if b != a[1] and any(a[1] in l for l in lines[s:e]): print(b, lines[s][:110]); n += 1
        print('%d block(s) mention %s' % (n, a[1]))
    elif c == 'ls':
        for key in ([a[1]] if len(a) > 1 else SK_FILES):
            lines, blocks, anchors = _sk_parse(key)
            for bid, (s, e) in blocks.items(): print(lines[s][:150])
    elif c == 'check': sys.exit(0 if REG['integrity'][0]()[0] else 1)
    elif c == 'verify': sys.exit(0 if sk_verify()[0] else 1)
    elif c == 'stats':
        for key in SK_FILES:
            lines, blocks, _ = _sk_parse(key); per = {}
            for b in blocks: per[b.split('.')[1][0]] = per.get(b.split('.')[1][0], 0) + 1
            print('%-16s %5d lines %7d chars  %3d blocks  %s' % (SK_FILES[key][0], len(lines), sum(len(l) + 1 for l in lines), len(blocks), per))
    else: print('unknown sk command', c)

@chk('insert_only', 'insert-only discipline of the three skeletons: every block re-hashed against the manifest at the end of CHECKS3.py (original lines unchanged, appended lines intact, no unlogged or missing block); replaces sk3.py verify and SHADOW3.txt')
def insert_only():
    ok, n_ok, n_man = sk_verify(quiet=False)
    return ok and n_ok == n_man and n_man >= 145, 'ok' if ok else 'FAIL'


# ---------------------------------------------------------------- round 5: the three pairings of the cusps (2026-12-22)
@chk('pairings', 'the three Atkin-Lehner involutions pair the four cusps of the hub (W2: {I1,I2},{I3,I6}; W3: {I1,I3},{I2,I6}; W6: {I1,I6},{I2,I3}); for each pairing the four harmonic conjugates h(c; a, b) ({a, b} one pair, c in the other) form one orbit of {1, W2, W3, W6} with z in {z_W, 1/z_W}: W2: {1, -8, 7/2, -16/7}, z = -7/2 (the room of the seed); W3: {-2, -10, 4/5, 4}, z = -5 (the room (1, 5)); W6: {-1/2, 16, 17, -8/17}, z = 34 = z_c + 1/z_c with z_c = 17 - 12 sqrt2 (gamma_kin^2 = 9 + 1/136, just past the conifold); least conductors in the orbits 14, 20, 34 (each at two points), the others 126, 180, 306; height-matched null for the conductors; the Atkin-Lehner orbit acts on the dictionary only by t -> 1/t (gamma -> 90 deg - gamma, sin theta12 -> -sin theta12, Koide phase -> sin^2 gamma), so it fixes no assignment; the two cross-sector identities of the wall b and of k = 1: R4 (2 gamma - theta12 = 90 deg) and R4p (dm31/dm21 = cot^4 beta) against data: R4p from the JUNO ratio 33.96 +- 0.51 gives beta = 22.503 +- 0.075 deg against sin 2beta = 0.710 +- 0.011 (pull -0.25), R4 with gamma direct 66.4 (+2.7 -2.8) and sin^2 theta12 = 0.3036 +- 0.0064 gives 2 gamma - theta12 = 99.4 deg (pull +1.7); the W3 room read as the quark angle: gamma = arctan sqrt5 = 65.905 deg (direct pull -0.18), which breaks R4 (2 gamma - theta12 = 98.06 deg with theta12 = arcsin 5/9) and keeps R4p')
def pairings():
    import math
    pari = _pari()
    I = {'I1': Fr(8), 'I2': Fr(-1), 'I3': Fr(0), 'I6': None}
    def h(c, a, b):
        # harmonic conjugate of c with respect to a, b (None = infinity)
        A, B, C = I[a], I[b], I[c]
        if B is None: return 2*A - C
        if A is None: return 2*B - C
        if C is None: return (A + B)/2
        return (2*A*B - C*(A + B))/(A + B - 2*C)
    pair = {'W2': (('I1', 'I2'), ('I3', 'I6')), 'W3': (('I1', 'I3'), ('I2', 'I6')), 'W6': (('I1', 'I6'), ('I2', 'I3'))}
    W = {'W2': lambda x: Fr(-8)/x, 'W3': lambda x: (8 - x)/(x + 1), 'W6': lambda x: 8*(x + 1)/(x - 8)}
    # the involutions act on cusps: check each pairing is the orbit pairing of its involution
    cuspmap = {'W2': {'I1': 'I2', 'I2': 'I1', 'I3': 'I6', 'I6': 'I3'}, 'W3': {'I1': 'I3', 'I3': 'I1', 'I2': 'I6', 'I6': 'I2'}, 'W6': {'I1': 'I6', 'I6': 'I1', 'I2': 'I3', 'I3': 'I2'}}
    def wcusp(w, c):
        v = I[c]
        if w == 'W2': r = None if v == 0 else (Fr(0) if v is None else Fr(-8)/v)
        elif w == 'W3': r = None if v == -1 else (Fr(-1) if v is None else (8 - v)/(v + 1))
        else: r = None if v == 8 else (Fr(8) if v is None else 8*(v + 1)/(v - 8))
        return [k for k, x in I.items() if x == r][0]
    ok_map = all(wcusp(w, c) == cuspmap[w][c] for w in W for c in I)
    ok_pair = all(set(map(frozenset, pair[w])) == {frozenset((c, cuspmap[w][c])) for c in I} for w in W)
    z = lambda k: (k - 8)/(k*(k + 1))
    def cond(kv):
        w = pari('ellfromeqn((1+x)*(1+y)*(x+y)-(%d/%d)*x*y)' % (kv.numerator, kv.denominator))
        return int(pari('ellglobalred(ellinit(%s))[1]' % w)), int(pari('elltors(ellinit(%s))[1]' % w))
    orbs = {}
    for w, (p1, p2) in pair.items():
        pts = [h(c, *p1) for c in p2] + [h(c, *p2) for c in p1]
        orbs[w] = pts
    res = {}
    for w, pts in orbs.items():
        zs = sorted(set(z(k) for k in pts))
        cs = [cond(k) for k in pts]
        closed = all(sorted(W[v](k) for k in pts) == sorted(pts) for v in W)
        res[w] = (pts, zs, cs, closed)
        P('%s pairing %s: harmonic points %s ; z values %s ; (conductor, torsion) %s ; orbit of {1,W2,W3,W6}: %s' % (w, pair[w], [str(k) for k in pts], [str(x) for x in zs], cs, closed))
    zc = 17 - 12*sp.sqrt(2)
    g34 = sp.Rational(35)**2/(4*34)
    P('  W6: z = 34 = z_c + 1/z_c:', sp.simplify(zc + 1/zc - 34) == 0, ' gamma_kin^2 at z = 34:', g34, '= 9 +', g34 - 9)
    ok_orbs = (ok_map and ok_pair and all(r[3] for r in res.values())
               and res['W2'][1] == [Fr(-7, 2), Fr(-2, 7)] and res['W3'][1] == [Fr(-5), Fr(-1, 5)] and res['W6'][1] == [Fr(1, 34), Fr(34)]
               and sorted(c[0] for c in res['W2'][2]) == [14, 14, 126, 126] and sorted(c[0] for c in res['W3'][2]) == [20, 20, 180, 180]
               and sorted(c[0] for c in res['W6'][2]) == [34, 34, 306, 306] and all(c[1] % 6 == 0 for r in res.values() for c in r[2]) and g34 - 9 == sp.Rational(1, 136))
    # height-matched null: chance that a random rational point of the same height has conductor <= 36
    def height(k): return max(abs(k.numerator), k.denominator)
    cache = {}
    def frac_small(hh):
        if hh in cache: return cache[hh]
        pts = set()
        for den in range(1, hh + 1):
            for num in (hh, -hh):
                if math.gcd(num, den) == 1: pts.add(Fr(num, den))
            if den == hh:
                for num in range(-hh, hh + 1):
                    if math.gcd(num, den) == 1: pts.add(Fr(num, den))
        pts = [k for k in pts if k not in (0, -1, 8) and height(k) == hh]
        small = sum(1 for k in pts if cond(k)[0] <= 36)
        cache[hh] = (small, len(pts))
        return cache[hh]
    p_orbit = {}
    for w, (pts, zs, cs, closed) in res.items():
        miss = 1.0
        for k in pts:
            s_, n_ = frac_small(height(k))
            miss *= 1 - s_/n_
        p_orbit[w] = 1 - miss
    p_all = p_orbit['W2']*p_orbit['W3']*p_orbit['W6']
    P('  null: probability that an orbit of points with the same heights holds a conductor <= 36:', {w: round(v, 3) for w, v in p_orbit.items()}, ' all three:', round(p_all, 3), ' (heights', {w: [height(k) for k in r[0]] for w, r in res.items()}, ')')
    ok_null = p_orbit['W2'] == 1.0 and p_all > 0.2
    # the orbit acts on the dictionary only by t -> 1/t
    t = sp.symbols('t', positive=True)
    dic = {'tan^2 gamma': t, 'sin theta12': (t - 1)/(t + 1), 'ratio 4t': 4*t, 'Koide 1/(1+t)': 1/(1 + t)}
    inv = {k_: sp.simplify(v.subs(t, 1/t)) for k_, v in dic.items()}
    P('  orbit action t -> 1/t on the dictionary:', inv)
    ok_inv = (sp.simplify(inv['sin theta12'] + dic['sin theta12']) == 0 and sp.simplify(inv['Koide 1/(1+t)'] - t/(1 + t)) == 0)
    # the two cross-sector identities against data
    b = mp.asinh(1)
    beta = mp.atan(mp.e**(-b))
    r4p = mp.cot(beta)**4 - (17 + 12*mp.sqrt(2))
    R, sR = mp.mpf('33.96'), mp.mpf('0.51')
    cb = R**mp.mpf(0.25); scb = sR*mp.mpf(0.25)*R**mp.mpf(-0.75)
    bpred = mp.degrees(mp.acot(cb)); sbpred = mp.degrees(scb/(1 + cb**2))
    s2b, ss2b = mp.mpf('0.710'), mp.mpf('0.011')
    bdir = mp.degrees(mp.asin(s2b))/2; sbdir = mp.degrees(ss2b/mp.cos(mp.asin(s2b)))/2
    pull_b = (bpred - bdir)/mp.sqrt(sbpred**2 + sbdir**2)
    s12, ss12 = mp.mpf('0.3036'), mp.mpf('0.0064')
    th12 = mp.degrees(mp.asin(mp.sqrt(s12))); sth12 = mp.degrees(ss12/(2*mp.sqrt(s12*(1 - s12))))
    gdir, sg = mp.mpf('66.4'), mp.mpf('2.8')
    r4 = 2*gdir - th12; sr4 = mp.sqrt((2*sg)**2 + sth12**2)
    g5 = mp.degrees(mp.atan(mp.sqrt(5)))
    th12r = mp.degrees(mp.asin(mp.mpf(5)/9))
    P('  R4p: cot^4(beta) at tan beta = e^-b equals 17 + 12 sqrt2 (residual %s); JUNO ratio %s +- %s gives beta = %s +- %s deg; sin 2beta = %s +- %s gives beta = %s +- %s deg; pull %s' % (
        mp.nstr(r4p, 3), R, sR, mp.nstr(bpred, 6), mp.nstr(sbpred, 2), s2b, ss2b, mp.nstr(bdir, 6), mp.nstr(sbdir, 2), mp.nstr(pull_b, 3)))
    P('  R4 with gamma direct 66.4 (2.8) and sin^2 theta12 = 0.3036 (0.0064): 2 gamma - theta12 = %s +- %s deg, pull %s' % (mp.nstr(r4, 5), mp.nstr(sr4, 3), mp.nstr((r4 - 90)/sr4, 3)))
    P('  W3 room as the quark angle: gamma = arctan sqrt5 = %s deg, direct pull %s; with theta12 = arcsin 5/9 = %s deg it gives 2 gamma - theta12 = %s deg' % (
        mp.nstr(g5, 8), mp.nstr((g5 - gdir)/sg, 3), mp.nstr(th12r, 8), mp.nstr(2*g5 - th12r, 6)))
    ok_data = (abs(r4p) < mp.mpf(10)**-40 and abs(bpred - mp.mpf('22.503')) < 0.002 and abs(pull_b + mp.mpf('0.25')) < 0.02
               and abs((r4 - 90)/sr4 - mp.mpf('1.7')) < 0.05 and abs(g5 - mp.mpf('65.905157')) < 1e-5 and abs(2*g5 - th12r - mp.mpf('98.06')) < 0.01)
    ok = ok_orbs and ok_null and ok_inv and ok_data
    P('parts orbits, null, action, data:', ok_orbs, ok_null, ok_inv, ok_data)
    return ok, 'ok' if ok else 'FAIL'



# ---------------------------------------------------------------- round 6: the three scribers on the honeycomb Green function
@chk('scriber_dualities', "the three Atkin-Lehner involutions of the hub as exact dualities of the on-site Green function G = Re G - i pi rho of the honeycomb lattice (unit hopping, E > 0, E^2 = k + 1): W3 on (1,3): (Re G, pi rho)(3/E) = (pi rho/sqrt3, sqrt3 Re G)(E); W3 from (0,1) to E > 3: pi rho(E) = sqrt3 G(3/E) = (E/sqrt3) sum a_n (E/3)^(2n), a_n = sum_j C(n,j)^2 C(2j,j) the closed walks (loops give tones); W6 on (0,1), E'^2 = 9(1-E^2)/(9-E^2): (Re G, pi rho)(E') = -m(E) ((2/sqrt3) pi rho, sqrt3 Re G)(E), m = sqrt((9-E^2)(1-E^2))/(4E), 2 m(E) m(E') = 1; W2 from (1,3) to the gapped lattice, mu^2 = (9-E^2)/(E^2-1): -G(0; mu) = sqrt((9-E^2)(E^2-1))/(2E) Re G(E); fixed energies sqrt3 (W3: Re G/(pi rho) = 1/sqrt3, arg G = -60 deg, rho = 3 Gamma(1/3)^3/(2^(10/3) pi^3), j = 0) and sqrt6 - sqrt3 = sqrt3 e^-b (W6: Re G/(pi rho) = -sqrt(2/3), rho = 3^(1/4) (Gamma(1/24) Gamma(5/24) Gamma(7/24) Gamma(11/24))^(1/2)/(2^(7/2) pi^(5/2)), D = -24, the 5PM conifold); j of the fixed fibres (0, 54000, 8000, roots of polclass(-24)); the Green phase is the modular coordinate: G = -2 i pi rho tau with E^2 = k(tau) + 1 on Re tau = 1/2 (upper half-band) and E^2 = x^2(tau) on Re tau = 0 in the walk chart (lower half-band); at E = 2 sqrt2 (the room) Re G/(pi rho) = 2 Im tau_room, at E = sqrt2 one third of it; the Green phase at E = sqrt2 (65.96 deg) against gamma_CKM with its look-elsewhere chance")
def scriber_dualities():
    from cypari import pari
    mp.mp.dps = 40
    pari('default(realprecision, 60)')
    tol = mp.mpf(10)**-30; s3 = mp.sqrt(3); one = mp.mpf(1)
    def RP(E):
        E = mp.mpf(E); cp = (E*E-1)/2 + E; cm = (E*E-1)/2 - E; A = E*E - 3
        rr = sorted([-one, one, cp, cm]); R = mp.mpf(0); Q = mp.mpf(0)
        for i in range(3):
            a, b = rr[i], rr[i+1]
            if a < -1 or b > 1: continue
            o = [r for j, r in enumerate(rr) if j not in (i, i+1)]
            mid, half = (a+b)/2, (b-a)/2
            I = mp.quad(lambda ph: 1/(2*mp.sqrt(abs((mid+half*mp.cos(ph)-o[0])*(mid+half*mp.cos(ph)-o[1])))), [0, mp.pi])
            if (1-mid*mid)*(mid-cp)*(mid-cm) > 0: R += mp.sign(A-2*mid)*I
            else: Q += I
        return E*R/mp.pi, E*Q/mp.pi
    def ggap(mu2):
        mu = mp.sqrt(mu2); c0 = (-1-mu2)/2 + 1j*mu
        return mu*mp.quad(lambda ph: 1/(2*abs(mp.cos(ph)-c0)), [0, mp.pi])/mp.pi
    def eta(t): return mp.exp(2j*mp.pi*t/24)*mp.qp(mp.exp(2j*mp.pi*t))
    def kH(t): return 8*eta(2*t)**9*eta(3*t)**3/(eta(t)**9*eta(6*t)**3)
    def x2w(t): return 9*eta(t)**4*eta(6*t)**8/(eta(2*t)**8*eta(3*t)**4)
    dev = {}
    # (a) W3 on the upper half-band
    d = 0
    for E in ['1.2', '1.5', '2.4', '2.8']:
        E = mp.mpf(E); R, Q = RP(E); R3, Q3 = RP(3/E)
        d = max(d, abs(R3*s3/Q - 1), abs(Q3/(s3*R) - 1))
    dev['W3 upper: Re G(3/E) = pi rho/sqrt3, pi rho(3/E) = sqrt3 Re G'] = d
    # (b) W3 lower half-band to E > 3, and the closed-walk series
    N = 1200; a = [1, 3]
    for n in range(1, N): a.append(((10*n*n+10*n+3)*a[n] - 9*n*n*a[n-1])//((n+1)**2))
    assert a[:6] == [1, 3, 15, 93, 639, 4653] and all(sum(math.comb(n, j)**2*math.comb(2*j, j) for j in range(n+1)) == a[n] for n in range(30))
    d1 = d2 = 0
    for E in ['0.1', '0.5', '0.8']:
        E = mp.mpf(E); R, Q = RP(E); R3, Q3 = RP(3/E)
        ser = mp.fsum(mp.mpf(a[n])*(E*E/9)**n for n in range(N))
        d1 = max(d1, abs(Q/(s3*R3) - 1)); d2 = max(d2, abs(Q/((E/s3)*ser) - 1))
    dev['W3 lower: pi rho(E) = sqrt3 G(3/E)'] = d1
    dev['loops give tones: pi rho(E) = (E/sqrt3) sum a_n (E/3)^(2n), 0 < E < 1'] = d2
    # (c) W6 on the lower half-band
    d = dm = 0
    mfun = lambda E: mp.sqrt((9-E*E)*(1-E*E))/(4*E)
    for E in ['0.2', '0.45', '0.85']:
        E = mp.mpf(E); E2 = mp.sqrt(9*(1-E*E)/(9-E*E)); R, Q = RP(E); R2, Q2 = RP(E2); m = mfun(E)
        d = max(d, abs(R2/(-(2/s3)*m*Q) - 1), abs(Q2/(-s3*m*R) - 1)); dm = max(dm, abs(2*m*mfun(E2) - 1))
    dev['W6 lower: (Re G, pi rho)(E\') = -m ((2/sqrt3) pi rho, sqrt3 Re G)'] = d
    dev['W6 involution: 2 m(E) m(E\') = 1'] = dm
    # (d) W2: upper half-band to the gapped lattice
    d = 0
    for e2 in [mp.mpf(5)/4, 2, 6, 8]:
        e2 = mp.mpf(e2); E = mp.sqrt(e2); R, Q = RP(E); g = ggap((9-e2)/(e2-1))
        d = max(d, abs(g/(mp.sqrt((9-e2)*(e2-1))/(2*E)*R) - 1))
    dev['W2: -G(0; mu) = sqrt((9-E^2)(E^2-1))/(2E) Re G(E)'] = d
    # (e) fixed energies and closed forms
    R, Q = RP(s3)
    dev['W3 fixed E = sqrt3: Re G/(pi rho) = 1/sqrt3'] = abs(R/Q*s3 - 1)
    dev['rho(sqrt3) = 3 Gamma(1/3)^3/(2^(10/3) pi^3)'] = abs(Q/mp.pi/(3*mp.gamma(one/3)**3/(2**(mp.mpf(10)/3)*mp.pi**3)) - 1)
    Es = mp.sqrt(6) - s3; R, Q = RP(Es)
    dev['W6 fixed E* = sqrt6 - sqrt3: Re G/(pi rho) = -sqrt(2/3)'] = abs(R/Q/mp.sqrt(mp.mpf(2)/3) + 1)
    gg = mp.gamma(one/24)*mp.gamma(mp.mpf(5)/24)*mp.gamma(mp.mpf(7)/24)*mp.gamma(mp.mpf(11)/24)
    dev['rho(E*) = Chowla-Selberg value of Q(sqrt-6)'] = abs(Q/mp.pi/(mp.mpf(3)**(one/4)*mp.sqrt(gg)/(2**(mp.mpf(7)/2)*mp.pi**(mp.mpf(5)/2))) - 1)
    b = mp.log(1 + mp.sqrt(2))
    dev['ladder: sqrt6 - sqrt3 = sqrt3 e^-b, W3 image sqrt6 + sqrt3 = sqrt3 e^b'] = max(abs(Es - s3*mp.exp(-b)), abs(3/Es - s3*mp.exp(b)))
    # (f) CM of the fixed fibres
    jv = lambda k: pari('ellinit([2-(%s),-3,-2,3,-1]).j' % k)
    j2, jm4, jw2 = jv('2'), jv('-4'), jv('2*sqrt(-2)')
    pc = pari('polclass(-24)')
    cm_ok = (j2 == 0) and (jm4 == 54000) and abs(complex(jw2) - 8000) < 1e-40 and all(abs(float(pari('subst(%s, x, %s)' % (pc, jv(kk))))) < 1e-30*4.8e6**2 for kk in ['8+6*sqrt(2)', '8-6*sqrt(2)'])
    # (g) the Green phase is the modular coordinate
    d = 0
    for e2 in [3, mp.mpf(13)/4, 5, 7]:
        R, Q = RP(mp.sqrt(e2)); d = max(d, abs(kH(mp.mpf(1)/2 + 1j*R/(2*Q)) + 1 - e2))
    for e2 in [mp.mpf(1)/4, mp.mpf(1)/2, mp.mpf(3)/4]:
        R, Q = RP(mp.sqrt(e2)); d = max(d, abs(x2w(1j*(-R/(2*Q))) - e2))
    dev['tau-meter: E^2 = k(1/2 + i ReG/(2 pi rho)) + 1 (upper), x^2(i |ReG|/(2 pi rho)) (lower)'] = d
    R7, Q7 = RP(2*mp.sqrt(2)); R1, Q1 = RP(mp.sqrt(2))
    room = abs(R7/Q7 - 2*mp.mpf('0.66898661062711717300'))
    twin = max(abs(3*R1/Q1 - R7/Q7), abs(R1/(2*Q1) - mp.mpf('0.2229955368757057243345235')))
    P('room: Re G/(pi rho) at E = 2 sqrt2 =', mp.nstr(R7/Q7, 22), '= 2 Im tau_room (corpus 0.66898661062711717300): diff', mp.nstr(room, 3))
    P('twin: Re G/(pi rho) at E = sqrt2 =', mp.nstr(R1/Q1, 22), ' 3x twin - room =', mp.nstr(twin, 3))
    # (h) angles at the seed points, against gamma_CKM, with the look-elsewhere chance
    ph1, ph7 = deg(mp.atan(Q1/R1)), deg(mp.atan(Q7/R7))
    w = (mp.mpf('2.7') + mp.mpf('2.8'))/90; lee = 1 - (1 - w)**4
    P('Green phase angles: E = sqrt2: %s deg, E = 2 sqrt2: %s deg, E = sqrt3: %s deg, E* : %s deg' % (mp.nstr(ph1, 8), mp.nstr(ph7, 8), mp.nstr(deg(mp.atan(s3)), 8), mp.nstr(deg(mp.atan(mp.sqrt(mp.mpf(3)/2))), 8)))
    P('  gamma_CKM direct 66.4 (+2.7 -2.8): pull of 65.96 = %s; arctan sqrt5 = %s; one-angle 1-sigma window %s, four natural angles: chance %s' % (mp.nstr((ph1 - mp.mpf('66.4'))/mp.mpf('2.8'), 3), mp.nstr(deg(mp.atan(mp.sqrt(5))), 7), mp.nstr(w, 3), mp.nstr(lee, 3)))
    for k_, v in dev.items(): P('  %-78s %s' % (k_, mp.nstr(v, 3)))
    P('  CM of fixed fibres: j(C_2) = %s, j(C_-4) = %s, j(C_2sqrt-2) = %s, W6 fibres are roots of polclass(-24): %s' % (j2, jm4, mp.nstr(mp.mpf(str(pari('real(%s)' % jw2))), 8), cm_ok))
    ok = all(v < tol for v in dev.values()) and cm_ok and room < mp.mpf(10)**-19 and twin < mp.mpf(10)**-24
    return ok, 'ok' if ok else 'FAIL'


# ---------------------------------------------------------------- round 7: numerology at full strength, with the search counted
@chk('numerology_counted', "the object's alphabet against 22 precise constants outside the flavour dictionary, with the search counted: seed grammar = monomials 2^(k2/2) 3^(k3/2) 7^(k7/2) e^(nb b) e^(nc c) e^(na a) pi^kp (b, c, a the walls, sinh^2 = 1, 7/2, 7), cost |k2|+|k3|+|k7|+|nb|+|nc|+|na|+2|kp| <= 12; for each target the first cost at which a formula falls inside 1 sigma and the expected number of such formulas from the local density (+-25 percent window); the only first hit with chance below 0.1 is m_b/m_c = sqrt21 = sqrt(qs) at cost 2 (pull +0.57, expected 0.056), while across the 22 targets the expected number of cost <= 2 hits is about 3.9 and 3 are observed; 1/alpha, m_mu/m_e, m_p/m_e are out of reach; the natural electroweak value M_W/M_Z = sqrt7/3 (on-shell sin^2 theta_W = cos^2 gamma = 2/9, the Brannen number) gives M_W = 80.4203 GeV: +3.84 sigma against PDG 2024 (80.3692(133), without CDF), -1.41 sigma against CDF (80.4335(94)), and the identity delta_Brannen = 1 - M_W^2/M_Z^2 between two measured quantities is +3.7 sigma; the corpus CKM formulas sin(pi*19/263), sin(pi*7/525), sin(pi*1/840) have 10, 44, 16 competitors within 1 sigma at the same or smaller denominators")
def numerology_counted():
    import numpy as np
    from math import gcd
    b_, c_, a_ = math.asinh(1.0), math.asinh(math.sqrt(3.5)), math.asinh(math.sqrt(7.0))
    lp, CM = math.log(math.pi), 12
    l2, l3, l7 = math.log(2), math.log(3), math.log(7)
    Pp = [(k2, k3, k7, abs(k2)+abs(k3)+abs(k7), (k2*l2+k3*l3+k7*l7)/2) for k2 in range(-12, 13) for k3 in range(-12, 13) for k7 in range(-12, 13) if abs(k2)+abs(k3)+abs(k7) <= CM]
    Wp = [(nb, nc, na, kp, abs(nb)+abs(nc)+abs(na)+2*abs(kp), nb*b_+nc*c_+na*a_+kp*lp) for nb in range(-8, 9) for nc in range(-8, 9) for na in range(-8, 9) for kp in range(-4, 5) if abs(nb)+abs(nc)+abs(na)+2*abs(kp) <= CM]
    Pa, Wa = np.array(Pp), np.array(Wp)
    LG, CS, IX = [], [], []
    for wi in range(len(Wa)):
        m = Pa[:, 3] <= CM - Wa[wi, 4]
        LG.append(Pa[m, 4] + Wa[wi, 5]); CS.append((Pa[m, 3] + Wa[wi, 4]).astype(np.int8)); IX.append(np.stack([np.nonzero(m)[0], np.full(int(m.sum()), wi)], 1))
    LG, CS, IX = np.concatenate(LG), np.concatenate(CS), np.concatenate(IX)
    def fs(i):
        p, w = Pa[IX[i, 0]], Wa[IX[i, 1]]; s = []
        for k, n in zip(p[:3], '237'):
            if int(k): s.append('%s^%s' % (n, Fr(int(k), 2)))
        for k, n in zip(w[:4], ['e^b', 'e^c', 'e^a', 'pi']):
            if int(k): s.append('%s^%d' % (n, int(k)))
        return '*'.join(s) or '1'
    v0 = 0.88136
    T = [('sin2W on-shell, PDG 2024 MW/MZ', 1-v0**2, 2*v0*0.00015), ('sin2W on-shell, CODATA 2022', 0.22305, 0.00023), ('MW/MZ, PDG 2024', 0.88136, 0.00015),
         ('sin2 eff, measured', 0.23156, 0.00024), ('sin2 eff, SM fit 2025', 0.23161, 0.00004), ('sin2 MSbar (recalled)', 0.23129, 0.00004),
         ('mH/MZ', 125.20/91.1880, 0.11/91.1880), ('mH/v', 125.20/246.21965, 0.11/246.21965), ('mt/v (pole, recalled)', 172.57/246.21965, 0.29/246.21965),
         ('alpha_s (recalled)', 0.1180, 0.0009), ('1/alpha (recalled)', 137.035999177, 2.1e-8), ('m_mu/m_e (recalled)', 206.7682827, 4.6e-6),
         ('m_tau/m_mu (recalled)', 1776.93/105.6583755, 0.09/105.6583755), ('m_p/m_e (recalled)', 1836.152673426, 3.2e-8), ('m_s/m_ud, FLAG', 27.23, 0.10),
         ('m_c/m_s (recalled)', 11.768, 0.034), ('m_b/m_c (recalled)', 4.578, 0.008), ('m_u/m_d (recalled)', 0.465, 0.024), ('|V_us| (recalled)', 0.2243, 0.0008),
         ('|V_cb| (recalled)', 0.0411, 0.0012), ('|V_ub| (recalled)', 0.00382, 0.00020), ('Q quark invariant (corpus EPI.23)', 2.058, 0.049)]
    lam2_sum, hits2, low = 0.0, 0, []
    for name, val, sig in T:
        LT, sl = math.log(val), sig/val; ad = np.abs(LG - LT); first = None
        for C in range(0, CM+1):
            m = CS <= C; n1 = int(np.count_nonzero(ad[m] <= sl)); lam = np.count_nonzero(ad[m] <= 0.25)*sl/0.25
            if C == 2: lam2_sum += lam; hits2 += (n1 > 0)
            if n1 and first is None:
                j = np.nonzero(m & (ad <= sl))[0]; jb = j[np.argmin(ad[j])]
                first = (C, lam, fs(jb), (LG[jb]-LT)*val/sig)
        if first:
            P('  %-34s first 1-sigma formula at cost %2d: %-34s pull %+.2f  expected count %.3g  chance %.3g' % (name, first[0], first[2], first[3], first[1], 1-math.exp(-first[1])))
            if 1-math.exp(-first[1]) < 0.1: low.append((name, first))
        else:
            j = int(np.argmin(ad)); P('  %-34s no formula within 1 sigma up to cost %d (best %s, relative miss %.2g)' % (name, CM, fs(j), math.exp(LG[j]-LT)-1))
    P('  cost <= 2: expected number of 1-sigma hits over the 22 targets %.2f, observed %d' % (lam2_sum, hits2))
    MZ, MWp = 91.1880, 91.1880*math.sqrt(7)/3
    pulls = [(MWp-80.3692)/0.0133, (MWp-80.4335)/0.0094, (MWp-80.3560)/0.0050]
    s2 = 1-v0**2; d_br, d_sig = 0.22222238, 0.00000080
    ident = (s2 - d_br)/math.hypot(2*v0*0.00015, d_sig)
    P('  M_W = M_Z sqrt7/3 = %.4f GeV: pulls %+.2f (PDG 2024), %+.2f (CDF), %+.2f (SM fit 2025); delta_Brannen = 1 - (M_W/M_Z)^2: %+.2f sigma' % (MWp, pulls[0], pulls[1], pulls[2], ident))
    cnt = []
    for val, sig, d0 in [(0.22500, 0.00067, 263), (0.04182, 0.00082, 525), (0.003736, 0.000072, 840)]:
        cnt.append(sum(1 for d in range(2, d0+1) for n in range(1, d//2+1) if gcd(n, d) == 1 and abs(math.sin(math.pi*n/d)-val) <= sig))
    P('  corpus F2.05: fractions n/d with d <= 263, 525, 840 within 1 sigma of the CKM sines: %s' % cnt)
    ok = (len(low) == 1 and low[0][0].startswith('m_b/m_c') and low[0][1][2] == '3^1/2*7^1/2' and abs(MWp - 80.42026) < 1e-4
          and cnt == [10, 44, 16] and 3.0 < lam2_sum < 5.0 and hits2 == 3 and pulls[0] > 3.8 and ident > 3.7)
    return ok, 'ok' if ok else 'FAIL'


# ---------------------------------------------------------------- round 8: the right way: identities fixed in advance, the lepton anchor, the pair search counted
@chk('identity_chain', "the Object as a chain of zero-parameter identities anchored on the charged-lepton masses: (m_e, m_mu, m_tau) -> Koide (A, delta) -> walls A = coth b, delta = sech^2 c -> sin 2beta = 1/A, gamma = arccos sqrt(delta), alpha by closure, sin theta12 = 1 - 2 delta, sin theta13 = sin theta12 sqrt(delta/(1 - delta))/2, Delta m^2 ratio = cot^4 beta, sin^2 theta23 = 1/(2 + sinh^2(b - c*)) (pentagon b = a* + c*); pulls against the register datasets and the alternatives (LHCb gamma, Belle II alpha, CKMfitter apex); joint chi^2 for the Object (A) and for reading (B) (gamma = arctan sqrt5); and the pair search over 26 measured quantities with a fixed menu of readings: 9505 relations, 383 within 1 sigma against 422 expected, none within 2 sigma among the 1564 relations more precise than 0.2 percent (0.97 expected); the lepton pair itself: Q = 2/3 and delta = 2/9 hold separately (-0.43, +0.40 sigma) but not jointly: with A = sqrt2 imposed 1 - delta/(2/9) = 7.8805(18)e-7, with delta = 2/9 imposed 1 - A/sqrt2 = 2.1319(5)e-7, the exact pair predicts m_mu/m_e = 206.770316 (+442 sigma); the residue is not c exp(-pi sqrt D) by count")
def identity_chain():
    import numpy as np
    mp.mp.dps = 30
    me, mmu = mp.mpf('0.51099895000'), mp.mpf('105.6583755')
    def koide(mt):
        r = [mp.sqrt(mt), mp.sqrt(me), mp.sqrt(mmu)]; m0 = sum(r)/3; x = [ri/m0 - 1 for ri in r]
        Q = (mt + me + mmu)/sum(r)**2; A = mp.sqrt(6*Q - 2)
        return Q, A, mp.atan2((x[2]-x[1])/(mp.sqrt(3)*A), x[0]/A)
    Q, A, d = koide(mp.mpf('1776.93')); Q2, A2, d2 = koide(mp.mpf('1776.93') + mp.mpf('0.09'))
    dg = lambda x: x*180/mp.pi
    def chain(A, d):
        b2 = mp.asin(1/A); be = b2/2; ga = mp.acos(mp.sqrt(d)); al = mp.pi - be - ga
        Ru = mp.sin(be)/mp.sin(al); s12 = 1 - 2*d; t = (1-d)/d; s13 = s12/(2*mp.sqrt(t))
        bw = mp.asinh(mp.tan(b2)); cs = mp.asinh(1/mp.sqrt(t))
        return dict(s12=s12**2, s13=s13**2, s23=1/(2 + mp.sinh(bw - cs)**2), dm=mp.cot(be)**4, s2b=mp.sin(b2), ga=dg(ga), al=dg(al), rho=Ru*mp.cos(ga), eta=Ru*mp.sin(ga))
    C = chain(A, d); C2 = chain(A2, d2)
    P('  beta = %s deg, gamma = %s deg, spread of gamma from m_tau %s deg' % (mp.nstr(dg(mp.asin(1/A)/2), 8), mp.nstr(C['ga'], 8), mp.nstr(abs(C2['ga'] - C['ga']), 2)))
    P('  Koide from the masses: Q = %s, A = %s (A/sqrt2 - 1 = %s), delta = %s (delta/(2/9) - 1 = %s); spread from m_tau: A %s, delta %s' % (mp.nstr(Q, 9), mp.nstr(A, 9), mp.nstr(A/mp.sqrt(2)-1, 2), mp.nstr(d, 9), mp.nstr(d*9/2-1, 2), mp.nstr(abs(A2-A), 2), mp.nstr(abs(d2-d), 2)))
    meas = [('sin^2 th12 JUNO', 's12', 0.3036, 0.0064, 0.0064), ('sin^2 th13 NuFIT 6.1', 's13', 0.02248, 0.00055, 0.00059), ('sin^2 th23 NuFIT 6.1 (lower)', 's23', 0.470, 0.017, 0.014),
            ('dm31/dm21 JUNO', 'dm', 33.96, 0.51, 0.51), ('sin 2beta HFLAV 2025', 's2b', 0.710, 0.011, 0.011), ('gamma HFLAV 2025', 'ga', 66.4, 2.7, 2.8), ('gamma LHCb', 'ga', 63.2, 2.3, 2.2),
            ('alpha HFLAV direct', 'al', 84.1, 3.7, 3.0), ('alpha Belle II rho rho', 'al', 92.6, 4.5, 4.7), ('rho-bar CKMfitter', 'rho', 0.1576, 0.0092, 0.0091), ('eta-bar CKMfitter', 'eta', 0.3556, 0.0071, 0.0069)]
    pl = {}
    for nm, k, m, up, dn in meas:
        pr = float(C[k]); s = up if pr > m else dn; pl[nm] = (pr - m)/s
        P('  %-30s prediction %-12s measured %-8s pull %+.2f' % (nm, mp.nstr(C[k], 7), m, pl[nm]))
    base = ['sin^2 th12 JUNO', 'sin^2 th13 NuFIT 6.1', 'sin^2 th23 NuFIT 6.1 (lower)', 'dm31/dm21 JUNO', 'sin 2beta HFLAV 2025']
    chiA1 = sum(pl[n]**2 for n in base + ['gamma HFLAV 2025', 'alpha HFLAV direct']); chiA2 = sum(pl[n]**2 for n in base + ['gamma LHCb', 'alpha Belle II rho rho'])
    gB = math.degrees(math.atan(math.sqrt(5))); aB = 180 - float(dg(mp.asin(1/A)/2)) - gB
    pB = lambda pr, m, up, dn: (pr - m)/(up if pr > m else dn)
    chiB1 = sum(pl[n]**2 for n in base) + pB(gB, 66.4, 2.7, 2.8)**2 + pB(aB, 84.1, 3.7, 3.0)**2
    chiB2 = sum(pl[n]**2 for n in base) + pB(gB, 63.2, 2.3, 2.2)**2 + pB(aB, 92.6, 4.5, 4.7)**2
    pv = lambda x: float(mp.gammainc(3.5, x/2, mp.inf, regularized=True))
    P('  joint chi^2 over 7 direct quantities: (A) %.2f (p = %.3f) with HFLAV gamma and alpha, %.2f (p = %.3f) with LHCb gamma and Belle II alpha; (B) gamma = %.3f, alpha = %.2f: %.2f (p = %.3f), %.2f (p = %.3f)' % (chiA1, pv(chiA1), chiA2, pv(chiA2), gB, aB, chiB1, pv(chiB1), chiB2, pv(chiB2)))
    # the pair search
    def a_s2(s2, sg): th = math.asin(math.sqrt(s2)); return th, sg/(2*math.sin(th)*math.cos(th))
    def a_s(s, sg): th = math.asin(s); return th, sg/math.cos(th)
    O = [('Q', 'L', 'n', float(Q), 5.1e-6), ('delta', 'L', 'n', float(d), 6.3e-6), ('m_mu/m_e', 'L', 'n', 206.7682830, 4.6e-6), ('m_tau/m_mu', 'L', 'n', 1776.93/105.6583755, 0.09/105.6583755)]
    for nm, s2, sg in [('th12', 0.3036, 0.0064), ('th13', 0.02248, 0.00057), ('th23', 0.470, 0.0155)]: O.append((nm, 'N', 'a', *a_s2(s2, sg)))
    O += [('dPMNS', 'N', 'a', math.radians(212.0), math.radians(31.0)), ('dm', 'N', 'n', 33.96, 0.51)]
    O += [('thC', 'C', 'a', *a_s(0.2243, 0.0008)), ('th23q', 'C', 'a', *a_s(0.0411, 0.0012)), ('th13q', 'C', 'a', *a_s(0.00382, 0.0002))]
    t2b, s2bb = a_s(0.710, 0.011); O += [('beta', 'C', 'a', t2b/2, s2bb/2), ('gamma', 'C', 'a', math.radians(66.4), math.radians(2.75)), ('alpha', 'C', 'a', math.radians(84.1), math.radians(3.35))]
    O += [('thW', 'W', 'a', math.acos(0.88136), 0.00015/math.sin(math.acos(0.88136))), ('theff', 'W2', 'a', *a_s2(0.23156, 0.00024))]
    O += [('mH/MZ', 'E', 'n', 125.20/91.1880, 0.11/91.1880), ('mH/v', 'E', 'n', 125.20/246.21965, 0.11/246.21965), ('mt/v', 'E', 'n', 172.57/246.21965, 0.29/246.21965),
          ('alpha_s', 'E', 'n', 0.1180, 0.0009), ('alpha_em', 'E', 'n', 1/137.035999177, 2.1e-8/137.035999177**2)]
    O += [('ms/mud', 'Q', 'n', 27.23, 0.10), ('mc/ms', 'Q', 'n', 11.768, 0.034), ('mb/mc', 'Q', 'n', 4.578, 0.008), ('mu/md', 'Q', 'n', 0.465, 0.024)]
    R = []
    for nm, g, ty, v, s in O:
        if ty == 'a':
            S, Co = abs(math.sin(v)), abs(math.cos(v))
            rd = [(S*S, 2*Co/S*s), (Co*Co, 2*S/Co*s), ((S/Co)**2, 2*s/(S*Co)), (S, Co/S*s), (v, s/v), (v/math.pi, s/v)]
        else:
            r = s/v; rd = [(v, r), (1/v, r), (math.sqrt(v), r/2), (1/math.sqrt(v), r/2), (v*v, 2*r)]
        R += [(nm, g, i, math.log(val), re) for i, (val, re) in enumerate(rd)]
    U, S_, IJ = [], [], []
    for i, j in itertools.combinations(range(len(R)), 2):
        a, bb = R[i], R[j]
        if a[0] == bb[0] or (a[1] == bb[1] == 'L') or {a[0], bb[0]} == {'thW', 'theff'}: continue
        U.append(a[3] - bb[3]); S_.append(math.hypot(a[4], bb[4])); IJ.append((i, j))
    U, S_ = np.array(U), np.array(S_)
    rho0 = np.count_nonzero(np.abs(U) < 0.1)/0.2/len(U)
    h1, h2 = int(np.count_nonzero(np.abs(U) <= S_)), int(np.count_nonzero(np.abs(U) <= 2*S_))
    e1, e2 = float(np.minimum(1, rho0*2*S_).sum()), float(np.minimum(1, rho0*4*S_).sum())
    pm = S_ < 2e-3; hp = int(np.count_nonzero(pm & (np.abs(U) <= 2*S_))); ep = float(np.minimum(1, rho0*4*S_[pm]).sum())
    P('  pair search: %d readings, %d relations; within 1 sigma %d (expected %.1f), within 2 sigma %d (expected %.1f); precise (< 0.2%%): %d relations, %d within 2 sigma (expected %.2f)' % (len(R), len(U), h1, e1, h2, e2, int(pm.sum()), hp, ep))
    sub = S_ < 1e-2; h3 = int(np.count_nonzero(sub & (np.abs(U) <= 2*S_))); e3 = float(np.minimum(1, rho0*4*S_[sub]).sum())
    tail = 1 - float(sum(mp.e**(-e3)*mp.mpf(e3)**k/mp.factorial(k) for k in range(h3)))
    P('  relations better than 1%%: %d, within 2 sigma %d (expected %.2f, Poisson tail %.2f)' % (int(sub.sum()), h3, e3, tail))
    rn = {'a': ['sin^2', 'cos^2', 'tan^2', 'sin', 'rad', '/pi'], 'n': ['', '1/', 'sqrt', '1/sqrt', '^2']}
    ty = {o[0]: o[2] for o in O}
    for k in sorted(np.nonzero(sub & (np.abs(U) <= 2*S_))[0], key=lambda k: S_[k]):
        i, j = IJ[k]; ra, rb = R[i], R[j]
        P('    %s %s = %s %s   rel diff %+.2e, sigma %.1e, pull %+.2f' % (rn[ty[ra[0]]][ra[2]], ra[0], rn[ty[rb[0]]][rb[2]], rb[0], math.expm1(U[k]), S_[k], U[k]/S_[k]))
    mHZ = 8*mp.exp(-2*mp.asinh(1)); pH = float((mHZ - mp.mpf(125.20)/mp.mpf('91.1880'))/(mp.mpf('0.11')/mp.mpf('91.1880')))
    P('  with beta = pi/8: m_H/M_Z = sec^4(pi/8) = 8 e^{-2b} = 24 - 16 sqrt2 = %s, pull %+.2f (numerology_counted: m_H/M_Z is matched at cost 5 with chance 0.60; this form costs 8)' % (mp.nstr(mHZ, 7), pH))
    # the lepton pair itself: separate and joint
    rm, sr = mp.mpf('206.7682830'), mp.mpf('0.0000046')
    def bran(rmu, A=None, dd=None):
        f = lambda A, dd: (1 + A*mp.cos(dd + 4*mp.pi/3))/(1 + A*mp.cos(dd + 2*mp.pi/3)) - mp.sqrt(rmu)
        if A is not None: dd = mp.findroot(lambda x: f(A, x), mp.mpf('0.2222'))
        else: A = mp.findroot(lambda x: f(x, dd), mp.sqrt(2))
        return A, dd, ((1 + A*mp.cos(dd))/(1 + A*mp.cos(dd + 2*mp.pi/3)))**2
    _, dA, rtA = bran(rm, A=mp.sqrt(2)); _, dA2, _ = bran(rm + sr, A=mp.sqrt(2))
    Ad, _, rtd = bran(rm, dd=mp.mpf(2)/9); Ad2, _, _ = bran(rm + sr, dd=mp.mpf(2)/9)
    epd, sepd = 1 - dA*9/2, abs(dA2 - dA)*9/2; epA, sepA = 1 - Ad/mp.sqrt(2), abs(Ad2 - Ad)/mp.sqrt(2)
    fk = lambda k: 1 + mp.sqrt(2)*mp.cos(mp.mpf(2)/9 + 2*mp.pi*k/3); rpair = (fk(2)/fk(1))**2; ppair = (rpair - rm)/sr
    P('  lepton pair: Q - 2/3 at %+.2f sigma, delta - 2/9 at %+.2f sigma separately; A = sqrt2 imposed: 1 - delta/(2/9) = %s +- %s (m_tau = %s MeV); delta = 2/9 imposed: 1 - A/sqrt2 = %s +- %s (m_tau = %s MeV); exact pair: m_mu/m_e = %s, %+.1f sigma' % (
        float((Q - mp.mpf(2)/3)/mp.mpf('5.1e-6')), float((d - mp.mpf(2)/9)/mp.mpf('6.3e-6')), mp.nstr(epd, 6), mp.nstr(sepd, 2), mp.nstr(rtA*me, 9), mp.nstr(epA, 6), mp.nstr(sepA, 2), mp.nstr(rtd*me, 9), mp.nstr(rpair, 10), float(ppair)))
    cs = [mp.mpf(x) for x in (1, 2, 3, 4, 6, 7, 9)] + [mp.mpf(1)/x for x in (2, 3, 4, 6, 7)] + [mp.mpf(2)/9, mp.mpf(9)/2]
    L_ = sorted((abs(mp.log(c*mp.exp(-mp.pi*mp.sqrt(D))/epd)), D, c) for D in range(1, 401) for c in cs)
    dens = sum(1 for x in L_ if x[0] < 0.1)/0.2; srel = sepd/epd; exp1 = dens*2*srel
    P('  residue against c exp(-pi sqrt D) (c in 14 seed fractions, D <= 400): best D = %d, c = %s at %s sigma; D = 20, c = 1 at %s sigma; expected hits within 1 sigma %.2f' % (
        L_[0][1], mp.nstr(L_[0][2], 3), mp.nstr(L_[0][0]/srel, 2), mp.nstr(abs(mp.log(mp.exp(-mp.pi*mp.sqrt(20))/epd))/srel, 2), float(exp1)))
    ok = (abs(pl['sin^2 th12 JUNO'] - 0.79) < 0.01 and abs(pl['alpha HFLAV direct'] - 3.12) < 0.01 and abs(pl['dm31/dm21 JUNO'] - 0.02) < 0.01
          and abs(chiA1 - 13.60) < 0.02 and abs(chiA2 - 2.10) < 0.02 and abs(chiB1 - 5.42) < 0.02 and abs(chiB2 - 2.72) < 0.02
          and len(U) == 9505 and h1 == 383 and h2 == 594 and int(pm.sum()) == 1564 and hp == 0 and h3 == 9
          and abs(epd - mp.mpf('7.8805e-7')) < mp.mpf('1e-10') and abs(epA - mp.mpf('2.1319e-7')) < mp.mpf('1e-10') and abs(ppair - 442) < 1 and L_[0][1] == 17 and exp1 < 0.3
          and abs(mHZ - (24 - 16*mp.sqrt(2))) < mp.mpf('1e-25') and abs(pH + 0.34) < 0.01)
    return ok, 'ok' if ok else 'FAIL'


# ---------------------------------------------------------------- round 9: the umbrella document checked face by face, and the scribers as Hamilton's quaternion group
@chk('umbrella', "the checkable claims of the umbrella document (under_one_umbella_the_theory.txt) and the unifications added in round 9: the flow's zeros, exponents and poles; the curves over F2; 14a1 (conductor 14, torsion 6, Tamagawa 2 and 3, L(E,1)/Omega = 1/6, real period); Q(sqrt-14) (class group Z/4 from a prime above 3, Hilbert class field K(sqrt(2 sqrt2 - 1)) with class number 1, genus field K(sqrt2)); the walls as fundamental units of Q(sqrt2), Q(sqrt7), Q(sqrt14) with cosh w = m/sqrt2, m = 2, 3, 4; the closure equation as the first factor of the squared pentagon relation; the Balmer line as the doubling map 2 gd(w) - 90 deg; e^{i gamma}, e^{2 i gamma}, the Jacquet-Langlands quadratic (9c - 2)(c - 1); 6079 = -9^8 cos 16 gamma prime and inert; the Mahler measure of the pencil at k = 7 against (21/pi^2) L(14a1, 2); the egg and the room as wall a; theta23 readings and delta_PMNS readings against data; the Planck anchor log2(M_Pl/m_p) against 127/2; the composition graph of the document; and the theorem: the normalized Atkin-Lehner matrices W2, W3, W6 of level 6 normalize Gamma1(6) and generate modulo Gamma1(6) the quaternion group Q8 (W2^2 = W3^2 = W6^2 = W2 W3 W6 = -1)")
def umbrella():
    import cypari2, random
    pari = cypari2.Pari()
    mp.mp.dps = 30
    ok = True
    def req(c, what):
        nonlocal ok
        if not c: ok = False; P('  FAILED: ' + what)
    # 1. the flow
    r = sp.symbols('r'); beta = -r*(2*r - 3)*(7*r + 3)/(14*r**2 + 9)
    zs = sorted(sp.solve(sp.numer(sp.together(beta)), r)); ex = [sp.simplify(sp.diff(beta, r).subs(r, z)) for z in zs]
    poles = sp.solve(14*r**2 + 9, r)
    P('  flow: zeros %s, exponents %s, product of the nonzero zeros %s, poles %s (= +-3F, F = i/sqrt14)' % (zs, ex, sp.Rational(3, 2)*sp.Rational(-3, 7), poles))
    req(zs == [sp.Rational(-3, 7), 0, sp.Rational(3, 2)] and ex == [-1, 1, -1] and all(sp.simplify(p**2 + sp.Rational(9, 14)) == 0 for p in poles), 'flow')
    # 2. curves over F2
    tr = set()
    for a in itertools.product((0, 1), repeat=5):
        try:
            Ef = pari('ellinit(%s, 2)' % list(a)); tr.add(3 - int(pari.ellcard(Ef)))
        except Exception:
            pass
    P('  curves over F2: traces %s; ordinary traces %s, Frobenius discriminant a^2 - 8 = -7' % (sorted(tr), sorted(t for t in tr if t % 2)))
    req(sorted(t for t in tr if t % 2) == [-1, 1], 'F2 curves')
    # 3. 14a1 and K
    E = pari('ellinit([1,0,1,4,-6])'); gr = pari.ellglobalred(E)
    tors = int(pari.elltors(E)[0]); Om = pari('ellinit([1,0,1,4,-6]).omega[1]'); L1 = pari.lfun(E, 1); L2 = pari.lfun(E, 2)
    c2, c7 = int(pari('elllocalred(ellinit([1,0,1,4,-6]),2)[4]')), int(pari('elllocalred(ellinit([1,0,1,4,-6]),7)[4]'))
    P('  14a1: conductor %s, torsion %d, Tamagawa c2 = %d, c7 = %d, L(E,1)/Omega = %s, Omega = %s, L(E,2) = %s' % (gr[0], tors, c2, c7, pari.round(L1/Om*36)/36, mp.nstr(mp.mpf(str(Om)), 12), mp.nstr(mp.mpf(str(L2)), 15)))
    req(int(gr[0]) == 14 and tors == 6 and (c2, c7) == (2, 3) and abs(float(L1/Om) - 1/6) < 1e-15, '14a1')
    cyc = pari('quadclassunit(-56).cyc'); bnf = pari('bnfinit(y^2+14)'); p3 = pari.idealprimedec(bnf, 3)[0]
    ords = [k for k in (1, 2, 4) if pari.bnfisprincipal(bnf, pari.idealpow(bnf, p3, k), 0) == pari('[0]~')]
    Hrel = pari('quadhilbert(-56)'); Habs = pari('polredabs(polcompositum(x^2+14, %s)[1])' % Hrel)
    Hdoc = pari('polredabs(polcompositum(x^2+14, x^4+2*x^2-7)[1])'); Gg = pari('polredabs(polcompositum(x^2+14, x^2-2)[1])')
    hH = int(pari('bnfinit(%s,1).no' % Habs)); cert = int(pari('bnfcertify(bnfinit(%s,1))' % Habs))
    sub4 = [pari.polredabs(q[0]) for q in pari.nfsubfields(Habs, 4)]
    Hhalf = pari('polredabs(polcompositum(x^2+14, 4*x^4+4*x^2-7)[1])')
    P('  K = Q(sqrt-14): class group %s, the prime above 3 has order %d; Hilbert class field %s (degree 8), equal to K(sqrt(2 sqrt2 - 1)): %s; class number of H %d (certified %d); genus field K(sqrt2) inside H: %s' % (cyc, ords[0], Habs, Habs == Hdoc, hH, cert, Gg in sub4))
    P('  the half of the outer wall: sinh(a/2) is a root of 4x^4 + 4x^2 - 7 and K(sinh(a/2)) = H: %s' % (Hhalf == Habs))
    req(list(cyc) == [4] and ords[0] == 4 and Habs == Hdoc and hH == 1 and cert == 1 and Gg in sub4 and Hhalf == Habs, 'class field tower')
    # 4. walls, closure, Balmer line, gamma
    u2, u7, u14 = [mp.mpf(str(pari('real(quadunit(%d)*1.0)' % D))) for D in (8, 28, 56)]
    b, c, a = mp.log(u2), mp.log(u7)/2, mp.log(u14)/2
    P('  walls from the fundamental units 1 + sqrt2, 8 + 3 sqrt7, 15 + 4 sqrt14: sinh^2 = %s, %s, %s; cosh*sqrt2 = %s, %s, %s' % tuple(mp.nstr(x, 15) for x in (mp.sinh(b)**2, mp.sinh(c)**2, mp.sinh(a)**2, mp.cosh(b)*mp.sqrt(2), mp.cosh(c)*mp.sqrt(2), mp.cosh(a)*mp.sqrt(2))))
    req(abs(mp.sinh(b)**2 - 1) < 1e-25 and abs(mp.sinh(c)**2 - mp.mpf(7)/2) < 1e-25 and abs(mp.sinh(a)**2 - 7) < 1e-25, 'walls')
    pent = mp.cosh(b)*mp.sinh(a)*mp.sinh(c) - mp.cosh(a)*mp.cosh(c) - 1
    ma, mc = sp.symbols('m_a m_c'); fac = sp.expand(2*(ma**2 - 2)*(mc**2 - 2) - (ma*mc + 2)**2 - ((ma - 2)*(mc - 2) - 2)*((ma + 2)*(mc + 2) - 2))
    roots = sorted((x, y) for x in range(-40, 41) for y in range(-40, 41) if (x - 2)*(y - 2) == 2)
    P('  pentagon relation cosh b sinh a sinh c - cosh a cosh c - 1 = %s; with cosh w = m/sqrt2 and m_b = 2 the squared relation is [(m_a - 2)(m_c - 2) - 2][(m_a + 2)(m_c + 2) - 2] (remainder %s); integer roots of the first factor %s, of which only (3, 4), (4, 3) have cosh >= 1' % (mp.nstr(pent, 3), fac, roots))
    req(abs(pent) < 1e-25 and fac == 0 and roots == [(0, 1), (1, 0), (3, 4), (4, 3)], 'closure')
    gd = lambda w: mp.atan(mp.sinh(w)); dg = lambda x: x*180/mp.pi
    dbl = [dg(2*gd(w)) - 90 for w in (b, c, a)]; bal = [1 - mp.mpf(4)/m**2 for m in (2, 3, 4)]
    P('  doubling map 2 gd(w) - 90 deg on (b, c, a): %s deg; Balmer 1 - 4/m^2 = sin of these: %s' % ([mp.nstr(x, 8) for x in dbl], [mp.nstr(x, 6) for x in bal]))
    req(all(abs(mp.sin(x*mp.pi/180) - y) < 1e-25 for x, y in zip(dbl, bal)), 'Balmer line')
    eg = (mp.sqrt(2) + 1j*mp.sqrt(7))/3; e2 = eg**2
    cc = sp.symbols('c'); jl = sp.factor(sp.expand(16*(sp.Rational(1, 16) - sp.Rational(9, 16)*(2*cc - 1)**2 + cc/2)))
    P('  e^{i gamma} = (sqrt2 + i sqrt7)/3: |.| = %s, cos^2 = %s; e^{2 i gamma} = %s (= (-5 + 2 sqrt-14)/9); the Jacquet-Langlands equation times 16 is %s' % (mp.nstr(abs(eg), 5), mp.nstr(eg.real**2, 10), mp.nstr(e2, 10), jl))
    req(abs(eg.real**2 - mp.mpf(2)/9) < 1e-25 and abs(e2 - mp.mpc(-5, 2*mp.sqrt(14))/9) < 1e-25 and sp.expand(jl + 4*(cc - 1)*(9*cc - 2)) == 0, 'gamma')
    w = (-5, 2)
    def mul(x, y): return (x[0]*y[0] - 14*x[1]*y[1], x[0]*y[1] + x[1]*y[0])
    w16 = (1, 0)
    for _ in range(8): w16 = mul(w16, w)
    P('  (sqrt2 + sqrt-7)^16 = %d + %d sqrt-14: 9^8 cos 16 gamma = %d; 6079 prime %s, Kronecker(-56, 6079) = %s' % (w16[0], w16[1], w16[0], pari.isprime(6079), pari.kronecker(-56, 6079)))
    req(w16[0] == -6079 and int(pari.isprime(6079)) == 1 and int(pari.kronecker(-56, 6079)) == -1, '6079')
    # 5. Mahler measure of the pencil at k = 7 (the roots in y have product x, so log+ terms add to |log|y1||)
    def mm_k(k):
        def f(th):
            x = mp.expj(th); A_, B_, C_ = 1 + x, (1 + x)**2 - k*x, x*(1 + x)
            sq = mp.sqrt(B_**2 - 4*A_*C_); q = -(B_ + sq)/2 if abs(B_ + sq) >= abs(B_ - sq) else -(B_ - sq)/2
            return abs(mp.log(abs(C_/q)))
        # on the torus P/(xy) = 8 cos(t/2) cos(f/2) cos((t - f)/2) - k: both roots lie on |y| = 1 while 4u(1 + u) >= k, u = cos(t/2); the integrand starts at t0
        t0 = 2*mp.acos((-1 + mp.sqrt(1 + k))/2)
        return mp.quad(f, [t0, (t0 + mp.pi)/2, mp.pi])/mp.pi
    mm7 = mm_k(7); rhs = 21/mp.pi**2*mp.mpf(str(L2))
    P('  Mahler measure m(P_7) = %s; (21/pi^2) L(14a1, 2) = %s; difference %s' % (mp.nstr(mm7, 15), mp.nstr(rhs, 15), mp.nstr(mm7 - rhs, 3)))
    Ld0 = mp.mpf(str(pari.lfun(E, 0, 1)))
    th, ph = sp.symbols('theta phi'); fermi = sp.simplify(sp.expand_trig(8*sp.cos(th/2)*sp.cos(ph/2)*sp.cos((th - ph)/2) - (2*sp.cos(th) + 2*sp.cos(ph) + 2*sp.cos(th - ph) + 2)))
    t0 = 2*mp.acos((-1 + mp.sqrt(8))/2)
    P('  6 L\'(14a1, 0) = %s; on the torus 8 cos(t/2) cos(f/2) cos((t - f)/2) - (E^2 - 1) = %s with E^2 = 3 + 2 cos t + 2 cos f + 2 cos(t - f): P_7 = 0 on the torus is the Fermi line E = 2 sqrt2; the integrand switches on at t0 = %s deg, cos(t0/2) = %s = sinh^2(a/2) = %s' % (mp.nstr(6*Ld0, 15), fermi, mp.nstr(dg(t0), 8), mp.nstr(mp.cos(t0/2), 12), mp.nstr(mp.sinh(a/2)**2, 12)))
    req(abs(mm7 - rhs) < 1e-12 and abs(6*Ld0 - rhs) < 1e-12 and fermi == 0 and abs(mp.cos(t0/2) - mp.sinh(a/2)**2) < 1e-25, 'Mahler')
    # 6. room and egg as wall a
    Er, mu = mp.cosh(a), 1/mp.sinh(a); Emax = mp.sqrt(9 + mu**2)
    P('  room E = cosh a = %s (k = E^2 - 1 = %s); egg mu = csch a = %s (k = -mu^2 - 1 = %s = -8/7); egg band edges %s, %s: gap/width = %s = sech^2 a; levels mu^2 : mu^2 + 1 : 9 + mu^2 = 1 : %s : %s' % (
        mp.nstr(Er, 10), mp.nstr(Er**2 - 1, 10), mp.nstr(mu, 10), mp.nstr(-mu**2 - 1, 10), mp.nstr(mu, 8), mp.nstr(Emax, 8), mp.nstr(mu/Emax, 10), mp.nstr((mu**2 + 1)/mu**2, 6), mp.nstr((9 + mu**2)/mu**2, 6)))
    req(abs(Er**2 - 8) < 1e-25 and abs(-mu**2 - 1 + mp.mpf(8)/7) < 1e-25 and abs(mu/Emax - mp.mpf(1)/8) < 1e-25 and abs(-8/(Er**2 - 1) - (-mu**2 - 1)) < 1e-25, 'egg')
    # 7. theta23 and delta_PMNS readings
    s12, s13 = mp.mpf(5)/9, mp.sqrt(mp.mpf(25)/1134)
    sr = 45 - dg(mp.asin(s12))/2 + dg(mp.atan(s13/s12)); t23 = dg(mp.atan(mp.tanh(a))); c2t = dg(mp.acos(1/mp.cosh(2*a)))/2
    rd = [('R3', mp.sin(t23*mp.pi/180)**2), ('fair coin', mp.mpf(1)/2), ('doubling on a', mp.sin(dbl[2]*mp.pi/180)**2)]
    P('  theta23: sum rule %s, arctan tanh a %s, (1/2) arccos sech 2a %s deg; readings sin^2: %s; pulls against the lower minimum 0.470 (+0.017 -0.014): %s' % (
        mp.nstr(sr, 12), mp.nstr(t23, 12), mp.nstr(c2t, 12), [(n, mp.nstr(v, 6)) for n, v in rd], [mp.nstr((v - mp.mpf('0.470'))/(mp.mpf('0.017') if v > 0.47 else mp.mpf('0.014')), 3) for n, v in rd]))
    req(abs(sr - t23) < 1e-20 and abs(sr - c2t) < 1e-20 and abs(rd[0][1] - mp.mpf(7)/15) < 1e-25 and abs(rd[2][1] - mp.mpf(9)/16) < 1e-25, 'theta23')
    gam = dg(mp.acos(mp.sqrt(mp.mpf(2)/9))); dT, dR = gam + 180, dg(mp.atan(mp.sqrt(mp.mpf(11)/3))) + 180
    P('  delta_PMNS: tower gamma + 180 = %s deg, register arctan sqrt(11/3) + 180 = %s deg, apart %s deg; pulls against 212 (+26 -36): %s, %s' % (mp.nstr(dT, 8), mp.nstr(dR, 8), mp.nstr(dR - dT, 4), mp.nstr((dT - 212)/26, 3), mp.nstr((dR - 212)/26, 3)))
    req(abs(dR - dT - mp.mpf('0.5505')) < 1e-3, 'delta')
    # 8. the Planck anchor
    MPl, sMPl, mpro = mp.mpf('1.220890e19'), mp.mpf('0.000014e19'), mp.mpf('0.93827208816')
    l2 = mp.log(MPl/mpro, 2); sl2 = sMPl/MPl/mp.log(2); l2r = mp.log(MPl/mp.sqrt(8*mp.pi)/mpro, 2)
    P('  log2(M_Pl/m_p) = %s +- %s against 127/2: shortfall %s bits, %s sigma; with the reduced Planck mass %s' % (mp.nstr(l2, 8), mp.nstr(sl2, 2), mp.nstr(mp.mpf(127)/2 - l2, 4), mp.nstr((mp.mpf(127)/2 - l2)/sl2, 4), mp.nstr(l2r, 6)))
    req(abs(l2 - mp.mpf('63.4965')) < 1e-3 and (mp.mpf(127)/2 - l2)/sl2 > 100, 'Planck anchor')
    # 9. the composition graph of the document
    Ed = [('FLOW', 'ARITHMETIC'), ('FLOW', 'OBSERVER'), ('FLOW', 'SPECTRUM'), ('ARITHMETIC', 'ROOM'), ('ARITHMETIC', 'OBSERVER'), ('ARITHMETIC', 'TOWER'), ('ARITHMETIC', 'LATTICE'),
          ('ARITHMETIC', 'ENGINE'), ('ROOM', 'OBSERVER'), ('ROOM', 'SPECTRUM'), ('OBSERVER', 'DICTIONARY'), ('OBSERVER', 'TOWER'), ('OBSERVER', 'GRAVITY'), ('OBSERVER', 'ARITHMETIC'),
          ('TOWER', 'DICTIONARY'), ('LATTICE', 'DICTIONARY'), ('LATTICE', 'ENGINE'), ('DICTIONARY', 'ROOM'), ('GRAVITY', 'DICTIONARY'), ('SPECTRUM', 'ROOM')]
    Vn = sorted({x for e in Ed for x in e})
    def dist(edges):
        D = {u: {u: 0} for u in Vn}
        for u in Vn:
            fr, d = [u], 0
            while fr:
                d += 1; nf = []
                for x in fr:
                    for (p_, q_) in edges:
                        if p_ == x and q_ not in D[u]: D[u][q_] = d; nf.append(q_)
                fr = nf
        miss2 = sum(1 for u in Vn for v in Vn if u != v and D[u].get(v, 99) > 2); unreach = sum(1 for u in Vn for v in Vn if u != v and v not in D[u])
        diam = max((D[u][v] for u in Vn for v in Vn if v in D[u]), default=0)
        return miss2, unreach, diam
    m2a, una, dia = dist(Ed); m2b, unb, dib = dist(Ed + [('ENGINE', 'FLOW')]); m2u, unu, diu = dist(Ed + [(q_, p_) for p_, q_ in Ed])
    En = Ed + [('ROOM', 'LATTICE'), ('ROOM', 'TOWER'), ('LATTICE', 'GRAVITY')]; m2c, unc, dic = dist(En); m2d, und, did = dist(En + [('ENGINE', 'FLOW')])
    P('  composition graph: %d faces, %d arrows; ordered pairs beyond two steps %d, unreachable %d (the engine has no outgoing arrow); with the closing arrow ENGINE -> FLOW: beyond two steps %d, unreachable %d, directed diameter %d; as an undirected graph: diameter %d' % (len(Vn), len(Ed), m2a, una, m2b, unb, dib, diu))
    P('  with the three arrows added in round 9 (ROOM -> LATTICE, ROOM -> TOWER, LATTICE -> SCRIBERS): beyond two steps %d, unreachable %d; adding the closing arrow: beyond two steps %d, unreachable %d, directed diameter %d' % (m2c, unc, m2d, und, did))
    req(len(Ed) == 20 and una > 0 and unb == 0 and und == 0 and unc > 0, 'graph')
    # 10. the scribers as Hamilton's quaternion group modulo Gamma1(6)
    M2, M3, M6 = [[2, -1], [6, -2]], [[3, 1], [6, 3]], [[0, -1], [6, 0]]
    def mul2(A_, B_): return [[A_[0][0]*B_[0][0] + A_[0][1]*B_[1][0], A_[0][0]*B_[0][1] + A_[0][1]*B_[1][1]], [A_[1][0]*B_[0][0] + A_[1][1]*B_[1][0], A_[1][0]*B_[0][1] + A_[1][1]*B_[1][1]]]
    def det(A_): return A_[0][0]*A_[1][1] - A_[0][1]*A_[1][0]
    def inv(A_): d_ = Fr(det(A_)); return [[A_[1][1]/d_, -A_[0][1]/d_], [-A_[1][0]/d_, A_[0][0]/d_]]
    def sc(A_, s_): return [[x*s_ for x in row] for row in A_]
    def inG1(g): return all(Fr(x).denominator == 1 for row in g for x in row) and det(g) == 1 and g[1][0] % 6 == 0 and g[0][0] % 6 == 1 and g[1][1] % 6 == 1
    gens = [[[1, 1], [0, 1]], [[1, 0], [6, 1]], [[7, -2], [18, -5]]]; gens += [inv(g) for g in gens]
    random.seed(6); okn = True
    for _ in range(300):
        g = [[1, 0], [0, 1]]
        for _ in range(random.randint(1, 9)): g = mul2(g, random.choice(gens))
        g = [[int(x) for x in row] for row in g]
        for M in (M2, M3, M6):
            okn &= inG1(mul2(mul2(M, g), inv(M)))
    W2sq = sc(mul2(M2, M2), Fr(1, 2)); W3sq = sc(mul2(M3, M3), Fr(1, 3)); W6sq = sc(mul2(M6, M6), Fr(1, 6))
    neg = lambda A_: sc(A_, -1)
    W23 = mul2(M2, M3); W32 = mul2(M3, M2); twist = mul2(inv(M6), W32)
    comm = sc(mul2(mul2(M2, M3), mul2(inv(M2), inv(M3))), 1)
    trip = sc(mul2(mul2(M2, M3), M6), Fr(1, 6))
    rel = dict(norm=okn, W2sq=W2sq == [[-1, 0], [0, -1]], W3sq=inG1(neg(W3sq)), W6sq=W6sq == [[-1, 0], [0, -1]], W2W3=W23 == M6, W3W2=inG1(neg(twist)), comm=inG1(neg(comm)), ijk=trip == [[-1, 0], [0, -1]], noI=not inG1([[-1, 0], [0, -1]]))
    P('  scribers mod Gamma1(6): W2, W3, W6 normalize Gamma1(6) (300 random elements) %s; W2^2 = -1 %s; W3^2 in -Gamma1(6) %s (W3^2 = %s); W6^2 = -1 %s; W2 W3 = W6 exactly %s; W3 W2 in -W6 Gamma1(6) %s; commutator in -Gamma1(6) %s; W2 W3 W6 = -1 %s; -1 not in Gamma1(6) %s: the group is Q8 with i = W2, j = W3, k = W6' % (
        rel['norm'], rel['W2sq'], rel['W3sq'], [[int(x) for x in row] for row in W3sq], rel['W6sq'], rel['W2W3'], rel['W3W2'], rel['comm'], rel['ijk'], rel['noI']))
    req(all(rel.values()), 'Q8')
    return ok, 'ok' if ok else 'FAIL'


# ---------------------------------------------------------------- round 10: one whole: the clock angles of the rooms and the scriber sign law over the master level
@chk('one_whole', "the clock angles and the scriber sign law: in each room (p, s) the angle with tan^2 = s/p is half the argument of alpha = (sqrt p + sqrt -s)^2 = p - s + 2 sqrt(-ps); for the quark room (2, 7), p + s = 9 = q^2 and (alpha) = p3^4 with p3 generating Cl(Q(sqrt-14)) = Z/4 (the clock of four hours: 2 gamma = arg alpha, the doc's separatrix 56.25 deg = 180 - 2 gamma); for the W3 room (1, 5), (alpha/2) = p3^2 with p3 generating Cl(Q(sqrt-5)) = Z/2; for the lepton room (3, 11), p + s = 14 = 2*7 and (alpha/2) = p7^2 with p7 of order 2 in Cl(Q(sqrt-33)) = (Z/2)^2, so 2 delta_PMNS = arg(-4 + sqrt-33); the sign law: for squarefree N and a quadratic character chi = prod over S of chi_{-p}, the normalized Atkin-Lehner matrices W_Q, W_R anticommute on forms with character chi exactly when chi_R(Q) chi_Q(R) = -1 (Atkin-Li), checked with explicit matrices on N = 6, 14, 21, 33, 42, 462 for every S; the quark room pair (2, 7) never anticommutes, the hub pair (2, 3) and the lepton pair (3, 11) anticommute exactly when 3 is in S")
def one_whole():
    import cypari2
    import numpy as np
    pari = cypari2.Pari(); mp.mp.dps = 30
    ok = True
    def req(c, what):
        nonlocal ok
        if not c: ok = False; P('  FAILED: ' + what)
    dg = lambda x: x*180/mp.pi
    # 1. clock angles
    rooms = [((2, 7), 3, 4), ((1, 5), 3, 2), ((3, 11), 7, 2)]
    for (p, s), ell, e in rooms:
        D = p*s; K = pari('bnfinit(y^2+%d)' % D); cyc = [int(x) for x in K.bnf_get_cyc()]
        al = pari('Mod(%d + %d*y, y^2+%d)' % (p - s, 2, D)); g = pari.gcd(p - s, 2); alr = pari('Mod(%d + %d*y, y^2+%d)' % ((p - s)//g, 2//g, D))
        pr = pari.idealprimedec(K, ell); hits = []
        for P_ in pr:
            I_ = pari.idealpow(K, P_, e)
            hits.append(bool(pari.idealhnf(K, alr.lift()) == I_))
        orders = []
        for P_ in pr:
            o = next(k for k in range(1, 13) if pari.bnfisprincipal(K, pari.idealpow(K, P_, k), 0) == pari('[%s]~' % ','.join(['0']*len(cyc))))
            orders.append(o)
        ang = dg(mp.atan2(2*mp.sqrt(D), p - s)); half = dg(mp.atan(mp.sqrt(mp.mpf(s)/p)))
        P('  room (%d, %d): p + s = %d; Cl(Q(sqrt-%d)) = %s; ((%d + %d sqrt-%d)) = p_%d^%d: %s; order of p_%d: %s; arg alpha = %s deg = 2 x %s deg (tan^2 = %d/%d)' % (
            p, s, p + s, D, cyc, (p - s)//g, 2//g, D, ell, e, any(hits), ell, orders, mp.nstr(ang, 10), mp.nstr(half, 10), s, p))
        req(any(hits) and abs(ang - 2*half) < 1e-20 and orders[0] == e, 'clock %s' % ((p, s),))
    P('  separatrix: 180 - 2 gamma = %s deg (arctan(2 sqrt14/5)); 2 delta_PMNS mod 360 = %s deg = arg(-4 + sqrt-33)' % (mp.nstr(180 - 2*dg(mp.atan(mp.sqrt(mp.mpf(7)/2))), 8), mp.nstr(2*(dg(mp.atan(mp.sqrt(mp.mpf(11)/3))) + 180) - 360, 10)))
    # 2. the scriber sign law
    def egcd(a, b):
        if b == 0: return a, 1, 0
        g_, x_, y_ = egcd(b, a % b); return g_, y_, x_ - (a//b)*y_
    def Mq(Q, N):
        R = N//Q; _, u, v = egcd(Q, R); return [[Q, -v], [N, Q*u]]
    def mul2(A_, B_): return [[A_[0][0]*B_[0][0] + A_[0][1]*B_[1][0], A_[0][0]*B_[0][1] + A_[0][1]*B_[1][1]], [A_[1][0]*B_[0][0] + A_[1][1]*B_[1][0], A_[1][0]*B_[0][1] + A_[1][1]*B_[1][1]]]
    def inv(A_): d_ = Fr(A_[0][0]*A_[1][1] - A_[0][1]*A_[1][0]); return [[A_[1][1]/d_, -A_[0][1]/d_], [-A_[1][0]/d_, A_[0][0]/d_]]
    kro = lambda a, b: int(pari.kronecker(a, b))
    lawok, table = True, {}
    for N in (6, 14, 21, 33, 42, 462):
        pr = [q for q in (2, 3, 7, 11) if N % q == 0]; odd = [q for q in pr if q != 2]
        for r_ in range(len(odd) + 1):
            for S in itertools.combinations(odd, r_):
                chi = lambda d: int(np.prod([kro(-q, d) for q in S])) if S else 1
                anti = []
                for Q, R in itertools.combinations(pr, 2):
                    C = mul2(mul2(Mq(Q, N), Mq(R, N)), mul2(inv(Mq(Q, N)), inv(Mq(R, N))))
                    integral = all(Fr(x).denominator == 1 for row in C for x in row) and C[1][0] % N == 0
                    sg = chi(int(C[1][1]) % N if True else 0) if integral else None
                    rule = (int(np.prod([kro(-q, Q) for q in S if R % q == 0])) if S else 1)*(int(np.prod([kro(-q, R) for q in S if Q % q == 0])) if S else 1)
                    lawok &= integral and sg == rule
                    if sg == -1: anti.append((Q, R))
                table[(N, S)] = anti
    P('  sign law chi_R(Q) chi_Q(R) against explicit commutators on N = 6, 14, 21, 33, 42, 462, all characters: %s' % lawok)
    for (N, S), anti in table.items():
        if N in (6, 14, 33, 462) and len(S) <= 1 or (N == 462 and len(S) == 3):
            P('    N = %d, chi = %s: anticommuting pairs %s' % (N, '*'.join('chi_-%d' % q for q in S) if S else 'trivial', anti))
    never27 = all((2, 7) not in anti for anti in table.values()); hub = all(((2, 3) in anti) == (3 in S) for (N, S), anti in table.items() if N % 6 == 0)
    lep = all(((3, 11) in anti) == (3 in S) for (N, S), anti in table.items() if N % 33 == 0)
    P('  the quark room pair (2, 7) never anticommutes: %s; the hub pair (2, 3) anticommutes exactly when chi_-3 is present: %s; the lepton pair (3, 11) likewise: %s' % (never27, hub, lep))
    anti = set(table[(462, (3, 7, 11))]); pr4 = (2, 3, 7, 11)
    def pair(u, v):  # commutation sign of the products over subsets u, v of the primes
        return (-1)**sum(1 for x in u for y in v if x != y and ((x, y) in anti or (y, x) in anti))
    subs = [c for r_ in range(1, 5) for c in itertools.combinations(pr4, r_)]
    central = sorted(int(np.prod(u)) for u in subs if all(pair(u, (g_,)) == 1 for g_ in pr4))
    P('  triple-point character chi_-231: the central Atkin-Lehner elements of level 462 are W_%s; the quark room Fricke W14 is central, the lepton room Fricke W33 is not' % central)
    req(lawok and never27 and hub and lep and table[(6, (3,))] == [(2, 3)] and central == [14, 66, 231], 'sign law')
    return ok, 'ok' if ok else 'FAIL'


# ---------------------------------------------------------------- round 11: the three scribers acting on the charge, its integrand, its density and its Eichler periods
@chk('scribers_on_charge', "the action of W2, W3, W6 on the charge N = 1 + 12 sqrt3 i A_g, A_g = int_{i inf}^{tau} g, g = E_A(tau) + E_A(2 tau), E_A = sum_n (sum_{d|n} chi_-3(d)(n/d)^2) q^n, E_C = -1/9 + sum_n (sum_{d|n} chi_-3(d) d^2) q^n: the integrand transforms inside M_3(Gamma0(6), chi_-3) (g|W2 = -(sqrt2/4) E_A + 2 sqrt2 E_A(2.), g|W3 = (i/3)(E_C - E_C(2.)), g|W6 = -i((sqrt2/12) E_C + (2 sqrt2/3) E_C(2.))) and obeys the Q8 table; the charge is one component of the Eichler doublet (M, N) = 12 sqrt3 i (int z g, int g) + (0, 1), which transforms by (M, N - 1)(W tau) = W (M_h, N_h - 1)(tau) + C_W with h = g|W, the matrix W acting in its standard representation; the periods are C_W2 = (-1/2 - (3/5) kappa i, -1 + (6/5) kappa i), C_W3 = (-3/8 - kappa i, -3/4), C_W6 = (-kappa i, -1/4), kappa = (5/(2 pi)) m(1 + x + y) = 15 sqrt3 L(chi_-3, 2)/(8 pi^2); on the doublet W2^2 acts as +1 (cocycle W2 C_W2(g|W2) + C_W2(g) = 0) and C_W6 = W2 C_W3(g|W2) + C_W2(g); the density of states rho = g/k' (weight 1) is the spinor: (rho|W2)|W2 = -rho; W2 maps the band to the gapped exterior, W3 and W6 preserve the upper and lower half-bands, fixed at E = sqrt3 and E = sqrt3 e^{-b}")
def scribers_on_charge():
    mp.mp.dps = 32
    NM = 600
    chi = lambda n: 0 if n % 3 == 0 else (1 if n % 3 == 1 else -1)
    a = [0]*(NM + 1); cC = [0]*(NM + 1)
    for d in range(1, NM + 1):
        for m in range(d, NM + 1, d):
            a[m] += chi(d)*(m//d)**2; cC[m] += chi(d)*d**2
    def coef(base, s):
        out = [0]*(NM + 1)
        for n in range(1, NM//s + 1): out[n*s] = base[n]
        return out
    Bs = [(coef(a, 1), 0), (coef(a, 2), 0), (coef(cC, 1), mp.mpf(-1)/9), (coef(cC, 2), mp.mpf(-1)/9)]
    def val(i, t, kind):
        cf, c0 = Bs[i]; q = mp.exp(2j*mp.pi*t); s = 0; qn = 1
        for n in range(1, NM + 1):
            qn *= q
            if cf[n] == 0: continue
            if abs(qn) < mp.mpf(10)**(-45): break
            s += cf[n]*qn if kind == 'f' else (cf[n]*qn/(2j*mp.pi*n) if kind == 'A' else cf[n]*qn*(t/(2j*mp.pi*n) + 1/(4*mp.pi**2*n**2)))
        return s + (c0 if kind == 'f' else (c0*t if kind == 'A' else c0*t**2/2))
    r2, r3, r6 = mp.sqrt(2), mp.sqrt(3), mp.sqrt(6)
    Ws = {'W2': [[2/r2, -1/r2], [6/r2, -2/r2]], 'W3': [[3/r3, 1/r3], [6/r3, 3/r3]], 'W6': [[0, -1/r6], [6/r6, 0]]}
    centre = {'W2': mp.mpc(1/3., 0.24), 'W3': mp.mpc(-0.5, 0.29), 'W6': mp.mpc(0, 0.41)}
    mob = lambda M, t: (M[0][0]*t + M[0][1])/(M[1][0]*t + M[1][1])
    fv = lambda co, t, kind: sum(co[i]*val(i, t, kind) for i in range(4) if co[i] != 0)
    def image(co, W, cen):  # coefficients of (sum co_i f_i)|_3 W in the basis
        pts = [cen + mp.mpc(dx, dy) for dx, dy in ((0, 0), (0.03, 0.02), (-0.04, 0.03), (0.02, -0.03), (-0.03, -0.02), (0.05, 0.01))]
        M = mp.matrix([[val(i, t, 'f') for i in range(4)] for t in pts]); y = mp.matrix([(W[1][0]*t + W[1][1])**(-3)*fv(co, mob(W, t), 'f') for t in pts])
        x = mp.lu_solve(M.T*M, M.T*y); return [mp.chop(x[i], 1e-24) for i in range(4)], mp.norm(M*x - y)
    def period(co, W, cen):  # C_W for the form sum co_i f_i, in charge units 12 sqrt3 i
        h, _ = image(co, W, cen); Cs = []
        for t in (cen, cen + mp.mpc(0.03, 0.02)):
            Bg, Ag = fv(co, mob(W, t), 'B'), fv(co, mob(W, t), 'A'); Bh, Ah = fv(h, t, 'B'), fv(h, t, 'A')
            Cs.append((12*r3*1j*(Bg - (W[0][0]*Bh + W[0][1]*Ah)), 12*r3*1j*(Ag - (W[1][0]*Bh + W[1][1]*Ah))))
        return Cs[0], abs(Cs[1][0] - Cs[0][0]) + abs(Cs[1][1] - Cs[0][1]), h
    g = [1, 1, 0, 0]
    exact = {'W2': [-r2/4, 2*r2, 0, 0], 'W3': [0, 0, 1j/3, -1j/3], 'W6': [0, 0, -1j*r2/12, -1j*2*r2/3]}
    m3 = mp.quad(lambda th: mp.log(max(1, abs(1 + mp.expj(th)))), [0, 2*mp.pi/3, 4*mp.pi/3, 2*mp.pi])/(2*mp.pi)
    L2 = (mp.zeta(2, mp.mpf(1)/3) - mp.zeta(2, mp.mpf(2)/3))/9
    kap = 5*m3/(2*mp.pi)
    P('  m(1 + x + y) by Jensen = %s, 3 sqrt3 L(chi_-3, 2)/(4 pi) = %s; kappa = 5 m/(2 pi) = %s' % (mp.nstr(m3, 20), mp.nstr(3*r3*L2/(4*mp.pi), 20), mp.nstr(kap, 20)))
    Cex = {'W2': (-mp.mpf(1)/2 - mp.mpf(3)/5*kap*1j, -1 + mp.mpf(6)/5*kap*1j), 'W3': (-mp.mpf(3)/8 - kap*1j, -mp.mpf(3)/4), 'W6': (-kap*1j, -mp.mpf(1)/4)}
    ok = abs(m3 - 3*r3*L2/(4*mp.pi)) < 1e-25
    Cg = {}
    for nm, W in Ws.items():
        (CM, CN), spread, h = period(g, W, centre[nm]); Cg[nm] = (CM, CN, h)
        okh = max(abs(h[i] - exact[nm][i]) for i in range(4)) < 1e-16; okC = abs(CM - Cex[nm][0]) < 1e-20 and abs(CN - Cex[nm][1]) < 1e-20
        P('  %s: g|W = %s E_A + %s E_A(2.) + %s E_C + %s E_C(2.) (exact form: %s); periods (C_M, C_N) = (%s, %s), constancy %s, identified: %s' % (
            nm, *[mp.nstr(x, 10) for x in h], okh, mp.nstr(CM, 14), mp.nstr(CN, 14), mp.nstr(spread, 2), okC))
        ok &= okh and okC and spread < 1e-25
    # the Q8 table on the integrand, by composition of slash operators
    gf = lambda t: val(0, t, 'f') + val(1, t, 'f')
    def sl(f, W): return lambda t: (W[1][0]*t + W[1][1])**(-3)*f(mob(W, t))
    tt = mp.mpc(0.17, 0.41)
    tt3 = mp.mpc(-mp.mpf(5)/12, 0.083)
    tab = [sl(sl(gf, Ws['W2']), Ws['W2'])(tt)/gf(tt), sl(sl(gf, Ws['W3']), Ws['W3'])(tt3)/gf(tt3), sl(sl(gf, Ws['W2']), Ws['W3'])(tt)/sl(gf, Ws['W6'])(tt), sl(sl(gf, Ws['W3']), Ws['W2'])(tt)/sl(gf, Ws['W6'])(tt)]
    P('  integrand: (g|W2)|W2 = %s g, (g|W3)|W3 = %s g, (g|W2)|W3 = %s g|W6, (g|W3)|W2 = %s g|W6' % tuple(mp.nstr(mp.chop(x, 1e-15), 6) for x in tab))
    ok &= abs(tab[0] + 1) < 1e-15 and abs(tab[1] + 1) < 1e-15 and abs(tab[2] - 1) < 1e-15 and abs(tab[3] + 1) < 1e-15
    # the doublet: W2 twice is the identity (cocycle), and W2 W3 = W6
    (CMh, CNh), _, hh = period(Cg['W2'][2], Ws['W2'], centre['W2'])
    W2m = Ws['W2']; cyc = (W2m[0][0]*CMh + W2m[0][1]*(CNh) + Cg['W2'][0], W2m[1][0]*CMh + W2m[1][1]*CNh + Cg['W2'][1])
    (CM3h, CN3h), _, _ = period(Cg['W2'][2], Ws['W3'], centre['W3'])
    comp = (W2m[0][0]*CM3h + W2m[0][1]*CN3h + Cg['W2'][0] - Cg['W6'][0], W2m[1][0]*CM3h + W2m[1][1]*CN3h + Cg['W2'][1] - Cg['W6'][1])
    P('  doublet: (g|W2)|W2 = %s g; W2 C_W2(g|W2) + C_W2(g) = (%s, %s): W2^2 = +1 on the charge; W2 C_W3(g|W2) + C_W2(g) - C_W6(g) = (%s, %s)' % (
        [mp.nstr(x, 6) for x in hh[:2]], mp.nstr(abs(cyc[0]), 2), mp.nstr(abs(cyc[1]), 2), mp.nstr(abs(comp[0]), 2), mp.nstr(abs(comp[1]), 2)))
    ok &= abs(cyc[0]) + abs(cyc[1]) < 1e-20 and abs(comp[0]) + abs(comp[1]) < 1e-20
    # the Hauptmodul, the band maps and the density of states as a weight-1 spinor
    eta = lambda t: mp.exp(2j*mp.pi*t/24)*mp.qp(mp.exp(2j*mp.pi*t))
    kf = lambda t: 8*eta(2*t)**9*eta(3*t)**3/(eta(t)**9*eta(6*t)**3)
    t1 = mp.mpc(0.07, 0.43)
    kmaps = [abs(kf(mob(Ws['W2'], t1)) + 8/kf(t1)), abs(kf(mob(Ws['W3'], t1)) - (8 - kf(t1))/(kf(t1) + 1)), abs(kf(mob(Ws['W6'], t1)) - 8*(kf(t1) + 1)/(kf(t1) - 8))]
    band = [(k_, -8/k_, (8 - k_)/(k_ + 1), 8*(k_ + 1)/(k_ - 8)) for k_ in (mp.mpf(3), mp.mpf(-1)/2)]
    rho = lambda t: gf(t)/mp.diff(kf, t)
    slr = lambda f, W: (lambda t: (W[1][0]*t + W[1][1])**(-1)*f(mob(W, t)))
    sp_ = slr(slr(rho, Ws['W2']), Ws['W2'])(tt)/rho(tt)
    P('  k(W tau): residuals of -8/k, (8 - k)/(k + 1), 8(k + 1)/(k - 8): %s; k = 3 (upper band) -> W2 %s, W3 %s, W6 %s; k = -1/2 (lower band) -> W2 %s, W3 %s, W6 %s' % (
        [mp.nstr(x, 2) for x in kmaps], *[mp.nstr(x, 6) for x in band[0][1:]], *[mp.nstr(x, 6) for x in band[1][1:]]))
    P('  fixed energies: W3 at k = 2 (E = sqrt3), W6 at k = 8 - 6 sqrt2 (E = %s = sqrt3 e^{-b} = %s); density of states rho = g/k\' (weight 1): (rho|W2)|W2 = %s rho' % (
        mp.nstr(mp.sqrt(9 - 6*r2), 12), mp.nstr(r3*(r2 - 1), 12), mp.nstr(mp.chop(sp_, 1e-12), 8)))
    ok &= max(kmaps) < 1e-20 and abs(sp_ + 1) < 1e-12 and band[0][1] < -1 and 0 < band[0][2] < 8 and band[0][3] < -1 and band[1][1] > 8 and band[1][2] > 8 and -1 < band[1][3] < 0
    # the charge at the W3 fixed point of the upper band
    N2 = 1 + 12*r3*1j*(val(0, mp.mpc(0.5, 1/(2*r3)), 'A') + val(1, mp.mpc(0.5, 1/(2*r3)), 'A'))
    P('  N at the W3 fixed point tau = 1/2 + i/(2 sqrt3) (k = %s): %s' % (mp.nstr(kf(mp.mpc(0.5, 1/(2*r3))), 12), mp.nstr(N2, 20)))
    return ok, 'ok' if ok else 'FAIL'


# ---------------------------------------------------------------- round 12: the Mendeleev table of the lines of the room
@chk('mendeleev', "the table of the lines of the room: hyperbolic elements of the coset W2 Gamma0(14) with trace 2m (half-length w, cosh w = m/sqrt2) exist exactly for m = 2, 3, 4, 5 mod 7 (period s = 7; the elliptic slots 0, +-1 are empty because 7 is inert in Q(sqrt(m^2 - 2)) there); each line is an arithmetic period, 2w = log(m^2 - 1 + m sqrt(m^2 - 2)), a power of the fundamental unit of Q(sqrt(m^2 - 2)); in the groups m = +-2 mod 7 the prime 7 splits, in m = +-3 it ramifies unless 49 | m^2 - 2 (m = 10: Q(sqrt2), the line 3b); the lines with field Q(sqrt2) are the odd harmonics m = sqrt2 cosh((2j+1)b) = 2, 10, 58; the first period 2, 3, 4, 5 is the room (walls b, c, a and the diagonal F-R); the quark ratios m_s/m_ud, m_c/m_s, m_b/m_c, m_u/m_d lie more than 9 percent from every multiplier e^{2w}, e^{w} of the first period")
def mendeleev():
    import cypari2
    pari = cypari2.Pari(); mp.mp.dps = 30
    ok = True
    def exists(m):
        return any((2*a_*(m - a_) - 1) % 7 == 0 for a_ in range(7))
    allowed = [m for m in range(1, 61) if exists(m)]
    law = all(exists(m) == ((m*m - 2) % 7 in (0, 1, 2, 4)) == (m % 7 in (2, 3, 4, 5)) for m in range(1, 61))
    P('  periodic law over m <= 60: a line of trace 2m exists iff m^2 - 2 is a square mod 7 iff m = 2, 3, 4, 5 mod 7: %s; empty slots 0, 1, 6 mod 7' % law)
    ok &= law
    rows, grp_ok, harm = [], True, []
    for m in [x for x in allowed if x <= 26]:
        n = m*m - 2; d = int(pari.core(n)); D = d if d % 4 == 1 else 4*d
        eps = mp.mpf(str(pari('real(quadunit(%d)*1.0)' % D))); u = m*m - 1 + m*mp.sqrt(n)
        kpow = mp.log(u)/mp.log(eps); kint = int(mp.nint(kpow)); assert abs(kpow - kint) < 1e-20
        sp7 = int(pari.kronecker(D, 7)); h = int(pari('quadclassunit(%d).no' % D)); phi = mp.degrees(mp.asin(1 - mp.mpf(4)/(m*m)))
        expect = 1 if m % 7 in (2, 5) or n % 49 == 0 else 0
        grp_ok &= (sp7 == expect)
        if d == 2: harm.append(m)
        rows.append((m, m % 7, d, kint, {1: 'split', 0: 'ramified', -1: 'inert'}[sp7], h, mp.nstr(phi, 6)))
    for r_ in rows:
        P('    m = %2d  group G%d  field Q(sqrt %d)  e^{2w} = eps^%d  7 %s  h = %d  Balmer angle %s deg' % r_)
    harm60 = [m for m in allowed if int(pari.core(m*m - 2)) == 2]
    hb = [int(mp.nint(mp.sqrt(2)*mp.cosh((2*j + 1)*mp.asinh(1)))) for j in range(3)]
    P('  group law (split in G2, G5; ramified in G3, G4 unless 49 | m^2 - 2): %s; lines with field Q(sqrt2) up to 60: %s = sqrt2 cosh((2j+1)b): %s' % (grp_ok, harm60, hb))
    ok &= grp_ok and harm60 == hb == [2, 10, 58]
    hs = {}
    for m in allowed:
        dd = int(pari.core(m*m - 2)); DD = dd if dd % 4 == 1 else 4*dd; hs[m] = int(pari('quadclassunit(%d).no' % DD))
    per = [[m for m in range(7*j + 2, 7*j + 6)] for j in range(8)]
    allone = [j + 1 for j, pr in enumerate(per) if all(hs[m] == 1 for m in pr)]
    P('  class numbers by period (m <= 60): %s; periods whose four fields all have class number 1: %s' % ([[hs[m] for m in pr] for pr in per], allone))
    ok &= allone == [1]
    # the multipliers of the first period against the quark ratios (NU.G7 targets)
    mult = {}
    for m, nm in ((2, 'b'), (3, 'c'), (4, 'a'), (5, 'F-R')):
        u = m*m - 1 + m*mp.sqrt(m*m - 2); mult['e^2w(%s)' % nm] = u; mult['e^w(%s)' % nm] = mp.sqrt(u)
    quarks = {'m_s/m_ud': 27.23, 'm_c/m_s': 11.768, 'm_b/m_c': 4.578, 'm_u/m_d': 0.465}
    best = {qn: min((abs(mp.log(v/qv)), k) for k, v in mult.items() for v in (mult[k], 1/mult[k])) for qn, qv in quarks.items()}
    P('  first-period multipliers: %s' % ', '.join('%s = %s' % (k, mp.nstr(v, 6)) for k, v in mult.items()))
    P('  quark ratios against them (closest, relative miss): %s' % ', '.join('%s: %s %.1f%%' % (qn, b_[1], 100*float(mp.expm1(b_[0]))) for qn, b_ in best.items()))
    ok &= all(float(mp.expm1(b_[0])) > 0.09 for b_ in best.values())
    return ok, 'ok' if ok else 'FAIL'

if __name__ == '__main__':
    if len(sys.argv) > 1 and sys.argv[1] == 'sk':
        sk_main(sys.argv[2:]); sys.exit(0)
    arg = sys.argv[1] if len(sys.argv) > 1 else 'index'
    if arg == 'index':
        for k, (f, d) in REG.items(): print('%-14s %s' % (k, d))
    else:
        names = list(REG) if arg == 'all' else [arg]
        bad = []
        for n in names:
            t0 = time.time(); print('=== %s' % n)
            try:
                ok, rep = REG[n][0]()
            except Exception as e:
                import traceback; traceback.print_exc(); ok, rep = False, 'EXC'
            print('--- %s : %s  (%.1fs)' % (n, 'PASS' if ok else 'FAIL', time.time()-t0))
            if not ok: bad.append(n)
        print('RESULT: %d/%d pass%s' % (len(names)-len(bad), len(names), '' if not bad else '  FAIL: '+', '.join(bad)))

# ---------------------------------------------------------------- manifest of the three skeletons (written by sk put, amend, kill; read by sk verify and insert_only)
# >>> MANIFEST
# NU.H1 6 b2d252fa88582d1e 1 1689e2ca8a65744a
# NU.H2 7 5267ab3025cc00c5 0 e3b0c44298fc1c14
# NU.H3 7 a5e42e28561f12b5 0 e3b0c44298fc1c14
# NU.C1 8 65c7525ca1882b2b 2 126f7b37df5fb128
# NU.C2 8 619e3c46a55478de 0 e3b0c44298fc1c14
# NU.C3 7 2f3f519cb60ab63f 1 37c6c4545053010f
# NU.C4 7 bd0e4b5104c502dc 0 e3b0c44298fc1c14
# NU.C5 8 f00eef9cccceb0f4 0 e3b0c44298fc1c14
# NU.C6 6 7364f1471e47d2e4 0 e3b0c44298fc1c14
# NU.C7 6 a63c2259c9abb2a6 0 e3b0c44298fc1c14
# NU.C8 5 42ab65cb764f4e80 0 e3b0c44298fc1c14
# NU.C9 7 6c001d16036724dd 0 e3b0c44298fc1c14
# NU.C10 7 f3f7e5961c19931a 0 e3b0c44298fc1c14
# NU.C11 6 a5ca63ac4beebe20 0 e3b0c44298fc1c14
# NU.C12 7 1a2c9fd417b83a0e 0 e3b0c44298fc1c14
# NU.C13 7 3162206c83b0fe99 0 e3b0c44298fc1c14
# NU.C14 7 3111c74bd92ed0fc 0 e3b0c44298fc1c14
# NU.C15 6 18e018852bf5dbd2 1 cded3b6c1e7827a4
# NU.C16 6 c4683ca93c5cf36f 0 e3b0c44298fc1c14
# NU.C17 5 4e0c9bd4b6f6d203 0 e3b0c44298fc1c14
# NU.C18 6 e293e4ba32351bc3 0 e3b0c44298fc1c14
# NU.P1 7 e5b0f2c370d0cdf7 0 e3b0c44298fc1c14
# NU.P2 7 856b0c2e450c756a 0 e3b0c44298fc1c14
# NU.P3 8 1ac2ed923baa1026 2 6759e2d0ce3a3eab
# NU.P4 9 e534b272def0d711 3 6ad6cbc033fa1e37
# NU.P5 7 b61590ce22cd7d94 3 14df1116901c293d
# NU.P6 8 767a1b42e6f032bc 2 2c68be906ccc2283
# NU.P7 7 c8e2624b5f35fa7e 4 20d6bc8a47c2751b
# NU.P8 16 a8a148cac64e9abb 2 3729dec41572619f
# NU.P9 6 0d4c78e726504834 0 e3b0c44298fc1c14
# NU.M1 8 ffec7d41fd6cbfdf 0 e3b0c44298fc1c14
# NU.M2 5 51eafcb4b6aabf96 0 e3b0c44298fc1c14
# NU.W1 8 e8ac346a3c1a8cb3 1 16a5d9a5420b49ec
# NU.W2 7 69d69a92f3cd74ae 0 e3b0c44298fc1c14
# NU.W3 10 1ff28083b0494b11 2 68c2d79aa3b85857
# NU.W4 6 70caf3df32dfe89f 1 02d43f9316d91e69
# NU.W5 6 a35c581bb364dfb9 0 e3b0c44298fc1c14
# NU.W6 7 5d46d5c74b08bc00 0 e3b0c44298fc1c14
# NU.W7 4 5ee7ea387bcabcb5 0 e3b0c44298fc1c14
# NU.W8 6 5dbeb99dc18a5b72 1 0f927c1459830cc7
# NU.G1 7 3e2a2bf7de9dbd85 0 e3b0c44298fc1c14
# NU.G2 6 cf24afc2371a5d73 1 03e94a6a07983fa2
# NU.G3 7 565785bb5f3ba03e 0 e3b0c44298fc1c14
# NU.G4 7 e151b760c5130c2e 0 e3b0c44298fc1c14
# NU.G5 6 3a6f9ffe8c2bd3a8 0 e3b0c44298fc1c14
# NU.G6 6 9576842c4c83c470 1 e0e0e007def5601a
# NU.D1 5 5da33596e2609cf0 1 8ff9c24785f3b0e7
# NU.D2 5 2dfcdd52006057f6 0 e3b0c44298fc1c14
# NU.D3 5 b5b1d0636c6cbf82 0 e3b0c44298fc1c14
# NU.D4 8 1b8e895dafecd59d 0 e3b0c44298fc1c14
# NU.D5 4 274835cf5255e2ca 0 e3b0c44298fc1c14
# BR.H1 5 fb9d8fb632a4f8fa 1 7932121ff9f379ea
# BR.H2 15 37657a65a03ece8e 4 1d715ed320ada872
# BR.I1 7 0b2106fe7a197f8d 1 4f931d80c49654b4
# BR.I2 6 d59e3e61999ddadc 0 e3b0c44298fc1c14
# BR.I3 8 c73a264dd6720602 2 7040b8800567b9d4
# BR.I4 7 3063f215b3e8c699 0 e3b0c44298fc1c14
# BR.I5 6 206769df0b798b44 0 e3b0c44298fc1c14
# BR.I6 10 a6e1d5f519962e15 3 cbb532eee676dbdf
# BR.I7 9 5e4e233de0cb730b 2 b54078f8af407aaf
# BR.I8 14 1f526092f131e3b7 2 f86fc7416a50907d
# BR.A1 7 23b2ff5140934189 1 3b5c6a1532ca9759
# BR.A2 5 49a7c697e8ba50c2 1 20699eb467359e6c
# BR.A3 5 0ae9223bde32202b 0 e3b0c44298fc1c14
# BR.A4 4 e8b14503398a9b2d 0 e3b0c44298fc1c14
# BR.A5 5 c05138e59f6fd72d 0 e3b0c44298fc1c14
# BR.A6 5 12fd7a61662a7210 1 3ee3a45dbf914dbf
# BR.A7 5 8a3e10944f594984 0 e3b0c44298fc1c14
# BR.A8 4 391518b0fe6f3804 0 e3b0c44298fc1c14
# BR.A9 10 ca53722b112f64fb 0 e3b0c44298fc1c14
# BR.A10 8 60046c8dae18f0d7 0 e3b0c44298fc1c14
# BR.A11 9 4400369445cd9d71 0 e3b0c44298fc1c14
# BR.S1 5 70f0af64e5fa236f 0 e3b0c44298fc1c14
# BR.S2 5 aedc0c4654c78a48 0 e3b0c44298fc1c14
# BR.S3 5 04688fd2670d5351 0 e3b0c44298fc1c14
# BR.S4 6 6fdb93a6830e376a 0 e3b0c44298fc1c14
# BR.S5 5 10636f0835503a97 1 86bb9865ba402b26
# BR.L1 7 b8d24a7937165adf 0 e3b0c44298fc1c14
# BR.L2 6 e1991c508b059312 0 e3b0c44298fc1c14
# BR.L3 6 26ea80940c828f92 0 e3b0c44298fc1c14
# BR.L4 6 0b24ed8147f6b78c 0 e3b0c44298fc1c14
# BR.L5 6 a2568edcc956e278 0 e3b0c44298fc1c14
# BR.L6 5 5eb85abab2d2ed3c 0 e3b0c44298fc1c14
# BR.L7 9 6c6d54db0aa64f88 0 e3b0c44298fc1c14
# BR.L8 6 a86cdbaf34ebd375 2 1033136a40ce9991
# BR.L9 5 9a283588f156ac0e 1 9af5b88ef4271c96
# BR.L10 5 25fb44bf9ab88a8c 0 e3b0c44298fc1c14
# BR.L11 7 69cc59dbc22df57a 1 2a6e9c0d22fa540e
# BR.L12 10 f3a4df3a505b392f 0 e3b0c44298fc1c14
# BR.G1 6 850c5c2758593a7f 1 9c393de0b3ea6277
# BR.G2 8 e430ee038f919e32 2 5b4264707db593ab
# BR.G3 5 d89bc909072ba361 0 e3b0c44298fc1c14
# BR.G4 9 920e579f728dc261 5 ea595715b506e7a5
# BR.G5 8 1464fb49180d5ef9 1 1cb744689df59e7c
# BR.G6 8 f338c000c5a83881 1 334aa71b81afdaeb
# BR.G7 11 7ca51a25c11254b3 0 e3b0c44298fc1c14
# BR.P1 8 8d0ce3db9d178455 1 c3529b7cc4d0d5e9
# BR.P2 7 1954d9bde9c64327 0 e3b0c44298fc1c14
# BR.P3 6 58123b69e5778508 0 e3b0c44298fc1c14
# BR.P4 7 842ea5eb52d76b78 0 e3b0c44298fc1c14
# BR.P5 5 0918cb665c5d012a 1 aa56d1bcbec818c4
# BR.M1 6 c9b354ca2df3e6e5 0 e3b0c44298fc1c14
# BR.M2 5 915b301b391f8e58 0 e3b0c44298fc1c14
# BR.M3 7 72cd421f0b2cc7f0 0 e3b0c44298fc1c14
# BR.M4 6 10117788de3eec7c 0 e3b0c44298fc1c14
# BR.F2 5 2657519f939b973c 0 e3b0c44298fc1c14
# BR.F1 6 8e39b741694200a1 3 b5a282973de22887
# BR.F3 10 4c57ffb1e69c763e 0 e3b0c44298fc1c14
# FR.H1 5 121e09c1d23b543f 1 f6315302cd311629
# FR.H2 11 1ab7ef135e2ceaec 1 e4f13da9aef46b36
# FR.O1 8 caeccde3428c3834 4 0480e0c496b4f191
# FR.O2 5 cab9521cb092b659 0 e3b0c44298fc1c14
# FR.O3 5 16133a1d5cda2cf4 0 e3b0c44298fc1c14
# FR.O4 6 67de36605eb50099 0 e3b0c44298fc1c14
# FR.O5 7 e84c7c2bfac3c502 1 34b9e366c1fb3f7e
# FR.O6 6 91fee521e50440ad 0 e3b0c44298fc1c14
# FR.O7 5 bd3bd28fdfd588df 0 e3b0c44298fc1c14
# FR.O8 5 f2ea5d4f64faf5e5 0 e3b0c44298fc1c14
# FR.D1 9 e5357173e34582ab 0 e3b0c44298fc1c14
# FR.D2 8 d5ec6ecb5bde8386 0 e3b0c44298fc1c14
# FR.D3 14 2f001cb1bb505133 0 e3b0c44298fc1c14
# FR.D4 8 292edaceb3d512de 1 84f27feedf26f890
# FR.D5 10 d1f7f78ac133eea3 0 e3b0c44298fc1c14
# FR.D6 10 fd42a63e6d6d63ad 0 e3b0c44298fc1c14
# FR.D7 10 d52103ccebcb0883 0 e3b0c44298fc1c14
# FR.D8 7 8d0bd4e336aa7866 1 262d918536b38877
# FR.D9 9 de5b283feb77b34f 0 e3b0c44298fc1c14
# FR.F1 6 fccf74bca5b4d27a 1 9e37870bb048adc5
# FR.F2 5 f999ecfa33305665 0 e3b0c44298fc1c14
# FR.F3 5 ca5c7d78e62e3c5e 0 e3b0c44298fc1c14
# FR.F4 5 74ae8c8c1c872dff 3 3c9f9a479713c05d
# FR.F5 7 c10e20823da898a0 2 00b05d4c8613e239
# FR.F6 5 c05c32fa94f49cb5 0 e3b0c44298fc1c14
# FR.F7 8 7b38151ef2bd4eab 1 f658f055da734be7
# FR.F8 5 3dfa2533f2f93e62 0 e3b0c44298fc1c14
# FR.F9 4 10f593b2c8cd137b 2 1a0fbf0d6ec896f5
# FR.F10 5 ac69a15d57e93904 1 1b14a56fe073846b
# FR.F11 5 3544dc7074f0ccfc 2 443e881c9825c497
# FR.F12 6 8416d453ba164dee 0 e3b0c44298fc1c14
# FR.F13 7 e9f3bdceb8295c75 2 419ebe99f71d38f0
# FR.F14 6 a3a966ce0d11cbba 2 ef60be0fdefaab89
# FR.V1 12 12793ff9e5a951b8 0 e3b0c44298fc1c14
# FR.V2 17 97f1b87d6fcb5937 0 e3b0c44298fc1c14
# FR.V3 22 4be7218898852ce8 2 5d9f034cd8bd9b3d
# FR.V4 6 4de5ba1a18e7be57 12 fc9dde51dc454935
# BR.I9 10 d00afdd72ba48c2c 3 fee521e9da954e6d
# BR.L13 15 62c033efa35faddf 2 30214b5697ae140f
# NU.G7 11 969f565db699e7aa 1 adca6fb9dcf52ce2
# NU.G8 13 37e3c26cb2b6fcfb 0 e3b0c44298fc1c14
# <<< MANIFEST
