#!/usr/bin/env python3
"""BOD.61 — open-mode keys (12-11).
(a) K1: Q(E[4]) = H·Q(i, ⁴√Δ) for 14a1; the observer 3φ(F) ∈ E[4] generates H (BOD.47 seen through E[4]).
(b) Lepton room: φ(i/√33) on 33a1 has order 4, 2φ = (11/4, −11/8), x = (11 + 3√33)/4.
(c) Mod-12 law on 14a1: #E(F_p) ≡ 6 (mod 12) ⟺ p is represented by 3x² + 2xy + 5y² (class of order 4 in Cl(−56)).
(d) Antisymmetric complex free energy: F⁻(1) = (7/3)F⁺(1) + iπ on 14a4; on the arc below the band N⁺ ≡ 0, N⁻ ≡ −1/9.
(e) Triple point: Cl(−1848) = 8 ambiguous classes [Q, 0, 462/Q]; 14a1 and 33a1 have the same genus sign pattern;
    rank of the b-channel (8, −231): 2 for 14a1, 0 for 33a1.
Run: OMP_NUM_THREADS=1 python3 checks/bod61_open_keys.py   (about two minutes)
"""
import cypari2, itertools
from mpmath import mp, mpf, mpc, pi, exp, sqrt, clsin, im, re
pari = cypari2.Pari(); pari.allocatemem(4 * 10**9); pari.set_real_precision(80)
G = lambda s: pari(s)
ok = []
def check(name, cond):
    ok.append(bool(cond)); print(('PASS ' if cond else 'FAIL ') + name)

# (a) K1
G('E = ellinit([1,0,1,4,-6]); an = ellan(E, 900)')
G('tau = I/sqrt(14); q = exp(2*Pi*I*tau); F = ellztopoint(E, sum(n=1, 900, an[n]/n*q^n))')
check('(a) 2*phi(F) = (9,-33), 4*phi(F) = (2,-5), 6*phi(F) = (1,-1)',
      G('my(a=ellmul(E,F,2),b=ellmul(E,F,4),c=ellmul(E,F,6)); abs(a[1]-9)+abs(a[2]+33)+abs(b[1]-2)+abs(b[2]+5)+abs(c[1]-1)+abs(c[2]+1) < 1e-60'))
check('(a) x(phi(F)) is a root of the BOD.02 quartic x^4-36x^3-18x^2-116x+233',
      G('abs(subst(x^4-36*x^3-18*x^2-116*x+233, x, real(F[1]))) < 1e-60'))
G('T4 = ellmul(E, F, 3); py = algdep(real(T4[2]), 4)')
G('K = bnfinit(y^2+14); Hpol = bnrclassfield(K,,2); Spl = nfsplitting(py)')
check('(a) 2*(3 phi(F)) = (1,-1), x(3 phi(F)) = 1 + 2 sqrt 2, and the Galois closure of Q(y(3 phi(F))) is H (degree 8)',
      G('my(d=ellmul(E,T4,2)); abs(d[1]-1)+abs(d[2]+1) < 1e-60 && abs(T4[1]-1-2*sqrt(2)) < 1e-60') and
      G('poldegree(py) == 4 && poldegree(Spl) == 8 && #nfisisom(Spl, Hpol) > 0'))
G('h = elldivpol(E,4)/elldivpol(E,2); C = y^2+(E.a1*x+E.a3)*y-(x^3+E.a2*x^2+E.a4*x+E.a6)')
G('c = 3; R = polresultant(polresultant(t-x-c*y, C, y), h, x); while(!issquarefree(R), c++; R = polresultant(polresultant(t-x-c*y, C, y), h, x))')
G('S4 = polredbest(nfsplitting(R)); S4 = subst(S4, variable(S4), x)')
G('Kum = polredbest(nfsplitting((x^4-7)*(x^4+2*x^2-7)))')
check('(a) Q(E[4]) has degree 32 and equals the splitting field of (x^4-7)(x^4+2x^2-7) = Q(i, 7^(1/4), sqrt(2sqrt2-1))',
      G('poldegree(S4) == 32 && #nfisisom(S4, Kum) > 0'))

# (b) lepton room
G('E3 = ellinit([1,1,0,-11,0]); a3 = ellan(E3, 1500)')
G('tau = I/sqrt(33); q = exp(2*Pi*I*tau); F3 = ellztopoint(E3, sum(n=1, 1500, a3[n]/n*q^n)); D2 = ellmul(E3, F3, 2)')
check('(b) 2*phi(F_33) = (11/4, -11/8), 4*phi(F_33) = O, x(phi(F_33)) root of 2x^2-11x-22',
      G('abs(D2[1]-11/4)+abs(D2[2]+11/8) < 1e-60 && abs(subst(2*x^2-11*x-22, x, real(F3[1]))) < 1e-60 && ellisoncurve(E3, [11/4,-11/8]) && ellorder(E3,[11/4,-11/8]) == 2'))

# (c) mod-12 law
bad = G('my(b=0, n4=0, Q=Qfb(3,2,5)); forprime(p=5, 30000, if(p==7, next); my(r = (#qfbsolve(Q,p) > 0), m = (ellcard(E,p) % 12 == 6)); n4 += r; if(r != m, b++)); [b, n4]')
check('(c) #E(F_p) = 6 mod 12 <=> p = 3x^2+2xy+5y^2 for 5 <= p < 30000 (counterexamples, order-4 primes) = %s' % bad, int(bad[0]) == 0 and int(bad[1]) > 500)

# (d) antisymmetric complex free energy
mp.dps = 60
G('ef(z, n) = eta(n*z, 1)'); G('kk(z) = 8*ef(z,2)^9*ef(z,3)^3/(ef(z,1)^9*ef(z,6)^3)')
M = lambda s: mpf(str(G(s)).replace(' E', 'E'))
def chi6(d): r = d % 6; return 1 if r == 1 else (-1 if r == 5 else 0)
def chim3(j): r = j % 3; return 1 if r == 1 else (-1 if r == 2 else 0)
def psi(d): return chim3(d // 2) if d % 2 == 0 else 0
NM = 3000
cP = [0] + [sum(chi6(d) / mpf(d)**2 for d in range(1, n+1) if n % d == 0) for n in range(1, NM+1)]
cM = [0] + [sum(psi(d) / mpf(d)**2 for d in range(1, n+1) if n % d == 0) for n in range(1, NM+1)]
C2 = clsin(2, pi/3)
def Fc(tau, s):
    q = exp(2j*pi*tau); c = cP if s > 0 else cM; Es = mpc(0); DE = mpc(0); qn = mpc(1)
    for n in range(1, NM+1):
        qn *= q; Es += c[n]*qn; DE += c[n]*n*qn
        if abs(qn) < mpf(10)**(-62): break
    return (5*C2/pi - 1j*pi if s > 0 else C2/pi) + 6*sqrt(3)/pi*(Es - 2j*pi*tau*DE)
t1 = M('solve(t = 0.004, 4.0, real(kk(1/2 + t*I)) - 1)'); tau1 = mpf(1)/2 + 1j*t1
r = Fc(tau1, -1) - mpf(7)/3*Fc(tau1, 1) - 1j*pi
check('(d) F-(1) - (7/3) F+(1) - i*pi = %s' % mp.nstr(abs(r), 5), abs(r) < mpf(10)**-45)
worst = 0
for th in ['0.4', '1.0', '1.7']:
    tau = mpc(M('real(1/6+exp(I*%s)/6)' % th), M('imag(1/6+exp(I*%s)/6)' % th))
    worst = max(worst, abs(im(Fc(tau, 1))), abs(-im(Fc(tau, -1))/pi + mpf(1)/9))
check('(d) below the band (|tau - 1/6| = 1/6): N+ = 0 and N- = -1/9 (max deviation %s)' % mp.nstr(worst, 3), worst < mpf(10)**-35)

# (e) triple point
check('(e) Cl(-1848) = (Z/2)^3 and its classes are the ambiguous forms [Q,0,462/Q], Q | 462, Q < 462/Q',
      G('quadclassunit(-1848).cyc == [2,2,2]') and
      G('my(S=Set(), A=Set([qfbred(Qfb(Q,0,462/Q)) | Q<-divisors(462), Q^2 < 462])); #A == 8'))
pairs = [(1,-1848),(8,-231),(-3,616),(-7,264),(-11,168),(21,-88),(33,-56),(77,-24)]
def wtw(a, D):
    return int(G('ellrootno(ellinit(%s))' % a)) if D == 1 else int(G('ellrootno(ellinit(elltwist(ellinit(%s),%d)))' % (a, D)))
pat = {a: [wtw(a, d1)*wtw(a, d2) for d1, d2 in pairs] for a in ['[1,0,1,4,-6]', '[1,1,0,-11,0]']}
check('(e) genus sign pattern of 14a1 = 33a1 = ++--++-- : %s' % pat, pat['[1,0,1,4,-6]'] == pat['[1,1,0,-11,0]'] == [1,1,-1,-1,1,1,-1,-1])
def rk(a, D): return [int(v) for v in G('ellrank(ellinit(ellminimalmodel(ellinit(elltwist(ellinit(%s),%d)))))[1..2]' % (a, D))]
rq = (rk('[1,0,1,4,-6]', 8), rk('[1,0,1,4,-6]', -231)); rl = (rk('[1,1,0,-11,0]', 8), rk('[1,1,0,-11,0]', -231))
check('(e) b-channel (8,-231): ranks 14a1 %s, 33a1 %s (quark 0+2, lepton 0+0)' % (rq, rl), rq == ([0,0],[2,2]) and rl == ([0,0],[0,0]))
print('%d/%d checks passed' % (sum(ok), len(ok)))
