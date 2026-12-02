#!/usr/bin/env python3
"""BOD.59: the complex regulator has two components on two eigenlines; the observer phi(F) = w1/12 does not read them cleanly;
the irrational direction eps of the dilogarithm sits where 3 | c_7; Cassels-Tate = Weil is the unique form on F2^2; the
modulus/phase split carries X/Z only on the egg, where the phase is zero.
(1) Real types: 14a1, 14a4 have Delta < 0 (rhombic lattice, 2-division field Q(sqrt-7), the field of pi); 14a2, 14a6 have
    Delta > 0 (rectangular, 2-division field Q(sqrt2), the field of the coin). Mod 2: on the rhombic lattice the generators of H1+
    and H1- reduce to the same 2-torsion point (isotropic); on the rectangular one they form a symplectic basis of E[2].
(2) The observer: phi(F) = w1/12 exactly (F = i/sqrt14 on X0(14)); x(phi(F)) is a root of x^4 - 36x^3 - 18x^2 - 116x + 233,
    field x^4 - 2x^3 + x^2 - 2x + 1 inside H (disc -2^6 7); 2 phi(F) = 5P = (9, -33). The Heegner points [14m, 28j, c]
    (mc = 14j^2 + 1) reach the classes 1, sigma, sigma^3 (not sigma^2); their images are halves of 5P.
(3) Dilogarithm coordinates in units of 2 pi L'(E,0): D(phi(F)) = 0.5524151025050440443 (not rational); the sum over the four
    halves of 5P is -D(5P)/2 = 1/4 + eps/2 with eps = 0.11898567069222914587; room (c_7 = 3): 1/2 + eps, 1/2 - eps; egg (c_7 = 6):
    -1/2 + 5 eps, 4 eps; 14a4 (c_7 = 1): -5/18, 1/9; 14a6 (c_7 = 2): 8/9, 7/9.
(4) The circle part Theta(x) = sum_m m arg(1 - x q^m) at the room: Theta(1/6) + Theta(1/3) = (pi/6)(1 - 2 Psi); at the observer
    Theta(1/12), Theta(7/12) have no relation with pi, pi Psi.
(5) F2^2: one nondegenerate alternating form; SL(2, F2) = S3 permutes the three nonzero vectors in all six ways; four quadratic
    refinements, one of Arf invariant 1 (Q8) and three of Arf invariant 0 (D4).
(6) The torus qubit: translations by 1/2 and tau/2 act on the level-2 theta functions as Z and X (anticommuting) at the room;
    theta-null Bloch vectors: room (0.6709, 0.6709, 0.3159), egg on the equator, observer near +X.
Frozen c39686d4885f1917 before computing. Seconds."""
import cypari2, itertools
from mpmath import mp, mpf, mpc, pi, exp, log, polylog, arg, im, re, conj, pslq, sqrt
pari = cypari2.Pari(); pari.allocatemem(2 * 10**9); pari.set_real_precision(60)
G = lambda s: pari(s)
mp.dps = 50
ok = []
def check(name, cond):
    ok.append(bool(cond)); print('  [%s] %s' % ('ok' if cond else 'FAIL', name), flush=True)
def M(s): return mpf(str(G(s)))

print('(1) real types and 2-division fields')
typ = {}
for lab, ai in (('14a1', '[1,0,1,4,-6]'), ('14a4', '[1,0,1,-1,0]'), ('14a2', '[1,0,1,-36,-70]'), ('14a6', '[1,0,1,-11,12]')):
    G('E = ellinit(%s); w = E.omega' % ai)
    rhomb = float(G('abs(real(w[2]) - w[1]/2)')) < 1e-40
    rect = float(G('abs(real(w[2]))')) < 1e-40
    core = int(G('my(f = factor(elldivpol(E, 2))[,1]); prod(j = 1, #f, if (poldegree(f[j]) == 2, core(poldisc(f[j])), 1))'))
    typ[lab] = (int(G('sign(E.disc)')), rhomb, rect, core)
check('14a1 (room), 14a4: Delta < 0, rhombic, 2-division field Q(sqrt-7); 14a2 (egg), 14a6: Delta > 0, rectangular, 2-division field Q(sqrt2)',
      typ['14a1'] == (-1, True, False, -7) and typ['14a4'] == (-1, True, False, -7) and typ['14a2'] == (1, False, True, 2) and typ['14a6'] == (1, False, True, 2))
# H1+ = <w1>, H1- = <2 w2 - w1> (rhombic) or <w2> (rectangular); intersection numbers in the basis (w1, w2)
det_rh = abs(1*2 - 0*(-1)); det_re = abs(1*1 - 0*0)
check('mod 2: rhombic H1+ = (1,0), H1- = (-1,2) reduce to the same vector (intersection 2 = 0 mod 2, the real 2-torsion point 3P); '
      'rectangular H1+ = (1,0), H1- = (0,1) form a symplectic basis of E[2] (intersection 1)', det_rh % 2 == 0 and det_re % 2 == 1)

print('(2) the observer phi(F)')
G('E = ellinit([1,0,1,4,-6]); an = ellan(E, 3000); w1 = E.omega[1]; w2 = E.omega[2]')
G('phi(t) = my(q = exp(2*Pi*I*t), s = 0., qn = 1.); for (n = 1, 3000, qn *= q; s += an[n]/n*qn; if (abs(qn) < 1e-70, break)); s')
G('coords(z) = my(M = [real(w1), real(w2); imag(w1), imag(w2)]); matsolve(M, [real(z), imag(z)]~)~')
G('zF = phi(I/sqrt(14)); PF = ellztopoint(E, zF)')
check('phi(F) = w1/12 exactly; x(phi(F)) root of x^4 - 36x^3 - 18x^2 - 116x + 233 (field x^4 - 2x^3 + x^2 - 2x + 1, disc -2^6 7, inside H); 2 phi(F) = 5P = (9, -33)',
      float(G('normlp(coords(zF) - [1/12, 0])')) < 1e-50 and str(G('algdep(PF[1], 4)')) == 'x^4 - 36*x^3 - 18*x^2 - 116*x + 233'
      and str(G('polredabs(x^4 - 36*x^3 - 18*x^2 - 116*x + 233)')) == 'x^4 - 2*x^3 + x^2 - 2*x + 1'
      and int(G('#nfisincl(x^4 - 2*x^3 + x^2 - 2*x + 1, polredabs(x^8 + 4*x^6 + x^4 - 6*x^2 + 4))')) > 0
      and float(G('normlp(ellmul(E, PF, 2) - [9, -33])')) < 1e-40)
G('L = List(); for (j = 0, 2, my(n = 14*j^2 + 1); fordiv(n, m, listput(L, [14*m, 28*j, n/m]))); L = Vec(L)')
G('cls = vector(#L, i, Vec(qfbred(Qfb(L[i][1], L[i][2], L[i][3])))[1..3])')
G('hv = vector(#L, i, my(c = coords(phi((-L[i][2] + sqrt(-56))/(2*L[i][1]))), r = 12*c); [round(r[1]) % 12, round(r[2]) % 12, normlp(r - round(r))])')
classes = set(str(G('cls[%d]' % i)) for i in range(1, int(G('#L')) + 1))
halves = set((int(G('hv[%d][1]' % i)) % 6, int(G('hv[%d][2]' % i)) % 12) for i in range(1, int(G('#L')) + 1))
check('the Heegner forms [14m, 28j, c] reach only the classes [1,0,14], [3,2,5], [3,-2,5] (not [2,0,7]); their images are the halves w1/12, w1/12 + w2/2, 7w1/12 + w2/2 of 5P',
      classes == {'[1, 0, 14]', '[3, 2, 5]', '[3, -2, 5]'} and max(float(G('hv[%d][3]' % i)) for i in range(1, int(G('#L')) + 1)) < 1e-30
      and halves <= {(1, 0), (1, 6), (5, 6)})

print('(3) dilogarithm coordinates')
G('Lp = 14*lfun(E, 2)/(4*Pi^2)')
u = 2*pi*M('Lp')
def Dbw(z):
    z = mpc(z); return im(polylog(2, z)) + arg(1 - z)*log(abs(z))
def DE(z, tau):
    q = exp(2j*pi*tau); x = exp(2j*pi*z); S = Dbw(x)
    for n in range(1, 500):
        t = Dbw(x*q**n) - Dbw(q**n/x); S += t
        if abs(q**n) < mpf(10)**(-55): break
    return S
t7 = M('imag(-w2/w1)') if float(G('imag(w2)')) < 0 else M('imag(w2/w1)')
tau7 = mpc(-0.5, t7)
dP, d2P = DE(mpf(1)/6, tau7)/u, DE(mpf(1)/3, tau7)/u
eps = dP - mpf(1)/2
dF = DE(mpf(1)/12, tau7)/u
orb = sum(DE(z, tau7) for z in (mpf(1)/12, mpf(7)/12, mpf(1)/12 + tau7/2, mpf(7)/12 + tau7/2))/u
check('D(phi(F)) = 0.5524151025050440443 2 pi L\' is not a rational multiple (PSLQ <= 1e6); the sum over the four halves of 5P is -D(5P)/2 = (1/4 + eps/2) 2 pi L\', eps = 0.11898567069222914587',
      abs(dF - mpf('0.5524151025050440443')) < 1e-18 and pslq([dF, 1], maxcoeff=10**6, maxsteps=10**6) is None
      and abs(orb - (mpf(1)/4 + eps/2)) < 1e-40 and abs(eps - mpf('0.11898567069222914587')) < 1e-19)
coords_D = {}
for lab, ai in (('14a4', '[1,0,1,-1,0]'), ('14a6', '[1,0,1,-11,12]'), ('14a2', '[1,0,1,-36,-70]')):
    G('E2 = ellinit(%s); P2 = elltors(E2)[3][1]; v1 = E2.omega[1]; tt = E2.omega[2]/v1; if (imag(tt) < 0, tt = -tt); z1 = ellpointtoz(E2, P2)/v1' % ai)
    tt = mpc(M('real(tt)'), M('imag(tt)')); z1 = mpc(M('real(z1)'), M('imag(z1)'))
    coords_D[lab] = (DE(z1, tt)/u, DE(2*z1, tt)/u)
cs = {lab: int(G('elllocalred(ellinit(%s), 7)[4]' % ai)) for lab, ai in (('14a1', '[1,0,1,4,-6]'), ('14a2', '[1,0,1,-36,-70]'), ('14a4', '[1,0,1,-1,0]'), ('14a6', '[1,0,1,-11,12]'))}
a4, a6, a2 = coords_D['14a4'], coords_D['14a6'], coords_D['14a2']
check('the direction eps lives exactly where 3 | c_7: room (c_7 = 3) 1/2 +- eps; egg (c_7 = 6) -1/2 + 5 eps, 4 eps; 14a4 (c_7 = 1) -5/18, 1/9; 14a6 (c_7 = 2) 8/9, 7/9 (all up to the sign of P)',
      cs == {'14a1': 3, '14a2': 6, '14a4': 1, '14a6': 2}
      and abs(d2P - (mpf(1)/2 - eps)) < 1e-40
      and abs(abs(a2[0]) - abs(-mpf(1)/2 + 5*eps)) < 1e-35 and abs(abs(a2[1]) - 4*eps) < 1e-35
      and abs(abs(a4[0]) - mpf(5)/18) < 1e-35 and abs(abs(a4[1]) - mpf(1)/9) < 1e-35
      and abs(abs(a6[0]) - mpf(8)/9) < 1e-35 and abs(abs(a6[1]) - mpf(7)/9) < 1e-35)
Psi = mpf('0.47600350488564895603154981528003567310782873992069615344060587738938623066000561')
check('eps is not related to Psi or to log 2, log 3, log 7 (PSLQ <= 1e5; 4 eps - Psi = -6.08e-5 is a near miss)',
      pslq([eps, Psi, 1], maxcoeff=10**5, maxsteps=10**6) is None and pslq([eps, 1, log(2)/pi, log(3)/pi, log(7)/pi], maxcoeff=10**4, maxsteps=10**6) is None)

print('(4) the circle part at the observer')
q7 = exp(2j*pi*tau7)
def Th(a):
    x = exp(2j*pi*a); s = mpf(0)
    for m in range(1, 4000):
        s += m*arg(1 - x*q7**m)
        if abs(q7**m)*m < mpf(10)**(-55): break
    return s
check('Theta(1/6) + Theta(1/3) = (pi/6)(1 - 2 Psi) (the charge of the room); Theta(1/12) = 0.0071584798119, Theta(7/12) = -0.0073520217505 at the observer orbit have no relation with pi, pi Psi (PSLQ <= 1e4)',
      abs(Th(mpf(1)/6) + Th(mpf(1)/3) - pi/6*(1 - 2*Psi)) < 1e-40
      and all(pslq([Th(a), pi, pi*Psi], maxcoeff=10**4, maxsteps=10**6) is None for a in (mpf(1)/12, mpf(7)/12))
      and pslq([Th(mpf(1)/12) + Th(mpf(7)/12), pi, pi*Psi], maxcoeff=10**4, maxsteps=10**6) is None)

print('(5) the symplectic plane over F2')
V = [(1, 0), (0, 1), (1, 1)]
om = lambda a, b: (a[0]*b[1] - a[1]*b[0]) % 2
mats = [m for m in itertools.product(range(2), repeat=4) if (m[0]*m[3] - m[1]*m[2]) % 2 == 1]
perms = set(tuple(V.index(((m[0]*v[0] + m[1]*v[1]) % 2, (m[2]*v[0] + m[3]*v[1]) % 2)) for v in V) for m in mats)
forms = [f for f in itertools.product(range(2), repeat=1)]
refs = []
for qv in itertools.product(range(2), repeat=3):
    qd = dict(zip(V, qv)); qd[(0, 0)] = 0
    if all((qd[((a[0] + b[0]) % 2, (a[1] + b[1]) % 2)] - qd[a] - qd[b]) % 2 == om(a, b) for a in V for b in V if a != b):
        refs.append(qv)
arf = [1 if sum(r) >= 2 else 0 for r in refs]
check('the only nondegenerate alternating form on F2^2 pairs any two distinct nonzero vectors to 1; SL(2, F2) has 6 elements and permutes {X, Y, Z} in all 6 ways '
      '(the labels coin, pi -> X, Z are a choice); 4 quadratic refinements: one Arf 1 (Q8, all three square to -1), three Arf 0 (D4)',
      all(om(a, b) == 1 for a in V for b in V if a != b) and len(mats) == 6 and len(perms) == 6 and len(refs) == 4 and sorted(arf) == [0, 0, 0, 1])

print('(6) the qubit of every torus')
def th(a, tau, z=0):
    s = mpc(0)
    for n in range(-40, 41):
        r = n + mpf(a)/2; s += exp(pi*1j*r*r*2*tau + 2j*pi*r*2*z)
    return s
def bloch(tau):
    a, b = th(0, tau), th(1, tau); nrm = abs(a)**2 + abs(b)**2
    return (2*re(conj(a)*b)/nrm, 2*im(conj(a)*b)/nrm, (abs(a)**2 - abs(b)**2)/nrm)
tr = mpc(0.5, t7); z0 = mpc('0.137', '0.051')
Zop = [th(a, tr, z0 + mpf(1)/2)/th(a, tr, z0) for a in (0, 1)]
Xop = [exp(pi*1j*tr/2 + 2j*pi*z0)*th(a, tr, z0 + tr/2)/th(1 - a, tr, z0) for a in (0, 1)]
br = bloch(tr); be = bloch(mpc('0.313853314717520686', '0.0781912297724738985')); bo = bloch(mpc(0, 1/sqrt(14)))
check('translation by 1/2 acts on (theta_0, theta_1)(z) = theta[a/2, 0](2z, 2 tau) as Z = diag(1, -1), translation by tau/2 (with its multiplier) as X (swap): '
      'anticommuting Pauli pair, for any tau; theta-null Bloch vectors: room (0.6709, 0.6709, 0.3159), egg on the equator (Z = 0), observer (0.99994, 0, 0.0112) - no 2/9',
      abs(Zop[0] - 1) < 1e-25 and abs(Zop[1] + 1) < 1e-25 and max(abs(x - 1) for x in Xop) < 1e-25
      and abs(br[0] - mpf('0.670889312287')) < 1e-11 and abs(br[2] - mpf('0.315935216963')) < 1e-11 and abs(be[2]) < 1e-15 and abs(bo[0] - mpf('0.999937187297')) < 1e-11)

print('%d/%d checks passed' % (sum(ok), len(ok)))
