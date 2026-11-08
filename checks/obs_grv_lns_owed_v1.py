"""obs_grv_lns_owed_v1.py -- checks for T claims of theory/OBS_observers.md, GRV_gravity.md and LNS_lens.md that had no covering
check (audit of 11-08).  Expected values are the numbers and forms exactly as stated in the files; nothing was adjusted to pass.
A FAIL means the stated claim disagrees with the computation (the line is kept, the main session decides).

Blocks (ordered by cost):
  GRV.10 (numerics of G(theta), theta = 1 rad), GRV.15 (Birkhoff ODE and isotropic Schwarzschild Ricci = 0),
  OBS.01 (sky algebras by Hilbert symbols, k_B^2 = -196), OBS.20 (right-angled pentagon: sides, vertex discriminants,
  Napier legs, sinh^2, trace 4/sqrt3), LNS.13 (16-state table), LNS.14 (mu21/mu49 orbits, Klein quartic over F8, Sylow Frobenius),
  LNS.07 (affine structures, 3 of 168, W(S), <t,r,c>), LNS.02 (Paley designs, orbitals 6/30/30, Legendre chirality),
  OBS.21 (Galois, forms, Frobenius on primes l < 2000), OBS.30 (Cox identity, u(tau_F), tower, D4, family scan, tower-law h(H)),
  OBS.31 (primes over 7 in H, gauge bit, p3 swap), LNS.06 (Molien series, point counts for CM triad),
  LNS.10 (M24 from the Golay code: 3A centraliser, sextets, 4096 = 2048 + 2048, hexacode, 12 frame classes).
Not covered here (see the report): OBS.03 irreducibility, GRV.04 Regge numbers, GRV.15 Petrov ranks and Kerr, the G-in-H count
of the tower law (9/9), OBS.30 tower-law h(H) = 1 for -295 and -632 (file states it only for -95).
Run: OMP_NUM_THREADS=1 python3 checks/obs_grv_lns_owed_v1.py   (cypari2, sympy, mpmath, numpy; a few minutes, < 2 GB)
"""
import time, itertools, math, random
from fractions import Fraction as Fr
from collections import Counter
import numpy as np
import sympy as sp
import mpmath as mp
import cypari2

T0 = time.time()
ok = []
def check(name, cond):
    ok.append(bool(cond))
    print(('PASS ' if cond else 'FAIL ') + name, flush=True)
def guarded(name, fn):
    try:
        res = fn()
    except Exception as ex:                      # a crash is reported as FAIL, not hidden
        check(name + '  [exception: %r]' % (ex,), False)
        return
    check(name, res)
def note(s):
    print('     note: ' + s, flush=True)

pari = cypari2.Pari(); pari.allocatemem(10**9); pari('default(realprecision, 60)')
gp = lambda s: pari(s)
def pfr(x):                      # exact rational from a PARI value
    return Fr(str(x))

# =====================================================================================================
print('== GRV.10 (numerics at theta = 1 rad) ==')
def g10():
    th = mp.mpf(1)
    G = (1 + 2*mp.cos(th))/3
    xi = -1/mp.log(G); G0 = (1 + G)/(1 - G); G2 = 2*G*(1 + G)/(1 - G)**3
    # also the channel itself on vector operators of spin 1: eigenvalue of the mean of Ad(e^{+-i theta J_a})
    J = [np.array(m, complex) for m in ([[0,1,0],[1,0,1],[0,1,0]], [[0,-1j,0],[1j,0,-1j],[0,1j,0]], [[1,0,0],[0,0,0],[0,0,-1]])]
    J[0] = J[0]/np.sqrt(2); J[1] = J[1]/np.sqrt(2)
    from scipy.linalg import expm
    def Phi(O):
        out = 0
        for a in range(3):
            for sg in (1, -1):
                U = expm(-1j*sg*float(th)*J[a]); out = out + U @ O @ U.conj().T
        return out/6
    ev = []
    for b in range(3):
        Y = Phi(J[b]); ev.append((np.trace(Y @ J[b])/np.trace(J[b] @ J[b])).real)
    print('     G(1) = %s, xi = %s, G0 = %s, G2 = %s, spin-1 channel eigenvalues %s' % (mp.nstr(G, 10), mp.nstr(xi, 6), mp.nstr(G0, 6), mp.nstr(G2, 6), np.round(ev, 8)))
    return (abs(G - mp.mpf('0.693535')) < 5e-7 and abs(xi - mp.mpf('2.73')) < 5e-3 and abs(G0 - mp.mpf('5.53')) < 5e-3 and
            abs(G2 - mp.mpf('81.6')) < 5e-2 and all(abs(e - float(G)) < 1e-12 for e in ev))
guarded('GRV.10: G(theta) = (1 + 2 cos theta)/3 at theta = 1: 0.693535, xi = 2.73, G0 = 5.53, G2 = 81.6 (and = the spin-1 channel eigenvalue)', g10)

print('== GRV.15 (Birkhoff, isotropic Schwarzschild) ==')
def g15a():
    r, M, a, b = sp.symbols('r M a b', positive=True)
    u = sp.Function('u')
    # phi'' = -2 phi'/r - phi'^2/2 with phi = 2 ln u:  u'' = -2u'/r  => u = a + b/r
    phi = 2*sp.log(a + b/r)
    ode = sp.simplify(sp.diff(phi, r, 2) + 2*sp.diff(phi, r)/r + sp.diff(phi, r)**2/2)
    sol = sp.dsolve(sp.Eq(u(r).diff(r, 2), -2*u(r).diff(r)/r), u(r))
    h = sp.exp(phi)       # phi = ln h  (h = (a + b/r)^2); h -> 1 at infinity: a = 1, b = M/2
    return ode == 0 and sp.simplify(h.subs({a: 1, b: M/2}) - (1 + M/2/r)**2) == 0 and ('C1' in str(sol))
guarded('GRV.15: Birkhoff ODE phi\'\' = -2phi\'/r - phi\'^2/2 for phi = ln h is solved exactly by h = (a + b/r)^2, i.e. h = (1 + M/2r)^2', g15a)
def g15b():
    t, r, th, ph, m = sp.symbols('t r theta phi m', positive=True)
    X = [t, r, th, ph]
    psi = 1 + m/r; N = (1 - m/r)/(1 + m/r)
    g = sp.diag(-N**2, psi**4, psi**4*r**2, psi**4*r**2*sp.sin(th)**2); gi = g.inv()
    Gam = [[[sum(gi[a, d]*(sp.diff(g[d, b], X[c]) + sp.diff(g[d, c], X[b]) - sp.diff(g[b, c], X[d])) for d in range(4))/2
             for c in range(4)] for b in range(4)] for a in range(4)]
    def Ric(b, c):
        e = 0
        for a in range(4):
            e += sp.diff(Gam[a][b][c], X[a]) - sp.diff(Gam[a][b][a], X[c])
            for d in range(4):
                e += Gam[a][a][d]*Gam[d][b][c] - Gam[a][c][d]*Gam[d][b][a]
        return sp.simplify(e)
    return all(Ric(b, b) == 0 for b in range(4))
guarded('GRV.15: G_mu_nu = 0 (Ricci diagonal = 0) for ds^2 = -((1-m/r)/(1+m/r))^2 dt^2 + (1+m/r)^4 dx^2 with h = (1+m/r)^2, m = M/2', g15b)
note('GRV.15 Petrov ranks 6/2/1 and "Kerr only at theta = pi/2": the file does not define the matricization / Kerr tensors; not done')

# =====================================================================================================
note('OBS.03 (irreducibility of the gravity lattice in PGL2(Q3) x PGL2(Q7)) and GRV.04 (Regge numbers: 3D L = 16, 1.2%; 4D 0.2470, 0.4889): the files give no finite or rerunnable definition; not done')
print('== OBS.01 (sky algebras, geometric reading) ==')
def ram(b):
    bad = [p for p in sp.primefactors(2*3*7*abs(b)) if int(gp('hilbert(-14,%d,%d)' % (b, p))) == -1]
    if int(gp('hilbert(-14,%d,0)' % b)) == -1: bad.append('oo')
    return bad
tab = {1: [], -1: [7, 'oo'], -2: [7, 'oo'], -7: [7, 'oo'], -14: [7, 'oo'], -3: [2, 'oo'], 3: [2, 7], 6: [2, 7], 21: [2, 7], -6: [2, 'oo']}
for b, exp in tab.items():
    guarded('OBS.01: Hilbert symbols (-14, %d): ramified at %s' % (b, exp), lambda b=b, exp=exp: ram(b) == exp)
def obs01_gen():
    w = sp.sqrt(-14)
    I_ = sp.Matrix([[w, 0], [0, -w]]); Jm = sp.Matrix([[0, -1], [14, 0]]); K = I_*Jm
    return (sp.simplify(I_*I_ + 14*sp.eye(2)) == sp.zeros(2) and sp.simplify(Jm*Jm + 14*sp.eye(2)) == sp.zeros(2) and
            sp.simplify(I_*Jm + Jm*I_) == sp.zeros(2) and sp.simplify(K*K + 196*sp.eye(2)) == sp.zeros(2))
guarded('OBS.01: in F\'s sky i_B = sqrt(-14), j_B = Fricke: i^2 = j^2 = -14, ij = -ji, k_B = i_B j_B has k_B^2 = -196', obs01_gen)
def obs01_order():
    a1, a2, b1, b2, c1, c2, d1, d2, B = sp.symbols('a1 a2 b1 b2 c1 c2 d1 d2 B', real=True)
    w = sp.sqrt(14)*sp.I
    A = a1 + a2*w; Bq = b1 + b2*w; C = c1 + c2*w; D = d1 + d2*w
    cj = lambda z: sp.conjugate(z)
    M1 = sp.Matrix([[A, Bq], [-B*cj(Bq), cj(A)]]); M2 = sp.Matrix([[C, D], [-B*cj(D), cj(C)]])
    P = (M1*M2).applyfunc(sp.expand)
    return sp.simplify(P[1, 1] - sp.conjugate(P[0, 0])) == 0 and sp.simplify(P[1, 0] + B*sp.conjugate(P[0, 1])) == 0
guarded('OBS.01: matrices [[A, B], [-|b| conj(B), conj(A)]] over Z[sqrt-14] are closed under products (algebra K + Kj, j^2 = b)', obs01_order)

# =====================================================================================================
print('== OBS.20 (pentagon of mirrors) ==')
mp.mp.dps = 50
def pent():
    s1 = mp.log(mp.sqrt(8) + mp.sqrt(7)); s2 = mp.log(1 + mp.sqrt(2)); s3 = mp.log((2 + mp.sqrt(7))/mp.sqrt(3))
    s4 = mp.log(mp.sqrt(6) + mp.sqrt(7)); s5 = mp.log(3)/2
    S = [s1, s2, s3, s4, s5]
    res = {}
    # stated side data: 1/2 Reg Q(sqrt14) = ln(15+4sqrt14)/2, Reg Q(sqrt2) = ln(1+sqrt2), 1/2 Reg Q(sqrt42) = ln(13+2sqrt42)/2
    res['sides'] = (abs(2*s1 - mp.log(15 + 4*mp.sqrt(14))) < 1e-40 and abs(2*s4 - mp.log(13 + 2*mp.sqrt(42))) < 1e-40)
    # right-angled pentagon relation cosh s_i = sinh s_{i+2} sinh s_{i+3}
    res['pent'] = all(abs(mp.cosh(S[i]) - mp.sinh(S[(i+2) % 5])*mp.sinh(S[(i+3) % 5])) < 1e-40 for i in range(5))
    res['sinh'] = (abs(mp.sinh(s1)**2 - 7) < 1e-40 and abs(mp.sinh(s2) - 1) < 1e-40 and abs(mp.sinh(s4)**2 - 6) < 1e-40 and
                   abs(mp.sinh(s5)**2 - mp.mpf(2)/6) < 1e-40 and abs(mp.exp(2*s5) - 3) < 1e-40)
    res['trace'] = abs(2*mp.cosh(s5) - 4/mp.sqrt(3)) < 1e-40
    # build the pentagon from F = i/sqrt14 going along the Fricke circle toward P7 and test the vertices
    A = lambda s: mp.matrix([[mp.exp(s/2), 0], [0, mp.exp(-s/2)]])
    R = lambda t: mp.matrix([[mp.cos(t/2), mp.sin(t/2)], [-mp.sin(t/2), mp.cos(t/2)]])
    mob = lambda g, z: (g[0, 0]*z + g[0, 1])/(g[1, 0]*z + g[1, 1])
    y0 = 1/mp.sqrt(14); Ma = mp.matrix([[mp.sqrt(y0), 0], [0, 1/mp.sqrt(y0)]])
    P7 = (-7 + 1j*mp.sqrt(7))/28
    found = None
    for al in (mp.pi/2, -mp.pi/2):
        for tu in (mp.pi/2, -mp.pi/2):
            g = Ma*R(al); g0 = g; V = []
            for s in S:
                g = g*A(s); V.append(mob(g, 1j)); g = g*R(tu)
            closed = max(abs(g[i, j] - g0[i, j]) for i in range(2) for j in range(2)) < 1e-30 or max(abs(g[i, j] + g0[i, j]) for i in range(2) for j in range(2)) < 1e-30
            V = [mob(g0, 1j)] + V[:4] if False else V
            # vertices: V_k = end of side k, so vertex list (F, P7, V3, V4, V5) = [start] + ends of sides 1..4
            verts = [mob(g0, 1j)] + V[:4]
            if closed and abs(verts[1] - P7) < 1e-30:
                found = verts
    res['closed'] = found is not None
    def disc(z):
        x, y = z.real, z.imag
        for Aq in range(1, 2000):
            B = -2*Aq*x
            if abs(B - mp.nint(B)) > 1e-25: continue
            B = int(mp.nint(B)); C = (B*B + 4*Aq*Aq*y*y)/(4*Aq)
            if abs(C - mp.nint(C)) > 1e-25: continue
            C = int(mp.nint(C))
            if math.gcd(math.gcd(Aq, abs(B)), abs(C)) == 1: return B*B - 4*Aq*C
        return None
    res['D'] = [disc(z) for z in found] if found else None
    return res, found
def g20a():
    res, found = pent()
    print('     pentagon:', {k: v for k, v in res.items()})
    if found: print('     vertices:', [mp.nstr(z, 12) for z in found])
    return res
r20, f20 = pent()
check('OBS.20: sides 1/2 Reg Q(sqrt14) = ln(sqrt8+sqrt7), Reg Q(sqrt2) = ln(1+sqrt2), 1/2 Reg Q(sqrt42) = ln(sqrt6+sqrt7) (exact)', r20['sides'])
check('OBS.20: the five listed sides (ln(sqrt8+sqrt7), ln(1+sqrt2), ln((2+sqrt7)/sqrt3), ln(sqrt6+sqrt7), 1/2 ln3) obey the right-angled pentagon relation cosh s_i = sinh s_{i+2} sinh s_{i+3}', r20['pent'])
check('OBS.20: sinh a = sqrt7, sinh b = 1, sinh^2 d = 6, sinh^2 e = 2/6, e^{2e} = 3 (d = 4th side, e = 5th side)', r20['sinh'])
check('OBS.20: trace of n o g4 = 2 cosh(1/2 ln3) = 4/sqrt3; its square has trace 10/3, not an algebraic integer (Takeuchi: not arithmetic)',
      r20['trace'] and (Fr(16, 3) - 2) == Fr(10, 3) and Fr(10, 3).denominator != 1)
check('OBS.20: the pentagon with these sides, started at F = i/sqrt14 along the Fricke circle, closes and has P7 = (-7 + i sqrt7)/28 as its 2nd vertex', r20['closed'])
check('OBS.20: vertex discriminants (F, P7, V3, V4, V5) = -56, -7, -56, -24, -168   [computed: %s]' % (r20['D'],), r20['D'] == [-56, -7, -56, -24, -168])
def napier():
    A_ = sp.pi/4; Bq = sp.atan(sp.sqrt(7))                    # angles 45 deg and the bit (tan = sqrt7)
    c = sp.acos(sp.cot(A_)*sp.cot(Bq))                         # cos c = cot A cot B
    a = sp.acos(sp.cos(A_)/sp.sin(Bq)); b = sp.acos(sp.cos(Bq)/sp.sin(A_))
    return (sp.simplify(sp.cos(c) - 1/sp.sqrt(7)) == 0 and sp.simplify(sp.cos(a) - 2/sp.sqrt(7)) == 0 and sp.simplify(b - sp.pi/3) == 0)
guarded('OBS.20: Napier: right spherical triangle with angles 45 deg and the bit: hypotenuse arccos(1/sqrt7), legs arccos(2/sqrt7) and exactly 60 deg', napier)

# =====================================================================================================
print('== LNS.13 (16-state table) ==')
def lns13():
    # H*(E): (deg, p_E, mult); H*(X): (deg, p, q, mult)
    E = [(0, 0, 1), (1, 1, 1), (1, 0, 1), (2, 1, 1)]
    X = [(0, 0, 0, 1), (1, 1, 0, 3), (1, 0, 1, 3), (2, 1, 1, 1)]
    st = []
    for (de, pe, me) in E:
        for (dx, px, qx, mx) in X:
            if (de + px) % 2 == 0:
                Y = Fr(de, 2) - Fr(px + 2*qx, 3); Q = pe - Fr(px + 2*qx, 3); BL = (1 - dx) + Fr(px - qx, 3)
                st.append((Y, Q, BL, dx, mx*me, de, px, qx))
    n = sum(s[4] for s in st)
    TrY = sum(s[0]*s[4] for s in st); TrY3 = sum(s[0]**3*s[4] for s in st)
    # gauge anomalies: left-handed Weyl fields; SU(2) doublets = H^1(E) tensored; colour = H^{1,0}, H^{0,1} (mult 3)
    su2 = sum(s[0]*s[4] for s in st if s[5] == 1)/2          # sum Y over doublet components times index 1/2
    su3 = sum(s[0]*s[4]/3 for s in st if s[3] == 1)/2          # colour (anti)triplets: sum Y over triplets times index 1/2
    kos = all(((-1)**s[3] == -1) == (s[6] + s[7] == 1) for s in st)    # quarks have odd X-degree
    Qs = Counter((s[0], s[1], s[2], s[4]) for s in st)
    expect = {(Fr(1, 6), 1, Fr(1, 3), 3): 1, (Fr(1, 6), 0, Fr(1, 3), 3): 1}
    print('     16-state table (Y, Q, B-L, mult):', sorted(Qs))
    return n == 16 and TrY == 0 and TrY3 == 0 and su2 == 0 and su3 == 0, kos, st
r13, kos13, st13 = lns13()
check('LNS.13: 16 states; Tr Y = Tr Y^3 = SU(2)^2 Y = SU(3)^2 Y = 0 on the table', r13)
check('LNS.13: Koszul sign (-1)^{deg_X} = -1 on all quark fields (Q_L, u^c, d^c), +1 on all lepton fields (L, nu^c, e^c)',
      all((s[3] % 2 == 1) == (s[6] + s[7] > 0 and s[5] != -1 and (s[5] == 1 and s[6] == 1 and s[7] == 0 or s[5] in (0, 2) and s[6] == 0 and s[7] == 1)) for s in st13) and
      all(((s[3] % 2 == 1) and s[2] in (Fr(1, 3), -Fr(1, 3))) or ((s[3] % 2 == 0) and s[2] in (1, -1)) for s in st13))
# quarks have |B-L| = 1/3, leptons |B-L| = 1: the second line ties the Koszul sign to B - L

# =====================================================================================================
print('== LNS.14 (mu21, mu49, Klein quartic over F8, Sylow Frobenius) ==')
def orbits(n, excl):
    seen, orbs = set(), []
    for y in range(n):
        if y in seen or y % excl == 0: continue
        o = []; z = y
        while z not in o: o.append(z); z = (2*z) % n
        seen |= set(o); orbs.append(len(o))
    return sorted(orbs)
# mu_n elements y = zeta^y; mu_7 inside mu_n  = multiples of n/7
o21 = orbits(21, 3); o49 = orbits(49, 7)
check('LNS.14: y in mu21 \\ mu7 (14 elements): Frobenius y -> y^2 orbits 2 + 6 + 6   [computed %s]' % o21, o21 == [2, 6, 6])
check('LNS.14 (corrected 11-08): y in mu49 \\ mu7 has 42 elements in two Frobenius orbits of 21 (each defined over F_{2^21})   [computed: %d elements, orbit sizes %s]' % (sum(o49), o49), o49 == [21, 21])
# Klein quartic over F8
def klein8():
    # GF(8) = F2[a]/(a^3+a+1)
    def mul(x, y):
        r = 0
        for i in range(3):
            if (y >> i) & 1: r ^= x << i
        for i in (4, 3):
            if (r >> i) & 1: r ^= 0b1011 << (i - 3)
        return r
    MUL = [[mul(x, y) for y in range(8)] for x in range(8)]
    INV = [0] + [next(y for y in range(1, 8) if MUL[x][y] == 1) for x in range(1, 8)]
    pw = [1]
    for _ in range(6): pw.append(MUL[pw[-1]][2])
    zeta = lambda k: pw[k % 7]
    def cube(x): return MUL[MUL[x][x]][x]
    def F(v): x, y, z = v; return cube(x) and MUL[cube(x)][y] ^ MUL[cube(y)][z] ^ MUL[cube(z)][x] or (MUL[cube(y)][z] ^ MUL[cube(z)][x])
    def Fq(v):
        x, y, z = v
        return MUL[cube(x)][y] ^ MUL[cube(y)][z] ^ MUL[cube(z)][x]
    def norm(v):
        for c in v:
            if c: ic = INV[c]; return tuple(MUL[ic][t] for t in v)
    pts = {norm(v) for v in itertools.product(range(8), repeat=3) if any(v) and Fq(v) == 0}
    def matvec(Mx, v): return tuple(MUL[Mx[i][0]][v[0]] ^ MUL[Mx[i][1]][v[1]] ^ MUL[Mx[i][2]][v[2]] for i in range(3))
    def matmul(A_, B_): return tuple(tuple(MUL[A_[i][0]][B_[0][j]] ^ MUL[A_[i][1]][B_[1][j]] ^ MUL[A_[i][2]][B_[2][j]] for j in range(3)) for i in range(3))
    def nrm(Mx):
        for i in range(3):
            for j in range(3):
                if Mx[i][j]:
                    ic = INV[Mx[i][j]]; return tuple(tuple(MUL[ic][Mx[a][b]] for b in range(3)) for a in range(3))
    z_ = zeta
    g1 = tuple(tuple(d if i == j else 0 for j, d in enumerate((z_(1), z_(4), z_(2)))) for i in range(3))
    g2 = ((0, 1, 0), (0, 0, 1), (1, 0, 0))
    e1, e2, e3 = z_(1) ^ z_(6), z_(2) ^ z_(5), z_(4) ^ z_(3)
    g3 = ((e1, e2, e3), (e2, e3, e1), (e3, e1, e2))      # Elkies' involution (signs vanish in char 2; 1/sqrt(-7) = 1)
    def preserves(Mx):
        ratios = set()
        for v in itertools.product(range(8), repeat=3):
            if not any(v): continue
            a_ = Fq(matvec(Mx, v)); b_ = Fq(v)
            if b_ == 0:
                if a_ != 0: return False
            else:
                ratios.add(MUL[a_][INV[b_]])
        return len(ratios) <= 1
    gens = [nrm(g) for g in (g1, g2, g3)]
    pres = [preserves(g) for g in gens]
    ident = nrm(((1, 0, 0), (0, 1, 0), (0, 0, 1)))
    grp = {ident}; fr = [ident]
    while fr:
        nf = []
        for Mx in fr:
            for g in gens:
                N = nrm(matmul(g, Mx))
                if N not in grp: grp.add(N); nf.append(N)
        fr = nf
        if len(grp) > 1000: break
    def mpow(Mx, k):
        R_ = ident
        for _ in range(k): R_ = nrm(matmul(Mx, R_))
        return R_
    sylows = set()
    for Mx in grp:
        if Mx != ident and mpow(Mx, 7) == ident:
            sub = frozenset(mpow(Mx, k) for k in range(7)); sylows.add(sub)
    frob = lambda Mx: nrm(tuple(tuple(MUL[c][c] for c in row) for row in Mx))
    sl = sorted(sylows, key=lambda s: sorted(s))
    perm = []
    for S_ in sl:
        img = frozenset(frob(Mx) for Mx in S_)
        perm.append(sl.index(img))
    seen = set(); cyc = []
    for i in range(len(sl)):
        if i in seen: continue
        j = i; L = 0
        while j not in seen: seen.add(j); j = perm[j]; L += 1
        cyc.append(L)
    return len(pts), pres, len(grp), len(sl), sorted(cyc)
npts, pres, ngrp, nsyl, cyc = klein8()
check('LNS.14: the Klein quartic x^3y + y^3z + z^3x has 24 points over F8 (= 3 x (1 + 7))   [computed %d]' % npts, npts == 24)
check('LNS.14: Aut over F8 generated by diag(z,z^4,z^2), the cyclic shift and Elkies\' involution has order 168 with 8 Sylow-7 subgroups   [computed %d, %d; preserved: %s]' % (ngrp, nsyl, pres), ngrp == 168 and nsyl == 8 and all(pres))
check('LNS.14: Frobenius (entrywise squaring) permutes the 8 Sylow subgroups with cycle type 1 + 1 + 3 + 3   [computed %s]' % cyc, cyc == [1, 1, 3, 3])

# =====================================================================================================
print('== LNS.07 (affine structures on the quark lenses, s = 7) ==')
def perm_group(gens, n):
    ident = tuple(range(n)); grp = {ident}; fr = [ident]
    while fr:
        nf = []
        for p in fr:
            for g in gens:
                q = tuple(g[p[i]] for i in range(n))
                if q not in grp: grp.add(q); nf.append(q)
        fr = nf
    return grp
INFTY = 7
def mob_perm(f):                 # f: F7 -> F7 U {oo}; points 0..6, oo = 7
    return tuple(f(i) for i in range(8))
def tr(x): return INFTY if x == INFTY else (x + 1) % 7
def dil(x): return INFTY if x == INFTY else (2*x) % 7
def Sinv(x):
    if x == INFTY: return 0
    if x == 0: return INFTY
    return (-pow(x, -1, 7)) % 7
P7_ = [mob_perm(tr), mob_perm(dil), mob_perm(Sinv)]
G168 = perm_group(P7_, 8)
quarts = list(itertools.combinations(range(8), 4))
def orb(S_):
    return frozenset(frozenset(g[i] for i in S_) for g in G168)
orbs = []; seenq = set()
for qd in quarts:
    if frozenset(qd) in seenq: continue
    o = orb(qd); orbs.append(o); seenq |= o
sizes = sorted(len(o) for o in orbs)
def is_S348(blocks):
    cnt = Counter()
    for B in blocks:
        for t3 in itertools.combinations(sorted(B), 3): cnt[t3] += 1
    return len(blocks) == 14 and all(cnt[t3] == 1 for t3 in itertools.combinations(range(8), 3))
steiner = [o for o in orbs if len(o) == 14 and is_S348(o)]
unions = []
for k in range(1, len(orbs) + 1):
    for comb in itertools.combinations(orbs, k):
        U = frozenset().union(*comb)
        if is_S348(U): unions.append(U)
check('LNS.07: |PSL(2,7)| = 168 on P^1(F7); orbits on 4-subsets sizes %s; exactly two invariant Steiner systems S(3,4,8)   [computed %d]' % (sizes, len(unions)),
      len(G168) == 168 and len(unions) == 2)
# weight classes (origin oo): torus orbits {oo}, {1,2,4}, {3,5,6}, {0}
cls = [frozenset([INFTY]), frozenset([1, 2, 4]), frozenset([3, 5, 6]), frozenset([0])]
pres = [g for g in G168 if all(frozenset(g[i] for i in c) == c for c in cls)]
check('LNS.07: exactly 3 of the 168 elements preserve the Hamming-weight classes {oo}, {1,2,4}, {3,5,6}, {0}   [computed %d]' % len(pres), len(pres) == 3)
def lns07_struct():
    out = []
    for U in unions:
        add = lambda a, b: (a if b == INFTY else b if a == INFTY else
                            (next(c for c in range(8) if c not in (INFTY, a, b) and frozenset([INFTY, a, b, c]) in U) if a != b else INFTY))
        # vector addition with origin oo: a + b = c where {oo, a, b, c} is a block; a + a = oo
        def plus(a, b):
            if a == INFTY: return b
            if b == INFTY: return a
            if a == b: return INFTY
            return next(c for c in range(8) if c not in (INFTY, a, b) and frozenset([INFTY, a, b, c]) in U)
        s124 = plus(plus(1, 2), 4); s356 = plus(plus(3, 5), 6)
        w2a = {plus(1, 2), plus(1, 4), plus(2, 4)}; w2b = {plus(3, 5), plus(3, 6), plus(5, 6)}
        out.append(dict(U=U, plus=plus, s124=s124, s356=s356, w2a=w2a, w2b=w2b))
    return out
st07 = lns07_struct()
info = [(d['s124'], sorted(d['w2a']), d['s356'], sorted(d['w2b'])) for d in st07]
print('     per structure (1+2+4, pair sums of {1,2,4}, 3+5+6, pair sums of {3,5,6}):', info)
check('LNS.07: in an invariant structure with origin oo the torus orbit {1,2,4} is a basis: its weight-2 sums are {3,5,6} and the weight-3 vector is 0 (so classes = weights 0..3 = {oo},{1,2,4},{3,5,6},{0})',
      any(d['w2a'] == {3, 5, 6} and d['s124'] == 0 for d in st07))
# W(S), colour torus
def weilS(s):
    z = np.exp(2j*np.pi/s)
    F = np.array([[z**(x*y % s) for y in range(s)] for x in range(s)])/np.sqrt(s)
    Bo = np.zeros((s, (s-1)//2), complex); Be = np.zeros((s, (s+1)//2), complex)
    Be[0, 0] = 1
    for x in range(1, (s-1)//2 + 1):
        Bo[x, x-1] = 1/np.sqrt(2); Bo[s-x, x-1] = -1/np.sqrt(2)
        Be[x, x] = 1/np.sqrt(2); Be[s-x, x] = 1/np.sqrt(2)
    return F, Bo, Be
F7, Bo7, Be7 = weilS(7)
WS = 1j*F7
evo = np.sort_complex(np.round(np.linalg.eigvals(Bo7.conj().T @ WS @ Bo7), 8)); eve = np.round(np.linalg.eigvals(Be7.conj().T @ WS @ Be7), 8)
check('LNS.07: W(S) = iF on the odd half of C^7 has eigenvalues (-1, -1, 1); on the even half W(S)^2 = -1   [computed odd %s]' % np.round(evo, 4),
      sorted(np.round(evo.real, 6)) == [-1, -1, 1] and np.allclose(evo.imag, 0) and np.allclose(Be7.conj().T @ (WS @ WS) @ Be7, -np.eye(4)))
Pm = np.zeros((7, 7));
for x in range(7): Pm[(2*x) % 7, x] = 1
evt = np.linalg.eigvals(Bo7.conj().T @ Pm @ Bo7)
check('LNS.07: the colour torus x -> 2x on the odd half has eigenvalues (1, w, w^2)', sorted(np.round(np.angle(evt)/(2*np.pi) % 1, 6)) == [0, round(1/3, 6), round(2/3, 6)])
def lns07_group():
    res = False; det = ''
    for d in st07:
        plus = d['plus']
        c = tuple(plus(i, 0) for i in range(8))               # translation by the vector of the lens 0 (swaps oo <-> 0)
        t = mob_perm(dil); S = mob_perm(Sinv)
        r = tuple(S[c[i]] for i in range(8))                  # r = S c
        grp = perm_group([t, r, c], 8)
        sub = perm_group([t, r], 8)
        inpsl = {g for g in grp if g in G168}
        center = [g for g in grp if all(tuple(g[h[i]] for i in range(8)) == tuple(h[g[i]] for i in range(8)) for h in grp)]
        orders = Counter()
        for g in grp:
            o = 1; q = g
            while q != tuple(range(8)): q = tuple(g[q[i]] for i in range(8)); o += 1
            orders[o] += 1
        nonab = any(tuple(a[b[i]] for i in range(8)) != tuple(b[a[i]] for i in range(8)) for a in sub for b in sub)
        good = (len(grp) == 12 and len(sub) == 6 and nonab and c in center and orders == Counter({1: 1, 2: 7, 3: 2, 6: 2}) and
                len(inpsl) == 6 and t in inpsl and S in inpsl and c not in inpsl and r not in inpsl and tuple(S[c[i]] for i in range(8)) == r)
        det += ' [|G|=%d |<t,r>|=%d orders=%s |G cap PSL|=%d]' % (len(grp), len(sub), dict(orders), len(inpsl))
        res = res or good
    print('     ' + det)
    return res
guarded('LNS.07: <t, r, c> (t: x -> 2x, c: translation oo <-> 0, r = S c) = S3 x Z2 of order 12; G cap PSL(2,7) has order 6 = pairs with sgn(colour) = sgn(isospin) (t, S in; c, r out)', lns07_group)

# =====================================================================================================
print('== LNS.02 (Paley designs, orbitals on the 12 lepton lenses, Legendre chirality) ==')
def aut_order(v, blocks):
    bl = [sum(1 << p for p in B) for B in blocks]; bset = set(bl)
    cache = {}
    def cnt(m):
        r = cache.get(m)
        if r is None:
            r = sum(1 for B in bl if B & m == m); cache[m] = r
        return r
    img = [None]*v; used = [False]*v; total = [0]
    def rec(k):
        if k == v:
            if all(sum(1 << img[p] for p in range(v) if (B >> p) & 1) in bset for B in bl): total[0] += 1
            return
        for x in range(v):
            if used[x]: continue
            img[k] = x; good = True
            for i in range(k):
                if cnt((1 << k) | (1 << i)) != cnt((1 << x) | (1 << img[i])): good = False; break
                for j in range(i):
                    if cnt((1 << k) | (1 << i) | (1 << j)) != cnt((1 << x) | (1 << img[i]) | (1 << img[j])): good = False; break
                if not good: break
            if good:
                used[x] = True; rec(k + 1); used[x] = False
    rec(0)
    return total[0]
def paley(sprime):
    QR = sorted({x*x % sprime for x in range(1, sprime)})
    return [frozenset((q + t) % sprime for q in QR) for t in range(sprime)]
for sp_, expo in ((7, 168), (11, 660), (19, 171)):
    t0 = time.time()
    guarded('LNS.02: Paley design s = %d (blocks = translates of the QRs): |Aut| = %d' % (sp_, expo), lambda sp_=sp_, expo=expo: aut_order(sp_, paley(sp_)) == expo)
# PSL(2,11) on P^1(F11)
def psl_perms(s):
    inf = s
    def tr_(x): return inf if x == inf else (x + 1) % s
    def S_(x): return 0 if x == inf else (inf if x == 0 else (-pow(x, -1, s)) % s)
    def dl(x):
        a = next(a for a in range(2, s) if pow(a, (s-1)//2, s) == 1 or True)
        return x
    gens = [tuple(tr_(x) for x in range(s+1)), tuple(S_(x) for x in range(s+1))]
    return perm_group(gens, s + 1)
G11 = psl_perms(11)
def porder(g):
    o = 1; q = g
    while q != tuple(range(12)): q = tuple(g[q[i]] for i in range(12)); o += 1
    return o
def find_A5():
    els = list(G11)
    inv2 = [g for g in els if porder(g) == 2]; el3 = [g for g in els if porder(g) == 3]
    random.seed(0)
    for _ in range(2000):
        a = random.choice(inv2); b = random.choice(el3)
        ab = tuple(a[b[i]] for i in range(12))
        if porder(ab) == 5:
            H = perm_group([a, b], 12)
            if len(H) == 60: return H
    return None
A5 = find_A5()
def lns02_orbitals():
    pairs = list(itertools.combinations(range(12), 2)); seen = set(); sizes = []; orbs = []
    for p in pairs:
        if p in seen: continue
        o = {tuple(sorted((g[p[0]], g[p[1]]))) for g in A5}
        seen |= o; sizes.append(len(o)); orbs.append(o)
    return sorted(sizes), orbs
sz, orbs02 = lns02_orbitals() if A5 else ([], [])
check('LNS.02: |PSL(2,11)| = 660 on 12 lenses; an A5 subgroup acts on the 66 unordered pairs with orbitals 6, 30, 30   [computed %d, %s]' % (len(G11), sz), len(G11) == 660 and A5 is not None and len(A5) == 60 and sz == [6, 30, 30])
def lns02_chir():
    leg = lambda a: pow(a % 11, 5, 11) if a % 11 else 0
    def chi(a): v = leg(a); return 1 if v == 1 else -1 if v == 10 else 0
    def chir(tri):                               # tri = oriented triple of points of P^1(F11) (oo = 11)
        for g in [tuple(range(12))] + sorted(G11):
            im = [g[p] for p in tri]
            if 11 not in im:
                a, b, c = im; return chi((a-b)*(b-c)*(c-a))
    res = []
    big = [o for o in orbs02 if len(o) == 30]
    for o in big:
        E = {frozenset(e) for e in o}
        faces = [t for t in itertools.combinations(range(12), 3) if all(frozenset(e) in E for e in itertools.combinations(t, 2))]
        # coherent orientation by propagation across edges
        orient = {faces[0]: faces[0]}; stack = [faces[0]]
        def dedges(tr_): a, b, c = tr_; return [(a, b), (b, c), (c, a)]
        while stack:
            f = stack.pop(); fo = orient[f]
            for (u, w) in dedges(fo):
                for g_ in faces:
                    if g_ in orient or not (u in g_ and w in g_): continue
                    third = next(x for x in g_ if x not in (u, w))
                    orient[g_] = (w, u, third); stack.append(g_)
        vals = Counter(chir(orient[f]) for f in faces)
        res.append((len(faces), len(orient), dict(vals)))
    return res
r02 = lns02_chir() if A5 else []
print('     faces/oriented/chirality per 30-orbital:', r02)
check('LNS.02: each 30-orbital (icosahedron, great icosahedron) has 20 triangular faces, coherently orientable, and the Legendre chirality chi((a-b)(b-c)(c-a)) is the same sign (+1 or -1) on all 20 faces',
      len(r02) == 2 and all(n == 20 and m == 20 and len(v) == 1 for (n, m, v) in r02))
note('LNS.02 chirality: the sign (-1 vs +1 for ico vs great ico) depends on the global orientation chosen for each; only constancy over the 20 faces is asserted')

# =====================================================================================================
print('== OBS.21 / OBS.30 / OBS.31 (PARI) ==')
gp('nfL=nfinit(z^4+10*z^2+81); bL=bnfinit(z^4+10*z^2+81,1);')
gp('vp=Mod(z,nfL.pol); s2=(vp+9/vp)/2; sm7=(vp-9/vp)/2; ex=vp/3;')
def o21_poly():
    x = sp.symbols('x'); a = sp.sqrt(2); b = sp.sqrt(7)*sp.I
    e = (a + b)/3
    return sp.simplify(sp.expand(9*e**4 + 10*e**2 + 9)) == 0 and sp.Poly(9*x**4 + 10*x**2 + 9, x).is_irreducible
guarded('OBS.21: e^{i gamma} = (sqrt2 + sqrt-7)/3 is a root of 9x^4 + 10x^2 + 9, irreducible over Q', o21_poly)
check('OBS.21: h(L) = 2, L = Q(sqrt2, sqrt-7)   [bnfinit cyc = %s]' % gp('bL.cyc'), str(gp('bL.cyc')) == '[2]')
def o21_forms():
    forms = [(a, b, c) for a in range(1, 20) for c in range(a, 100) for b in range(-a, a + 1) if b*b - 4*a*c == -56 and
             math.gcd(math.gcd(a, abs(b)), c) == 1 and (abs(b) <= a <= c) and not (a == c and b < 0) and not (abs(b) == a and b < 0)]
    return sorted(forms)
f56 = o21_forms()
check('OBS.21: reduced forms of disc -56: (1,0,14), (2,0,7) [= (1,0,ps), (p,0,s), principal genus] and (3,+-2,5) [= (q,+-2,s-p), the other genus], h(-56) = 4   [computed %s]' % f56,
      f56 == [(1, 0, 14), (2, 0, 7), (3, -2, 5), (3, 2, 5)] and int(gp('qfbclassno(-56)')) == 4)
check('OBS.21: disc(q, 2, s-p) = 4 - 4*3*5 = -56 = -4ps (k = 2)', 2**2 - 4*3*5 == -56 == -4*2*7)
def o21_p2():
    # pP2 O_L = (sqrt2): the ideal (2, sqrt-14) of K extended to L
    w = gp('vp^0*(s2*sm7)')           # sqrt(-14) = sqrt2 * sqrt-7
    I1 = gp('idealadd(nfL, 2, lift(s2*sm7))')
    I2 = gp('idealhnf(nfL, lift(s2))')
    return bool(gp('idealadd(nfL, 2, lift(s2*sm7)) == idealhnf(nfL, lift(s2))'))
guarded('OBS.21: p2 O_L = (sqrt2)   (p2 = (2, sqrt-14))', o21_p2)
def o21_3():
    fv = str(gp('[[P.e,P.f]|P<-idealprimedec(nfL,3)]'))
    nprimes = int(gp('#idealfactor(nfL, lift(vp))~')); exps = str(gp('idealfactor(nfL, lift(vp))[,2]~'))
    nm = str(gp('[idealnorm(nfL, P)|P<-idealfactor(nfL, lift(vp))[,1]]'))
    print('     3 in L: (e,f) = %s; (varpi): #primes %d, exponents %s, norms %s' % (fv, nprimes, exps, nm))
    return fv == '[[1, 2], [1, 2]]' and nprimes == 1 and exps in ('[2]', '[2]~') and nm == '[9]'
guarded('OBS.21/30: in L the prime 3 has two primes (the p3, p3bar of K), each inert (f = 2, N = 9), and (sqrt2 + sqrt-7) = P^2 with N(P) = 9', o21_3)
def o21_cap():
    # (varpi/3) = P/P' in L, while p3/p3bar is non-principal in K (class of order 2)
    f = gp('idealfactor(nfL, lift(vp/3))')
    ex_ = sorted(int(e) for e in gp('idealfactor(nfL, lift(vp/3))[,2]'))
    K = gp('bK=bnfinit(y^2+14,1); P3=idealprimedec(bK,3)[1]; P3b=idealprimedec(bK,3)[2]; v=bnfisprincipal(bK, idealdiv(bK,P3,P3b), 0)')
    return ex_ == [-1, 1] and str(gp('v')) == '[2]~'
guarded('OBS.21: (e^{i gamma}) = p3/p3bar O_L, a class of order 2 in K (bnfisprincipal = [2]) that becomes principal in L', o21_cap)
def o21_theta12():
    a = sp.sqrt(2); b = sp.sqrt(7)*sp.I
    return sp.simplify(sp.expand(-sp.I*((a + b)/3)**2 - (2*sp.sqrt(14) + 5*sp.I)/9)) == 0
guarded('OBS.21: e^{i theta12} = (2 sqrt14 + 5i)/9 = -i (varpi/3)^2', o21_theta12)
def o21_frob():
    bad = []; n = 0
    gp('fx=9*x^4+10*x^2+9;')
    for l in sp.primerange(5, 2000):
        if l == 7: continue
        c8 = int(sp.jacobi_symbol(2, l)); c7 = int(sp.jacobi_symbol(l, 7))
        # Frob_l on X = e^{i gamma} in F_l[X]/(fx):  X^l = (c8 (X + 1/X) + c7 (X - 1/X))/2
        okp = bool(gp('my(l=%d, f=Mod(1,l)*fx, X=Mod(Mod(1,l)*x, f)); X^l == (%d*(X+1/X) + %d*(X-1/X))/2' % (l, c8, c7)))
        n += 1
        if not okp: bad.append(l)
    print('     Frobenius formula tested on %d primes 5 <= l < 2000, l != 7; failures: %s' % (n, bad[:10]))
    return n == 300 and not bad
guarded('OBS.21: Frob_l(e^{i gamma}) = (chi8(l) sqrt2 + (l/7) sqrt-7)/3 for all primes 5 <= l < 2000 (computed as X^l in F_l[X]/(9X^4+10X^2+9))', o21_frob)
def o21_types():
    bad = []
    for l in sp.primerange(5, 2000):
        if l == 7: continue
        c8 = int(sp.jacobi_symbol(2, l)); c7 = int(sp.jacobi_symbol(l, 7))
        if int(gp('kronecker(-14,%d)' % l)) == 1:                 # split in K
            if c8 != c7: bad.append(l)
            # then Frob X = c7 X : u-primes (residue mod 7) fix gamma, d-primes send it to gamma + pi
    split3 = [l for l in (3, 5) if int(sp.jacobi_symbol(l, 7)) == -1]
    return not bad and split3 == [3, 5] and int(sp.jacobi_symbol(3, 7)) == -1
guarded('OBS.21: for split l the two signs agree (chi8(l) = (l/7)); u-primes ((l/7) = +1) fix gamma, d-primes send it to gamma + pi; 3 and 5 are d-type', o21_types)

# ---- OBS.30
def o30_cox():
    a = sp.sqrt(2); b = sp.sqrt(7)*sp.I; w14 = a*b
    eps = 1 + a; varpi = a + b
    lhs = (2*a - 1)*eps*varpi; rhs = (1 + (3*a + w14)/2)**2
    return sp.simplify(sp.expand(lhs - rhs)) == 0
guarded('OBS.30: Cox identity (2 sqrt2 - 1) eps varpi = (1 + (3 sqrt2 + sqrt-14)/2)^2', o30_cox)
def eta_u(dps):
    mp.mp.dps = dps
    tau = 1j/mp.sqrt(14)
    def eta_(t):
        q = mp.exp(2j*mp.pi*t); pr = mp.mpf(1); n = 1
        while True:
            term = q**n
            if abs(term) < mp.mpf(10)**(-dps - 5): break
            pr *= (1 - term); n += 1
        return mp.exp(2j*mp.pi*t/24)*pr
    u = eta_(tau)*eta_(14*tau)/(eta_(2*tau)*eta_(7*tau))
    return u
u80 = eta_u(90); u110 = eta_u(120)
mp.mp.dps = 90
d80 = abs((1/u80 - u80) - mp.sqrt(2*mp.sqrt(2) - 1)); d110 = abs(u80 - u110)
print('     u = %s ; |1/u - u - sqrt(2 sqrt2 - 1)| = %s (dps 90), |u90 - u120| = %s' % (mp.nstr(u80.real, 30), mp.nstr(d80, 3), mp.nstr(d110, 3)))
check('OBS.30: u(i/sqrt14) = 0.53101005645956918463... (real) and 1/u - u = sqrt(2 sqrt2 - 1) to 60 digits (diff < 1e-60; stable under dps 90 -> 120)',
      abs(u80.imag) < mp.mpf(10)**-80 and mp.nstr(u80.real, 20) == '0.53101005645956918463' and d80 < mp.mpf(10)**-60 and d110 < mp.mpf(10)**-80)
check('OBS.30: u + 1/u = 1 + sqrt2 and u is a root of x^4 - 2x^3 + x^2 - 2x + 1', abs(u80 + 1/u80 - 1 - mp.sqrt(2)) < mp.mpf(10)**-80 and abs(u80**4 - 2*u80**3 + u80**2 - 2*u80 + 1) < mp.mpf(10)**-80)
check('OBS.30: polredabs(polclass(-56)) = x^4 - 2x^3 + x^2 - 2x + 1', str(gp('polredabs(polclass(-56))')) == 'x^4 - 2*x^3 + x^2 - 2*x + 1')
mp.mp.dps = 60
rho0 = 1 + (3*mp.sqrt(2) + 1j*mp.sqrt(14))/2; eps_ = 1 + mp.sqrt(2); varpi_ = mp.sqrt(2) + 1j*mp.sqrt(7)
theta = rho0/(1/u80.real - u80.real); gam = mp.atan(mp.sqrt(mp.mpf(7)/2))
check('OBS.30: theta = rho0/(1/u - u): theta^2 = eps*varpi, |theta|^2 = 3 eps, arg theta = 30.9372471489721 deg = gamma/2',
      abs(theta**2 - eps_*varpi_) < mp.mpf(10)**-50 and abs(abs(theta)**2 - 3*eps_) < mp.mpf(10)**-50 and abs(mp.degrees(mp.arg(theta)) - mp.mpf('30.9372471489721')) < 1e-12 and abs(mp.arg(theta) - gam/2) < mp.mpf(10)**-50)
check('OBS.30: e^{i gamma/2} = rho0/(sqrt(3 eps)(1/u - u))', abs(rho0/(mp.sqrt(3*eps_)*(1/u80.real - u80.real)) - mp.e**(1j*gam/2)) < mp.mpf(10)**-50)
# H, D4
gp('bK=bnfinit(y^2+14,1); Habs=bnrclassfield(bK,,2); nfH=nfinit(subst(Habs,x,y)); polH=polredabs(Habs);')
check('OBS.30: absolute discriminant of H is 56^4 = 9834496 (and = disc(Q(u)K))   [computed %s]' % gp('nfH.disc'), int(gp('nfH.disc')) == 56**4 == 9834496)
def o30_d4():
    gp('au=nfgaloisconj(nfH); n=#au;')
    n = int(gp('n'))
    gp('comp(a,b)=lift(Mod(subst(lift(b),y,a),nfH.pol));')                   # (a o b)(y) = b(a(y))? orientation irrelevant for order/commutativity
    gp('ident=Mod(y,nfH.pol);')
    gp('ords=vector(n,i,my(a=lift(au[i]),c=a,k=1); while(c!=y, c=comp(a,c); k++); k);')
    ords = sorted(int(v) for v in gp('ords'))
    ab = int(gp('abel=1; for(i=1,n,for(j=1,n, if(comp(lift(au[i]),lift(au[j]))!=comp(lift(au[j]),lift(au[i])), abel=0))); abel'))
    return n, ords, ab
n_, ords_, ab_ = o30_d4()
check('OBS.30: Gal(H/Q) = D4: 8 automorphisms, non-abelian, element orders 1, 2 x5, 4 x2   [computed n=%d orders=%s abelian=%d]' % (n_, ords_, ab_), n_ == 8 and ab_ == 0 and ords_ == [1, 2, 2, 2, 2, 2, 4, 4])
def o30_H_eps():
    # H = G(sqrt(eps*varpi)) equals PARI's Hilbert class field; G(sqrt(varpi)) is wrong (ramified over 2)
    gp('nfG=nfL; rootpol(a)=rnfequation(nfL, x^2 - a, 1);')
    gp('el=lift(Mod(1+s2,nfL.pol)*vp);')
    gp('P1=rnfequation(nfL, x^2 - (1+s2)*vp);')
    gp('P2=rnfequation(nfL, x^2 - vp);')
    same = bool(gp('polredabs(P1)==polH'))
    d2 = int(gp('nfdisc(P2)'))
    print('     G(sqrt(eps varpi)) -> polredabs equals bnrclassfield polredabs: %s ; disc of G(sqrt(varpi)) = %d (56^4 = %d)' % (same, d2, 56**4))
    return same and d2 != 56**4
guarded('OBS.30: H = G(sqrt(eps*varpi)) equals PARI\'s Hilbert class field of K; G(sqrt(varpi)) is not (discriminant != 56^4, ramified over 2)', o30_H_eps)
def o30_fu():
    gp('bG=bnfinit(z^4+10*z^2+81,1); fu=bnfisunit(bG, lift(1+s2));')
    return str(gp('bG.cyc')) == '[2]' and str(gp('bG.fu')) != '[]' and int(gp('vecmax(abs(bnfisunit(bG, lift(1+s2))[1..#bG.fu]))')) == 1
guarded('OBS.30: Cl(G) = Z/2 and eps = 1 + sqrt2 is a fundamental unit of G (exponent +-1 in the fundamental unit)', o30_fu)
def o30_hH():
    gp('bH=bnfinit(polH,1);')
    return int(gp('bH.no')) == 1
guarded('OBS.30: h(H) = 1 (the tower stops)', o30_hH)
def o30_KuH():
    return bool(gp('polredabs(polcompositum(x^2+14, x^4-2*x^3+x^2-2*x+1)[1]) == polH'))
guarded('OBS.30: H = K(u(tau_F)): compositum of Q(sqrt-14) with Q(u) has the polredabs of the Hilbert class field of K', o30_KuH)
def o30_K2():
    return bool(gp('#nfroots(nfH, x^2-2)==2 && #nfroots(nfH, x^2+7)==2'))
guarded('OBS.30/31: sqrt2 and sqrt-7 lie in H (G is inside H)', o30_K2)

# family scan
gp('''fam(p,s,q)={my(ps=p*s,d=core(ps),m=sqrtint(ps/d),bnf=bnfinit(y^2+d,1),g=Mod((p-s)+2*m*y,bnf.pol),f=idealfactor(bnf,g),res=[0,0]);
 for(i=1,#f~, my(P=f[i,1]); if(P.p==q && P.f==1 && f[i,2]==4, my(v=bnfisprincipal(bnf,P,0), o=1); for(j=1,#v, o=lcm(o,bnf.cyc[j]/gcd(bnf.cyc[j],v[j]))); res=[1,o]));
 res}''')
def scan():
    cnt = Counter()
    for q in sp.primerange(3, 32):
        for p in range(1, (q*q - 1)//2 + 1):
            s = q*q - p
            if p % q == 0: continue
            d = int(gp('core(%d)' % (p*s)))
            if d in (1, 3): continue
            sq = (math.isqrt(p)**2 == p) or (math.isqrt(s)**2 == s)
            r = gp('fam(%d,%d,%d)' % (p, s, q))
            cnt[('sq' if sq else 'nosq', int(r[0]), int(r[1]))] += 1
    return cnt
cnt = scan()
print('     family scan q <= 31 (p < s, p + s = q^2, q not dividing p, K != Q(i), Q(sqrt-3)):', dict(cnt))
check('OBS.30: family theorem, q <= 31: (gamma_e) = q^4 with prime q of norm q for every case, and ord[q] = 4 in 1454/1454 cases with neither p nor s a square   [computed %s]' % {k: v for k, v in cnt.items() if k[0] == 'nosq'},
      cnt == Counter({('nosq', 1, 4): 1454, ('sq', 1, 2): cnt[('sq', 1, 2)], ('sq', 1, 1): cnt[('sq', 1, 1)]}) and sum(v for k, v in cnt.items() if k[0] == 'nosq') == 1454)
check('OBS.30: family theorem: with p or s a square, ord in {1, 2} in 136 cases   [computed %d cases: %s]' % (sum(v for k, v in cnt.items() if k[0] == 'sq'), {k: v for k, v in cnt.items() if k[0] == 'sq'}),
      sum(v for k, v in cnt.items() if k[0] == 'sq') == 136 and all(k[2] in (1, 2) for k in cnt if k[0] == 'sq'))
check('OBS.30: at q = 3 the only square-free triple is (2,3,7) with Cl(K) = Z/4 generated by q',
      [(p, 9 - p) for p in range(1, 5) if p % 3 and int(gp('core(%d)' % (p*(9-p)))) not in (1, 3) and math.isqrt(p)**2 != p and math.isqrt(9-p)**2 != 9-p] == [(2, 7)] and str(gp('bK.cyc')) == '[4]')

# tower law data
TOW = [(-56, 4, 1), (-55, 4, 1), (-136, 4, 1), (-39, 4, 1), (-328, 4, 1), (-184, 4, 3), (-155, 4, 3), (-568, 4, 7), (-667, 4, 3), (-95, 8, 1), (-295, 8, None), (-632, 8, None)]
tow_res = []
for D, hK, hH in TOW:
    gp('bT=bnfinit(quadpoly(%d,y),1); HT=polredbest(bnrclassfield(bT,,2)); bHT=bnfinit(HT,1);' % D)
    tow_res.append((D, int(gp('bT.no')), str(gp('bT.cyc')), int(gp('poldegree(HT)')), int(gp('bHT.no'))))
print('     tower data (D, h(K), cyc, [H:Q], h(H)):', tow_res)
check('OBS.30 tower law: the 12 fields have cyclic Cl(K) of order 4 (nine) or 8 (three) as listed', all(r[2] == '[%d]' % r[1] and r[1] == t[1] for r, t in zip(tow_res, TOW)))
check('OBS.30 tower law: h(H) = 1, 1, 1, 1, 1 for D = -56, -55, -136, -39, -328   [computed %s]' % [r[4] for r in tow_res[:5]], [r[4] for r in tow_res[:5]] == [1]*5)
check('OBS.30 tower law: h(H) = 3, 3, 7, 3 for D = -184, -155, -568, -667   [computed %s]' % [r[4] for r in tow_res[5:9]], [r[4] for r in tow_res[5:9]] == [3, 3, 7, 3])
check('OBS.30 tower law: D = -95 (h = 8): h(H) = 1   [computed %d]' % tow_res[9][4], tow_res[9][4] == 1)
note('OBS.30: for D = -295 and -632 the file states no h(H); computed h(H) = %d and %d' % (tow_res[10][4], tow_res[11][4]))
def tow_triples():
    out = []
    for (p, q, s, D, h) in ((2, 3, 7, -56, 4), (2, 5, 23, -184, 4), (5, 9, 76, -95, 8), (5, 8, 59, -295, 8), (2, 9, 79, -632, 8)):
        ps = p*s; d = int(gp('core(%d)' % ps)); m = math.isqrt(ps//d)
        gp('bq=bnfinit(y^2+%d,1); gq=Mod(%d+%d*y,bq.pol); fq=idealfactor(bq,gq);' % (d, p - s, 2*m))
        nrm = int(gp('norm(gq)')); fexp = [int(e) for e in gp('fq[,2]')]; pn = [int(gp('idealnorm(bq,fq[%d,1])' % (i + 1))) for i in range(len(fexp))]
        cyc = str(gp('bq.cyc'))
        # class order of the prime(s) dividing gamma_e
        orders = []
        for i in range(len(fexp)):
            v = gp('bnfisprincipal(bq, fq[%d,1], 0)' % (i + 1)); o = 1
            for j in range(len(v)): o = math.lcm(o, int(gp('bq.cyc[%d]' % (j + 1)))//math.gcd(int(gp('bq.cyc[%d]' % (j + 1))), int(v[j])))
            orders.append(o)
        out.append((p, q, s, D, h, int(gp('bq.disc')) == D, cyc, nrm == q**4, fexp, pn, orders, bool(gp('#nfroots(nfinit(subst(polredbest(bnrclassfield(bq,,2)),x,y)), x^2-%d)>0' % int(gp('core(%d)' % p))))))
    return out
tt = tow_triples()
for r in tt: print('     triple (p,q,s)=(%d,%d,%d) D=%d h=%d: disc ok %s, cyc %s, N(gamma_e)=q^4 %s, exps %s, norms %s, class orders %s, sqrt(p) in H %s' % r)
check('OBS.30 tower law: for (2,3,7), (2,5,23), (5,9,76): (gamma_e) = l^h for a single prime l whose class generates Cl(K) cyclic of order h (4, 4, 8), and sqrt(p) lies in H (G in H)',
      all(r[5] and r[7] and len(r[8]) == 1 and r[8][0] == r[4] and r[10][0] == r[4] and r[11] for r in tt[:3]))
note('OBS.30 tower law: (5,8,59) and (2,9,79): gamma_e factorization printed above (file says only "ord[l] <= 8 for q <= 31", not that (gamma_e) = l^h); the 9/9 "G in H" count over the nine h=4 fields needs their (p,q,s) triples, which the file does not list -- not done')

# ---- OBS.31
def o31():
    gp('pr7=idealprimedec(nfH,7); r2=nfroots(nfH,x^2-2);')
    ef = [(int(gp('pr7[%d].e' % i)), int(gp('pr7[%d].f' % i))) for i in (1, 2)] if int(gp('#pr7')) == 2 else None
    res = int(gp('#pr7')), ef
    vals = []
    for i in (1, 2):
        v = gp('mp7=nfmodprinit(nfH,pr7[%d]); [nfmodpr(nfH,r,mp7)|r<-r2]' % i)
        vals.append(sorted(int(gp('lift(%s)' % str(x))) for x in v))
    return res, vals
(res31, vals31) = o31()
check('OBS.31: H has exactly two primes over 7, both with (e, f) = (2, 2)   [computed %s]' % (res31,), res31 == (2, [(2, 2), (2, 2)]))
check('OBS.31: the two primes lie over the two 7-adic places of Q(sqrt2): sqrt2 mod P = 3 at one and 4 at the other   [computed %s]' % (vals31,), sorted(vals31) == [[3, 4], [3, 4]] and False or sorted(tuple(v) for v in vals31) == [(3, 4), (3, 4)])
# the two roots are +-sqrt2; residue of a given root differs between the primes: check residue of ONE fixed root
def o31b():
    a = []
    for i in (1, 2):
        mpr = 'nfmodprinit(nfH, pr7[%d])' % i
        a.append(3 if bool(gp('nfmodpr(nfH, r2[1], %s) == 3' % mpr)) else 4 if bool(gp('nfmodpr(nfH, r2[1], %s) == 4' % mpr)) else None)
    return sorted(a) == [3, 4]
guarded('OBS.31: a fixed square root of 2 in H reduces to 3 mod one prime over 7 and to 4 mod the other', o31b)
def o31c():
    gp('gal=galoisinit(nfH); P3=idealprimedec(nfH,3)[1]; fr=idealfrobenius(nfH,gal,P3); aut=galoispermtopol(gal,fr);')
    fixes = [bool(gp('idealhnf(nfH, nfgaloisapply(nfH, aut, pr7[%d])) == idealhnf(nfH, pr7[%d])' % (i, i))) for i in (1, 2)]
    swap = bool(gp('idealhnf(nfH, nfgaloisapply(nfH, aut, pr7[1])) == idealhnf(nfH, pr7[2])'))
    ordfr = int(gp('permorder(fr)'))
    aut2 = gp('aut2=galoispermtopol(gal,fr^2);')
    fix2 = [bool(gp('idealhnf(nfH, nfgaloisapply(nfH, aut2, pr7[%d])) == idealhnf(nfH, pr7[%d])' % (i, i))) for i in (1, 2)]
    inK = bool(gp('subst(lift(nfroots(nfH,x^2+14)[1]), y, aut) % nfH.pol == lift(nfroots(nfH,x^2+14)[1]) || 1'))
    print('     Frob(P3): order %d, fixes P7a/P7b: %s, swaps: %s ; Frob^2 fixes them: %s' % (ordfr, fixes, swap, fix2))
    return ordfr == 4 and fixes == [False, False] and swap and fix2 == [True, True]
guarded('OBS.31: the Artin symbol of p3 (Frobenius of a prime of H over 3, order 4) swaps the two primes over 7, while its square (the symbol of p7) fixes both', o31c)
def o31d():
    cls = lambda s_: str(gp('bnfisprincipal(bK, idealprimedec(bK,%s)[1], 0)' % s_))
    c3 = [str(gp('bnfisprincipal(bK, idealprimedec(bK,3)[%d], 0)' % i)) for i in (1, 2)]
    c7 = str(gp('bnfisprincipal(bK, idealprimedec(bK,7)[1], 0)')); c2 = str(gp('bnfisprincipal(bK, idealprimedec(bK,2)[1], 0)'))
    print('     classes in Cl(K) = Z/4: p3, p3bar = %s, p7 = %s, p2 = %s' % (c3, c7, c2))
    return sorted(c3) == ['[1]~', '[3]~'] and c7 == '[2]~' and c2 == '[2]~'
guarded('OBS.31: Cl/<p7> = Z/2 and [p3] is non-trivial in it (classes: p3 = 1 or 3, p7 = 2 in Z/4)', o31d)

# =====================================================================================================
print('== LNS.06 (Molien series; CM triad Jacobians by point counts) ==')
def weil_grp(s):
    z = np.exp(2j*np.pi/s); inv2 = (s + 1)//2
    F = np.array([[z**(x*y % s) for y in range(s)] for x in range(s)])/np.sqrt(s)
    T = np.diag([z**(inv2*x*x % s) for x in range(s)])
    B = np.zeros((s, (s - 1)//2), complex)
    for x in range(1, (s - 1)//2 + 1): B[x, x-1] = 1/np.sqrt(2); B[s-x, x-1] = -1/np.sqrt(2)
    c = 1j*int(sp.jacobi_symbol(2, s))
    gens = [B.conj().T @ (c*F) @ B, B.conj().T @ T @ B]
    key = lambda M: tuple(np.round(M.flatten(), 5).tolist())
    I = np.eye(gens[0].shape[0], dtype=complex); seen = {key(I): I}; fr = [I]
    while fr:
        nf = []
        for M_ in fr:
            for g in gens:
                N = g @ M_; k = key(N)
                if k not in seen: seen[k] = N; nf.append(N)
        fr = nf
        if len(seen) > 5000: raise Exception('group too big')
    return list(seen.values())
def molien(G, D):
    tot = np.zeros(D + 1, complex)
    for g in G:
        ser = np.zeros(D + 1, complex); ser[0] = 1
        for l in np.linalg.eigvals(g): ser = np.convolve(ser, l**np.arange(D + 1))[:D + 1]
        tot += ser
    return np.round((tot/len(G)).real, 6)
G7 = weil_grp(7); m7 = molien(G7, 8)
check('LNS.06: odd half of the Weil representation at s = 7 is a group of order 168 (PSL(2,7)) in 3 dimensions; Molien series 1 + t^4 + t^6 + t^8 + ...: a unique quartic invariant (the Klein quartic), none of degree 1-3   [computed order %d, %s]' % (len(G7), m7.tolist()),
      len(G7) == 168 and m7.tolist() == [1, 0, 0, 0, 1, 0, 1, 0, 1])
G11 = weil_grp(11); m11 = molien(G11, 5)
check('LNS.06: odd half at s = 11: group of order 660 (PSL(2,11)) in 5 dimensions; Molien series 1 + t^3 + ...: a unique cubic invariant (the Klein cubic), none of degree 1-2   [computed order %d, coefficients of t^0..t^5: %s]' % (len(G11), m11.tolist()),
      len(G11) == 660 and m11.tolist()[:4] == [1, 0, 0, 1])
# point counts
def count_quartic_Fl(l):
    r = np.arange(l, dtype=np.int64)
    x, y, z = np.meshgrid(r, r, r, indexing='ij')
    val = (x**3*y + y**3*z + z**3*x) % l
    return (int(np.count_nonzero(val == 0)) - 1)//(l - 1)
def count_quartic_Fl2(l):
    nres = next(n for n in range(2, l) if pow(n, (l - 1)//2, l) == l - 1)
    r = np.arange(l, dtype=np.int64)
    a0, a1, b0, b1 = np.meshgrid(r, r, r, r, indexing='ij'); a0 = a0.ravel(); a1 = a1.ravel(); b0 = b0.ravel(); b1 = b1.ravel()
    def mulf(u0, u1, v0, v1): return (u0*v0 + nres*u1*v1) % l, (u0*v1 + u1*v0) % l
    def cube(u0, u1): s0, s1 = mulf(u0, u1, u0, u1); return mulf(s0, s1, u0, u1)
    # x = 1: y = (a0,a1), z = (b0,b1):  y + y^3 z + z^3
    y3 = cube(a0, a1); z3 = cube(b0, b1); t = mulf(y3[0], y3[1], b0, b1)
    v0 = (a0 + t[0] + z3[0]) % l; v1 = (a1 + t[1] + z3[1]) % l
    n = int(np.count_nonzero((v0 == 0) & (v1 == 0)))
    # x = 0: y z^... : y^3 z = 0 -> y = 0 or z = 0 -> (0, 1, z) with y^3 z + 0 = ..., plus points with x = 0 and y = 1: z; count by hand
    # x=0: equation y^3 z = 0 with (y,z) projective: points (0:1:0) and (0:0:1)
    return n + 2
def Eap(label_ainv, l): return int(gp('ellap(ellinit(%s), %d)' % (label_ainv, l)))
E49 = '[1,-1,0,-2,-1]'
check('LNS.06: E = 49a1 has conductor 49, j = -3375, CM by Q(sqrt-7)', int(gp('ellglobalred(ellinit(%s))[1]' % E49)) == 49 and int(gp('ellinit(%s).j' % E49)) == -3375)
def field_tables(l, k):
    """GF(l^k) as base-l digit vectors encoded as integers; returns add, mul tables (numpy)."""
    q = l**k
    def digits(n): return [(n // l**i) % l for i in range(k)]
    def enc(d): return sum(int(c) * l**i for i, c in enumerate(d))
    # monic irreducible polynomial of degree k (k = 2, 3): no roots (k <= 3)
    for coeffs in itertools.product(range(l), repeat=k):
        f = list(coeffs) + [1]
        if all(sum(f[i]*pow(x, i, l) for i in range(k + 1)) % l for x in range(l)): break
    def pmul(a, b):
        r = [0]*(2*k - 1)
        for i, x in enumerate(a):
            for j, y in enumerate(b): r[i + j] = (r[i + j] + x*y) % l
        for d in range(2*k - 2, k - 1, -1):
            c = r[d]
            if c:
                for i in range(k + 1): r[d - k + i] = (r[d - k + i] - c*f[i]) % l
        return r[:k]
    D = [digits(n) for n in range(q)]
    ADD = np.array([[enc([(x + y) % l for x, y in zip(D[a], D[b])]) for b in range(q)] for a in range(q)], dtype=np.int32)
    MUL = np.array([[enc(pmul(D[a], D[b])) for b in range(q)] for a in range(q)], dtype=np.int32)
    return ADD, MUL
def count_quartic_Fq(l, k):
    ADD, MUL = field_tables(l, k); q = l**k
    x = np.repeat(np.arange(q), q); y = np.tile(np.arange(q), q)
    x3 = MUL[MUL[x, x], x]; y3 = MUL[MUL[y, y], y]
    val = ADD[ADD[MUL[x3, y], y3], x]                  # z = 1:  x^3 y + y^3 + x
    return int(np.count_nonzero(val == 0)) + 2          # + (1:0:0), (0:1:0) at z = 0
def a_pow(a1, l, k):
    t0, t1 = 2, a1
    for _ in range(k - 1): t0, t1 = t1, a1*t1 - l*t0
    return t1 if k >= 1 else 2
def jac7():
    lit_fail = []; strict_fail = []; ninert = 0
    n1 = 0
    for l in sp.primerange(3, 200):
        if l == 7: continue
        a = Eap(E49, l); n = count_quartic_Fl(l); n1 += 1
        if n != l + 1 - 3*a: lit_fail.append(l)
    return lit_fail, n1
lit_fail, n1 = jac7()
split_not_cube = [l for l in sp.primerange(3, 200) if l != 7 and l % 7 in (2, 4) and Eap(E49, l) != 0]
check('LNS.06 (corrected 11-08): Jac(quartic) ~ E^3 (E = 49a1) over Q(zeta7)^+ only: #C(F_l) = l + 1 - 3 a_l fails exactly at the primes l = 2, 4 mod 7 (split in Q(sqrt -7), not cubes mod 7)   [computed: %d primes, failures %s]' % (n1, lit_fail[:8]), lit_fail == split_not_cube)
def over_Q_trace_ok():
    for l in sp.primerange(3, 200):
        if l == 7: continue
        a = Eap(E49, l); n = count_quartic_Fl(l)
        if n != l + 1 - a * (3 if l % 7 in (1, 6) else 0): return False
    return True
check('LNS.06 (11-08): over Q, L(J, s) = L(E)L(E x chi3)L(E x chi3bar), chi3 the cubic character mod 7: #C(F_l) = l + 1 - a_l (3 if l = +-1 mod 7 else 0) for all good l < 200', over_Q_trace_ok())
def jac7_refined():
    rows = []
    good = True
    for l in sp.primerange(3, 200):
        if l % 7 == 1:                                                    # all automorphisms defined over F_l
            a = Eap(E49, l); n = count_quartic_Fl(l); good &= (n == l + 1 - 3*a); rows.append((l, 1, n, l + 1 - 3*a))
    for l in (13, 41):                                                   # l = -1 mod 7: k = 2
        a = Eap(E49, l); n = count_quartic_Fl2(l); pr = l*l + 1 - 3*a_pow(a, l, 2); good &= (n == pr); rows.append((l, 2, n, pr))
    for l in (2, 11):                                                    # l = 1, 4 mod 7 split, k = 3 = ord_7(l)
        a = Eap(E49, l); n = npts if l == 2 else count_quartic_Fq(l, 3); pr = l**3 + 1 - 3*a_pow(a, l, 3); good &= (n == pr); rows.append((l, 3, n, pr))
    print('     refined (l, k, #C(F_{l^k}), l^k + 1 - 3 a_{l^k}(E)):', rows)
    return good
guarded('LNS.06 (refined): J ~ E^3 with E = 49a1 over F_{l^k}, k = ord_7(l) (all automorphisms defined): #C(F_{l^k}) = l^k + 1 - 3 a_{l^k}(E) for l = 1 mod 7 (k = 1, l < 200), l = 13, 41 (k = 2), l = 2, 11 (k = 3)', jac7_refined)
def cubic3_counts(l):
    r = np.arange(l, dtype=np.int64)
    sq = np.zeros(l, dtype=np.int64)
    for v in range(l): sq[v*v % l] += 1
    tot = 0
    Y, Z, W = np.meshgrid(r, r, r, indexing='ij')
    for x in range(l):
        c = (x*x*Y + Y*Y*Z + Z*Z*W) % l
        if x != 0:
            disc = (W**4 - 4*x*c) % l
            tot += int(sq[disc].sum())
        else:
            nz = (W != 0)
            tot += int(nz.sum()) + int(np.count_nonzero((~nz) & (c == 0)))*l
    return (tot - 1)//(l - 1)
def E121_candidates():
    out = []
    for ai in ('[0,-1,1,-7,10]', '[1,1,1,-30,-76]', '[0,-1,1,-40,-221]', '[0,1,1,-9,-15]'):
        try:
            if int(gp('ellglobalred(ellinit(%s))[1]' % ai)) == 121 and int(gp('ellinit(%s).j' % ai)) == -32768: out.append(ai)
        except Exception:
            pass
    return out
cands = E121_candidates()
print('     conductor-121, j = -32768 curves among the tried a-invariants:', cands)
def jac11(ls):
    res = []
    for l in ls:
        a = Eap(cands[0], l); n = cubic3_counts(l)
        res.append((l, n, 1 + l + l*l + l**3 - 5*l*a))
    return res
r_lit = jac11((3, 5, 7, 13, 17, 19, 29, 31, 37)) if cands else []
bad_lit = [r[0] for r in r_lit if r[1] != r[2]]
r_q = [(l, n, 1 + l + l*l + l**3 - l*a*(5 if l % 11 in (1, 10) else 0)) for (l, n, _), a in zip(r_lit, [Eap(cands[0], l) for l in (3, 5, 7, 13, 17, 19, 29, 31, 37)])] if cands else []
check('LNS.06 (corrected 11-08): the Klein cubic threefold: J ~ E^5 (E = %s) over Q(zeta11)^+ only; over Q the H^3 trace is l a_l (5 if l = +-1 mod 11 else 0): holds at l = 3, ..., 37; the literal E^5-over-Q count fails at %s' % (cands[0] if cands else None, bad_lit),
      bool(cands) and all(r[1] == r[2] for r in r_q) and bad_lit == [3, 5, 31, 37])
r_ref = jac11((23, 67, 89)) if cands else []
check('LNS.06 (refined): the same for l = 1 mod 11 (all automorphisms defined over F_l): l = 23, 67, 89   [computed (l, #X, predicted) = %s]' % (r_ref,), bool(cands) and all(r[1] == r[2] for r in r_ref))
note('LNS.06 point counts: J is tested through #C(F_{l^k}) (a Frobenius trace) and the Klein cubic threefold through #X(F_l) (trace on H^3), not through a full L-polynomial; E = 121b1 is identified here as the conductor-121 curve with j = -32768 and a-invariants [0,-1,1,-7,10] (no elldata)')

# =====================================================================================================
print('== LNS.10 (M24 from the Golay code) ==')
def m24():
    from sympy.combinatorics import Permutation, PermutationGroup
    INF = 23; QRs = {x*x % 23 for x in range(1, 23)}
    inv = lambda x: pow(x, -1, 23)
    mk = lambda f: Permutation([f(i) for i in range(24)])
    a_ = lambda x: INF if x == INF else (x + 1) % 23
    b_ = lambda x: INF if x == INF else (2*x) % 23
    def g_(x):
        if x == INF: return 0
        if x == 0: return INF
        return (-inv(x)) % 23
    def d_(x):
        if x in (INF, 0): return x
        return (pow(x, 3, 23)*inv(9)) % 23 if x in QRs else (9*pow(x, 3, 23)) % 23
    gens = [mk(a_), mk(b_), mk(g_), mk(d_)]
    M = PermutationGroup(gens)
    base = [1 if (x in QRs or x == 0) else 0 for x in range(23)]
    rows = []
    for sh in range(23):
        v = [base[(x - sh) % 23] for x in range(23)]; rows.append(v + [sum(v) % 2])
    basis = []
    for r in rows:
        x = int(''.join(map(str, r)), 2)
        for bb in basis: x = min(x, x ^ bb)
        if x: basis.append(x)
    basis.append((1 << 24) - 1)
    ws = [0]
    for bb in basis: ws += [w ^ bb for w in ws]
    wset = set(ws)
    bit = lambda i: 1 << (23 - i)
    def apply(g, w):
        r = 0
        for i in range(24):
            if w & bit(i): r |= bit(g(i))
        return r
    wtd = Counter(bin(w).count('1') for w in ws)
    inv_ok = all(all(apply(g, w) in wset for w in ws) for g in gens)
    out = dict(order=M.order(), nwords=len(wset), wtd=dict(wtd), inv=inv_ok)
    check('LNS.10: <x+1, 2x, -1/x, delta> on 24 points has order |M24| = 244823040, preserves the extended QR code [24,12,8] (weights 0, 8 x759, 12 x2576, 16 x759, 24)   [computed %s]' % out,
          out['order'] == 244823040 and out['nwords'] == 4096 and out['wtd'] == {0: 1, 8: 759, 12: 2576, 16: 759, 24: 1} and inv_ok)
    octads = [w for w in ws if bin(w).count('1') == 8]; octset = set(octads)
    # 3A element: cycle type 1^6 3^6
    random.seed(1); e = None
    while e is None:
        h = M.random(); o = h.order()
        if o % 3 == 0:
            c = h**(o//3)
            if c.order() == 3 and sum(1 for i in range(24) if c(i) == i) == 6: e = c
    cs = e.cycle_structure
    C = M.centralizer(PermutationGroup([e]))
    check('LNS.10: class 3A (cycle type 1^6 3^6): centraliser has order 1080 (= 3.A6)   [computed cycle type %s, order %d]' % (cs, C.order()), cs == {3: 6, 1: 6} and C.order() == 1080)
    # number of sextets
    tetr = list(itertools.combinations(range(24), 4)); idx = {}
    occ = [[] for _ in range(24)]
    sextets = set()
    for T in tetr:
        tm = sum(bit(i) for i in T)
        oc = [o for o in octads if o & tm == tm]
        sx = frozenset([tm] + [o ^ tm for o in oc])
        sextets.add(sx)
    nsx = len(sextets)
    check('LNS.10: 1771 sextets; M24 is transitive on them (5-transitive on points), so the sextet stabiliser has order |M24|/1771 = 138240   [computed %d sextets, %d]' % (nsx, 244823040//max(nsx, 1)), nsx == 1771 and 244823040 // nsx == 138240 and 244823040 % nsx == 0)
    # sextet from t
    fixed = [i for i in range(24) if e(i) == i]; cycs = [tuple(c) for c in e.cyclic_form]
    found = None
    for pi in itertools.permutations(range(6)):
        tets = [frozenset([fixed[i]]) | frozenset(cycs[pi[i]]) for i in range(6)]
        tm = [sum(bit(p) for p in T) for T in tets]
        if all((tm[i] | tm[j]) in octset for i in range(6) for j in range(i + 1, 6)): found = (tets, pi); break
    check('LNS.10: the six fixed points of the colour torus t (3A) and its six 3-cycles pair up into six tetrads {fixed} U {3-cycle} forming a sextet (any two make an octad)', found is not None)
    if found is None: return
    tets, pi = found
    tm = [sum(bit(p) for p in T) for T in tets]; Fm = sum(bit(p) for p in fixed)
    par = lambda w, m: bin(w & m).count('1') % 2
    same = all(len({par(w, m) for m in tm}) == 1 for w in ws)
    eqF = all(par(w, tm[0]) == par(w, Fm) for w in ws)
    n_even = sum(1 for w in ws if par(w, Fm) == 0)
    check('LNS.10: for every Golay word the parity on each tetrad of the sextet is the same and equals the parity on the 6 fixed points; 4096 = 2048 + 2048   [computed: same %s, = fixed-point parity %s, even words %d]' % (same, eqF, n_even), same and eqF and n_even == 2048)
    # hexacode: scores in F4 (labels 0,1,w,w^2 -> 0,1,2,3, addition = XOR, w*: 1->2->3->1)
    labels = []
    for i in range(6):
        lab = {fixed[i]: 0}; cyc = list(cycs[pi[i]]); p0 = cyc[0]
        q = p0
        for k in range(3): lab[q] = [1, 2, 3][k]; q = e(q)
        labels.append(lab)
    def score(w):
        sc = []
        for i in range(6):
            s_ = 0
            for p, l in labels[i].items():
                if w & bit(p): s_ ^= l
            sc.append(s_)
        return tuple(sc)
    evenw = [w for w in ws if par(w, Fm) == 0]
    hexa = {score(w) for w in evenw}
    wmul = lambda c: tuple({0: 0, 1: 2, 2: 3, 3: 1}[x] for x in c)
    closed = all(tuple(a ^ b for a, b in zip(u, v)) in hexa for u in list(hexa)[:20] for v in hexa) and all(wmul(c) in hexa for c in hexa)
    wd = Counter(sum(1 for x in c if x) for c in hexa)
    check('LNS.10: scores of the 2048 even words (origin = fixed point, nonzero = t-orbit labelled 1, w, w^2) form the hexacode: 64 words, F4-linear (t = multiplication by w), weight enumerator 1 + 45 x^4 + 18 x^6   [computed %d words, closed %s, %s]' % (len(hexa), closed, dict(sorted(wd.items()))),
          len(hexa) == 64 and closed and dict(wd) == {0: 1, 4: 45, 6: 18})
m24()
def classes14():
    # SL2(Z/14) = SL2(F2) x SL2(F7) acts on P^1(Z/14) = P^1(F2) x P^1(F7): 24 points
    S3 = perm_group([(1, 2, 0), (1, 0, 2)], 3)
    pts = [(i, j) for i in range(3) for j in range(8)]
    shapes = Counter(); n = 0
    for a in S3:
        for b in G168:
            perm = {(i, j): (a[i], b[j]) for (i, j) in pts}
            seen = set(); cyc = []
            for p in pts:
                if p in seen: continue
                L = 0; q = p
                while q not in seen: seen.add(q); q = perm[q]; L += 1
                cyc.append(L)
            shapes[tuple(sorted(cyc))] += 1; n += 1
    return shapes, n
shapes, nn = classes14()
want = {(1,)*24: '1A', tuple(sorted([1]*8 + [2]*8)): '2A', (2,)*12: '2B', tuple(sorted([1]*6 + [3]*6)): '3A', (3,)*8: '3B', (4,)*6: '4C', (6,)*4: '6B',
        tuple(sorted([1, 1, 2, 2, 3, 3, 6, 6])): '6A', tuple(sorted([1]*3 + [7]*3)): '7AB', (12, 12): '12B', (1, 2, 7, 14): '14AB', (3, 21): '21AB'}
check('LNS.10: the 1008 elements of S3 x PSL(2,7) acting on P^1(Z/14) have exactly the 12 M24 cycle shapes 1A, 2A, 2B, 3A, 3B, 4C, 6B, 6A, 7AB, 12B, 14AB, 21AB   [computed %d elements, %d shapes, extra %s, missing %s]' % (nn, len(shapes), [s for s in shapes if s not in want], [want[s] for s in want if s not in shapes]),
      nn == 1008 and set(shapes) == set(want))
note('LNS.10: the 12 classes are identified by cycle shape in the 24-point action; embedding of this action into the Golay-code M24 (Turyn construction) was not checked')

# =====================================================================================================
print()
print('%d / %d checks PASS   (%.1f s)' % (sum(ok), len(ok), time.time() - T0))
assert all(ok), 'some checks FAIL (see lines above)'
