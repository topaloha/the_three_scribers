"""BOD.25, the geometric half of the covering law (companion of bod25_cover_arith.py).
For q odd >= 5 with s = q^2 - 2 squarefree, N = 2s, A = (q-1)/2.  Readings used (the file does not define them):
 disc   = Ford disc of type e || N: centre -d/((N/e)c), radius sqrt(e)/(N c), gcd(e d, (N/e) c) = 1, any d (all translates);
          it is the isometric disc of gamma = (e x, y; N c, e d) in Gamma0(N)+ (det e), and the disc covers a point P iff
          Im(gamma P) > Im P, i.e. P is strictly inside it.  Type = e.  Covered = strictly inside (exact, Fractions).
 V1, V2, T = P_q, Q_q, R_q of the tail theorem.
 (1) number of discs strictly covering P_q equals 2^(omega(s)+1) - 4, one per type e not in {1, 2, s, N}; Q_q, R_q never covered
     (q <= QMAX, exact rationals);
 (2) orbit points (u, a) of 8a^2 - u^2 = s (form [a, u, 2a], disc -s): the step eps^-2 = 3 - 2 sqrt2 gives (u, a) -> (3u - 8a, 3a - u),
     shifts l = asinh(u/sqrt s) by exactly -2L (L = ln(1 + sqrt2), 60 digits) and sends the class of [a,u,2a] to its inverse (PARI);
     minimal a on 0 < u < sqrt s satisfies a <= A, and rho = a/A > 1/sqrt2;
 (3) G = H_P H_Q / content (half-turns at P_q, Q_q): at q = 11 it is (106,49;-238,-110), det 2, trace -4; for every covering disc
     (gamma0 = its matrix) and j = -4..4, Im(gamma0 G^j P)/Im P = A/a_j with a_j a positive integer on the Pell conic
     8a^2 - u^2 = s (right multiplication); and the left multiplication G^j gamma0 P is tested for contrast.
Run: OMP_NUM_THREADS=1 python3 checks/bod25_cover_geometry.py   (about a minute)"""
import math, sys
from fractions import Fraction as Fr
from math import isqrt, gcd
import cypari2, sympy as sp
from mpmath import mp, mpf, asinh, log, sqrt as msqrt
mp.dps = 60
P_ = cypari2.Pari(); P_.allocatemem(10**9)
ok = []
def check(name, cond): ok.append(bool(cond)); print(('PASS ' if cond else 'FAIL ') + name)
QMAX = 301
def sqfree(n): return all(e == 1 for e in sp.factorint(n).values())
def omega(n): return len(sp.factorint(n))
def hall(N): return [e for e in range(1, N + 1) if N % e == 0 and gcd(e, N // e) == 1]
def issq(n): return n >= 0 and isqrt(n) ** 2 == n

def vertices(q):
    s = q * q - 2
    x = lambda num, den: Fr(num, den)
    return {'P': (Fr(-(q - 2), 2 * (q - 1)), Fr(1, 4 * s * (q - 1) ** 2)),
            'Q': (Fr(-(q - 1), 2 * q), Fr(1, 2 * s * q * q)),
            'R': (Fr(-1, 2), Fr(1, 4 * s))}          # (x, y^2)

def discs_covering(q, pt):
    """all Ford discs (e, c, d) of Gamma0(2s)+ strictly containing the point pt = (x, y^2); exact."""
    s = q * q - 2; N = 2 * s; x0, y2 = pt; out = []
    yf = float(y2) ** 0.5
    for e in hall(N):
        m = N // e
        r2 = lambda c: Fr(e, (N * c) ** 2)
        cmax = int(math.sqrt(e) / (N * yf)) + 2
        for c in range(1, cmax + 1):
            if r2(c) <= y2: break
            rf = math.sqrt(e) / (N * c)
            lo = math.floor((-x0 - Fr(rf)) * m * c) - 1; hi = math.ceil((-x0 + Fr(rf)) * m * c) + 1
            for d in range(int(lo), int(hi) + 1):
                if gcd(e * d, m * c) != 1: continue
                if r2(c) - (Fr(-d, m * c) - x0) ** 2 > y2: out.append((e, c, d))
    return out

def matof(e, c, d, N):
    m = N // e
    # e x d - y m c = 1
    g, xx, yy = sp.gcdex(e * d, -(m * c))[2], None, None
    s_, t_, g = sp.gcdex(e * d, -(m * c))
    assert g == 1
    return ((e * int(s_), int(t_)), (N * c, e * d))   # det = e^2 x d - y N c ... check below
def mat(e, c, d, N):
    m = N // e
    s_, t_, g = sp.gcdex(e * d, -(m * c)); assert g == 1
    x, y = int(s_), int(t_)                      # e d x - m c y = 1
    M = ((e * x, y), (N * c, e * d)); assert M[0][0] * M[1][1] - M[0][1] * M[1][0] == e
    return M
def mul(A, B): return ((A[0][0]*B[0][0] + A[0][1]*B[1][0], A[0][0]*B[0][1] + A[0][1]*B[1][1]),
                       (A[1][0]*B[0][0] + A[1][1]*B[1][0], A[1][0]*B[0][1] + A[1][1]*B[1][1]))
def det(M): return M[0][0]*M[1][1] - M[0][1]*M[1][0]
def im_ratio(M, pt):
    x, y2 = pt; (a, b), (c, d) = M
    return det(M) / ((c * x + d) ** 2 + c * c * y2)
def halfturn(pt):
    x, y2 = pt                                  # tau^2 - 2x tau + (x^2 + y^2) = 0
    den = math.lcm(x.denominator, (x * x + y2).denominator)
    A = den; B = int(-2 * x * den); C = int((x * x + y2) * den); g = gcd(gcd(A, B), C)
    A, B, C = A // g, B // g, C // g
    M = ((B, 2 * C), (-2 * A, -B)); g = gcd(gcd(M[0][0], M[0][1]), gcd(M[1][0], M[1][1]))
    return tuple(tuple(v // g for v in row) for row in M)
def inatkin(M, N):
    e = det(M); (a, b), (c, d) = M
    return e > 0 and N % e == 0 and gcd(e, N // e) == 1 and a % e == 0 and d % e == 0 and c % N == 0
def matpow(M, j):
    if j < 0:
        (a, b), (c, d) = M; dt = det(M); inv = ((d, -b), (-c, a))   # = dt * M^-1 (projectively the same)
        M = inv; j = -j
    R = ((1, 0), (0, 1))
    for _ in range(j): R = mul(R, M)
    return R

# ---------- (1) ----------
n1 = 0; good1 = True; good1b = True; goodtype = True; bad = []
data = {}
for q in range(5, QMAX + 1, 2):
    s = q * q - 2
    if not sqfree(s): continue
    N = 2 * s; V = vertices(q)
    cov = discs_covering(q, V['P'])
    want = 2 ** (omega(s) + 1) - 4
    types = sorted(c[0] for c in cov)
    triv = {1, 2, s, N}
    if len(cov) != want or len(set(types)) != len(types) or set(types) & triv or set(types) != set(hall(N)) - triv:
        good1 = False; bad.append((q, len(cov), want))
    others = discs_covering(q, V['Q']) + discs_covering(q, V['R'])
    good1b &= not others
    data[q] = cov; n1 += 1
check('(1) V1 = P_q strictly covered by exactly 2^(omega(s)+1) - 4 discs, one per type n not in {1,2,s,N}, for all %d squarefree s (q <= %d); bad: %s'
      % (n1, QMAX, bad[:5]), good1)
check('(1) s prime (omega = 1) gives 0 discs; %d prime s among them' % sum(1 for q in data if sp.isprime(q*q-2)),
      all(len(v) == 0 for q, v in data.items() if sp.isprime(q*q-2)))
check('(1) V2 = Q_q and T = R_q never covered (q <= %d)' % QMAX, good1b)
ntot = sum(len(v) for v in data.values())
print('   total covering discs, q <= %d: %d (claim 3 quotes 436 covering elements)' % (QMAX, ntot))

# ---------- (2) ----------
L = log(1 + msqrt(2)); n2 = 0; steps = 0; good_shift = True; good_inv = True; good_amin = True; rho_min = (mpf(10), None); good_rho = True
good_eq = True; good_phi = True
for q in range(5, QMAX * 10 + 1, 2) if False else range(5, 2001, 2):
    s = q * q - 2
    if not sqfree(s): continue
    A = (q - 1) // 2
    base = []
    for a in range(1, isqrt(s) + 2):
        u2 = 8 * a * a - s
        if u2 > 0 and issq(u2) and 0 < isqrt(u2) * isqrt(u2) < s: base.append((isqrt(u2), a))
    amin = min(a for u, a in base)
    good_amin &= amin <= A and (amin < A or q in (5,)) or amin == A
    for u, a in base:
        rho = mpf(a) / A
        if rho < rho_min[0]: rho_min = (rho, q)
        good_rho &= rho * msqrt(2) > 1
    if q <= QMAX:
        for u0, a0 in base:
            for sg in (1, -1):
                u, a = sg * u0, a0
                for _ in range(3):
                    u1, a1 = 3 * u - 8 * a, 3 * a - u
                    good_eq &= 8 * a1 * a1 - u1 * u1 == s
                    sq = mp.sqrt(s)
                    good_shift &= abs(asinh(mpf(u1) / sq) - asinh(mpf(u) / sq) + 2 * L) < mpf(10) ** -50
                    c0 = P_.qfbred(P_.Qfb(a, u, 2 * a)); c1 = P_.qfbred(P_.Qfb(a1, u1, 2 * a1))
                    good_inv &= (c1 == P_.qfbred(P_.Qfb(a, -u, 2 * a)))
                    steps += 1; u, a = u1, a1
    n2 += 1
check('(2) orbit step (u,a)->(3u-8a, 3a-u) stays on 8a^2-u^2 = s (%d steps, q <= %d)' % (steps, QMAX), good_eq)
check('(2) the step shifts l = asinh(u/sqrt s) by exactly -2L (60 digits, error < 1e-50)', good_shift)
check('(2) the step inverts the class of [a, u, 2a] (PARI qfbred, %d steps)' % steps, good_inv)
check('(2) minimal orbit a on 0 < u < sqrt s satisfies a <= A = (q-1)/2 (q < 2001, %d values of s)' % n2, good_amin)
check('(2) rho = a/A > 1/sqrt2 for every orbit point with 0 < u < sqrt s (q < 2001); min rho = %s at q = %d (file: 0.7073)'
      % (mp.nstr(rho_min[0], 6), rho_min[1]), good_rho)

# ---------- (3) ----------
q = 11; s = 119; N = 238; V = vertices(q)
HP, HQ = halfturn(V['P']), halfturn(V['Q'])
prod = mul(HP, HQ); g = gcd(gcd(prod[0][0], prod[0][1]), gcd(prod[1][0], prod[1][1]))
G = tuple(tuple(v // g for v in row) for row in prod)
print('   q = 11: H_P =', HP, 'H_Q =', HQ, ' H_P H_Q / %d =' % g, G)
check('(3) q = 11: H_P, H_Q are half-turns of Gamma0(238)+ (trace 0, Atkin-Lehner shape)',
      HP[0][0] + HP[1][1] == 0 and HQ[0][0] + HQ[1][1] == 0 and inatkin(HP, N) and inatkin(HQ, N))
check('(3) q = 11: G = H_P H_Q/%d = (106,49;-238,-110) up to sign, det 2, trace -4 (computed %s, det %d, tr %d)'
      % (g, G, det(G), G[0][0] + G[1][1]),
      g == 119 and det(G) == 2 and (G == ((106, 49), (-238, -110)) or G == ((-106, -49), (238, 110))) and abs(G[0][0] + G[1][1]) == 4)
# heights at q = 11
cov11 = discs_covering(11, V['P']); A = 5
print('   q = 11 covering discs (e,c,d):', cov11)
rows = {}
for dsc in cov11:
    g0 = mat(*dsc, N)
    rows[dsc] = [im_ratio(mul(g0, matpow(G, j)), V['P']) for j in range(-3, 4)]
want = [Fr(5, a) for a in (501, 86, 15, 4, 9, 50, 291)]
alla = [[(A / r) for r in rr] for rr in rows.values()]
print('   A/ratio_j for each covering disc at q=11, j=-3..3:', [[str(v) for v in rr] for rr in alla])
hit = [rr for rr in rows.values() if rr == want or rr[::-1] == want]
check('(3) q = 11: some covering element gives heights A/a_j with a_j = 501,86,15,4,9,50,291 (j = -3..3) exactly', len(hit) >= 1)
# Pell orbit through (3,4)
orb = [(3, 4)]
for _ in range(3): u, a = orb[-1]; orb.append((3*u - 8*a, 3*a - u))
check('(3) a = 501,86,15,4,9,50,291 all satisfy 8a^2 - u^2 = 119 (orbit through (3,4))',
      all(issq(8 * a * a - 119) for a in (501, 86, 15, 4, 9, 50, 291)))
# general q
nel = 0; fails = 0; lfails = 0; lfail_ex = None; detg = set(); shape = True; nlt = 0
for q, cov in data.items():
    s = q * q - 2; N = 2 * s; V = vertices(q); A = Fr(q - 1, 2)
    if not cov: continue
    HP, HQ = halfturn(V['P']), halfturn(V['Q'])
    prod = mul(HP, HQ); g = gcd(gcd(prod[0][0], prod[0][1]), gcd(prod[1][0], prod[1][1]))
    Gq = tuple(tuple(v // g for v in row) for row in prod); detg.add((det(Gq), abs(Gq[0][0] + Gq[1][1])))
    shape &= inatkin(HP, N) and inatkin(HQ, N) and inatkin(Gq, N)
    for dsc in cov:
        g0 = mat(*dsc, N); nel += 1; bad_el = False; lbad = False
        for j in range(-4, 5):
            r = im_ratio(mul(g0, matpow(Gq, j)), V['P']); a = A / r
            if a.denominator != 1 or not issq(8 * a.numerator ** 2 - s): bad_el = True
            rl = im_ratio(mul(matpow(Gq, j), g0), V['P']); al = A / rl
            if al.denominator != 1 or not issq(8 * al.numerator ** 2 - s): lbad = True
        fails += bad_el; lfails += lbad
check('(3) every q: H_P, H_Q, G lie in Gamma0(N)+ (Atkin-Lehner shape); (det G, |tr G|) values = %s' % sorted(detg), shape and detg == {(2, 4)})
check('(3) right multiplication gamma0 G^j: %d covering elements (q <= %d, j = -4..4), failures = %d (file: 436, 0)' % (nel, QMAX, fails),
      nel == 436 and fails == 0)
print('   left multiplication G^j gamma0: %d of %d elements leave the Pell conic (file: left does not work)' % (lfails, nel))
check('(3) left multiplication fails for at least one element (contrast)', lfails > 0)
print('\n%d/%d passed' % (sum(ok), len(ok)))
assert all(ok)
