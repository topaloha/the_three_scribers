#!/usr/bin/env python3
"""STP.40: the phases at the neutral point F = z0 = 3i/sqrt14 of the flow (2, 3, 7).
Frozen before computing (hash 70648b02f36d4af9, text in STP.40): the phase list L, the target angles, priors P1-P3.
(1) the frozen list: exact cos^2 of each phase, hits on the targets; (2) the field lemma: every L-value w has
w/conj(w) in K = Q(sqrt-14), and 16 of the 18 phases lie in Z*gamma + Z*pi/2; (3) home fields Q(e^{2i theta}) of the
registered angles; (4) normal form of the time at F for every (p, q, s); (5) post hoc: chord angles at F to the six
points of the flow and the four mirror points of STP.38 form Z*gamma/2 + Z*pi/4 (45 deg in, arcsin(3/4) and theta13 out);
(6) the three wall flows (2, m, m^2 - 2): fields of their neutral points and the units e^{2 l_m}."""
import itertools, hashlib, sympy as sp, mpmath as mp
mp.mp.dps = 50
I, sqrt = sp.I, sp.sqrt
ok = []
def check(name, cond):
    ok.append(bool(cond)); print('  [%s] %s' % ('ok' if cond else 'FAIL', name))

# ---------------- (1) the frozen list
r, h, zeta = sp.symbols('r h zeta')
z0, rp, rm = 3 * I / sqrt(14), sp.Rational(3, 2), sp.Rational(-3, 7)
gam = sp.atan(sqrt(sp.Rational(7, 2)))
E2 = (-5 + 2 * sqrt(14) * I) / 9                                # e^{2 i gamma}
beta = -r * (2 * r - 3) * (7 * r + 3) / (14 * r**2 + 9)
ser = sp.series(sp.simplify(beta.subs(r, z0 + h)), h, 0, 3).removeO()
c = sp.radsimp(ser.coeff(h, -1)); a0, a1, a2 = [sp.radsimp(ser.coeff(h, k)) for k in (0, 1, 2)]
invb = sp.together(1 / beta)                                     # t' = 1/beta, t = ln r/((r - 3/2)(r + 3/7))
Td = [sp.radsimp(sp.simplify(sp.diff(invb, r, k).subs(r, z0))) for k in (1, 2, 3)]
P = 14 * r**2 - 15 * r - 9
zc = sp.conjugate(z0)
def cr(a, b, cc, d):                                              # CR(a,b;c,d) = (a-c)(b-d)/((a-d)(b-c)); 'inf' allowed
    if d == 'inf': return sp.radsimp((a - cc) / (b - cc))
    if b == 'inf': return sp.radsimp((a - cc) / (a - d))
    return sp.radsimp(((a - cc) * (b - d)) / ((a - d) * (b - cc)))
L = {'z0': z0, 'z0-3/2': z0 - rp, 'z0+3/7': z0 - rm, 'Res c': c, 'a0': a0, 'a1': a1, 'a2': a2,
     "t''(z0)": Td[0], "t'''(z0)": Td[1], "t''''(z0)": Td[2], 'P(z0)': sp.expand(P.subs(r, z0)), "P'(z0)": sp.expand(sp.diff(P, r).subs(r, z0)),
     'CR(z0,0;r+,r-)': cr(z0, 0, rp, rm), 'CR(z0,inf;r+,r-)': cr(z0, 'inf', rp, rm), 'CR(z0,0;r+,inf)': cr(z0, 0, rp, 'inf'),
     'CR(z0,0;r-,inf)': cr(z0, 0, rm, 'inf'), 'CR(z0,z0b;0,inf)': cr(z0, zc, 0, 'inf'), 'CR(z0,z0b;r+,r-)': cr(z0, zc, rp, rm)}
targets = {'theta12': sp.Rational(56, 81), 'gamma': sp.Rational(2, 9), '2gamma': sp.Rational(25, 81), 'asin(3/4)': sp.Rational(7, 16),
           '45deg': sp.Rational(1, 2), 'theta13': 1 - sp.Rational(25, 1134), '22.5deg': (2 + sqrt(2)) / 4}
def cos2(w):
    re_, im_ = sp.re(w), sp.im(w); return sp.nsimplify(sp.radsimp(re_**2 / (re_**2 + im_**2)))
def hits(c2):
    return [n for n, t in targets.items() if sp.simplify(c2 - t) == 0] + ['90-' + n for n, t in targets.items() if sp.simplify(c2 - (1 - t)) == 0]
def in_K(u):                                                      # u = a + b sqrt(-14), a, b rational?
    u = sp.radsimp(sp.expand(u)); a_, b_ = sp.re(u), sp.simplify(sp.im(u) / sqrt(14))
    return a_.is_rational and b_.is_rational
def lattice_k(u, K=8):                                            # u = +-E2^k ?  <=>  phase in Z gamma + Z pi/2 (mod pi)
    for k in range(-K, K + 1):
        for sg in (1, -1):
            if sp.simplify(sp.expand(u - sg * E2**k)) == 0: return (k, sg)
    return None
print('(1) phases at F = z0 (deg mod 180), exact cos^2, hits; (2) w/conj(w) in K, lattice Z gamma + Z pi/2:')
nhit = {'P1': False, 'P2': False}; nlat = 0; allK = True
for k, w in L.items():
    c2 = cos2(w); deg = float(mp.degrees(mp.arg(complex(sp.N(w, 40))))) % 180
    u = sp.radsimp(w / sp.conjugate(w)); K_ = in_K(u); lat = lattice_k(u); allK &= K_; nlat += lat is not None
    hs = hits(c2); nhit['P1'] |= any('asin(3/4)' in x for x in hs); nhit['P2'] |= any('theta13' in x for x in hs)
    print('   %-18s %9.4f  cos^2 = %-18s in K: %-5s  lattice: %-8s %s' % (k, deg, str(c2)[:18], K_, ('E2^%d' % lat[0] if lat[1] > 0 else '-E2^%d' % lat[0]) if lat else '--', hs))
print('   a1 = sqrt(-14)(3 + sqrt(-14))^2/112:', sp.simplify(a1 - sqrt(14) * I * (3 + sqrt(14) * I)**2 / 112) == 0, '  (N(3 + sqrt-14) = 23)')
print('   monodromy 2 pi Re c = 2 pi (1/p + 1/s) = 9 pi/7 (a 14th root of unity, not the phase of a K-number)')
check('Re c = 1/p + 1/s = 9/14', sp.simplify(sp.re(c) - sp.Rational(9, 14)) == 0)
check('every L-value w has w/conj(w) in K (field lemma)', allK)
check('16 of 18 phases lie in Z gamma + Z pi/2; the two others are raw Laurent terms (a1, t\'\'\'\')', nlat == 16)
check('P1 fails: no phase is arcsin(3/4) or its complement', not nhit['P1'])
check('P2 fails: no phase is theta13 or its complement', not nhit['P2'])
names = list(L); p3 = False
for i, j in itertools.combinations(range(len(names)), 2):
    ai, aj = mp.arg(complex(sp.N(L[names[i]], 50))), mp.arg(complex(sp.N(L[names[j]], 50)))
    for v in (ai + aj, ai - aj):
        for t in (mp.asin(mp.mpf(3) / 4), mp.pi / 2 - mp.asin(mp.mpf(3) / 4)):
            vv = v % mp.pi; p3 |= min(abs(vv - t), abs(vv - (mp.pi - t))) < mp.mpf(10)**-30
check('P3 fails: no pairwise sum or difference of the 18 phases is arcsin(3/4) or its complement (306 combinations)', not p3)

# ---------------- (3) home fields
x = sp.symbols('x')
def home(cs):                                                      # cs = (cos theta, sin theta), exact
    w = sp.expand((cs[0] + I * cs[1])**2); mpol = sp.minimal_polynomial(w, x); d = sp.degree(mpol, x)
    if d == 1: return 'Q'
    if d == 2:
        cf = sp.Poly(mpol, x).all_coeffs(); disc = sp.nsimplify(cf[1]**2 - 4 * cf[0] * cf[2]); num, den = sp.fraction(disc)
        D = sp.sign(disc) * sp.prod([pp for pp, e in sp.factorint(abs(num * den)).items() if e % 2])
        return 'Q(sqrt(%s))' % D
    return 'degree %d' % d
R = sp.Rational
angles = [('theta12 = arcsin(5/9)', (sqrt(56) / 9, R(5, 9))), ('gamma', (sqrt(2) / 3, sqrt(7) / 3)), ('delta R3 = gamma + pi', (-sqrt(2) / 3, -sqrt(7) / 3)),
          ('theta23 D5 = 45 deg', (sqrt(2) / 2, sqrt(2) / 2)), ('theta23 D5b = arcsin(3/4)', (sqrt(7) / 4, R(3, 4))),
          ('theta13 = arcsin(5/(9 sqrt14))', (sqrt(1 - R(25, 1134)), 5 / (9 * sqrt(14)))), ('beta CKM = 22.5 deg', (sqrt(2 + sqrt(2)) / 2, sqrt(2 - sqrt(2)) / 2)),
          ('alpha21 = arctan(4/3)', (R(3, 5), R(4, 5))), ('alpha31 = arccos(-5/27)/2', (sqrt(R(11, 27)), 4 / sqrt(27))),
          ('gamma/2 (the tick)', (sqrt((1 + sqrt(2) / 3) / 2), sqrt((1 - sqrt(2) / 3) / 2)))]
print('(3) home fields Q(e^{2 i theta}):')
hf = {}
for n, t in angles:
    hf[n] = home(t); print('   %-32s %s' % (n, hf[n]))
check('theta12, gamma, delta R3 live in K; D5 in Q(i); D5b in Q(sqrt-7); theta13 in Q(sqrt-1109)',
      hf['theta12 = arcsin(5/9)'] == hf['gamma'] == hf['delta R3 = gamma + pi'] == 'Q(sqrt(-14))' and hf['theta23 D5 = 45 deg'] == 'Q(sqrt(-1))'
      and hf['theta23 D5b = arcsin(3/4)'] == 'Q(sqrt(-7))' and hf['theta13 = arcsin(5/(9 sqrt14))'] == 'Q(sqrt(-1109))' and sp.isprime(1109))

# ---------------- (4) normal form of the time at F, every member
p, q, s = sp.symbols('p q s', positive=True)
Z0, RP, RM = I * q / sqrt(p * s), q / p, -q / s
Tr = lambda rr: rr / ((rr - RP) * (rr - RM))                     # e^t
rz = Z0 * (1 + zeta) / (1 - zeta)                                 # zeta = (r - F)/(r - conj F): the disk at F, zeta(inf) = 1, zeta(0) = -1
em = (p - s - 2 * I * sqrt(p * s)) / (p + s)                      # e^{-2 i gamma}, tan^2 gamma = s/p
print('(4) normal form at F:')
check('e^{t - t(F)} = (1 - zeta^2)/(1 - e^{-4 i gamma} zeta^2) for all (p, q, s)', sp.simplify(Tr(rz) / Tr(Z0) - (1 - zeta**2) / (1 - em**2 * zeta**2)) == 0)
check('(z0 + r+)/(z0 - r+) = e^{-2 i gamma} = -(z0 + r-)/(z0 - r-)  (z0^2 = r+ r-)', sp.simplify((Z0 + RP) / (Z0 - RP) - em) == 0 and sp.simplify((Z0 + RM) / (Z0 - RM) + em) == 0)
jets = [sp.N((sp.exp(-4 * I * n * gam) - 1) / n, 30) for n in range(1, 6)]
pj = [float(mp.degrees(mp.arg(complex(j)))) % 180 for j in jets]
pred = [float((-90 - 2 * n * sp.N(gam * 180 / sp.pi, 30))) % 180 for n in range(1, 6)]
print('   jets of t at F: phases', ['%.4f' % v for v in pj], ' = -90 - 2n gamma mod 180:', ['%.4f' % v for v in pred])
check('jet phases -pi/2 - 2 n gamma, moduli 2|sin 2n gamma|/n (n = 1..5)', max(abs(a_ - b_) for a_, b_ in zip(pj, pred)) < 1e-9)

# ---------------- (5) post hoc: chord angles at F with the mirror points of STP.38
q0 = 3
g_pts = [q0 * (-2 + sg * q0 * sqrt(2)) / 14 for sg in (1, -1)]     # fixed points of g (T^ = +1)
fg_pts = [q0 * (7 + sg * q0 * sqrt(7)) / 14 for sg in (1, -1)]     # fixed points of fg (T^ = -1)
gfun = lambda rr: -3 * (2 * rr - 3) / (2 * (7 * rr + 3))
fgfun = lambda rr: 3 * (7 * rr + 3) / (7 * (2 * rr - 3))
check('the four points are the fixed points of g and fg', all(sp.simplify(gfun(x0) - x0) == 0 for x0 in g_pts) and all(sp.simplify(fgfun(x0) - x0) == 0 for x0 in fg_pts))
EG = (sqrt(2) + I * sqrt(7)) / 3                                  # e^{i gamma}
pts = {'0': 0, 'r+': rp, 'r-': rm, 'x1 (g)': g_pts[0], 'x2 (g)': g_pts[1], 'x3 (fg)': fg_pts[0], 'x4 (fg)': fg_pts[1]}
def chord(x0):                                                    # e^{2 i arg(x0 - F)} = (x0 - F)/(x0 - conj F)
    return sp.radsimp((x0 - z0) / (x0 - zc))
print('(5) chord directions from F (mod 180), as -90 + a gamma/2 + b 45:')
allin = True; dirs = {}
for n, x0 in pts.items():
    u = chord(x0); found = None
    for a_ in range(-8, 9):
        for b_ in range(4):
            if sp.simplify(sp.expand(u - (-1) * EG**a_ * I**b_)) == 0: found = (a_, b_); break
        if found: break
    allin &= found is not None; dirs[n] = found
    print('   %-8s %9.4f  (a, b) = %s' % (n, float(mp.degrees(mp.arg(complex(sp.N(x0 - z0, 40))))) % 180, found))
check('all chord directions at F lie in -pi/2 + Z gamma/2 + Z pi/4 (with infinity at pi/2)', allin)
check('the g- and fg-fixed points subtend exactly 45 deg at F (D5 is a chord angle at F)', sp.simplify(chord(g_pts[0]) / chord(fg_pts[1]) - I) == 0)
th23 = (-1 + 3 * sqrt(7) * I) / 8                                 # e^{2 i arcsin(3/4)}
# arcsin(3/4) in Z gamma/2 + Z pi/4 (mod pi)  <=>  th23 in {K^1, i K^1, e^{i gamma} K^1, i e^{i gamma} K^1}: real parts must be rational
cosets = [th23, th23 / I, th23 / EG, th23 / (I * EG)]
check('arcsin(3/4) is not in Z gamma/2 + Z pi/4: th23 / {1, i, e^{i gamma}, i e^{i gamma}} is outside K in each coset',
      all(not in_K(u) for u in cosets))
mx = min(abs(((mp.asin(mp.mpf(3) / 4) - a_ * mp.atan(mp.sqrt(mp.mpf(7) / 2)) / 2 - b_ * mp.pi / 4) / mp.pi + mp.mpf(1) / 2) % 1 - mp.mpf(1) / 2)
         for a_ in range(-400, 401) for b_ in range(4))
print('   closest approach of arcsin(3/4) to a gamma/2 + b pi/4, |a| <= 400: %.3e of pi' % mx)

# ---------------- (6) the three wall flows (2, m, m^2 - 2)
print('(6) wall flows (2, m, m^2 - 2):')
ok6 = True
for m_, wall in ((2, 'b'), (3, 'c'), (4, 'a')):
    p_, q_, s_ = 2, m_, m_ * m_ - 2
    F_m = I * q_ / sqrt(p_ * s_)
    D = -1 if p_ * s_ == 4 else -sp.prod([pp for pp, e in sp.factorint(p_ * s_).items() if e % 2])
    unit = m_**2 - 1 + m_ * sqrt(m_**2 - 2)
    phi = sp.asin(sp.Rational(s_ - p_, s_ + p_)); bm = -r * (p_ * r - q_) * (s_ * r + q_) / (p_ * s_ * r**2 + q_**2)
    cm = sp.radsimp(sp.residue(bm, r, F_m))
    ok6 &= sp.simplify(sp.expand(unit * (m_**2 - 1 - m_ * sqrt(m_**2 - 2))) - 1) == 0 and abs(float(sp.N(sp.arg(cm) - phi))) < 1e-12
    print('   wall %s, m = %d: F_m = %s in Q(sqrt(%d)); phi_m = arcsin(%s) = %.4f deg; e^{2 l_m} = %s; gamma_m = gd(l_m) = %.4f deg'
          % (wall, m_, F_m, D, sp.Rational(s_ - p_, s_ + p_), float(phi * 180 / sp.pi), unit, float(sp.atan(sqrt(sp.Rational(s_, p_))) * 180 / sp.pi)))
check('residue phases of the wall flows are arcsin((s - p)/(s + p)) and e^{2 l_m} are norm-one units', ok6)
print('%d/%d checks pass' % (sum(ok), len(ok)))
