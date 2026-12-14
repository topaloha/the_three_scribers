"""BOD.31 / FLV.17 checks: what the corners of the kaleidoscope K hear (11-02, echolocation session).

Verifies:
  1. the local cusp-scattering factor N_p(s) of Gamma_0(p) is unitary on Re s = 1/2 and reflects (p-1)/(p+1)
     at the quarter-wave frequency t = pi/(2 ln p)  (the Fresnel numbers of FLV "cusps as media");
  2. the UV/IR signal u = eta(t)eta(14t)/(eta(2t)eta(7t)): g = u^4 is Gamma_0(14)- and Fricke-invariant, W_2 inverts it;
  3. the room in g: K maps onto the half unit disk; amplitude walls (oo-F, a = F-P7, R-oo: g real),
     phase walls (b = P7-Q3, c = Q3-R: |g| = 1); corners F, P7, Q3, R at u(F)^4, 1, e^{-i 47.81 deg}, -1;
  4. the four Heegner points of discriminant -56 (F, its W_2 partner, the two class-p3 points over Q3) are the
     branch points of X0(14) -> X0(14)+: w^2 = g^4 - 14g^3 + 19g^2 - 14g + 1 is 14a1;
  5. Kronecker at F: L'(0, chi_4) = -ln u(F), L'(0, chi_2) = ln(1 + sqrt 2), so 2 cosh L'(0,chi_4) = exp L'(0,chi_2);
  6. cosh d(F, Q3) = 4; the native flow N = H_Q3 H_R translates along the phase wall c, sinh c = sqrt(7/2);
  7. PREREGISTERED (dead): the period lattice of X0(14) does not see alpha (both diagonals are real periods).
Run: python3 checks/bod31_room_heard.py
"""
import math
import cypari2

P = cypari2.Pari()
P.set_real_precision(40)
P.allocatemem(10**9)
ok = []


def check(name, cond):
    ok.append(bool(cond))
    print(('PASS ' if cond else 'FAIL ') + name)


def close(a, b, tol=1e-15):
    diff = P(a) - P(b)
    if str(P.type(diff)) in ('t_MAT', 't_VEC', 't_COL'):
        return float(P.normlp(diff)) < tol
    return float(P.abs(diff)) < tol


# 1. local scattering factor = Fresnel step at the quarter-wave frequency
for p in (2, 7, 14):
    t = P.Pi()/(2*P.log(p))
    s = P('1/2') + P('I')*t
    off = p**s - p**(1 - s)
    den = p**(2*s) - 1
    N = P.matrix(2, 2, [(p - 1)/den, off/den, off/den, (p - 1)/den])
    U = P.conj(P.mattranspose(N))*N
    check('N_%d unitary on Re s = 1/2' % p, close(U, P.matid(2)))
    check('N_%d reflection at quarter wave = (p-1)/(p+1)' % p, close(P.abs(N[0, 0]), P(p - 1)/(p + 1)))


# 2. the UV/IR signal
def u(t):
    return P.eta(t, 1)*P.eta(14*t, 1)/(P.eta(2*t, 1)*P.eta(7*t, 1))


def g(t):
    return u(t)**4


t0 = P('0.123+0.456*I')
for a, b, c, d in ((1, 0, 14, 1), (3, 1, 14, 5), (5, 2, 42, 17)):
    check('g invariant under [[%d,%d],[%d,%d]]' % (a, b, c, d), close(g((a*t0 + b)/(c*t0 + d)), g(t0)))
check('u Fricke-invariant', close(u(-1/(14*t0)), u(t0)))
check('W_2 inverts u: u(W_2 t) u(t) = -i', close(u((2*t0 + 1)/(14*t0 + 8))*u(t0), -P('I')))

# 3. the room in g
def fixpt(M):
    a, b, c, d = M
    return ((a - d) + P.sqrt((a + d)**2 - 4*(a*d - b*c)))/(2*c)


Hh = {'F': (0, -1, 14, 0), 'P7': (-7, -2, 28, 7), 'Q3': (-14, -5, 42, 14), 'R': (-7, -4, 14, 7)}
C = {k: fixpt(m) for k, m in Hh.items()}
uF = u(C['F'])
check('u(F) + 1/u(F) = 1 + sqrt2', close(uF + 1/uF, 1 + P.sqrt(2)))
check('g(P7) = 1', close(g(C['P7']), 1, 1e-15))
check('g(R) = -1', close(g(C['R']), -1, 1e-15))
gQ = g(C['Q3'])
check('|g(Q3)| = 1 and 2 Re g(Q3) = 7 - 4 sqrt2', close(P.abs(gQ), 1, 1e-15) and close(2*P.real(gQ), 7 - 4*P.sqrt(2), 1e-15))
check('arg g(Q3) = -47.811 deg', abs(math.degrees(float(P.arg(gQ))) + 47.811) < 1e-3)
check('|u(Q3)| = 1: Q3 hears the UV/IR contrast as a pure phase', close(P.abs(u(C['Q3'])), 1, 1e-15))


def geodesic(z1, z2, n=9):
    x1, y1, x2, y2 = (float(P.real(z1)), float(P.imag(z1)), float(P.real(z2)), float(P.imag(z2)))
    if abs(x1 - x2) < 1e-12:
        return [P(x1) + P('I')*P(math.exp(math.log(y1) + (math.log(y2) - math.log(y1))*k/n)) for k in range(1, n)]
    cen = ((x2**2 + y2**2) - (x1**2 + y1**2))/(2*(x2 - x1))
    r = math.hypot(x1 - cen, y1)
    a1, a2 = math.atan2(y1, x1 - cen), math.atan2(y2, x2 - cen)
    return [P(cen + r*math.cos(a1 + (a2 - a1)*k/n)) + P('I')*P(r*math.sin(a1 + (a2 - a1)*k/n)) for k in range(1, n)]


walls = {'oo-F': (P('3*I'), C['F'], 'amp'), 'a = F-P7': (C['F'], C['P7'], 'amp'), 'b = P7-Q3': (C['P7'], C['Q3'], 'phase'),
         'c = Q3-R': (C['Q3'], C['R'], 'phase'), 'R-oo': (C['R'], P('-1/2+3*I'), 'amp')}
for name, (z1, z2, kind) in walls.items():
    gs = [g(z) for z in geodesic(z1, z2)]
    if kind == 'amp':
        check('wall %s: g real (amplitude wall), |g| < 1' % name, all(abs(float(P.imag(x))) < 1e-15*max(1, float(P.abs(x))) and float(P.abs(x)) < 1 for x in gs))
    else:
        check('wall %s: |g| = 1 (phase wall), Im g <= 0' % name, all(abs(float(P.abs(x)) - 1) < 1e-15 and float(P.imag(x)) <= 1e-15 for x in gs))

# 4. listeners: the four Heegner points of D = -56 and the double cover
forms = {'1': (14, 0, 1), 'p3': (42, 28, 5), 'p3^-1': (42, -28, 5), 'p3^2': (126, 112, 25)}
gv = {}
for k, (A, B, Cc) in forms.items():
    assert B*B - 4*A*Cc == -56 and A % 14 == 0 and B % 28 == 0
    gv[k] = g((-B + P.sqrt(-56))/(2*A))
check('Heegner listeners: g(1) g(p3^2) = 1, |g(p3^{+-1})| = 1', close(gv['1']*gv['p3^2'], 1, 1e-15) and close(P.abs(gv['p3']), 1, 1e-15) and close(P.abs(gv['p3^-1']), 1, 1e-15))
x = P('x')
prod = 1
for v in gv.values():
    prod = prod*(x - v)
target = x**4 - 14*x**3 + 19*x**2 - 14*x + 1
check('prod (x - g(listener)) = x^4 - 14x^3 + 19x^2 - 14x + 1', all(close(P.polcoef(prod, k), P.polcoef(target, k), 1e-15) for k in range(5)))
E = P.ellinit(P.ellfromeqn(P('y^2') - target))
check('w^2 = g^4 - 14g^3 + 19g^2 - 14g + 1 has minimal model 14a1 = X0(14)', list(P.ellminimalmodel(E)[:5]) == [1, 0, 1, 4, -6] and P.ellglobalred(E)[0] == 14)

# 5. Kronecker at F
bnr = P.bnrinit(P.bnfinit(P('y^2+14'), 1), 1)
check('Cl(Q(sqrt-14)) = Z/4', list(bnr[4][1]) == [4])
L4 = P.lfun(P.lfuncreate([bnr, [1]]), 0, 1)
L2 = P.lfun(P.lfuncreate([bnr, [2]]), 0, 1)
check("L'(0, chi_4) = -ln u(F)", close(L4, -P.log(uF), 1e-15))
check("L'(0, chi_2) = ln(1 + sqrt2)", close(L2, P.log(1 + P.sqrt(2)), 1e-15))
check("2 cosh L'(0, chi_4) = exp L'(0, chi_2)", close(2*P.cosh(L4), P.exp(L2), 1e-15))

# 6. the diagonal F-Q3 and the native flow on the phase wall c
cosh_FQ = 1 + P.norm(C['F'] - C['Q3'])/(2*P.imag(C['F'])*P.imag(C['Q3']))
check('cosh d(F, Q3) = 4', close(cosh_FQ, 4, 1e-15))
a, b, c, d = Hh['Q3']
e, f, gg, h = Hh['R']
N = (a*e + b*gg, a*f + b*h, c*e + d*gg, c*f + d*h)
check('N = H_Q3 H_R = 7 [[4, 3], [-14, -10]]: det 2, trace -6 after /7', N == (28, 21, -98, -70))
disc = (N[3] - N[0])**2 + 4*N[1]*N[2]
xs = [(-(N[3] - N[0]) + sgn*math.sqrt(disc))/(2*N[2]) for sgn in (1, -1)]
cen, rad = (xs[0] + xs[1])/2, abs(xs[0] - xs[1])/2
check('axis of N passes through Q3 and R (the wall c)', all(abs(math.hypot(float(P.real(C[k])) - cen, float(P.imag(C[k]))) - rad) < 1e-12 for k in ('Q3', 'R')))
cosh_c = 1 + P.norm(C['Q3'] - C['R'])/(2*P.imag(C['Q3'])*P.imag(C['R']))
check('sinh c = sqrt(7/2) = tan gamma', close(P.sqrt(cosh_c**2 - 1), P.sqrt(P('7/2')), 1e-15))

# 7. PREREGISTERED (rule frozen before computing): angle between the diagonals in the period lattice = alpha. Dead.
E14 = P.ellinit([1, 0, 1, 4, -6])
vals = {}
for sgn in (1, -1):
    M, xs_ = P.msfromell(E14, sgn)
    vals[sgn] = (P.mseval(M, xs_, [0, P('oo')]), P.mseval(M, xs_, [P('-1/7'), P('1/2')]))
check('periods: UV = -1/6, IR = -5/6 (real), minus parts 0 -> the room does not see alpha (DEAD)', vals[1] == (P('-1/6'), P('-5/6')) and vals[-1] == (0, 0))
check('IR = -1 - UV: the 5 is 6 - 1 (cuspidal group Z/6, Fricke sign), not s - p', vals[1][1] == -1 - vals[1][0])

# 8. what the corners see (visual angles = 2 * angle of parallelism of the distance to a line)
def vis(z, e1, e2):
    x, y = float(P.real(z)), float(P.imag(z))
    if e2 is None:
        d = math.asinh(abs(x - e1)/y)
    else:
        cc, rr = (e1 + e2)/2, abs(e1 - e2)/2
        d = math.asinh(abs((x - cc)**2 + y*y - rr*rr)/(2*rr*y))
    return math.degrees(4*math.atan(math.exp(-d)))


alpha_deg = 180 - 2*math.degrees(math.atan(math.sqrt(3.5)))
check('from Q3 the line of a (Fricke circle) subtends 90 deg = 2 theta23', abs(vis(C['Q3'], -1/math.sqrt(14), 1/math.sqrt(14)) - 90) < 1e-9)
check('from Q3 and from F the line R-oo subtends alpha (theta12 = 90 - alpha)', abs(vis(C['Q3'], -0.5, None) - alpha_deg) < 1e-9 and abs(vis(C['F'], -0.5, None) - alpha_deg) < 1e-9)
check('F lies on the UV axis, the IR geodesic and the Fricke circle (triple point)', abs(float(P.real(C['F']))) < 1e-15 and abs(float(P.abs(C['F'] - P('5/28'))) - 9/28) < 1e-15 and abs(float(P.abs(C['F'])) - 1/math.sqrt(14)) < 1e-15)
check('aperture of the exit (horocycle Im = 1) from F: sin = Im F = 1/sqrt14; from Q3: 1/(3 sqrt14)', close(P.imag(C['F']), 1/P.sqrt(14)) and close(P.imag(C['Q3']), 1/(3*P.sqrt(14))))

# 9. the two Frobenius roots: the gamma + pi and -gamma packages are Galois conjugates (sqrt2 -> -sqrt2)
def Umu1sq(cosd):
    s12, s13 = P('5/9'), 5/(9*P.sqrt(14))
    c12 = P.sqrt(1 - s12**2)
    return (s12**2 + c12**2*s13**2)/2 + s12*c12*s13*cosd


rt2 = P.sqrt(2)
check('|U_mu1|^2 = 2125/13122 -+ 50 sqrt2/2187 at cos delta = -+ sqrt2/3; rational at cos delta = 0',
      close(Umu1sq(-rt2/3), P('2125/13122') - 50*rt2/2187) and close(Umu1sq(rt2/3), P('2125/13122') + 50*rt2/2187) and close(Umu1sq(0), P('2125/13122')))

print('\n%d/%d passed' % (sum(ok), len(ok)))
assert all(ok)
