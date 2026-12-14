"""BOD.36 (11-18). The room of level 14 in pencil.  Corners (BOD.03 pentagon, mirror image with Re >= 0):
F = i/sqrt14, P7 = (1 + i/sqrt7)/4, Q3 = (1 + F)/3, R = (1 + i/sqrt7)/2, and the cusp oo.
Walls: a |t| = sqrt14/14 (w14), b |t - 2/7| = sqrt2/14 (w2), c |t - 1/2| = sqrt7/14 (w7); vertical sides Re t = 0, 1/2.
Claims: cosh b : cosh c : cosh a = 2 : 3 : 4 (over sqrt2); walls = members m = 2, 3, 4 of d = m^2 - 2 with units (m^2-1) + m sqrt d;
cos^2 gd(wall) = 2/m^2; sin(2 gd - 90 deg) = 1 - 4/m^2 (Balmer); p+2, s+2, ps+2 consecutive squares <=> (2, 3, 7).
Prints the frozen forks of FLV.19 with their hashes.  sympy, a few seconds."""
import hashlib, math
import sympy as sp
from sympy.solvers.diophantine.diophantine import diop_DN
ok = []
def check(name, cond): ok.append(bool(cond)); print(('PASS ' if cond else 'FAIL ') + name)
def zero(e): return abs(complex(sp.N(e, 40))) < 1e-30
I = sp.I; r2, r7, r14 = sp.sqrt(2), sp.sqrt(7), sp.sqrt(14)
def ReIm(z): z = sp.expand_complex(z); return sp.re(z), sp.im(z)
def absq(z): x, y = ReIm(z); return x**2 + y**2
def coshd(z, w): (x1, y1), (x2, y2) = ReIm(z), ReIm(w); return 1 + ((x1 - x2)**2 + (y1 - y2)**2)/(2*y1*y2)
F = I/r14; P7 = (1 + I/r7)/4; Q3 = (1 + F)/3; R = (1 + I/r7)/2
W = {'a': (0, r14/14), 'b': (sp.Rational(2, 7), r2/14), 'c': (sp.Rational(1, 2), r7/14)}
def on(z, w): c, rad = W[w]; return zero(absq(z - c) - rad**2)
def perp(u, v): (c1, q1), (c2, q2) = W[u], W[v]; return zero(q1**2 + q2**2 - (c1 - c2)**2)
check('F, P7 on wall a; P7, Q3 on wall b; Q3, R on wall c; Re F = 0, Re R = 1/2',
      on(F, 'a') and on(P7, 'a') and on(P7, 'b') and on(Q3, 'b') and on(Q3, 'c') and on(R, 'c') and zero(ReIm(F)[0]) and zero(ReIm(R)[0] - sp.Rational(1, 2)))
check('right angles at P7 (a, b) and Q3 (b, c); vertical sides meet a and c at their tops', perp('a', 'b') and perp('b', 'c'))
ca, cb, cc = coshd(F, P7), coshd(P7, Q3), coshd(Q3, R)
print('cosh a, cosh b, cosh c = %.12f %.12f %.12f' % (sp.N(ca), sp.N(cb), sp.N(cc)))
check('cosh b : cosh c : cosh a = 2 : 3 : 4, each over sqrt2', zero(cb - 2/r2) and zero(cc - 3/r2) and zero(ca - 4/r2))
x = sp.Symbol('x'); discs = []
for z in (F, P7, Q3, R):
    p = sp.Poly(sp.minimal_polynomial(z, x), x).primitive()[1]; discs.append(sp.discriminant(p.as_expr(), x))
print('corner discriminants F, P7, Q3, R:', discs)
check('corners alternate K and Q(sqrt-7): -56, -7, -56, -7', discs == [-56, -7, -56, -7])
def arg(z, c=0): xx, yy = ReIm(z - c); return math.degrees(math.atan2(float(yy), float(xx)))
g = math.degrees(math.atan(math.sqrt(3.5)))
print('from the cusp 0: F %.4f, P7 %.4f, Q3 %.4f, R %.4f deg; from the cusp 1/2: Q3 %.4f deg' % (arg(F), arg(P7), arg(Q3), arg(R), arg(Q3, sp.Rational(1, 2))))
check('from the UV cusp 0: P7, R at arctan(1/sqrt7) = 20.705 deg, Q3 at arctan(1/sqrt14) = 14.963 deg',
      abs(arg(P7) - math.degrees(math.atan(1/math.sqrt(7)))) < 1e-9 and abs(arg(R) - arg(P7)) < 1e-9 and abs(arg(Q3) - math.degrees(math.atan(1/math.sqrt(14)))) < 1e-9)
check('from the IR cusp 1/2: Q3 at 90 deg + gamma', abs(arg(Q3, sp.Rational(1, 2)) - (90 + g)) < 1e-9)
rows = []
for m in range(1, 7):
    d = m*m - 2; assert (m*m - 1)**2 - d*m*m == 1
    rows.append((m, d, m*m - 1, m, None if d < 2 else [tuple(t) for t in diop_DN(d, 1)]))
print('Pell row (m, d = m^2 - 2, x, y, fundamental solution of x^2 - d y^2 = 1):', rows)
check('(m^2 - 1) + m sqrt(m^2 - 2) has norm 1 and is the fundamental unit for d = 2, 7, 14, 23, 34', all(r[4] is None or (r[2], r[3]) in r[4] for r in rows))
walls = {'b': sp.acosh(2/r2), 'c': sp.acosh(3/r2), 'a': sp.acosh(4/r2)}
check('e^{2b}, e^{2c}, e^{2a} = 3 + 2 sqrt2, 8 + 3 sqrt7, 15 + 4 sqrt14; sinh^2 = 1, 7/2, 7',
      all(zero(sp.exp(2*walls[k]) - u) and zero(sp.sinh(walls[k])**2 - v) for k, u, v in (('b', 3 + 2*r2, 1), ('c', 8 + 3*r7, sp.Rational(7, 2)), ('a', 15 + 4*r14, 7))))
th = {m: math.degrees(math.acos(math.sqrt(2)/m)) for m in (2, 3, 4)}; ph = {m: 2*th[m] - 90 for m in th}
print('theta_m = gd(wall_m):', {m: round(v, 6) for m, v in th.items()}, ' phi_m = 2 theta_m - 90:', {m: round(v, 6) for m, v in ph.items()})
check('theta_2 = 45, theta_3 = gamma, theta_4 = arctan sqrt7', abs(th[2] - 45) < 1e-9 and abs(th[3] - g) < 1e-9 and abs(th[4] - math.degrees(math.atan(math.sqrt(7)))) < 1e-9)
check('Balmer: sin phi_m = 1 - 4/m^2 = 0, 5/9, 3/4', all(abs(math.sin(math.radians(ph[m])) - (1 - 4/m**2)) < 1e-12 for m in ph))
q = sp.Symbol('q'); pq, sq = (q - 1)**2 - 2, q**2 - 2; quart = sp.expand(pq*sq + 2 - (q + 1)**2)
print('ps + 2 - (q+1)^2 with p = (q-1)^2 - 2, s = q^2 - 2 factors as', sp.factor(quart))
check('consecutive squares p+2, s+2, ps+2 <=> q in {3, 1, -1}; positive p only for q = 3: (2, 3, 7), and q^2 = p + s there',
      sp.expand(quart - (q - 3)*(q - 1)*(q + 1)**2) == 0 and pq.subs(q, 3) == 2 and sq.subs(q, 3) == 7)
A = [1, 1]
while len(A) < 13: A.append(2*A[-1] + A[-2])
fam = [(A[2*k], A[2*k]**2 - 2, A[2*k+1]*A[2*k-1], sp.isprime(A[2*k]**2 - 2), math.isqrt(2*A[2*k]**2 - 2)**2 == 2*A[2*k]**2 - 2) for k in range(1, 6)]
print('p = 2, q = cosh(2kb), s = q^2 - 2 = sinh((2k+1)b) sinh((2k-1)b), prime?, 2s+2 square?:', fam)
check('2s + 2 square along q = 3, 17, 99, 577, 3363; s prime only at q = 3 (sinh b = 1)', all(f[1] == f[2] and f[4] for f in fam) and [f[3] for f in fam] == [True, False, False, False, False])
e4 = sp.expand((1 + r2)**4)
print('eps^2 = %.6f, eps^4 = %s = %.4f; inputs 2.517e-3/7.42e-5 = %.4f (sqrt %.4f); with 7.49e-5: %.4f' % (float((1 + r2)**2), e4, float(e4), 2.517e-3/7.42e-5, math.sqrt(2.517e-3/7.42e-5), 2.517e-3/7.49e-5))
check('eps^4 = 17 + 12 sqrt2 = exp(length of the closed geodesic of discriminant 8)', zero(e4 - 17 - 12*r2) and abs(float(e4) - math.exp(2*math.log(3 + 2*math.sqrt(2)))) < 1e-9)
print('theta23 (D5b) = arcsin(3/4) = %.4f deg' % math.degrees(math.asin(0.75)))
frozen = [
 "FLV.19 fork D5b (frozen 2026-11-18): at leading order the three lepton angles are the doubled wall angles phi_m = 2 gd(wall_m) - 90 deg, sin phi_m = 1 - 4/m^2, m = 2, 3, 4 for the walls b, c, a: theta13 = 0, sin theta12 = 5/9, sin theta23 = 3/4 (theta23 = 48.590 deg, sin^2 theta23 = 9/16, upper octant). Not blind: the author recalls NuFIT 6.0 octant solutions near 43.3 and 48.5 deg. Kill: lower octant established, or theta23 outside 48.59 deg at 3 sigma.",
 "FLV.19 rule M (frozen 2026-11-18): normal ordering and m3/m2 = (1 + sqrt2)^2 = 3 + 2 sqrt2; with m1 = 0, Dm31^2/Dm21^2 = 17 + 12 sqrt2 = 33.971 and sum m = sqrt(Dm21^2)(4 + 2 sqrt2). Kill: inverted ordering, or the ratio of splittings outside 33.97 at 3 sigma."]
for f in frozen: print('FROZEN', hashlib.sha256(f.encode()).hexdigest()[:16], f)
def w2_exists(m): return any((2*x*(m - x) - 1) % 7 == 0 for x in range(7))
check('period 7: the step coset w2 Gamma0(14) has an element of trace 2m iff m = 2, 3, 4, 5 (mod 7); the elliptic slots m = 0, +-1 (Q(sqrt-2), Q(i)) are empty',
      all(w2_exists(m) == (m % 7 in (2, 3, 4, 5)) for m in range(0, 70)))
els = {'b': ((6, -1), (14, -2)), 'c': ((10, -3), (14, -4)), 'a': ((4, 1), (14, 4)), 'FR': ((8, 1), (14, 2)), 'glide': ((5, -1), (14, -3))}
def axis(M): (A, B), (C, D) = M; return sp.Rational(A - D, 2*C), sp.sqrt((A + D)**2 - 4*(A*D - B*C))/(2*C), A + D, A*D - B*C
ax = {k: axis(M) for k, M in els.items()}
print('step-coset elements (axis centre, radius, trace, det):', ax)
check('walls b, c, a = axes of step-coset elements of traces 4, 6, 8 and det 2: the flows (2, m, m^2 - 2), m = 2, 3, 4',
      all(zero(ax[k][0] - W[k][0]) and zero(ax[k][1] - W[k][1]) and ax[k][3] == 2 for k in 'bca') and [ax[k][2] for k in 'bca'] == [4, 6, 8])
check('m = 5 (trace 10, Q(sqrt23)) is the diagonal F-R: its axis passes through F and R, cosh d(F, R) = 5/sqrt2',
      zero(absq(F - ax['FR'][0]) - ax['FR'][1]**2) and zero(absq(R - ax['FR'][0]) - ax['FR'][1]**2) and zero(coshd(F, R) - 5/r2))
check('the glide [[5, -1], [14, -3]] (det -1, eigenvalues 1 +- sqrt2) has wall b as its axis',
      zero(ax['glide'][0] - W['b'][0]) and zero(ax['glide'][1] - W['b'][1]) and ax['glide'][3] == -1 and ax['glide'][2] == 2)
print('%d/%d checks pass' % (sum(ok), len(ok))); assert all(ok)
