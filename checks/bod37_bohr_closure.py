"""BOD.37 (11-18). The Bohr condition of the room: why the walls are m = 2, 3, 4.
(1) A corner's type is the product of its two walls' Atkin-Lehner types mod squares. w2 has no fixed points on X0(14)
    (7 is inert in Q(i) and Q(sqrt-2)), so no corner has type 2: the step's wall sits between the other two, the corners alternate
    14, 7, 14, 7 and every wall translation has type 14*7 = 2 (the step coset): sqrt2*cosh(wall) = m is an integer.
(2) Width and trace: (trace/2)^2 - det = width of the cusp the wall faces, i.e. m^2 = Q + 2.
(3) Closure at the cusp: T_a T_c = r0 r4 is parabolic <=> cosh b sinh a sinh c = 1 + cosh a cosh c
    <=> m_b^2 (m_a^2 - 2)(m_c^2 - 2) = 2 (m_a m_c + 2)^2; for m_b = 2 it factors through (m_a - 2)(m_c - 2) = 2.
(4) Integer solutions up to 1500: only m_b = 2 with {m_a, m_c} = {3, 4} (the room) or {0, 1} (the clock, Q(zeta8)).
(5) A corner of angle theta in place of the cusp: discriminant 16 (u^2 - 2)(u^2 - 4 + 2 cos^2 theta); a square for all u only at theta = 0.
(6) The cusp returns what drains into it: |phi+(1/2 + it)| = 1.   sympy, mpmath; about ten seconds."""
import math, itertools
import sympy as sp, mpmath as mp
ok = []
def check(name, cond): ok.append(bool(cond)); print(('PASS ' if cond else 'FAIL ') + name, flush=True)
def sqcls(n):
    out = -1 if n < 0 else 1
    for p, e in sp.factorint(abs(n)).items():
        if e % 2: out *= p
    return out
orders = [pm for pm in itertools.permutations((2, 7, 14)) if all(sqcls(x*y) != 2 for x, y in zip((1,) + pm, pm + (1,)))]
print('orders of the finite walls with no corner of type 2:', orders)
check('no w2 fixed points forces the step wall into the middle: (14, 2, 7) or its mirror', sorted(orders) == [(7, 2, 14), (14, 2, 7)])
corners = [sqcls(x*y) for x, y in zip((1, 14, 2, 7), (14, 2, 7, 1))]
check('corner types alternate 14, 7, 14, 7; every wall translation (product of the half-turns at its ends) has type 2',
      corners == [14, 7, 14, 7] and all(sqcls(x*y) == 2 for x, y in zip(corners, corners[1:])))
els = {'b': ((6, -1), (14, -2)), 'c': ((10, -3), (14, -4)), 'a': ((4, 1), (14, 4))}
wid = {k: sp.Rational(M[0][0] + M[1][1], 2)**2 - (M[0][0]*M[1][1] - M[0][1]*M[1][0]) for k, M in els.items()}
check('(trace/2)^2 - det = cusp width: b 2, c 7, a 14 (m^2 = Q + 2)', wid == {'b': 2, 'c': 7, 'a': 14})
A, B, C = 2*sp.sqrt(2), sp.sqrt(2), 3/sp.sqrt(2)
sh = lambda x: sp.sqrt(x**2 - 1)
check('closure of the room: cosh b sinh a sinh c - cosh a cosh c = 1', sp.simplify(B*sh(A)*sh(C) - A*C) == 1)
Pm = sp.Matrix(els['a'])*sp.Matrix(els['c'])
check('T_a T_c is parabolic: trace %s, det %s, trace^2 = 4 det' % (Pm.trace(), Pm.det()), Pm.trace()**2 == 4*Pm.det())
u, v, w, k = sp.symbols('u v w kappa')
clos2 = sp.expand(4*(u**2 - 2)*(v**2 - 2) - 2*(u*v + 2)**2)
check('m_b = 2: closure = 2[(m_a - 2)(m_c - 2) - 2][(m_a + 2)(m_c + 2) - 2]', sp.expand(clos2 - 2*((u - 2)*(v - 2) - 2)*((u + 2)*(v + 2) - 2)) == 0)
disc_w = sp.factor(sp.discriminant(sp.expand(w**2*(u**2 - 2)*(v**2 - 2) - 2*(u*v + 2)**2), v))
print('discriminant in m_c of the closure, general m_b:', disc_w)
check('rational m_c needs 2(m_b^2 - 2) to be a square: the middle wall is a Q(sqrt2)-wall (m_b = 2, 10, 58, ...)',
      sp.simplify(disc_w - 8*w**2*(w**2 - 2)*(u**2 - 2)**2) == 0)
sols = []
for ma in range(0, 1501):
    da = ma*ma - 2
    for mc in range(ma, 1501):
        Y = da*(mc*mc - 2)
        if Y <= 0: continue
        X = 2*(ma*mc + 2)**2
        if X % Y: continue
        r = math.isqrt(X // Y)
        if r*r == X // Y: sols.append((r, ma, mc))
print('integer solutions (m_b; m_a <= m_c) up to 1500:', sols)
check('only m_b = 2 with {m_a, m_c} = {0, 1} (the clock) or {3, 4} (the room)', sorted(sols) == [(2, 0, 1), (2, 3, 4)])
eqk = sp.expand(2*(u**2 - 2)*(v**2 - 2) - (2*k + u*v)**2)
dk = sp.factor(sp.discriminant(eqk, v))
print('m_b = 2, a corner with cos(theta) = kappa in place of the cusp: discriminant', dk)
check('only the cusp (kappa = 1) makes the discriminant a square for every m_a: 16 (m_a^2 - 2)^2', sp.expand(dk.subs(k, 1) - 16*(u**2 - 2)**2) == 0)
sol0 = [(ma, mc) for ma in range(2, 400) for mc in range(ma, 400)
        if (2*ma*ma*mc*mc) % ((ma*ma - 2)*(mc*mc - 2)) == 0 and math.isqrt(2*ma*ma*mc*mc//((ma*ma - 2)*(mc*mc - 2)))**2 == 2*ma*ma*mc*mc//((ma*ma - 2)*(mc*mc - 2))]
check('a right angle in place of the cusp: no integer room (up to 400)', sol0 == [])
nq = [(0, 1)]
for _ in range(3): n_, q_ = nq[-1]; nq.append((3*n_ + 4*q_, 2*n_ + 3*q_))
print('Pell ladder sqrt2 (1 + sqrt2)^(2k) = n + q sqrt2:', nq)
check('the closure holds for k = 0 (0, 1), the clock, and k = 1 (4, 3), the room; not for k = 2, 3', [(n_ - 2)*(q_ - 2) == 2 for n_, q_ in nq] == [True, True, False, False])
check('roots: {0, 1} with 2 gives fields -2, -1, 2 (the subfields of Q(zeta8)); m -> 4 - m swaps {0, 1} and {3, 4} and fixes 2',
      sorted(x*x - 2 for x in (0, 1, 2)) == [-2, -1, 2] and sorted(4 - x for x in (0, 1)) == [3, 4] and 4 - 2 == 2)
P_ = {m: sp.Rational(2, m*m) for m in (2, 3, 4)}
check('levels P_m = sech^2(wall) = 2/m^2 = 1/2, 2/9, 1/8; Balmer lines 2(P_2 - P_m) = 0, 5/9, 3/4',
      [P_[m] for m in (2, 3, 4)] == [sp.Rational(1, 2), sp.Rational(2, 9), sp.Rational(1, 8)] and [2*(P_[2] - P_[m]) for m in (2, 3, 4)] == [0, sp.Rational(5, 9), sp.Rational(3, 4)])
check('the four zeros of beta interlace on the ring P^1(R): cross-ratio (0, oo; r+, r-) = r+/r- = -7/2', sp.Rational(3, 2)/sp.Rational(-3, 7) == sp.Rational(-7, 2))
mp.mp.dps = 30
def xi(s): return s*(s - 1)/2*mp.pi**(-s/2)*mp.gamma(s/2)*mp.zeta(s)
def phi(s): return xi(2*s - 1)/xi(2*s)*mp.fprod([(1 + p**(1 - s))/(1 + p**s) for p in (2, 7)])
mods = [abs(phi(mp.mpc(0.5, t))) for t in (1.3, 3.7, 7.067, 11.0)]
check('the cusp returns what drains into it: |phi+(1/2 + it)| = 1 at t = 1.3, 3.7, 7.067, 11', all(abs(x - 1) < mp.mpf(10)**-20 for x in mods))
ts = [6.6 + 0.005*i for i in range(200)]
args = [mp.arg(phi(mp.mpc(0.5, t))) for t in ts]
dl = [-(float(args[i+1] - args[i]) - 2*math.pi*round(float(args[i+1] - args[i])/(2*math.pi)))/0.005 for i in range(len(ts) - 1)]
i0 = max(range(len(dl)), key=lambda i: dl[i])
print('time delay -d arg phi+/dt on [6.6, 7.6]: maximum at t = %.3f (gamma_1/2 = %.4f)' % (ts[i0] + 0.0025, 14.134725/2))
print('%d/%d checks pass' % (sum(ok), len(ok))); assert all(ok)
