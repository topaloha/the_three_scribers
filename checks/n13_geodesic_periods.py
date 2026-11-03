"""N13 / BOD.32 (11-03; PREREGISTERED, hash 198ad757174a8474): the tone along the closed geodesics of X0(14) (synthetic aperture).
Cycle integrals r(Q) = {oo, gamma_Q(oo)} of f = 14a1 (modular symbols, + and - parts) for the three boosts of OBS.20:
  D = 8 (Q(sqrt2), 45 deg): r = +-1 in the + part (real)        -> prediction (a) "silent" FAILED (a norm -1 unit makes it real, not 0);
  D = 28 (Q(sqrt7), gamma): r = +-1 in the - part (imaginary)   -> (b) passed; this geodesic is the axis of the native flow N (BOD.25);
  D = 56 (Q(sqrt14), bit):  r = +-1 in the - part (imaginary)   -> (b) passed;
  (c) (r28/r56)^2 = [sqrt28 L(f x chi_-4) L(f x chi_-7)] / [sqrt56 L(f x chi_-7) L(f x chi_-8)] = 1 exactly -> passed.
Post hoc pattern (Gross-Kohnen-Zagier with both parities): the real part hears D = 1 * D (L(f) L(f x chi_D)), the imaginary part
hears D = D0 * D1 with D0, D1 < 0. Run: python3 checks/n13_geodesic_periods.py   (seconds)
"""
import math, cypari2
P = cypari2.Pari(); P.allocatemem(10**9); P('default(realprecision, 40)')
ok = []
def check(name, cond): ok.append(bool(cond)); print(('PASS ' if cond else 'FAIL ') + name)
P('E = ellinit([1,0,1,4,-6]); Mp = msfromell(E, 1); Mm = msfromell(E, -1);')
def ms(a, c): return [P(f'mseval(Mp[1], Mp[2], [oo, {a}/{c}])'), P(f'mseval(Mm[1], Mm[2], [oo, {a}/{c}])')]
def pell(D):
    u = 1
    while True:
        t = math.isqrt(D*u*u + 4)
        if t*t == D*u*u + 4: return t, u
        u += 1
def periods(D):
    t, u = pell(D); vals = set()
    for a in range(-6, 7):
        if a == 0: continue
        A = 14*a
        for b in range(-60, 61):
            if (b*b - D) % (4*A): continue
            c = (b*b - D)//(4*A)
            if math.gcd(math.gcd(A, b), c) != 1: continue
            g = [[(t - b*u)//2, -c*u], [A*u, (t + b*u)//2]]
            vals.add(tuple(int(x) for x in ms(g[0][0], g[1][0])))
    return vals
check('sanity: the diagonals {0, oo} -> -1/6 and {-1/7, 1/2} -> -5/6 (real), as in DEAD 11-02',
      [str(x) for x in P('[mseval(Mp[1], Mp[2], [0, oo]), mseval(Mp[1], Mp[2], [-1/7, 1/2])]')] == ['-1/6', '-5/6'])
p8, p28, p56 = periods(8), periods(28), periods(56)
check('D = 8 (Q(sqrt2), the 45-degree boost): every class has period +-1 in the + part, 0 in the - part (real; NOT silent)', p8 == {(1, 0), (-1, 0)})
check('D = 28 (Q(sqrt7), the gamma boost): every class has period +-1 in the - part, 0 in the + part (purely imaginary)', p28 == {(0, 1), (0, -1)})
check('D = 56 (Q(sqrt14), the bit boost): every class has period +-1 in the - part (purely imaginary)', p56 == {(0, 1), (0, -1)})
check('the D = 28 geodesic is the axis of the native flow N = 7[[4,3],[-14,-10]]: fixed points 14z^2 + 14z + 3 = 0, gamma_Q = (N/7)^2/2',
      P('my(n = [4,3;-14,-10]); n^2 == 2*[-13,-9;42,29]') and 14**2 - 4*14*3 == 28)
Ls = {d: P(f'lfun(ellinit(elltwist(E, {d})), 1)') for d in (-4, -7, -8, 8, 28, 56)}
check('real parts vanish where the twist has rank 1: L(f x chi_28, 1) = L(f x chi_56, 1) = 0; L(f x chi_8, 1) != 0',
      abs(float(Ls[28])) < 1e-20 and abs(float(Ls[56])) < 1e-20 and float(Ls[8]) > 1)
check('PREREG (c): (r28/r56)^2 = 1 = sqrt28 L(-4) L(-7) / (sqrt56 L(-7) L(-8)), exactly',
      float(P(f'abs(sqrt(28)*{Ls[-4]}*{Ls[-7]}/(sqrt(56)*{Ls[-7]}*{Ls[-8]}) - 1)')) < 1e-30)
check('the three negative twists are equally loud: L(f x chi_d, 1) sqrt|d| = 2 |Im omega_2| for d = -4, -7, -8',
      all(float(P(f'abs({Ls[d]}*sqrt({abs(d)}) - 2*abs(imag(E.omega[2])))')) < 1e-30 for d in (-4, -7, -8)))
print('\n%d/%d passed (the failed prediction (a) is recorded in DEAD 11-03; the check above asserts what was found)' % (sum(ok), len(ok)))
assert all(ok)
