"""BOD.31 / NEXT N14 (Katok-Sarnak item): the room's Maass tones at the four listeners. Preregistered 11-09, hash 2425c49dfee6195b
(text below, frozen before any value was computed).

Listeners: the Heegner points of discriminant -56 on X0(14): z1 = F = i/sqrt14 (class 1), z2 = W2 F (class c = [p2] = p3^2),
z3 = (-1 + F)/3 (form [42, 28, 5], class p3^{+-1}), z4 = (1 + F)/3 = -conj(z3) (the inverse class).
For a level-14 Maass newform u with parity e0 (u(-conj z) = e0 u(z)) and Atkin-Lehner signs (w2, w7):
 (P1) Fricke sign w2 w7 = -1: u = 0 at all four listeners.
 (P2) (e0, w2, w7) = (-, +, +): u = 0 at all four (silent).
 (P3) (+, +, +): u(z2) = u(z1), u(z4) = u(z3); only the genus channels: P0 = 2(u(F) + u(z3)), P2 = 2(u(F) - u(z3)), P4 = 0.
 (P4) (+, -, -): u(z2) = -u(z1), u(z3) = u(z4) = 0; only the quartic channel: P4 = conj-P4 = 2 u(F).
 (P5) (-, -, -): u(z1) = u(z2) = 0, u(z4) = -u(z3); only the quartic channel: P4 = 2i u(z3).
 "= 0" means |u| < 1e-6 times the RMS of u over 64 random points of the fundamental domain; "nonzero" means > 1e-3 times it.
 (P6, H 90%) In the heard classes (P3-P5) no listener value vanishes accidentally for the newforms with R < 10.
Proof sketch of P1-P5: W14 fixes all four listeners; W2 (and W7) act on them as translation by the order-2 class c; the reflection
z -> -conj z acts as A -> A^-1. So u(z_cA) = w2 u(z_A) = w7 u(z_A) and u(z_A^-1) = e0 u(z_A).
The numerical values test the solver: the Fourier series at F and at z3 does not know these symmetries (z2 and z4 are reduced to
z1 and z3 by the pullback and the cos/sin parity, so only z1 and z3 are evaluated).
Run: OMP_NUM_THREADS=1 python3 checks/bod31_maass_listeners.py   (about 2 minutes)"""
import json, math, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from maass_lib import Room, pullback, Kir

ok = []
def check(name, cond): ok.append(bool(cond)); print(('PASS ' if cond else 'FAIL ') + name)
S14 = math.sqrt(14)
F = complex(0, 1/S14); Z3 = (-1 + F)/3; Z4 = (1 + F)/3; Z2 = (4*F + 1)/(14*F + 4)   # W2 = [[4, 1], [14, 4]]/sqrt2
# the Heegner forms: z = (-B + sqrt(-56))/(2A) with 14 | A, B = 0 mod 28, B^2 - 4AC = -56
for z, (A, B, C) in ((F, (14, 0, 1)), (Z3, (42, 28, 5)), (Z4, (42, -28, 5))):
    assert abs(A*z*z + B*z + C) < 1e-12 and A % 14 == 0 and B % 28 == 0 and B*B - 4*A*C == -56

def value(z, r, c, w2, w7, par):
    """u(z) = sum c_n sqrt(y) K_ir(2 pi n y) cos/sin(2 pi n x) after pulling z back into the fundamental domain."""
    w, ch = pullback(z, w2, w7)
    n = np.arange(1, len(c) + 1)
    trig = np.cos if par > 0 else np.sin
    return ch*float(np.sum(c*np.sqrt(w.imag)*Kir(r, 2*math.pi*n*w.imag)*trig(2*math.pi*n*w.real)))

rng = np.random.default_rng(2425)
RND = [complex(rng.uniform(-0.5, 0.5), rng.uniform(0.09, 1.2)) for _ in range(64)]
tones = [t for t in json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data', 'maass14_tones.json')))
         if t['origin'] == 'new14']
rows = []
for t in sorted(tones, key=lambda t: t['r']):
    par = 1 if t['parity'] == 'even' else -1; w2, w7 = t['w2'], t['w7']
    res = None
    for h, n in ((0.003, 25), (0.002, 41), (0.0008, 41)):
        res = Room(w2, w7, par).refine(t['r'], half=h, n=n)
        if res is not None: break
    assert res is not None, t
    r, c = res
    c = np.asarray(c, float)
    rms = math.sqrt(np.mean([value(z, r, c, w2, w7, par)**2 for z in RND]))
    u1, u3 = value(F, r, c, w2, w7, par)/rms, value(Z3, r, c, w2, w7, par)/rms
    u2 = value(Z2, r, c, w2, w7, par)/rms          # pullback consistency: must be w2 u(F)
    rows.append(dict(r=r, par=par, w2=w2, w7=w7, u1=u1, u3=u3, u2=u2))
    print('R = %.7f  (%s, %+d, %+d)   u(F)/rms = %+.3e   u(z3)/rms = %+.3e' % (r, t['parity'], w2, w7, u1, u3))

ZERO, NONZERO = 1e-6, 1e-3
def zero(x): return abs(x) < ZERO
def nonzero(x): return abs(x) > NONZERO
cls = lambda R, p, a, b: [x for x in R if (x['par'], x['w2'], x['w7']) == (p, a, b)]
check('(0) pullback consistency: u(W2 F) = w2 u(F) for all %d forms' % len(rows), all(abs(x['u2'] - x['w2']*x['u1']) < 1e-8 for x in rows))
fr = [x for x in rows if x['w2']*x['w7'] == -1]
check('(P1) Fricke -1 (%d forms): u(F) = u(z3) = 0' % len(fr), all(zero(x['u1']) and zero(x['u3']) for x in fr))
s = cls(rows, -1, 1, 1)
check('(P2) (-, +, +) (%d forms): silent at F and z3' % len(s), all(zero(x['u1']) and zero(x['u3']) for x in s))
g = cls(rows, 1, 1, 1)
check('(P3) (+, +, +) (%d forms): F and z3 both heard; genus channels only' % len(g), all(nonzero(x['u1']) and nonzero(x['u3']) for x in g))
q = cls(rows, 1, -1, -1)
check('(P4) (+, -, -) (%d forms): heard at F only, u(z3) = 0' % len(q), all(nonzero(x['u1']) and zero(x['u3']) for x in q))
o = cls(rows, -1, -1, -1)
check('(P5) (-, -, -) (%d forms): heard at z3 only, u(F) = 0' % len(o), all(zero(x['u1']) and nonzero(x['u3']) for x in o))
check('(P6) no accidental zero in the heard classes (%d forms)' % (len(g) + len(q) + len(o)),
      all(nonzero(x['u1']) for x in g + q) and all(nonzero(x['u3']) for x in g + o))
print('\nGenus channel of the (+, +, +) tones: P2/P0 = (u(F) - u(z3))/(u(F) + u(z3))')
for x in g:
    print('  R = %.7f   u(z3)/u(F) = %+.6f   P2/P0 = %+.6f   (P2/P0)^2 = %.6f' % (x['r'], x['u3']/x['u1'],
          (x['u1'] - x['u3'])/(x['u1'] + x['u3']), ((x['u1'] - x['u3'])/(x['u1'] + x['u3']))**2))
print('%d/%d passed' % (sum(ok), len(ok)))
assert all(ok)
