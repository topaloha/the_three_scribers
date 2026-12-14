#!/usr/bin/env python3
"""BOD.43: which of the 13 reflective rooms have an observer (Fricke corner i/sqrt N, field Q(sqrt -N)) with a cyclic
class group Z/4, and does the ring of BOD.41 close there (the tick's harmonics at s = 0 against the room's walls)."""
import cypari2
g = cypari2.Pari(); g.allocatemem(300 * 10**6); g.set_real_precision(50)
ok = []
def check(name, c): ok.append(bool(c)); print(('PASS ' if c else 'FAIL ') + name)
walls = {1: ['1/3'], 2: ['1'], 3: ['3'], 5: ['1/4', '4'], 6: ['1/2', '2'], 7: ['4/3', '25/3'], 10: ['4', '9'],
         13: ['9/4', '13/3', '49/3'], 14: ['7/2', '1', '7'], 21: ['3/4', '63', '27'], 30: ['3/2', '9', '2', '5'],
         34: ['16', '17', '16', '1', '17'], 39: ['12', '324', '3', '9/4', '12']}       # sinh^2 of the sides (BOD.33)
cyc = {}
for N in walls:
    cyc[N] = str(g('bnfinit(y^2+%d,1).cyc' % N))
print('observer class groups Cl(Q(sqrt -N)):', cyc)
z4 = [N for N in walls if cyc[N] == '[4]']
check('the observers with cyclic Z/4 are those of 14, 34 and 39 (21 and 30 have (Z/2)^2)', z4 == [14, 34, 39])
for N in z4:
    g('bnr = bnrinit(bnfinit(y^2+%d,1),1); x1 = lfun(lfuncreate([bnr,[1]]),0,1); x2 = lfun(lfuncreate([bnr,[2]]),0,1);' % N)
    W = [g('asinh(sqrt(%s))' % s) for s in sorted(set(walls[N]), key=lambda s: float(g(s)))]
    c = g('2*cosh(x1)')
    hits1 = [(i, k) for i, w in enumerate(W) for k in (1, 2) if abs(float(c - g('exp(%d*%s)' % (k, w)))) < 1e-30]
    hits2 = [(i, str(g('bestappr(x2/%s, 100)' % w))) for i, w in enumerate(W) if abs(float(g('x2/%s - bestappr(x2/%s,100)' % (w, w)))) < 1e-30]
    print('N = %d: walls %s' % (N, [round(float(w), 6) for w in W]))
    print("   genus: L'(0) = %.12f = (rational) x wall: %s" % (float(g('x2')), hits2))
    print("   order 4: L'(0) = %.12f, 2cosh L'(0) = %.12f; equals e^(k wall) for (wall, k): %s; minpoly of 2cosh: %s" %
          (float(g('x1')), float(c), hits1, g('algdep(2*cosh(x1), 4)')))
    if N == 14: check('N = 14: 2cosh L\'(0, chi_4) = e^(wall b) and L\'(0, chi_2) = wall b', hits1 == [(0, 1)] and hits2 == [(0, '1')])
print('%d/%d checks pass' % (sum(ok), len(ok)))
