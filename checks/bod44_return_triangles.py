#!/usr/bin/env python3
"""BOD.44: the return triangles of the ticking rooms 14, 34, 39; the shared step wall; audit of the session logs of 11-18/19
(fourth ticking room, negative Pell for 34, the wall convention, lepton masses from Pell units against a null of the same grammar)."""
import math, random, itertools, cypari2
g = cypari2.Pari(); g.allocatemem(300 * 10**6); g.set_real_precision(50)
ok = []
def check(name, c): ok.append(bool(c)); print(('PASS ' if c else 'FAIL ') + name)
walls = {14: ['7/2', '1', '7'], 34: ['16', '17', '16', '1', '17'], 39: ['12', '324', '3', '9/4', '12']}   # sinh^2 (BOD.33)
print('(1) return triangles: cosh L\'(0, chi_4) = alpha/2 = cosh x cosh y (hyperbolic Pythagoras)')
for N in (14, 34, 39):
    g('bnr = bnrinit(bnfinit(y^2+%d,1),1); L1 = lfun(lfuncreate([bnr,[1]]),0,1); L2 = lfun(lfuncreate([bnr,[2]]),0,1); al = 2*cosh(L1);' % N)
    x = g('acosh(sqrt(al/2))')                              # isosceles leg
    c2x = g('cosh(2*%s)' % x)                                # = alpha - 1
    W = sorted({float(g('asinh(sqrt(%s))' % s)) for s in walls[N]})
    cands = {**{'w%d' % i: w for i, w in enumerate(W)}, **{'w%d/2' % i: w / 2 for i, w in enumerate(W)},
             'g': float(g('L2')), 'g/2': float(g('L2')) / 2}
    hits = [(p, q) for p, q in itertools.combinations_with_replacement(cands, 2)
            if abs(math.cosh(cands[p]) * math.cosh(cands[q]) - float(g('al')) / 2) < 1e-12]
    print("   N = %d: alpha = 2cosh L' = %s (minpoly %s); isosceles leg x = %.10f, cosh 2x = alpha - 1 = %s (minpoly %s)"
          % (N, float(g('al')), g('algdep(al,2)'), float(x), float(c2x), g('algdep(%s,2)' % c2x)))
    print('      walls %s; legs among walls, half-walls, genus return: %s' % ([round(w, 6) for w in W], hits))
    if N == 14: check('N = 14: legs (b/2, b/2), the doubled leg is the wall b', abs(float(c2x) - math.sqrt(2)) < 1e-30 and ('w0/2', 'w0/2') in hits)
    else: check('N = %d: no pair of walls, half-walls or genus returns makes the legs; the doubled isosceles leg is not a wall' % N,
                hits == [] and all(abs(float(c2x) - math.cosh(w)) > 1e-6 for w in W))
print('(2) the step wall (sinh^2 = 1, translation det 2, trace 4) in the 13 rooms')
allw = {1: ['1/3'], 2: ['1'], 3: ['3'], 5: ['1/4', '4'], 6: ['1/2', '2'], 7: ['4/3', '25/3'], 10: ['4', '9'], 13: ['9/4', '13/3', '49/3'],
        14: ['7/2', '1', '7'], 21: ['3/4', '63', '27'], 30: ['3/2', '9', '2', '5'], 34: ['16', '17', '16', '1', '17'], 39: ['12', '324', '3', '9/4', '12']}
withb = [N for N, s in allw.items() if '1' in s]
even = [N for N in allw if N % 2 == 0]
sq = [N for N in even if N == 2 or all(int(g('issquare(Mod(2,%d))' % q)) for q in [N // 2])]
print('   rooms with the step wall:', withb, '| even levels:', even, '| N = 2p with 2 a square mod p:', sq)
check('the step wall b occurs exactly in rooms 2, 14, 34 = the even levels N = 2p with 2 a square mod p', withb == [2, 14, 34] and sq == withb)
print('(3) audit of the session logs')
check('Cl(Q(sqrt -21)) = (Z/2)^2, so 21 does not tick (the logs hard-coded Z/4)', str(g('bnfinit(y^2+21,1).cyc')) == '[2, 2]')
check('x^2 - 34 y^2 = -1 has no solution: the fundamental unit 35 + 6 sqrt 34 has norm +1 (the logs used only the necessary condition)',
      int(g('norm(quadunit(4*34))')) == 1 and str(g('quadunit(4*34)')) == '35 + 6*w')
check('e^(2b) = (1 + sqrt 2)^2 (norm +1), e^(2c) = 8 + 3 sqrt 7, e^(2a) = 15 + 4 sqrt 14: the logs set wall = log(eps)/2 also for 1 + sqrt 2, hence the false "b/2 wall" of room 34',
      abs(float(g('exp(2*asinh(1)) - (1+sqrt(2))^2'))) < 1e-40 and abs(float(g('exp(2*asinh(sqrt(7/2))) - (8+3*sqrt(7))'))) < 1e-40)
U = [1 + 2**.5, 8 + 3 * 7**.5, 15 + 4 * 14**.5, 4 + 17**.5, 35 + 6 * 34**.5, 2 + 3**.5, 18 + 5 * 13**.5, 25 + 4 * 39**.5]
vals = [u**p for u in U for p in (1, 2, 3, 4)]
for (i, u), (j, v) in itertools.combinations(enumerate(U), 2):
    for p, q in itertools.product((1, 2), repeat=2): vals += [u**p * v**q, u**p / v**q, v**q / u**p]
for a, b_, c in itertools.combinations(U, 3):
    for p in ((1, 1, 1), (2, 1, 1), (1, 2, 1), (1, 1, 2)): vals.append(a**p[0] * b_**p[1] * c**p[2])
lv = sorted(math.log(v) for v in vals if v > 1)
import bisect
def best(t):
    lt = math.log(t); k = bisect.bisect_left(lv, lt)
    return min(abs(math.exp(lv[j] - lt) - 1) for j in (k - 1, k) if 0 <= j < len(lv))
real = {'mmu/me': 105.6584 / 0.51099895, 'mtau/mmu': 1776.86 / 105.6584, 'mtau/me': 1776.86 / 0.51099895}
print('   grammar size: %d values; best errors on the real targets:' % len(vals), {k: '%.3f%%' % (100 * best(v)) for k, v in real.items()})
random.seed(1); R = [best(math.exp(random.uniform(math.log(10), math.log(5000)))) for _ in range(20000)]
p06 = sum(r <= 0.00594 for r in R) / len(R); p16 = sum(r <= 0.01554 for r in R) / len(R)
print('   null (20000 log-uniform targets in [10, 5000]): median best error %.3f%%, P(<= 0.594%%) = %.2f, P(<= 1.554%%) = %.2f'
      % (100 * sorted(R)[len(R) // 2], p06, p16))
check('lepton ratios from products of Pell units are what the grammar gives any number: P(best <= 0.6%) > 0.3', p06 > 0.3)
cf = g('contfrac(asinh(1)/acosh(2*sqrt(2)))'); print('   continued fraction of b/a:', cf[:8], '-> 14/27 is the convergent before the partial quotient', cf[4])
print('%d/%d checks pass' % (sum(ok), len(ok)))
