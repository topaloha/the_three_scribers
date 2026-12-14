"""BOD.25 owed checks (ported 11-03, BOD.33 chamber code): the area table and the tail theorem.
Area: Gauss-Bonnet on the computed chamber (vertices from x = -1/2 to x = 0 plus the cusp) equals (pi/6) psi(N)/2^omega(N);
among the 13 reflective levels the area is exactly pi only at N = 14.
Tail theorem: for N = 2s, s = q^2 - 2 prime, q odd >= 3, the chamber begins (from x = -1/2) with the arcs
L_c = (e, c, d) = (s, 1, 1), B = (2, 1, (s - q)/2), L_3 = (N, q - 2, (q - 3)/2), all meeting at right angles, with sinh|B| = 1
(|B| = ln(1 + sqrt2)) and cosh|L_c| = q/sqrt2. At q = 3 the chamber closes (N = 14).
Run: python3 checks/bod25_area_tail.py   (a minute or two)
"""
import math, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from chambers_lib import report, squarefree
ok = []
def check(name, cond): ok.append(bool(cond)); print(('PASS ' if cond else 'FAIL ') + name)
def psi(N): return N * math.prod(1 + 1/p for p in range(2, N + 1) if N % p == 0 and all(p % q for q in range(2, int(p**0.5) + 1)))
def omega(N): return sum(1 for p in range(2, N + 1) if N % p == 0 and all(p % q for q in range(2, int(p**0.5) + 1)))
refl = [1, 2, 3, 5, 6, 7, 10, 13, 14, 21, 30, 34, 39]
areas = {}
good = True
for N in refl + [11, 15, 22, 46]:
    r = report(N); n = len(r['angles']) + 1                     # + the cusp at infinity (angle 0)
    A = (n - 2) * math.pi - sum(math.radians(a) for a in r['angles'])
    areas[N] = A
    good &= abs(A - (math.pi / 6) * psi(N) / 2**omega(N)) < 1e-9
check('Gauss-Bonnet area of every computed chamber = (pi/6) psi(N)/2^omega(N)', good)
check('among the 13 reflective levels the area is exactly pi only at N = 14',
      [N for N in refl if abs(areas[N] - math.pi) < 1e-9] == [14])
print('   areas / pi:', {N: round(areas[N] / math.pi, 6) for N in refl})
tail_ok = True; rows = []
for q in range(3, 13, 2):
    s = q*q - 2
    if not all(s % k for k in range(2, int(s**0.5) + 1)): continue
    N = 2 * s; r = report(N)
    arcs = [tuple(a) for a in r['arcs']]
    want = [(s, 1, 1), (2, 1, (s - q) // 2), (N, q - 2, (q - 3) // 2)]
    first = arcs[:3]
    rt = all(abs(a - 90) < 1e-9 for a in r['angles'][:3])
    shB = math.sqrt(r['sinh2'][1]); chLc = math.sqrt(1 + r['sinh2'][0])
    this = first == want and rt and abs(shB - 1) < 1e-12 and abs(chLc - q / math.sqrt(2)) < 1e-12
    rows.append((q, s, N, this, r['reflective']))
    tail_ok &= this
check('tail theorem for q = 3, 5, 7, 9, 11 (s = q^2 - 2 prime): arcs L_c, B, L_3, right angles, sinh|B| = 1, cosh|L_c| = q/sqrt2', tail_ok)
check('the tail chamber is reflective (closes) only at q = 3, N = 14', [x[2] for x in rows if x[4]] == [14])
print('   (q, s, N, tail, reflective):', rows)
print('\n%d/%d passed' % (sum(ok), len(ok)))
assert all(ok)
