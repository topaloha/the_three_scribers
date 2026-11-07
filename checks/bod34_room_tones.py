"""BOD.34 (11-04): the bound tones of the room, i.e. Maass cusp forms of K with each of its eight boundary conditions.
A boundary condition on the walls of K is a symmetry class: parity eps0 under z -> -conj(z) (walls R, Re), and Atkin-Lehner signs
w2, w7, which put eps0*w2 on b, eps0*w7 on c and eps0*w2*w7 on the Fricke arc (+ Neumann, - Dirichlet). Hejhal's method on the
one-cusp group Gamma0(14)+ (checks/maass_lib.py); the full list of 138 tones in [1, 10] is checks/data/maass14_tones.json
(two independent scans at heights (0.06, 0.05) and (0.065, 0.055), merged; partner searches for old forms; the newform r = 9.1709917,
odd, w2 = -1, w7 = +1, was dropped by the scans as "not reproduced" and reinstated on 11-07 after the LMFDB comparison,
checks/bod34_lmfdb_validation.py).
This script re-derives from scratch:
  (1) the calibration: the first SL2(Z) form (r = 9.5336953, odd) appears in all four odd AL classes, with
      c2 = a2 + w2 sqrt2 (a2 = -1.0683337, known lambda_2 of that form);
  (2) the lowest tone of each of the eight classes, at two height pairs, with the independent Hecke relations
      c9 = c3^2 - 1, c25 = c5^2 - 1, c21 = c3 c7, c4 = c2^2 (newforms) and the newform signature c2 = -w2/sqrt2, c7 = -w7/sqrt7;
audits the table (every level-7 old form appears in both w2 classes, every level-2 one in both w7 classes, the level-1 form in
all four), and (4) measures the boundary conditions by reflecting eigenforms in the arcs.
Run: python3 checks/bod34_room_tones.py   (a few minutes; set OMP_NUM_THREADS=1 on small machines)
"""
import json, math, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from maass_lib import Room
ok = []
def check(name, cond): ok.append(bool(cond)); print(('PASS ' if cond else 'FAIL ') + name, flush=True)
s2, s7 = 1/math.sqrt(2), 1/math.sqrt(7)
T = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data', 'maass14_tones.json')))
# (1) calibration
a2 = -1.0683337; cal = True
for w2 in (1, -1):
    for w7 in (1, -1):
        R = Room(w2, w7, -1)
        res = next((x for x in (R.refine(9.5336953, half=h, n=n) for h, n in ((0.002, 41), (0.0008, 41), (0.002, 81))) if x is not None), None)
        cal &= res is not None and abs(res[0] - 9.5336953) < 2e-7 and abs(res[1][1] - (a2 + w2*math.sqrt(2))) < 1e-5
check('(1) the SL2(Z) form r = 9.5336953 is a tone of all four odd classes, with c2 = a2 + w2 sqrt2', cal)
# (2) lowest tone per class, two height pairs, Hecke relations
low_ok = True; rows = []
for par in (1, -1):
    for w2 in (1, -1):
        for w7 in (1, -1):
            cls = [x for x in T if x['parity'] == ('even' if par > 0 else 'odd') and x['w2'] == w2 and x['w7'] == w7]
            t = min(cls, key=lambda x: x['r'])
            A = Room(w2, w7, par).refine(t['r']); B = Room(w2, w7, par, 0.065, 0.055).refine(t['r'])
            good = A is not None and B is not None and abs(A[0] - t['r']) < 1e-6 and abs(B[0] - A[0]) < 1e-8
            if good:
                c = A[1]
                new = abs(c[1] + w2*s2) < 1e-6 and abs(c[6] + w7*s7) < 1e-6
                hecke = max(abs(c[8] - (c[2]**2 - 1)), abs(c[24] - (c[4]**2 - 1)), abs(c[20] - c[2]*c[6]) if new else 0, abs(c[3] - c[1]**2) if new else 0)
                good &= hecke < 1e-6 and new == (t['origin'] == 'new14')
                rows.append((par, w2, w7, A[0], t['origin'], hecke))
            low_ok &= good
for par, w2, w7, r, o, h in rows:
    print(f'   {"even" if par > 0 else "odd "} w2={w2:+d} w7={w7:+d}: lowest tone r = {r:.7f} ({o}), worst Hecke relation {h:.1e}')
check('(2) the lowest tone of every class is reproduced at two height pairs, with its Hecke relations and its origin', low_ok)
# (3) audit of the table: old forms appear in all required classes
def present(r, par, w2, w7): return any(abs(x['r'] - r) < 2e-5 and x['parity'] == par and x['w2'] == w2 and x['w7'] == w7 for x in T)
audit = True
for x in T:
    need = {'new14': [], 'old7': [(1, x['w7']), (-1, x['w7'])], 'old2': [(x['w2'], 1), (x['w2'], -1)], 'old1': [(1, 1), (1, -1), (-1, 1), (-1, -1)]}[x['origin']]
    audit &= all(present(x['r'], x['parity'], a, b) for a, b in need)
from collections import Counter
cnt = Counter(x['origin'] for x in T)
check(f'(3) the table ({len(T)} tones: {cnt["new14"]} level-14 newforms, {cnt["old7"]} level-7, {cnt["old2"]} level-2 and {cnt["old1"]} level-1 appearances) '
      'is closed under the old-form rules', audit and cnt['new14'] == 50)
# (4) the boundary-condition dictionary, measured: reflect the lowest eigenform of each class in the arcs b, c and Fr
import cmath, numpy as np
from maass_lib import Kir
arcs = {'b': (-2/7, math.sqrt(2)/14, 93.7), 'c': (-0.5, math.sqrt(7)/14, 75.0), 'Fr': (0.0, 1/math.sqrt(14), 120.0)}
def fval(c, r, z, par):
    l = np.arange(1, len(c) + 1); trig = np.cos if par > 0 else np.sin
    return float(np.sum(c*np.sqrt(z.imag)*Kir(r, 2*math.pi*l*z.imag)*trig(2*math.pi*l*z.real)))
bc_ok = True
for par in (1, -1):
    for w2 in (1, -1):
        for w7 in (1, -1):
            t = min([x for x in T if x['parity'] == ('even' if par > 0 else 'odd') and x['w2'] == w2 and x['w7'] == w7], key=lambda x: x['r'])
            res = Room(w2, w7, par).refine(t['r'], half=0.002, n=41)
            if res is None: bc_ok = False; continue
            r, c = res
            for name, sign in (('b', par*w2), ('c', par*w7), ('Fr', par*w2*w7)):
                c0, rho, ang = arcs[name]; e = cmath.exp(1j*math.radians(ang))
                bc_ok &= abs(fval(c, r, c0 + rho*e/1.08, par)/fval(c, r, c0 + 1.08*rho*e, par) - sign) < 1e-4
check('(4) boundary conditions: R and Re carry eps0, b eps0*w2, c eps0*w7, Fr eps0*w2*w7 (measured by reflecting each class\'s lowest tone)', bc_ok)
# (5) which corner hears which class: a corner hears a tone only if both walls through it are Neumann
corners = {'F': (complex(0, 1/math.sqrt(14)), ('RRe', 'Fr')), 'Q3': (complex(-1/3, math.sqrt(14)/42), ('b', 'c')),
           'P7': (complex(-0.25, math.sqrt(7)/28), ('Fr', 'b')), 'Rv': (complex(-0.5, 1/(2*math.sqrt(7))), ('c', 'RRe'))}
hear_ok = True; table = {}
for par in (1, -1):
    for w2 in (1, -1):
        for w7 in (1, -1):
            bcs = {'RRe': par, 'b': par*w2, 'c': par*w7, 'Fr': par*w2*w7}
            t = min([x for x in T if x['parity'] == ('even' if par > 0 else 'odd') and x['w2'] == w2 and x['w7'] == w7], key=lambda x: x['r'])
            r, c = Room(w2, w7, par).refine(t['r'], half=0.002, n=41)
            scale = max(abs(fval(c, r, complex(x, 0.3), par)) for x in np.linspace(-0.5, 0, 41))
            heard = []
            for k, (z, (u, v)) in corners.items():
                val = abs(fval(c, r, z, par))/scale; allowed = bcs[u] > 0 and bcs[v] > 0
                hear_ok &= (val > 0.05) if allowed else (val < 1e-6)
                if allowed: heard.append(k)
            table[(par, w2, w7)] = heard
hear_ok &= table[(1, 1, 1)] == ['F', 'Q3', 'P7', 'Rv'] and table[(1, -1, -1)] == ['F'] and table[(-1, -1, -1)] == ['Q3'] \
           and table[(-1, -1, 1)] == ['P7'] and table[(1, -1, 1)] == ['Rv'] and not table[(1, 1, -1)] and not table[(-1, 1, 1)] and not table[(-1, 1, -1)]
check('(5) hearing: all-Neumann at every corner; (even,-,-) only at F, (odd,-,-) only at Q3, (odd,-,+) only at P7, (even,-,+) only at the R-vertex; '
      'three classes silent at all corners (values at allowed corners are non-zero for the lowest tones)', hear_ok)
print('\n%d/%d passed' % (sum(ok), len(ok)))
assert all(ok)
