#!/usr/bin/env python3
"""OBS.36: what the observers on the UV rail resonate on.
(1) the cusp: the unit translation T(tau) = tau + 1 seen from the focus F_m = i/sqrt(2s) is a boost l_m and a rotation gamma_m = gd l_m
    (SL2 polar decomposition), with cosh(displacement) = m^2 - 1: each focus hears its own wall;
(2) the inner bell at zero frequency: genus characters of the observer's CM discriminant and L'(0, chi) (Kronecker);
(3) the cusp torus of the body (translations by O_K = Z[sqrt-14]): cosh d_omega = 1 + N(omega)/(2 t^2) at height t;
    which walls (cosh 2l = 15, 3, 8 for a, b, c) each observer hears."""
import math, itertools, numpy as np, cypari2
pari = cypari2.Pari(); pari.set_real_precision(40)
ok = []
def check(name, cond):
    ok.append(bool(cond)); print('  [%s] %s' % ('ok' if cond else 'FAIL', name))
print('(1) the cusp seen from the three foci:')
walls = {2: 'b', 3: 'c', 4: 'a'}; good = True
for m in (2, 3, 4):
    s = m * m - 2; y = 1 / math.sqrt(2 * s); u = 1 / y
    M = np.array([[1.0, u], [0.0, 1.0]])
    w, V = np.linalg.eigh(M @ M.T); P = V @ np.diag(np.sqrt(w)) @ V.T; R = np.linalg.inv(P) @ M
    theta = abs(math.degrees(math.atan2(R[1, 0], R[0, 0]))); ell = math.log(max(np.sqrt(w)))
    gm = math.degrees(math.atan(math.sqrt(s / 2))); lm = math.asinh(math.sqrt(s / 2))
    disp = math.acosh(1 + 1 / (2 * y * y))
    good &= abs(theta - gm) < 1e-9 and abs(ell - lm) < 1e-9 and abs(math.cosh(disp) - (m * m - 1)) < 1e-9
    print('   wall %s: F = i/sqrt(%d): boost %.6f = l_%s, rotation %.4f deg = gd l (%.4f), displacement cosh = %d = m^2 - 1'
          % (walls[m], 2 * s, ell, walls[m], theta, gm, round(math.cosh(disp))))
check('the cusp translation seen from F_m is the boost l_m and the rotation gamma_m = gd l_m (all three foci)', good)
print('(2) the inner bell at s = 0:')
obs = {'F (t^2 = 1)': -56, 'F7 (t^2 = 2)': -28, 'L3 (t^2 = 3)': -168, 'F4 (t^2 = 7/2)': -16, 'i (t^2 = 14)': -4}
bells = {}
for name, D in obs.items():
    h = int(pari.qfbclassno(D)); cyc = [int(x) for x in pari.quadclassunit(D)[1]]
    # genus characters: factorizations D = d1 d2 into fundamental discriminants, d1 < 0 < d2
    pairs = []
    for d1 in range(-abs(D), 0):
        if D % d1 == 0:
            d2 = D // d1
            if d2 > 1 and pari.isfundamental(d1) and pari.isfundamental(d2) and (d1, d2) not in pairs: pairs.append((d1, d2))
    vals = []
    for d1, d2 in pairs:
        L0 = pari.lfun(d1, 0); L1 = pari.lfun(d2, 0, 1)
        vals.append((d1, d2, float(L0 * L1), float(L0), float(L1)))
    bells[name] = (h, cyc, vals)
    print('   %-15s D = %5d, Cl = %s: %s' % (name, D, cyc if cyc else '1', '; '.join("chi(%d, %d): L'(0) = %.6f = %.4f x L'(0, chi_%d)" % (a, b, v, l0, b) for a, b, v, l0, l1 in vals) or 'no characters: silent'))
b = math.log(1 + math.sqrt(2)); a = math.log(15 + 4 * math.sqrt(14)) / 2
check("F rings on the b wall: L'(0, chi(-7, 8)) = log(1 + sqrt2) = b (BOD.31)", any(abs(v - b) < 1e-12 for _, _, v, _, _ in bells['F (t^2 = 1)'][2]))
check("L3 rings on the a wall: L'(0, chi(-3, 56)) = (1/3) log(15 + 4 sqrt14) = 2a/3", any(d2 == 56 and abs(v - 2 * a / 3) < 1e-12 for _, d2, v, _, _ in bells['L3 (t^2 = 3)'][2]))
check('F4, F7 and i have class number 1: no character, nothing rings inside them', all(bells[k][0] == 1 for k in ('F4 (t^2 = 7/2)', 'F7 (t^2 = 2)', 'i (t^2 = 14)')))
print('(3) the cusp torus of the body, translations by omega in Z[sqrt-14]:')
norms = sorted({x * x + 14 * y * y for x in range(0, 40) for y in range(0, 12)} - {0})
hear = {}
for name, t2 in (('F', 1), ('F7', 2), ('L3', 3), ('F4', 3.5), ('i', 14)):
    hs = []
    for w, ch in (('a', 15), ('b', 3), ('c', 8)):
        N = 2 * t2 * (ch - 1)
        if abs(N - round(N)) < 1e-12 and round(N) in norms: hs.append('%s (N = %d)' % (w, round(N)))
    hear[name] = hs; print('   %-3s (t^2 = %-4s) hears %s' % (name, t2, hs if hs else 'no wall'))
check('the cusp torus: F, F4, i hear b and c; F7 hears a only; L3 hears no wall',
      [h.split()[0] for h in hear['F']] == ['b', 'c'] and [h.split()[0] for h in hear['F4']] == ['b', 'c'] and [h.split()[0] for h in hear['i']] == ['b', 'c']
      and [h.split()[0] for h in hear['F7']] == ['a'] and hear['L3'] == [])
print('%d/%d checks pass' % (sum(ok), len(ok)))
