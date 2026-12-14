"""BOD.32: the bound tones along the closed geodesics of the three boosts (the Maass analogue of the weight-2 periods).
Preregistered 11-09 (main session), hash 8418d93b097c8339, frozen before any cycle integral of a Maass form was computed:
  Q8 = [14, 8, 1] (contains the side b), Q28 = [14, 14, 3] (contains c), Q56 = [14, 0, -1] (the Fricke arc, contains a);
  automorphs of trace 6, 16, 30; lengths 4b, 4c, 4a. I_D(u) = integral of u ds over one period (arc length, orientation-blind).
  (G1, H 80%) I_D(u) != 0 only for the six (+,+,+) tones, for each D; zero (< 1e-6 relative) for all other classes.
  (G2, H 85%) for the (+,+,+) tones, I_D^2 / (|Gamma(1/4 + ir/2)|^4 L(1/2, u) L(1/2, u x chi_D)) is one constant C_D in u
              (accuracy 1e-3 where lfuncheckfeq <= -15 bits); chi_8, chi_28 = chi_-4 chi_-7, chi_56 = chi_8 chi_-7 are even.
  (G3, T by construction) the odd genus channels ((-4)(-7) for D = 28, (-8)(-7) for D = 56) vanish for every Maass tone, because
              ds does not see orientation; the weight-2 tone 14a heard exactly these channels.
The geodesic is z(t) = x_c + rho tanh t + i rho sech t, so ds = dt; u(z(t)) is periodic with period l = 2 arccosh(trace/2), and the
trapezoid rule over one period converges spectrally (checked against half the points).
Run: OMP_NUM_THREADS=1 python3 checks/bod32_maass_geodesics.py   (about 5 minutes)
     python3 checks/bod32_maass_geodesics.py --summary checks/data/bod32_maass_geodesics_run.json   (the asserts on the saved 11-09 run)
RESULT (11-09): 8/8. G1 held along all three geodesics (6 heard, 44 silent to 1e-9). G2 held: C_8 = 0.112539554, C_28 = 0.105271101,
C_56 = 0.148875824 (spread <= 8e-7 over five tones). Observed, not predicted: C_D = sqrt(D) 2^-mu(14,D) / (4 pi) to 2e-7.
"""
import json, math, os, sys, time
os.environ.setdefault('NMAX', '2100')
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from maass_lib import Room
from bod31_quartic_channel import u_vals, big_coeffs, mult_coeffs, kron, lval, PRIMES, NL
import mpmath as mp
import cypari2

ok = []
def check(name, cond): ok.append(bool(cond)); print(('PASS ' if cond else 'FAIL ') + name, flush=True)
GEO = {8: (14, 8, 1, 6), 28: (14, 14, 3, 16), 56: (14, 0, -1, 30)}
GEO28b = (42, 14, 1, 16)            # the other narrow class of discriminant 28 on X0(14) (it represents 1; [14, 14, 3] represents -1)

def cycle(r, c, par, w2, w7, A, B, C, t, M=3000):
    D = B*B - 4*A*C; xc = -B/(2*A); rho = math.sqrt(D)/(2*A); ell = 2*math.acosh(t/2)
    ts = (np.arange(M) + 0.5)*ell/M
    z = xc + rho*np.tanh(ts) + 1j*rho/np.cosh(ts)
    return float(np.sum(u_vals(z, r, c[:NL], par, w2, w7)))*ell/M

def main():
    pari = cypari2.Pari(); pari.allocatemem(4*10**9); pari.set_real_precision(28)
    tones = [t for t in json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data', 'maass14_tones.json')))
             if t['origin'] == 'new14']
    tones.sort(key=lambda t: t['r'])
    rows = []
    for tn in tones:
        t0 = time.time()
        par = 1 if tn['parity'] == 'even' else -1; w2, w7 = tn['w2'], tn['w7']
        res = None
        for h, n in ((0.003, 25), (0.002, 41), (0.0008, 41)):
            res = Room(w2, w7, par).refine(tn['r'], half=h, n=n)
            if res is not None: break
        r, c = res; r = float(r); c = np.asarray(c, float)
        rms = math.sqrt(np.mean(u_vals(np.array([complex(x, y) for x, y in zip(np.linspace(-.45, .45, 40), np.linspace(.1, 1.1, 40))]),
                                       r, c[:NL], par, w2, w7)**2))
        I = {D: cycle(r, c, par, w2, w7, *GEO[D]) for D in GEO}
        Ihalf = cycle(r, c, par, w2, w7, *GEO[28], M=1500)
        I28b = cycle(r, c, par, w2, w7, *GEO28b)
        o = dict(r=r, par=par, w2=w2, w7=w7, rms=rms, I=I, I28_half=Ihalf, I28b=I28b)
        if (par, w2, w7) == (1, 1, 1):
            raw, err = big_coeffs(r, c, par, w2, w7)
            cp = {p: (-w2/math.sqrt(2) if p == 2 else (-w7/math.sqrt(7) if p == 7 else raw[p])) for p in PRIMES}
            cn = mult_coeffs(cp); nmax = len(cn) - 1; nn = np.arange(nmax + 1)
            Ls = {}
            for Dk, N in ((1, 14), (8, 448), (28, 784), (56, 3136)):
                ch = np.array([0.0] + [kron(Dk, int(k)) if Dk != 1 else 1.0 for k in nn[1:]])
                best = None
                for eps in (1, -1):
                    v = lval(pari, cn*ch, '[I*%r,-I*%r]' % (r, r), N, eps)
                    if best is None or v[0] < best[0]: best = (v[0], v[1], eps)
                Ls[Dk] = best
            o['L'] = Ls
            G4 = float(abs(mp.gamma(mp.mpf(1)/4 + 0.5j*r))**4)
            o['C'] = {D: I[D]**2/(G4*Ls[1][1]*Ls[D][1]) for D in GEO}
        rows.append(o)
        cls = '(%s,%+d,%+d)' % ('+' if par > 0 else '-', w2, w7)
        print('R=%.7f %s  I8/rms %+.3e  I28/rms %+.3e  I56/rms %+.3e  [M/2 check %.1e, I28 vs other class %.1e]  [%.0fs]' % (
            r, cls, I[8]/rms, I[28]/rms, I[56]/rms, abs(Ihalf - I[28])/rms, abs(I28b - I[28])/rms, time.time() - t0), flush=True)
        if 'C' in o:
            print('    L(1/2): ' + '  '.join('chi%d %.10g (bits %d, eps %+d)' % (k, *v[1:2], v[0], v[2]) for k, v in o['L'].items()) +
                  '\n    C_D = I^2/(|G(1/4+ir/2)|^4 L L): ' + '  '.join('C%d %.9g' % kv for kv in o['C'].items()), flush=True)
    json.dump(rows, open(os.environ.get('OUT', '/dev/null'), 'w'), indent=1, default=float)
    summary(rows)

def summary(rows):
    ppp = [o for o in rows if (o['par'], o['w2'], o['w7']) == (1, 1, 1)]
    oth = [o for o in rows if (o['par'], o['w2'], o['w7']) != (1, 1, 1)]
    Ik = lambda o, D: o['I'][D] if D in o['I'] else o['I'][str(D)]
    check('(quadrature) the trapezoid with 3000 and 1500 points agrees to 1e-9 (relative to the RMS of u) for all %d tones' % len(rows),
          all(abs(o['I28_half'] - Ik(o, 28)) < 1e-9*o['rms'] for o in rows))
    check('(G3) the two narrow classes of discriminant 28 give the same cycle integral (orientation-blind): odd channel = 0',
          all(abs(o['I28b'] - Ik(o, 28)) < 1e-8*o['rms'] for o in rows))
    nz = lambda o, D: abs(Ik(o, D)) > 1e-3*o['rms']; zz = lambda o, D: abs(Ik(o, D)) < 1e-6*o['rms']
    for D in (8, 28, 56):
        check('(G1) D = %d: nonzero for all %d (+,+,+) tones, zero for the other %d' % (D, len(ppp), len(oth)),
              all(nz(o, D) for o in ppp) and all(zz(o, D) for o in oth))
        exc = [(round(o['r'], 4), '(%+d,%+d,%+d)' % (o['par'], o['w2'], o['w7'])) for o in oth if not zz(o, D)]
        if exc: print('    D = %d: nonzero outside (+,+,+): %s' % (D, exc))
    for D in (8, 28, 56):
        good = [o for o in ppp if max(o['L']['1' if '1' in o['L'] else 1][0], o['L'][str(D) if str(D) in o['L'] else D][0]) <= -15]
        Cs = [o['C'][str(D) if str(D) in o['C'] else D] for o in good]
        if Cs:
            m = sum(Cs)/len(Cs)
            check('(G2) D = %d: C_D constant within 1e-3 over the %d tones with checkfeq <= -15 (mean %.9g, spread %.1e)' % (
                  D, len(Cs), m, (max(Cs) - min(Cs))/m), all(abs(x/m - 1) < 1e-3 for x in Cs))
    print('%d/%d passed' % (sum(ok), len(ok)))
    assert all(ok)

if __name__ == '__main__':
    if len(sys.argv) == 3 and sys.argv[1] == '--summary':
        summary(json.load(open(sys.argv[2])))
    else:
        main()
