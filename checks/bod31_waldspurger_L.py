"""BOD.31 Waldspurger test on X0(14): (P2/P0)^2 = L(1/2,u x chi_-7) L(1/2,u x chi_8) / (L(1/2,u) L(1/2,u x chi_-56))
for the six even (+,+,+) level-14 Maass newforms. Frozen prediction (11-09, before any L-value was computed): the local factors of the
trivial and the genus channel are equal (both characters are +1 on the primes over 2 and 7), so the ratio holds with factor 1.
Written by the worker agent 11-09; rerun by the main session (41 s, same numbers). Coefficients c_n (n <= NMAX) from Fourier inversion
of the Hejhal solution at small heights (bands with 2 pi n y in [2,7]), validated by Hecke relations, then completed multiplicatively
from the primes. L-functions via PARI lfuncreate/lfuncheckfeq (cypari2).
Run: OMP_NUM_THREADS=1 python3 checks/bod31_waldspurger_L.py [R-index ...]

RESULTS (run time 39 s for all six, NMAX = 2100): coefficients Hecke-consistent to 1e-12 (R=2.29) .. 2e-8 (R=7.99). The root numbers +1 and
conductors 14, 98, 448, 3136 are confirmed (the opposite sign gave worse checkfeq). Worst checkfeq bits per form (u, u x chi-7, u x chi8, u x chi-56):
 R=2.2901278: -45 -42 -43 -45 | pred 0.221020 vs 0.221020
 R=5.0307492: -35 -30 -33 -30 | 416.762805 vs 416.762804
 R=6.7163142: -26 -20 -22 -18 | 15.956993 vs 15.956993
 R=6.7749826: -27 -19 -17 -22 | 3.9e-5 vs 3.9e-5 (ratio 1.00000)
 R=7.9869611: -15 -16 -17 -17 | 58.117493 vs 58.116802 (ratio 1.00001)
 R=9.4755828: -12 -9 -11 -10 | 5.889536 vs 5.889667 (ratio 0.99998; checkfeq above -15, so excluded from the assert; still agrees to 2e-5)
"""
import json, math, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from maass_lib import Room, pullback, Kir
import cypari2

NMAX = 2100
ok = []
def check(name, cond): ok.append(bool(cond)); print(('PASS ' if cond else 'FAIL ') + name, flush=True)

def primes(n):
    s = np.ones(n + 1, bool); s[:2] = False
    for i in range(2, int(n**.5) + 1):
        if s[i]: s[i*i::i] = False
    return list(np.nonzero(s)[0])

def kron(D, n):
    """Kronecker symbol (D/n) for n>=1 via pari-free implementation."""
    res = 1
    while n % 2 == 0:
        n //= 2
        if D % 2 == 0: return 0
        res *= 1 if D % 8 in (1, 7) else -1
    # Jacobi (D/n), n odd
    a = D % n; m = n; j = 1
    while a:
        while a % 2 == 0:
            a //= 2
            if m % 8 in (3, 5): j = -j
        a, m = m, a
        if a % 4 == 3 and m % 4 == 3: j = -j
        a %= m
    return res*(j if m == 1 else 0)

def big_coeffs(r, c_low, w2, w7, par=1):
    """Return array c[0..NMAX] by band-wise Fourier inversion (prime-power/multiplicative completion done by the caller)."""
    nlow = len(c_low)
    NL = 80
    cl = np.asarray(c_low[:NL], float); nn = np.arange(1, NL + 1)
    def u(z):
        w, ch = pullback(z, w2, w7)
        return ch*float(np.sum(cl*np.sqrt(w.imag)*Kir(r, 2*math.pi*nn*w.imag)*np.cos(2*math.pi*nn*w.real)))
    out = np.full(NMAX + 1, np.nan); out[1:nlow + 1] = c_low
    n0 = 25
    while n0 <= NMAX:
        n1 = min(NMAX, int(n0*3.2))
        y = 2.0/(2*math.pi*n0)                       # x = 2 pi n y in [2, 6.4] across the band
        Q = int((r + 38)/(2*math.pi*y)) + 20
        xs = (np.arange(1, Q + 1) - 0.5)/(2*Q)
        uv = np.array([u(complex(x, y)) for x in xs])
        m = np.arange(n0 - 2 if n0 > 25 else 20, n1 + 1)
        C = (2/Q)*(np.cos(2*math.pi*np.outer(m, xs)) @ uv)
        out[m] = C/(math.sqrt(y)*Kir(r, 2*math.pi*m*y))
        n0 = n1 + 1
    return out

def complete(raw, w2, w7):
    """Multiplicative completion from primes (and prime squares via Hecke) -> full vector; report Hecke violations."""
    c = np.zeros(NMAX + 1); c[1] = 1
    P = primes(NMAX)
    cp = {}
    for p in P:
        cp[p] = -w2/math.sqrt(2) if p == 2 else (-w7/math.sqrt(7) if p == 7 else raw[p])
    for n in range(2, NMAX + 1):
        # factor n
        m, v, f = n, 1.0, {}
        for p in P:
            if p*p > m: break
            while m % p == 0: f[p] = f.get(p, 0) + 1; m //= p
        if m > 1: f[m] = f.get(m, 0) + 1
        val = 1.0
        for p, e in f.items():
            a, b = 1.0, cp[p]                         # c_{p^0}, c_{p^1}
            for k in range(2, e + 1):
                a, b = b, (cp[p]*b if p in (2, 7) else cp[p]*b - a)
            val *= b if e >= 1 else 1
        c[n] = val
    return c, cp

def run(R, w2, w7, c_low, r):
    raw = big_coeffs(r, c_low, w2, w7)
    # Hecke validation on directly inverted values
    errs = []
    for (m, n) in ((3, 101), (5, 211), (11, 97), (13, 71), (17, 61), (23, 53), (3, 641), (5, 397), (7, 283) , (2, 997)):
        if m*n <= NMAX and not np.isnan(raw[m*n]) and not np.isnan(raw[n]):
            cm = raw[m] if not np.isnan(raw[m]) else None
            if cm is not None: errs.append(abs(raw[m*n] - cm*raw[n]))
    sq = [abs(raw[p*p] - (raw[p]**2 - 1)) for p in (5, 11, 13, 17, 19, 23, 29, 31, 37, 41) if p*p <= NMAX]
    # multiplicativity at large index: c_{mn} (directly inverted) vs c_m c_n, both large
    mult = [abs(raw[a*b] - raw[a]*raw[b]) for a, b in ((31, 61), (37, 53), (41, 47), (29, 67), (43, 43*1), (3, 641))
            if a != b and a*b <= NMAX and not np.isnan(raw[a]) and not np.isnan(raw[b])]
    c, cp = complete(raw, w2, w7)
    d = np.abs(raw - c); dev = np.nanmax(d[[n for n in range(2, NMAX + 1) if n % 2 and n % 7]])
    return c, dict(mult=max(mult), sq=max(sq), maxdev_raw_vs_completed=dev, hecke_cmcn=max(errs) if errs else None)

def Lvals(c, r, w2, w7, pari):
    pari.allocatemem(4*10**9) if False else None
    Ds = {'u': (1, 14, 0), 'u*chi-7': (-7, 98, 1), 'u*chi8': (8, 448, 0), 'u*chi-56': (-56, 3136, 1)}
    eps_try = {'u': [w2*w7], 'u*chi-7': [w2, -w2], 'u*chi8': [w7, -w7], 'u*chi-56': [w2*w7, -w2*w7]}
    res = {}
    for key, (D, N, odd) in Ds.items():
        an = [float(c[n])*(kron(D, n) if D != 1 else 1) for n in range(1, NMAX + 1)]
        vec = pari('[' + ','.join(repr(a) for a in an) + ']')
        vga = pari('[1+I*%r,1-I*%r]' % (float(r), float(r))) if odd else pari('[I*%r,-I*%r]' % (float(r), float(r)))
        best = None
        for eps in eps_try[key]:
            L = pari.lfuncreate([vec, 0, vga, 1, N, eps])
            bits = int(pari.lfuncheckfeq(L))
            if best is None or bits < best[0]: best = (bits, eps, L)
        bits, eps, L = best
        val = pari.lfun(L, pari('1/2'))
        res[key] = (bits, eps, float(val.real()) if hasattr(val, 'real') else float(val))
    return res

if __name__ == '__main__':
    pari = cypari2.Pari(); pari.allocatemem(4*10**9); pari.set_real_precision(38)
    tones = [t for t in json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data', 'maass14_tones.json')))
             if t['origin'] == 'new14' and t['parity'] == 'even' and t['w2'] == 1 and t['w7'] == 1]
    tones.sort(key=lambda t: t['r'])
    sel = [int(a) for a in sys.argv[1:]] or range(len(tones))
    F = complex(0, 1/math.sqrt(14)); Z3 = (-1 + F)/3
    for i in sel:
        t = tones[i]; w2, w7 = t['w2'], t['w7']
        res = None
        for h, n in ((0.003, 25), (0.002, 41), (0.0008, 41)):
            res = Room(w2, w7, 1).refine(t['r'], half=h, n=n)
            if res is not None: break
        r, c_low = res; c_low = np.asarray(c_low, float)
        def val(z):
            w, ch = pullback(z, w2, w7); n = np.arange(1, len(c_low) + 1)
            return ch*float(np.sum(c_low*np.sqrt(w.imag)*Kir(r, 2*math.pi*n*w.imag)*np.cos(2*math.pi*n*w.real)))
        u1, u3 = val(F), val(Z3); g2 = ((u1 - u3)/(u1 + u3))**2
        c, info = run(t['r'], w2, w7, c_low, r)
        L = Lvals(c, r, w2, w7, pari)
        pred = L['u*chi-7'][2]*L['u*chi8'][2]/(L['u'][2]*L['u*chi-56'][2])
        good = all(v[0] <= -15 for v in L.values())
        print('R=%.7f  Hecke %s' % (r, info))
        print('   checkfeq(bits,eps,L(1/2)): ' + '; '.join('%s: %d,%+d,%.8g' % (k, *v) for k, v in L.items()))
        print('   (P2/P0)^2 = %.6f   predicted = %.6f   ratio = %.5f   feq_ok=%s' % (g2, pred, pred/g2, good))
        if good: check('R=%.4f within 1%%' % r, abs(pred/g2 - 1) < 0.01)
    if ok: assert all(ok)
