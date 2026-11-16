"""BOD.35 (11-17). The constant of the CM period formula when a level prime ramifies in K, tested away from D = -56.
FROZEN before the run (claude/proof_C56_maass_periods_v1.md, 2026-11-16): for the newforms of level 14 with w7 = +1, at the CM point
z7 = (-7 + sqrt(-7))/28 of discriminant -7 (7 | gcd(N, D), mu = 1; 2 splits), in the normalisation c_1 = 1 with cos/sin expansion,
    |u(z7)|^2 cosh(pi r) / (L(1/2, u) L(1/2, u x chi_-7)) = 2^mu sqrt(7)/32 = sqrt(7)/16 = 0.165359...
The earlier reading of preprint C 5.6, (sqrt|D|/4) 2^(-mu) Lambda, gives sqrt(7)/4 = 0.661438.  Instrument check: D = -56 must give sqrt(14)/4.
Selection: forms with w7 = -1 vanish at z7.
Second frozen case, no common prime: D = -31 (mu = 0, h = 3, 2 and 7 split), trivial character, the three Heegner points of one orientation
(-5 + sqrt-31)/28, (-33 + sqrt-31)/140, (-117 + sqrt-31)/140:  |sum u(z_A)|^2 cosh(pi r)/(L(1/2,u) L(1/2, u x chi_-31)) = sqrt(31)/32 = 0.173993
(the old baseline gives sqrt(31)/2 = 2.7839).   Usage: python3 checks/bod35_period_constant_D7.py [indices of (+,+,+) forms]
"""
import json, math, os, sys, hashlib
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from maass_lib import Room, pullback, Kir
import bod31_waldspurger_L as W
import cypari2
frozen = "BOD.35 frozen 2026-11-16: |u(z7)|^2 cosh(pi r)/(L(1/2,u)L(1/2,u x chi_-7)) = sqrt(7)/16; old reading sqrt(7)/4; w7=-1 => u(z7)=0"
print("FROZEN", hashlib.sha256(frozen.encode()).hexdigest()[:16], frozen, flush=True)
ok = []
def check(name, cond): ok.append(bool(cond)); print(('PASS ' if cond else 'FAIL ') + name, flush=True)
pari = cypari2.Pari(); pari.allocatemem(4*10**9); pari.set_real_precision(38)
here = os.path.dirname(os.path.abspath(__file__))
alltones = [t for t in json.load(open(os.path.join(here, 'data', 'maass14_tones.json'))) if t['origin'] == 'new14']
tones = sorted([t for t in alltones if t['parity'] == 'even' and t['w2'] == 1 and t['w7'] == 1], key=lambda t: t['r'])
sel = [int(a) for a in sys.argv[1:]] or range(len(tones))
F = complex(0, 1/math.sqrt(14)); Z3 = (-1 + F)/3
z7 = complex(-7, math.sqrt(7))/28; z7b = complex(-21, math.sqrt(7))/28
new, old = math.sqrt(7)/16, math.sqrt(7)/4
s31 = 1j*math.sqrt(31); Z31 = [(-5 + s31)/28, (-33 + s31)/140, (-117 + s31)/140]; new31 = math.sqrt(31)/32
def L31(c, r):
    an = [float(c[n])*W.kron(-31, n) for n in range(1, W.NMAX + 1)]
    vec = pari('[' + ','.join(repr(a) for a in an) + ']'); vga = pari('[1+I*%r,1-I*%r]' % (float(r), float(r)))
    best = None
    for eps in (1, -1):
        L = pari.lfuncreate([vec, 0, vga, 1, 14*31*31, eps]); bits = int(pari.lfuncheckfeq(L))
        if best is None or bits < best[0]: best = (bits, eps, L)
    v = pari.lfun(best[2], pari('1/2')); return best[0], best[1], float(v.real()) if hasattr(v, 'real') else float(v)
def refine(t, par=1):
    for h, n in ((0.003, 25), (0.002, 41), (0.0008, 41)):
        res = Room(t['w2'], t['w7'], par).refine(t['r'], half=h, n=n)
        if res is not None: return res
for i in sel:
    t = tones[i]; r, c_low = refine(t); c_low = np.asarray(c_low, float); n = np.arange(1, len(c_low) + 1)
    def val(z):
        w, ch = pullback(z, 1, 1)
        return ch*float(np.sum(c_low*np.sqrt(w.imag)*Kir(r, 2*math.pi*n*w.imag)*np.cos(2*math.pi*n*w.real)))
    u7, u7b, u1, u3 = val(z7), val(z7b), val(F), val(Z3)
    c, info = W.run(t['r'], 1, 1, c_low, r)
    L = W.Lvals(c, r, 1, 1, pari)
    good = all(v[0] <= -15 for v in L.values())
    q7 = u7**2*math.cosh(math.pi*r)/(L['u'][2]*L['u*chi-7'][2])
    q56 = (2*(u1 + u3))**2*math.cosh(math.pi*r)/(L['u'][2]*L['u*chi-56'][2])
    print('R=%.7f u(z7)=%.9g u(z7b)=%.9g  D=-7 quotient=%.7f  (new %.7f, old %.7f)  D=-56 quotient=%.7f (sqrt14/4=%.7f) feq_ok=%s'
          % (r, u7, u7b, q7, new, old, q56, math.sqrt(14)/4, good), flush=True)
    b31, e31, l31 = L31(c, r); P31 = sum(val(z) for z in Z31); q31 = P31**2*math.cosh(math.pi*r)/(L['u'][2]*l31) if abs(l31) > 1e-12 else float('nan')
    print('   D=-31: P0=%.9g  L(1/2,u x chi_-31)=%.8g (feq bits %d, eps %+d)  quotient=%.7f  (frozen %.7f, old %.4f)' % (P31, l31, b31, e31, q31, new31, 16*new31), flush=True)
    if good and b31 <= -15: check('R=%.4f D=-31 quotient = sqrt31/32 within 1%%' % r, abs(q31/new31 - 1) < 0.01)
    if good:
        check('R=%.4f D=-7 quotient = sqrt7/16 within 1%%' % r, abs(q7/new - 1) < 0.01)
        check('R=%.4f both points of D=-7 agree (w2=+1)' % r, abs(u7 - u7b) < 1e-6*max(1, abs(u7)))
        check('R=%.4f instrument: D=-56 quotient = sqrt14/4 within 1%%' % r, abs(q56/(math.sqrt(14)/4) - 1) < 0.01)
# selection: w7 = -1 forms vanish at z7
for t in sorted([t for t in alltones if t['w7'] == -1 and t['w2'] == -1 and t['parity'] == 'even'], key=lambda t: t['r'])[:3]:
    res = refine(t)
    if res is None: continue
    r, c_low = res; c_low = np.asarray(c_low, float); n = np.arange(1, len(c_low) + 1)
    w, ch = pullback(z7, -1, -1)
    v = ch*float(np.sum(c_low*np.sqrt(w.imag)*Kir(r, 2*math.pi*n*w.imag)*np.cos(2*math.pi*n*w.real)))
    wF, chF = pullback(F, -1, -1)
    vF = chF*float(np.sum(c_low*np.sqrt(wF.imag)*Kir(r, 2*math.pi*n*wF.imag)*np.cos(2*math.pi*n*wF.real)))
    print('R=%.6f (+,-,-): u(z7)=%.3e  u(F)=%.6f' % (r, v, vF), flush=True)
    check('R=%.4f (+,-,-) vanishes at z7' % r, abs(v) < 1e-6)
print('%d/%d checks pass' % (sum(ok), len(ok)))
if ok: assert all(ok)
