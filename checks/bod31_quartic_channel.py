"""BOD.31: the quartic channel of the listeners. Waldspurger's formula in absolute form, for all 18 heard level-14 Maass newforms.
Preregistered 11-09 (main session), hash df6b3489cd7271e8, frozen before any quartic L-value was computed:
  Q(u, chi) = |P_chi|^2 cosh(pi r) / L(1/2, u_K x chi)
  (Q1, H 90%) one constant over the 12 genus pairs (six (+,+,+) tones x chi0, chi2): the archimedean factor is 1/cosh(pi r);
  (Q2, H 85%) the 12 quartic tones ((+,-,-) with P4 = 2u(F), (-,-,-) with P4 = 2i u(z3)) give the same constant;
  (Q3) the degree-4 L(1/2, u_K x chi0), L(1/2, u_K x chi2) equal the products of the degree-2 values (D = 1, -56 and -7, 8).
Normalisation c_1 = 1, u = sum c_n sqrt(y) K_ir(2 pi n y) cos (even) or sin (odd) (checks/maass_lib.py).
L(s, u_K x chi) is degree 4, conductor 56^2 * 14 = 43904, gamma factor Gamma_C(s + ir) Gamma_C(s - ir), root number +1.
Euler factors (X = p^-s, A = c_p): p split, xi = chi(P): 1 - AB X + (A^2 + B^2 - 2) X^2 - AB X^3 + X^4 with B = xi + conj(xi);
p inert: 1 - (A^2 - 2) X^2 + X^4; p = 2, 7: 1 - c_p chi(P_p) X with chi(P_2) = chi(P_7) = chi(p3^2) (+1 for chi0, chi2; -1 for chi4).
Coefficients c_n up to NMAX by band-wise Fourier inversion at two heights per band (DCT/DST), the better-conditioned height
chosen per n; the two estimates give an error column. Validated by Hecke relations before any L-value is read.
Run: OMP_NUM_THREADS=1 python3 checks/bod31_quartic_channel.py [index ...]   (NMAX=6000 by default; about a minute per tone)
     python3 checks/bod31_quartic_channel.py --summary checks/data/bod31_quartic_run.json   (the asserts on the saved 11-09 run, seconds)
"""
import json, math, os, sys, time
import numpy as np
from scipy.fft import dct, dst
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from maass_lib import Room, Kir, elems
import cypari2

NMAX = int(os.environ.get('NMAX', 6000))
NL = 80
S14 = math.sqrt(14)
F = complex(0, 1/S14); Z3 = (-1 + F)/3
ok = []
def check(name, cond): ok.append(bool(cond)); print(('PASS ' if cond else 'FAIL ') + name, flush=True)

def pullback_vec(z, w2, w7):
    z = np.array(z, complex, ndmin=1); ch = np.ones(z.size); E = elems(w2, w7); idx = np.arange(z.size)
    for _ in range(400):
        z = z - np.floor(z.real + 0.5)
        vals = np.array([np.abs(c*z + d) for (a, b, c, d), cg in E])
        k = np.argmin(vals, axis=0); act = vals[k, idx] < 1 - 1e-13
        if not act.any(): return z, ch
        for j, ((a, b, c, d), cg) in enumerate(E):
            s = act & (k == j)
            if s.any(): z[s] = (a*z[s] + b)/(c*z[s] + d); ch[s] *= cg
    raise RuntimeError('no reduction')

def u_vals(zs, r, cl, par, w2, w7, chunk=1200):
    w, ch = pullback_vec(zs, w2, w7); n = np.arange(1, len(cl) + 1); out = np.empty(w.size)
    trig = np.cos if par > 0 else np.sin
    for i in range(0, w.size, chunk):
        ww = w[i:i + chunk]; y = ww.imag
        out[i:i + chunk] = ch[i:i + chunk]*np.sqrt(y)*np.sum(cl*Kir(r, 2*math.pi*np.outer(y, n))*trig(2*math.pi*np.outer(ww.real, n)), axis=1)
    return out

def big_coeffs(r, c_low, par, w2, w7):
    cl = np.asarray(c_low[:NL], float)
    out = np.full(NMAX + 1, np.nan); err = np.zeros(NMAX + 1); out[1:len(c_low) + 1] = c_low
    big_coeffs.h1 = out.copy(); big_coeffs.h2 = out.copy()
    n0 = 25
    while n0 <= NMAX:
        n1 = min(NMAX, int(n0*3.2)); m = np.arange(20 if n0 == 25 else n0 - 2, n1 + 1); ests = []
        for yfac in (1.0, 0.8):
            y = yfac*2.0/(2*math.pi*n0); Q = int((r + 38)/(2*math.pi*y)) + 20
            xs = (np.arange(Q) + 0.5)/(2*Q)
            uv = u_vals(xs + 1j*y, r, cl, par, w2, w7)
            C = dct(uv, type=2)/Q if par > 0 else np.concatenate([[0.0], dst(uv, type=2)/Q])
            Km = math.sqrt(y)*Kir(r, 2*math.pi*m*y)
            ests.append((C[m]/Km, np.abs(Km)))
        (e1, k1), (e2, k2) = ests
        out[m] = np.where(k1 >= k2, e1, e2); err[m] = np.abs(e1 - e2)
        big_coeffs.h1[m] = e1; big_coeffs.h2[m] = e2
        n0 = n1 + 1
    return out, err

def spf_table(n):
    s = np.zeros(n + 1, int)
    for i in range(2, n + 1):
        if s[i] == 0: s[i::i] = np.where(s[i::i] == 0, i, s[i::i])
    return s

def rep(p, a, b):
    y = 0
    while b*y*y <= p:
        t = p - b*y*y
        if t % a == 0:
            x = math.isqrt(t//a)
            if x*x == t//a: return True
        y += 1
    return False

def kron(D, n):
    res = 1
    while n % 2 == 0:
        n //= 2
        if D % 2 == 0: return 0
        res *= 1 if D % 8 in (1, 7) else -1
    a = D % n; m = n; j = 1
    while a:
        while a % 2 == 0:
            a //= 2
            if m % 8 in (3, 5): j = -j
        a, m = m, a
        if a % 4 == 3 and m % 4 == 3: j = -j
        a %= m
    return res*(j if m == 1 else 0)

SPF = spf_table(NMAX)
PRIMES = [p for p in range(2, NMAX + 1) if SPF[p] == p]
# class of the split primes in Cl(-56) = Z/4 = <p3>: k = 0 (x^2 + 14y^2), 2 (2x^2 + 7y^2), odd (3x^2 +- 2xy + 5y^2)
KCLS = {}
for p in PRIMES:
    if p in (2, 7) or kron(-56, p) != 1: continue
    KCLS[p] = 0 if rep(p, 1, 14) else (2 if rep(p, 2, 7) else 1)

def local_series(poly, p):
    K = int(math.log(NMAX)/math.log(p)) + 1; e = [1.0]
    for k in range(1, K + 1):
        e.append(-sum(poly[j]*e[k - j] for j in range(1, min(k, len(poly) - 1) + 1)))
    return e

def deg4_coeffs(cp, chan):
    """Dirichlet coefficients of L(s, u_K x chi), chan in {0, 2, 4}."""
    loc = {}
    for p in PRIMES:
        A = cp[p]
        if p in (2, 7):
            poly = [1.0, -A*(-1.0 if chan == 4 else 1.0)]
        elif kron(-56, p) == -1:
            poly = [1.0, 0.0, -(A*A - 2), 0.0, 1.0]
        else:
            k = KCLS[p]
            B = 2.0 if chan == 0 else (2.0*(-1)**k if chan == 2 else [2.0, 0.0, -2.0, 0.0][k])
            poly = [1.0, -A*B, A*A + B*B - 2, -A*B, 1.0]
        loc[p] = local_series(poly, p)
    a = np.zeros(NMAX + 1); a[1] = 1.0
    for n in range(2, NMAX + 1):
        p = SPF[n]; m = n; k = 0
        while m % p == 0: m //= p; k += 1
        a[n] = a[m]*loc[p][k]
    return a

def mult_coeffs(cp):
    c = np.zeros(NMAX + 1); c[1] = 1.0
    for n in range(2, NMAX + 1):
        p = SPF[n]; m = n; k = 0
        while m % p == 0: m //= p; k += 1
        x0, x1 = 1.0, cp[p]
        for _ in range(2, k + 1): x0, x1 = x1, (cp[p]*x1 if p in (2, 7) else cp[p]*x1 - x0)
        c[n] = c[m]*x1
    return c

def lval(pari, coeffs, vga, N, eps):
    vec = pari('[' + ','.join(repr(float(x)) for x in coeffs[1:]) + ']')
    L = pari.lfuncreate([vec, 0, pari(vga), 1, N, eps])
    bits = int(pari.lfuncheckfeq(L)); v = pari.lfun(L, pari('1/2'))
    return bits, float(pari.real(v))

def run_tone(t, pari):
    par = 1 if t['parity'] == 'even' else -1; w2, w7 = t['w2'], t['w7']
    res = None
    for h, n in ((0.003, 25), (0.002, 41), (0.0008, 41)):
        res = Room(w2, w7, par).refine(t['r'], half=h, n=n)
        if res is not None: break
    r, c_low = res; r = float(r); c_low = np.asarray(c_low, float)
    uF, u3 = (float(x) for x in u_vals(np.array([F, Z3]), r, c_low[:NL], par, w2, w7))
    raw, err = big_coeffs(r, c_low, par, w2, w7)
    cp = {p: (-w2/math.sqrt(2) if p == 2 else (-w7/math.sqrt(7) if p == 7 else raw[p])) for p in PRIMES}
    hecke = [abs(raw[a*b] - raw[a]*raw[b]) for a, b in ((3, 1999), (5, 1193), (11, 541), (13, 461), (31, 191), (61, 97), (3, 101), (43, 139))
             if a*b <= NMAX]
    sq = [abs(raw[p*p] - (raw[p]**2 - 1)) for p in (5, 11, 13, 17, 29, 41, 53, 67, 71) if p*p <= NMAX]
    errp = max(err[p] for p in PRIMES if p > 20)
    vg4 = '[I*%r,-I*%r,1+I*%r,1-I*%r]' % (r, r, r, r)
    out = dict(r=r, par=par, w2=w2, w7=w7, uF=uF, u3=u3, hecke=max(hecke), sq=max(sq), errp=errp,
               cost=int(pari.lfuncost(pari.lfuncreate([pari('n->0'), 0, pari(vg4), 1, 43904, 1]), pari('[1/2]'))[0]))
    alt = [{p: (cp[p] if p in (2, 7) else arr[p]) for p in PRIMES} for arr in (big_coeffs.h1, big_coeffs.h2)]
    for chan in (0, 2, 4):
        bits, L = lval(pari, deg4_coeffs(cp, chan), vg4, 43904, 1)
        spread = max(abs(lval(pari, deg4_coeffs(a, chan), vg4, 43904, 1)[1] - L) for a in alt)
        out['L%d' % chan] = (bits, L, spread)
    if (par, w2, w7) == (1, 1, 1):
        c = mult_coeffs(cp); nn = np.arange(NMAX + 1)
        d2 = {}
        for D, N, odd in ((1, 14, 0), (-56, 3136, 1), (-7, 98, 1), (8, 448, 0)):
            ch = np.array([0.0] + [kron(D, int(k)) if D != 1 else 1.0 for k in nn[1:]])
            vga = ('[1+I*%r,1-I*%r]' if odd else '[I*%r,-I*%r]') % (r, r)
            d2[D] = lval(pari, c*ch, vga, N, 1)
        out['d2'] = d2
    return out

def summary(rows):
    """Asserts. Frozen accuracy rule (hash df6b3489cd7271e8): relative 1e-3 where lfuncheckfeq <= -15 bits."""
    C = math.sqrt(14)/4
    d2 = lambda o, D: o['d2'][D] if D in o['d2'] else o['d2'][str(D)]
    gen = []
    for o in rows:
        if 'd2' not in o: continue
        ch = math.cosh(math.pi*o['r'])
        for name, Ddeg4, (Da, Db), P in (('chi0', o['L0'][1], (1, -56), 2*(o['uF'] + o['u3'])),
                                         ('chi2', o['L2'][1], (-7, 8), 2*(o['uF'] - o['u3']))):
            L = d2(o, Da)[1]*d2(o, Db)[1]; bits = max(d2(o, Da)[0], d2(o, Db)[0])
            gen.append(dict(r=o['r'], name=name, Q=P*P*ch/L, bits=bits, L=L, L4=Ddeg4))
    qua = []
    for o in rows:
        if 'd2' in o: continue
        P4sq = 4*(o['uF'] if o['par'] > 0 else o['u3'])**2
        qua.append(dict(r=o['r'], par=o['par'], Q=P4sq*math.cosh(math.pi*o['r'])/o['L4'][1], bits=o['L4'][0], L=o['L4'][1]))
    print('\nsqrt(14)/4 = sqrt|D|/8 = %.10f' % C)
    print('genus  (from degree-2 products): ' + ', '.join('%.3f %s %.10f' % (g['r'], g['name'], g['Q']) for g in gen))
    print('quartic (degree 4):              ' + ', '.join('%.3f%s %.8f' % (q['r'], '+' if q['par'] > 0 else '-', q['Q']) for q in qua))
    check('(Q3) degree-4 L(1/2, u_K x chi) = product of degree-2 values to 1e-6 (absolute), genus tones with R < 7',
          all(abs(g['L4'] - g['L']) < 1e-6*max(1, abs(g['L'])) for g in gen if g['r'] < 7))
    g15 = [g for g in gen if g['bits'] <= -15]; Qg = sum(g['Q'] for g in g15)/len(g15)
    check('(Q1, frozen rule) genus channel: Q constant within 1e-3 over the %d pairs with checkfeq <= -15 (observed spread %.1e)' % (
          len(g15), (max(g['Q'] for g in g15) - min(g['Q'] for g in g15))/Qg), all(abs(g['Q']/Qg - 1) < 1e-3 for g in g15))
    fz = [q for q in qua if q['bits'] <= -15]
    check('(Q2, frozen rule) quartic channel: Q = the genus constant within 1e-3 for the %d tones with checkfeq <= -15 (worst %.1e)' % (
          len(fz), max(abs(q['Q']/Qg - 1) for q in fz)), all(abs(q['Q']/Qg - 1) < 1e-3 for q in fz))
    lo = [q for q in qua if q['r'] < 7.1]; hi = [q for q in qua if q['r'] >= 7.1]
    check('(Q2, all twelve) R < 7.1: within 1e-5 (%d tones, worst %.1e); R > 7.1: within 1e-2, the degree-4 accuracy measured on the genus tones there (%d tones, worst %.1e)' % (
          len(lo), max(abs(q['Q']/Qg - 1) for q in lo), len(hi), max(abs(q['Q']/Qg - 1) for q in hi)),
          all(abs(q['Q']/Qg - 1) < 1e-5 for q in lo) and all(abs(q['Q']/Qg - 1) < 1e-2 for q in hi))
    print('genus constant %.10f = sqrt(14)/4 x (1 %+.1e)' % (Qg, Qg/C - 1))
    print('Q/(sqrt(14)/4) - 1, genus (degree 2): ' + ', '.join('%.3f %s %.1e' % (g['r'], g['name'], g['Q']/C - 1) for g in gen))
    print('Q/(sqrt(14)/4) - 1, quartic (degree 4): ' + ', '.join('%.3f%s %.1e' % (q['r'], '+' if q['par'] > 0 else '-', q['Q']/C - 1)
                                                            for q in sorted(qua, key=lambda q: q['r'])))
    print('%d/%d passed' % (sum(ok), len(ok)))
    assert all(ok)

if __name__ == '__main__':
    pari = cypari2.Pari(); pari.allocatemem(6*10**9); pari.set_real_precision(28)
    tones = [t for t in json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data', 'maass14_tones.json')))
             if t['origin'] == 'new14' and t['w2'] == t['w7'] and not (t['parity'] == 'odd' and t['w2'] == 1)]
    tones.sort(key=lambda t: (t['parity'] != 'even' or t['w2'] != 1, t['parity'], t['r']))
    if len(sys.argv) == 3 and sys.argv[1] == '--summary':
        summary(json.load(open(sys.argv[2]))); sys.exit()
    sel = [int(a) for a in sys.argv[1:]] or range(len(tones))
    rows = []
    for i in sel:
        t0 = time.time(); o = run_tone(tones[i], pari); rows.append(o)
        cls = '(%s,%+d,%+d)' % ('+' if o['par'] > 0 else '-', o['w2'], o['w7'])
        print('R=%.7f %s  u(F)=%+.6e u(z3)=%+.6e  Hecke %.1e sq %.1e  err(p>20) %.1e  lfuncost %d  [%.0fs]' % (
            o['r'], cls, o['uF'], o['u3'], o['hecke'], o['sq'], o['errp'], o['cost'], time.time() - t0), flush=True)
        print('    deg4 L(1/2) (checkfeq bits, two-height spread):  ' + '  '.join(
            'chi%d %.10g (%d, %.0e)' % (c, o['L%d' % c][1], o['L%d' % c][0], o['L%d' % c][2]) for c in (0, 2, 4)), flush=True)
        ch = math.cosh(math.pi*o['r'])
        if (o['par'], o['w2']) == (1, 1):
            d = o['d2']; L0, L2 = d[1][1]*d[-56][1], d[-7][1]*d[8][1]
            b0, b2 = max(d[1][0], d[-56][0]), max(d[-7][0], d[8][0])
            P0, P2 = 2*(o['uF'] + o['u3']), 2*(o['uF'] - o['u3'])
            o['Q'] = [('chi0', P0*P0*ch/L0, b0, o['L0'][1]/L0 - 1), ('chi2', P2*P2*ch/L2, b2, o['L2'][1]/L2 - 1)]
            print('    deg2 products: chi0 %.10g (bits %d)  chi2 %.10g (bits %d);  deg4/deg2 - 1 = %.1e, %.1e' % (
                L0, b0, L2, b2, o['Q'][0][3], o['Q'][1][3]), flush=True)
        else:
            P4sq = 4*(o['uF'] if o['par'] > 0 else o['u3'])**2
            o['Q'] = [('chi4', P4sq*ch/o['L4'][1], o['L4'][0], o['L4'][2]/abs(o['L4'][1]))]
        print('    Q = |P|^2 cosh(pi r)/L(1/2) = ' + '  '.join('%s %.9f' % (q[0], q[1]) for q in o['Q']), flush=True)
    json.dump(rows, open(os.environ.get('OUT', '/dev/null'), 'w'), default=float, indent=1)
    if len(sel) == len(tones): summary(rows)
