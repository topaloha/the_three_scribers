#!/usr/bin/env python3
"""BOD.73 (12-11) — the codec of the room (NEXT N1): the room's tones send its walls.
Data: checks/data/maass14_tones.json (BOD.34: 138 Maass cusp forms of Gamma0(14) in [1, 10], 80 of them odd).
A tone's sign on wall b is e0 w2, on wall c e0 w7, on the Fricke arc a e0 w2 w7 (+ Neumann, - Dirichlet). Over the odd tones
(no continuous spectrum, no constant), O_X(h) = sum (sign on X) h(r) = (1/2)[Tr(R_X h) - Tr(W_X h)] on Gamma0(14)\\H:
the type-X mirrors (total length 4X) give X g(0); W_2 has no fixed points on X0(14), W_7 and W_14 have 4 each, each a
rotation by pi with trivial centraliser contributing (1/4) int h sech(pi t) dt. Frozen before summing: 416d3d8b504229f4
(checks/data/frozen_n1_codec_pred.txt). Run: python3 checks/bod73_room_codec.py (seconds)."""
import json, os, math
import mpmath as mp
mp.mp.dps = 20
T = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data', 'maass14_tones.json')))
odd = [x for x in T if x['parity'] == 'odd']
a, b, c = mp.asinh(mp.sqrt(7)), mp.asinh(1), mp.asinh(mp.sqrt(mp.mpf(7)/2))
ok = []
def chk(name, cond, extra=''):
    ok.append(bool(cond)); print('(%d) %s: %s %s' % (len(ok), name, bool(cond), extra))
chk('80 odd tones in the table, lowest r = %.7f' % min(x['r'] for x in odd), len(odd) == 80)
rows = {}
for s in (2.5, 3, 3.5):
    h = lambda r: mp.exp(-mp.mpf(r)**2/(2*s**2)); g0 = s/mp.sqrt(2*mp.pi)
    E = mp.quad(lambda t: mp.exp(-t**2/(2*s**2))*mp.sech(mp.pi*t), [-mp.inf, 0, mp.inf])/2
    Ob = sum(-x['w2']*h(x['r']) for x in odd); Oc = sum(-x['w7']*h(x['r']) for x in odd); Oa = sum(-x['w2']*x['w7']*h(x['r']) for x in odd)
    rows[s] = (Ob/g0, (Oc + E)/g0, (Oa + E)/g0, (Oa - Oc)/((a - c)*g0) - 1)
    chk('sigma %.1f: O_b = b g(0), O_c = c g(0) - E, O_a = a g(0) - E within 2%%' % s,
        abs(Ob/(b*g0) - 1) < 0.02 and abs(Oc/(c*g0 - E) - 1) < 0.02 and abs(Oa/(a*g0 - E) - 1) < 0.02,
        '| walls read back: b %s, c %s, a %s (true %s, %s, %s)' % (mp.nstr(rows[s][0], 8), mp.nstr(rows[s][1], 8), mp.nstr(rows[s][2], 8), mp.nstr(b, 8), mp.nstr(c, 8), mp.nstr(a, 8)))
chk('sigma 2.5: b, c, a read back to 5e-4, 1e-5, 3e-4 (relative)', abs(rows[2.5][0]/b - 1) < 5e-4 and abs(rows[2.5][1]/c - 1) < 1e-5 and abs(rows[2.5][2]/a - 1) < 3e-4)
chk('O_a - O_c = (a - c) g(0) (corners cancel) within 2% at sigma 2.5 and 3; fails at 3.5 (truncation at r = 10)',
    abs(rows[2.5][3]) < 0.02 and abs(rows[3][3]) < 0.02 and abs(rows[3.5][3]) > 0.02, '| deviations %s' % ', '.join(mp.nstr(rows[s][3], 3) for s in (2.5, 3, 3.5)))
s = 3; g0 = s/mp.sqrt(2*mp.pi)
W2 = lambda l: sum(x['w2']*mp.exp(-mp.mpf(x['r'])**2/(2*s**2))*mp.cos(x['r']*l) for x in odd)
w0, wb = W2(0), W2(2*b)
chk('wave trace, sigma 3: the mirror b at time 0, W2(0) = -b g(0) within 1%', abs(w0/(-b*g0) - 1) < 0.01, '| W2(0) = %s, -b g(0) = %s' % (mp.nstr(w0, 8), mp.nstr(-b*g0, 8)))
chk('the loop 2b at time 2b, W2(2b) = +(2b/(2 sinh b)) g(0) = +b g(0) within 2% (sinh b = 1: echo as strong as the mirror)',
    abs(wb/(b*g0) - 1) < 0.02, '| W2(2b) = %s, b g(0) = %s' % (mp.nstr(wb, 8), mp.nstr(b*g0, 8)))
chk('loop-to-mirror weight 1/sinh(wall): 1 for b (sinh b = 1, b = b*), sqrt(2/7) for c, 1/sqrt7 for a',
    mp.almosteq(1/mp.sinh(b), 1) and mp.almosteq(1/mp.sinh(c), mp.sqrt(mp.mpf(2)/7)) and mp.almosteq(1/mp.sinh(a), 1/mp.sqrt(7)))
print('%d/%d checks pass' % (sum(ok), len(ok)))
