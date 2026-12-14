"""BOD.32 (11-03; PREREGISTERED, hash of the prediction table c0a686f6b46446d0): the real-tori sky rule on X0(14).
Rule (Tunnell-Saito with the Steinberg signs a2 = -1, a7 = +1): for a genus character of Q(sqrt D), D = D0 D1, at p in {2, 7}:
split -> M2; inert -> division; ramified -> division iff kronecker(D_i, p) = a_p for the D_i prime to p.
Both M2 -> heard by X0(14); both division -> heard by X^14; one of each -> silent (root number -1, L = 0).
Found (all 69 genus-only D <= 700 in the session; this script runs D <= 200 by default, or D <= argv[1]):
  - every channel the rule calls silent has L(f x chi_D0, 1) L(f x chi_D1, 1) = 0 (the parity part holds);
  - necessary direction: if no channel is heard by X0(14) with L != 0, every X0(14) cycle integral of disc D vanishes
    (e.g. D = 168 = Q(sqrt42), whose nonzero channels belong to X^14);
  - converse: if a channel is heard by X0(14) with L != 0, some X0(14) cycle integral of that parity is nonzero.
    The rule holds in both directions, 69/69. The modular symbols take half-integer values (D = 57: -1/2 and 3/2), so they
    must be read as exact rationals. The 11-03 "converse failure" (14 of 69 D) came from int() truncating +-1/2 to 0; retracted.
Run: python3 checks/bod32_real_tori_rule.py [Dmax]   (a few minutes for 200)
"""
import cypari2, math, sys
from fractions import Fraction as Fr
P = cypari2.Pari(); P.allocatemem(2*10**9); P('default(realprecision, 30)')
P('E = ellinit([1,0,1,4,-6]); Mp = msfromell(E, 1); Mm = msfromell(E, -1);')
a = {2: -1, 7: 1}
sq56 = {(r*r) % 56 for r in range(56)}
def is_fund(D):
    if D % 4 == 1: return int(P(f'issquarefree({D})')) == 1
    if D % 4 == 0: return (D//4) % 4 in (2, 3) and int(P(f'issquarefree({D//4})')) == 1
    return False
def prime_discs(D):
    out = [p if p % 4 == 1 else -p for p in (int(q) for q in P(f'factor({D})[,1]~')) if p != 2]
    rest = D
    for q in out: rest //= q
    return out + ([rest] if rest != 1 else [])
Lc = {}
def L(d):
    if d not in Lc: Lc[d] = float(P('lfun(E, 1)')) if d == 1 else float(P(f'lfun(ellinit(elltwist(E, {d})), 1)'))
    return Lc[d]
def unit(D):
    P(f'e = quadunit({D}); if (norm(e) == -1, e = e^2);')
    x, y = int(P('real(e)')), int(P('imag(e)'))
    return (2*x, y) if D % 4 == 0 else (2*x + y, y)
ok = []; silent_ok = True; nec_ok = True; conv_fail = []; half = []
Dmax = int(sys.argv[1]) if len(sys.argv) > 1 else 200
for D in range(5, Dmax + 1):
    if not is_fund(D) or D % 56 not in sq56 or int(P(f'issquare({D})')): continue
    pd = prime_discs(D); t = len(pd)
    pol = f'x^2 - {D//4}' if D % 4 == 0 else f'x^2 - x - {(D-1)//4}'
    cyc = [int(c) for c in P(f'bnfnarrow(bnfinit({pol}, 1))[2]')]
    if not (all(c == 2 for c in cyc) and len(cyc) == t - 1): continue
    splits = set()
    for mask in range(1 << t):
        D0 = 1
        for i in range(t):
            if mask >> i & 1: D0 *= pd[i]
        if (D0 > 0) == (D // D0 > 0): splits.add(tuple(sorted((D0, D // D0))))
    heard = {'+': False, '-': False}
    for D0, D1 in splits:
        loc = {}
        for p in (2, 7):
            if D % p == 0: loc[p] = 'div' if int(P(f'kronecker({D0 if D0 % p else D1}, {p})')) == a[p] else 'split'
            else: loc[p] = 'split' if int(P(f'kronecker({D}, {p})')) == 1 else 'div'
        Lv = L(D0) * L(D1)
        if (loc[2] == 'div') != (loc[7] == 'div'):
            silent_ok &= abs(Lv) < 1e-8
        elif loc[2] == loc[7] == 'split' and abs(Lv) > 1e-8:
            heard['+' if D0 > 0 else '-'] = True
    tt, u = unit(D); vals = set()
    for aa in range(-8, 9):
        if aa == 0: continue
        A = 14*aa
        for b in range(-300, 301):
            if (b*b - D) % (4*A): continue
            g11, g21 = (tt - b*u)//2, A*u
            vals.add((Fr(str(P(f'mseval(Mp[1], Mp[2], [oo, {g11}/{g21}])'))), Fr(str(P(f'mseval(Mm[1], Mm[2], [oo, {g11}/{g21}])')))))
    obs = {'+': any(v[0] for v in vals), '-': any(v[1] for v in vals)}
    if any(x.denominator == 2 for v in vals for x in v): half.append(D)
    for s in '+-':
        if obs[s] and not heard[s]: nec_ok = False
        if heard[s] and not obs[s]: conv_fail.append((D, s))
def check(name, cond): ok.append(bool(cond)); print(('PASS ' if cond else 'FAIL ') + name)
check('parity part: every silent channel (one local division) has L = 0', silent_ok)
check('necessary direction: no X0(14) period is nonzero unless a channel heard by X0(14) has L != 0 (genus-only D <= Dmax)', nec_ok)
check('converse: every channel heard by X0(14) with L != 0 has a nonzero X0(14) period of its parity (exact rationals)', not conv_fail)
print('converse failures (D, parity):', conv_fail, ' half-integer values seen:', half)
# Independent of mseval: integrate f along the horizontal segment z0 = (-d + i)/c -> gamma z0 = (a + i)/c (|c z0 + d| = 1)
# for Q = [14, 1, -1] (D = 57, gamma = [[131, 40], [560, 171]]) and read 2 pi i r in the basis (Omega+, Omega-).
import cmath
an = [int(v) for v in P('ellan(E, 8000)')]
ga, gb, gc, gd = 131, 40, 560, 171
r = sum(an[n-1]*math.exp(-2*math.pi*n/gc)*(cmath.exp(2j*math.pi*n*ga/gc) - cmath.exp(-2j*math.pi*n*gd/gc))/(2j*math.pi*n)
        for n in range(1, 8001) if an[n-1])
w1, w2 = complex(P('E.omega[1]')), complex(P('E.omega[2]'))
Om_plus, Om_minus = w1, 2*w2 - w1
val = 2j*math.pi*r
cp, cm = val.real/Om_plus.real, val.imag/Om_minus.imag
check('direct integral at D = 57: 2 pi i r = -1/2 Omega+ - 3/2 Omega- (= w1 - 3 w2), matching mseval (-1/2, 3/2) (PARI takes Omega- = w1 - 2 w2)',
      abs(cp + 0.5) < 1e-9 and abs(cm + 1.5) < 1e-9 and str(P('mseval(Mp[1], Mp[2], [oo, 131/560])')) == '-1/2'
      and str(P('mseval(Mm[1], Mm[2], [oo, 131/560])')) == '3/2')
print('\n%d/%d passed' % (sum(ok), len(ok)))
assert all(ok)
