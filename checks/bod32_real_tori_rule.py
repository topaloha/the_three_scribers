"""BOD.32 (11-03; PREREGISTERED, hash of the prediction table c0a686f6b46446d0): the real-tori sky rule on X0(14).
Rule (Tunnell-Saito with the Steinberg signs a2 = -1, a7 = +1): for a genus character of Q(sqrt D), D = D0 D1, at p in {2, 7}:
split -> M2; inert -> division; ramified -> division iff kronecker(D_i, p) = a_p for the D_i prime to p.
Both M2 -> heard by X0(14); both division -> heard by X^14; one of each -> silent (root number -1, L = 0).
Found (D <= 700 in the session; this script runs D <= 200):
  - every channel the rule calls silent has L(f x chi_D0, 1) L(f x chi_D1, 1) = 0 (the parity part holds);
  - necessary direction: if no channel is heard by X0(14) with L != 0, every X0(14) cycle integral of disc D vanishes
    (no counterexample in 69 genus-only D <= 700; e.g. D = 168 = Q(sqrt42), whose nonzero channels belong to X^14);
  - the converse FAILS (14 of 69 D, e.g. 57, 60, 105): a level-14 test-vector or orientation condition is missing (DEAD 11-03).
Run: python3 checks/bod32_real_tori_rule.py   (a few minutes)
"""
import cypari2, math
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
ok = []; silent_ok = True; nec_ok = True; conv_fail = []
for D in range(5, 201):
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
            vals.add((int(P(f'mseval(Mp[1], Mp[2], [oo, {g11}/{g21}])')), int(P(f'mseval(Mm[1], Mm[2], [oo, {g11}/{g21}])'))))
    obs = {'+': any(v[0] for v in vals), '-': any(v[1] for v in vals)}
    for s in '+-':
        if obs[s] and not heard[s]: nec_ok = False
        if heard[s] and not obs[s]: conv_fail.append((D, s))
def check(name, cond): ok.append(bool(cond)); print(('PASS ' if cond else 'FAIL ') + name)
check('parity part: every silent channel (one local division) has L = 0', silent_ok)
check('necessary direction: no X0(14) period is nonzero unless a channel heard by X0(14) has L != 0 (genus-only D <= 200)', nec_ok)
check('the converse fails as recorded (DEAD 11-03): the X0(14)-heard channels with L != 0 whose periods vanish include D = 57, 60, 105',
      {57, 60, 105} <= {d for d, s in conv_fail})
print('converse failures (D, parity):', conv_fail)
print('\n%d/%d passed' % (sum(ok), len(ok)))
assert all(ok)
