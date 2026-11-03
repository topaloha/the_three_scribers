"""BOD.32, the exact constant (11-03): Gross-Kohnen-Zagier / Popa at level 14 with explicit local factors, channel by channel.
For a genus-only real quadratic discriminant D (the narrow class group is its genus group, so the class of a form is fixed by
its genus characters), each Gamma0(14)-class of forms [14a, b, c] of disc D is labelled by (beta = b mod 28, genus vector).
r(A, beta) = the exact modular symbol of 14a along the closed geodesic (msfromell normalisation: plus part in units of
Omega+ = w1, minus part in units of |Omega-| = 2|Im w2|). For a genus channel D = D0 D1 (D0 D1 > 0) put
r_chi(beta) = sum over classes A of chi(A) r^{sign D0}(A, beta). Found:
  (1) forms in one class have identical periods (consistency of the labelling);
  (2) channels the sky rule (BOD.32) gives to X^14 or to silence have r_chi(beta) = 0 for every beta;
  (3) every channel heard by X0(14) satisfies, for every beta,
        r_chi(beta)^2 Omega^2 = 2^nu(D) sqrt(D) L(f x chi_D0, 1) L(f x chi_D1, 1),   nu(D) = #{p in {2, 7} : p | D},
      with L(f x chi_1, 1) = L(f, 1). So the constant is 1 when 2 and 7 split, and 2 for each of them that ramifies.
This is 69/69 genus-only D <= 700 (this script runs D <= 200 by default, or D <= argv[1]).
Run: python3 checks/bod32_gkz_constant.py [Dmax]   (about a minute for 200)
"""
import cypari2, math, sys
from fractions import Fraction as Fr
P = cypari2.Pari(); P.allocatemem(2*10**9); P('default(realprecision, 38)')
P('E = ellinit([1,0,1,4,-6]); Mp = msfromell(E, 1); Mm = msfromell(E, -1);')
Om = {'+': float(P('E.omega[1]')), '-': abs(2*float(P('imag(E.omega[2])')))}
a_p = {2: -1, 7: 1}
sq56 = {(r*r) % 56 for r in range(56)}
ok = []
def check(name, cond): ok.append(bool(cond)); print(('PASS ' if cond else 'FAIL ') + name)
def kron(a, n): return int(P(f'kronecker({a}, {n})'))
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
def classes(D, pd, t, u, amax, bmax):
    """One exact period per (beta, genus) class; up to three further forms per class are compared with the first."""
    table, dup, clash = {}, {}, False
    for a in range(-amax, amax + 1):
        if a == 0: continue
        A = 14*a
        for b in range(-bmax, bmax + 1):
            if (b*b - D) % (4*A): continue
            c = (b*b - D)//(4*A)
            vals = [A, c, A + b + c, A - b + c, 4*A + 2*b + c, A + 2*b + 4*c, 9*A + 3*b + c, A + 3*b + 9*c]
            g = tuple(kron(d, next(v for v in vals if v and math.gcd(v, d) == 1)) for d in pd)
            key = (b % 28, g)
            if dup.get(key, 0) >= 4: continue
            g11, g21 = (t - b*u)//2, A*u
            per = {'+': Fr(str(P(f'mseval(Mp[1], Mp[2], [oo, {g11}/{g21}])'))),
                   '-': Fr(str(P(f'mseval(Mm[1], Mm[2], [oo, {g11}/{g21}])')))}
            if key in table: clash |= per != table[key]
            else: table[key] = per
            dup[key] = dup.get(key, 0) + 1
    return table, clash
Dmax = int(sys.argv[1]) if len(sys.argv) > 1 else 200
n_D = 0; complete = True; consistent = True; silent_zero = True; const_ok = True; seen = set()
for D in range(5, Dmax + 1):
    if not is_fund(D) or D % 56 not in sq56 or int(P(f'issquare({D})')): continue
    pd = prime_discs(D); tt = len(pd)
    pol = f'x^2 - {D//4}' if D % 4 == 0 else f'x^2 - x - {(D-1)//4}'
    cyc = [int(c) for c in P(f'bnfnarrow(bnfinit({pol}, 1))[2]')]
    if not (all(c == 2 for c in cyc) and len(cyc) == tt - 1): continue
    n_D += 1
    t, u = unit(D)
    for amax, bmax in ((8, 300), (20, 800), (40, 1600)):
        table, clash = classes(D, pd, t, u, amax, bmax)
        betas = sorted({k[0] for k in table})
        if all(len([k for k in table if k[0] == bb]) == 2**(tt - 1) for bb in betas): break
    else:
        complete = False
    consistent &= not clash
    nu = sum(1 for p in (2, 7) if D % p == 0)
    splits = set()
    for mask in range(1 << tt):
        D0 = 1
        for i in range(tt):
            if mask >> i & 1: D0 *= pd[i]
        if (D0 > 0) == (D // D0 > 0): splits.add(tuple(sorted((D0, D // D0), key=lambda x: (abs(x) != 1, x))))
    for D0, D1 in splits:
        if D0 != 1 and abs(D1) == 1: D0, D1 = D1, D0
        loc = {}
        for p in (2, 7):
            if D % p == 0: loc[p] = 'div' if kron(D0 if D0 % p else D1, p) == a_p[p] else 'split'
            else: loc[p] = 'split' if kron(D, p) == 1 else 'div'
        heard = loc[2] == loc[7] == 'split'
        s = '+' if D0 > 0 else '-'
        Lv = L(D0) * L(D1)
        for bb in betas:
            r = Fr(0)
            for (b2, g), per in table.items():
                if b2 != bb: continue
                chi = 1; rem = D0
                for d, gi in zip(pd, g):
                    if rem != 1 and rem % d == 0: rem //= d; chi *= gi
                r += chi * per[s]
            if not heard or Lv < 1e-10:
                silent_zero &= r == 0
            else:
                C = float(r)**2 * Om[s]**2 / (math.sqrt(D) * Lv)
                const_ok &= abs(C - 2**nu) < 1e-8 * 2**nu
                seen.add((nu, s))
check(f'every genus-only D <= {Dmax} ({n_D} of them): all 2^(t-1) narrow classes found for every beta', complete)
check('forms of one (beta, genus) class have identical exact periods', consistent)
check('channels given to X^14 or silenced by the sky rule (or with L = 0) have r_chi(beta) = 0 for every beta', silent_zero)
check('every X0(14) channel: r_chi(beta)^2 Omega^2 = 2^nu sqrt(D) L(f x chi_D0, 1) L(f x chi_D1, 1), nu = #{2, 7 ramified}, every beta',
      const_ok and {(0, '+'), (1, '+'), (0, '-'), (1, '-'), (2, '-')} & seen)
print('constants seen (nu, parity):', sorted(seen))
print('\n%d/%d passed' % (sum(ok), len(ok)))
assert all(ok)
