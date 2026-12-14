"""BOD.32 beyond genus characters (11-03): the real-tori sky rule and its exact constant for every narrow class character.
The seven non-genus real quadratic D < 700 that are squares mod 56 (305, 316, 401, 473, 505, 568, 697) have narrow class
groups Z/4, Z/6, Z/5, Z/6, Z/8, Z/6, Z/6, so their characters psi have orders 1 to 8 except 7. For each:
  - the narrow class of a form Q = [A, b, c] (A = 14a) is that of I = A Z + ((-b + sqrt D)/2) Z, times (sqrt D) if A < 0;
    forms of one (b mod 28, class) have identical exact periods (x+, x-) (msfromell normalisation);
  - parity: conj R_psi = psi(N) R_psi for R_psi = sum psi(A) r(A), N = the class of (sqrt D). So even psi (psi(N) = 1) live in
    the plus symbol and odd psi in the minus symbol (Deligne's period of f x Ind psi is (Omega+)^2 or (Omega-)^2). Checked:
    the other symbol's twisted sum vanishes;
  - sky rule (BOD.32, with psi(p_p) in place of the genus value): at p in {2, 7}, split -> M2, inert -> division,
    ramified -> division iff psi(p_p) = a_p. Channels not heard by X0(14) have R_psi(beta) = 0 for every beta;
  - constant: for heard channels, |R_psi(beta)|^2 = 2^nu sqrt(D) L(f/K x psi, 1), nu = #{p in {2, 7} : p | D}, where
    L(f/K x psi, s) is built from its Euler factors (conductor D^2 * prod_{p | 14} p^(2 or 1), checked by lfuncheckfeq).
Run: python3 checks/bod32_class_characters.py   (about six minutes)
"""
import cypari2, math, cmath
from fractions import Fraction as Fr
P = cypari2.Pari(); P.allocatemem(2*10**9); P('default(realprecision, 38)')
P('E = ellinit([1,0,1,4,-6]); Mp = msfromell(E, 1); Mm = msfromell(E, -1);')
P(r'''locf(K, bnr, chi, p) = my(dec = idealprimedec(K, p), ap = ellap(E, p), Pl = 1);
  for (i = 1, #dec, my(pr = dec[i], z = exp(2*Pi*I*chareval(bnr, chi, pr)));
     if (p == 2 || p == 7,
        if (pr.f == 2, Pl *= (1 - ap^2*z*'X^2), Pl *= (1 - ap*z*'X)),
        if (pr.f == 2, Pl *= (1 - (ap^2 - 2*p)*z*'X^2 + p^2*z^2*'X^4), Pl *= (1 - ap*z*'X + p*z^2*'X^2))));
  real(Pl);''')
P(r'''mkL(K, bnr, chi, N) = lfuncreate([n -> direuler(p = 2, n, 1/locf(K, bnr, chi, p)), 0, [0,1,0,1], 2, N, 0]);''')
Om_p = float(P('E.omega[1]')); Om_m = abs(2*float(P('imag(E.omega[2])')))
a_p = {2: -1, 7: 1}
ok = []
def check(name, cond): ok.append(bool(cond)); print(('PASS ' if cond else 'FAIL ') + name)
def unit(D):
    P(f'e = quadunit({D}); if (norm(e) == -1, e = e^2);')
    x, y = int(P('real(e)')), int(P('imag(e)'))
    return (2*x, y) if D % 4 == 0 else (2*x + y, y)
consistent = complete = parity_ok = silent_ok = const_ok = feq_ok = genus_ok = True
orders_seen = set(); rows = []
for D in (305, 316, 401, 473, 505, 568, 697):
    pol = f'x^2 - {D//4}' if D % 4 == 0 else f'x^2 - x - {(D-1)//4}'
    P(f'K = bnfinit({pol}, 1); bnr = bnrinit(K, [1, [1, 1]]); sq = {"2*x" if D % 4 == 0 else "2*x - 1"};')
    cyc = [int(c) for c in P('bnr.cyc')]; h = math.prod(cyc)
    dlog = lambda expr: tuple(int(v) for v in P(f'bnrisprincipal(bnr, {expr}, 0)'))
    Nc = dlog('idealhnf(K, sq)')
    t, u = unit(D)
    table, clash = {}, False
    for amax, bmax in ((8, 300), (20, 800)):
        for a in range(-amax, amax + 1):
            if a == 0: continue
            A = 14*a
            for b in range(-bmax, bmax + 1):
                if (b*b - D) % (4*A): continue
                c = (b*b - D)//(4*A)
                e = dlog(f'idealhnf(K, {A}, ({-b} + sq)/2)')
                if A < 0: e = tuple((x + y) % m for x, y, m in zip(e, Nc, cyc))
                key = (b % 28, e)
                g11, g21 = (t - b*u)//2, A*u
                per = (Fr(str(P(f'mseval(Mp[1], Mp[2], [oo, {g11}/{g21}])'))), Fr(str(P(f'mseval(Mm[1], Mm[2], [oo, {g11}/{g21}])'))))
                if key in table: clash |= per != table[key]
                else: table[key] = per
        betas = sorted({k[0] for k in table})
        if all(len([k for k in table if k[0] == bb]) == h for bb in betas): break
    else:
        complete = False
    consistent &= not clash
    nu = sum(1 for p in (2, 7) if D % p == 0)
    # local data at 2 and 7
    dec = {p: [(int(P(f'idealprimedec(K, {p})[{i}].f')), int(P(f'idealprimedec(K, {p})[{i}].e'))) for i in range(1, int(P(f'#idealprimedec(K, {p})')) + 1)] for p in (2, 7)}
    Lcache = {}; checked_feq = [False]
    for kvec in __import__('itertools').product(*[range(m) for m in cyc]):
        chi = list(kvec)
        psi = lambda e: cmath.exp(2j*math.pi*sum(k*x/m for k, x, m in zip(chi, e, cyc)))
        order = math.lcm(*[m // math.gcd(k, m) for k, m in zip(chi, cyc)]) if any(chi) else 1
        even = abs(psi(Nc) - 1) < 1e-12
        # sky rule
        heard = True
        for p in (2, 7):
            types = dec[p]
            if types == [(1, 1), (1, 1)]: continue                     # split: M2
            if types == [(2, 1)]: heard = False; continue                # inert: division
            zpr = cmath.exp(2j*math.pi*float(Fr(str(P(f'chareval(bnr, {chi}, idealprimedec(K, {p})[1])')))))
            if abs(zpr - a_p[p]) < 1e-9: heard = False                   # ramified: division iff psi(p_p) = a_p
        conj_key = tuple((-k) % m for k, m in zip(chi, cyc))
        if conj_key in Lcache:                                           # psi-bar has the same L-function
            L1, fe = Lcache[conj_key]
        else:
            P(f'L = mkL(K, bnr, {chi}, {D}^2*{98 if D % 2 == 0 else 196});')
            fe = int(P('lfuncheckfeq(L)')) if (order > 2 and not checked_feq[0]) or order == 1 else -999
            if order > 2 and fe != -999: checked_feq[0] = True
            if fe != -999: feq_ok &= fe < -60
            L1 = float(P('real(lfun(L, 1))'))
        Lcache[tuple(chi)] = (L1, fe)
        if order <= 2:   # genus character: compare with the product of twists
            # chi on classes is +-1; identify D0 from its values on the prime ideals of the prime discriminants
            pass
        for bb in betas:
            Pp = sum(psi(e) * float(x[0]) for (b2, e), x in table.items() if b2 == bb)
            Mm_ = sum(psi(e) * float(x[1]) for (b2, e), x in table.items() if b2 == bb)
            other = Mm_ if even else Pp
            parity_ok &= abs(other) < 1e-9
            R = abs(Pp) * Om_p if even else abs(Mm_) * Om_m
            if not heard or L1 < 1e-8:
                silent_ok &= R < 1e-9
            else:
                C = R**2 / (math.sqrt(D) * L1)
                const_ok &= abs(C - 2**nu) < 1e-7 * 2**nu
                orders_seen.add(order)
        rows.append((D, tuple(cyc), chi, order, 'even' if even else 'odd', heard, round(L1, 8), ('2^%d' % fe) if fe != -999 else 'not rechecked'))
for r in rows: print('D=%d cyc=%s chi=%s order %d %s heard by X0(14): %s  L(f/K x psi, 1) = %s  feq %s' % r)
check('all narrow classes found for every residue b mod 28 (seven non-genus D)', complete)
check('forms of one (b mod 28, narrow class) have identical exact periods', consistent)
check('L(f/K x psi, s) satisfies its functional equation with conductor D^2 * prod p^(2 or 1) (error < 2^-60; trivial and one non-genus psi per D)', feq_ok)
check('parity: even psi have vanishing minus-symbol sums, odd psi vanishing plus-symbol sums', parity_ok)
check('sky rule: channels not heard by X0(14), or with L = 0, have R_psi(beta) = 0 for every beta', silent_ok)
check('constant: |R_psi(beta)|^2 = 2^nu sqrt(D) L(f/K x psi, 1) for every heard character, including orders 3, 4, 5, 6, 8',
      const_ok and {3, 4, 5, 6, 8} <= orders_seen)
print('character orders with a heard nonzero channel:', sorted(orders_seen))
print('\n%d/%d passed' % (sum(ok), len(ok)))
assert all(ok)
