"""STP.36: the point Q of J_{2,3,7}(Q) = E1(Q(sqrt 2)) is saturated at every prime l <= 1000.
Method (reduction sieve): if Q = l R in E1(K) for an odd prime l, then for every good prime P of K the reduction Q mod P lies in l E(F_P).
When the l-part of E(F_P) is cyclic (l does not divide d2 in E(F_P) = Z/d1 x Z/d2), Q mod P is in l E(F_P) iff (n/l) Q = O, n = #E(F_P).
So one prime P with (n/l)(Q mod P) != O proves Q is not in l E(K). (Odd l only: the torsion (Z/2)^2 has no l-part; l = 2 was settled
in checks/stp36_jacobian_point.py, including Q + t for every 2-torsion t.)
With the BSD ratio 1 (|Sha| = index^2), this leaves only an index with all prime factors > 1000, i.e. a point R with h(R) <= h(Q)/1009^2 ~ 6.5e-6.
Run: python3 checks/stp36_quark_saturation.py"""
import cypari2
P = cypari2.Pari(); P.allocatemem(10**9)
ok = []
def check(name, cond): ok.append(bool(cond)); print(('PASS ' if cond else 'FAIL ') + name)
P('K = nfinit(y^2 - 2); d = Mod(3 - y, y^2 - 2); E = ellinit([0,0,0,-180*d^2,-432*d^3], K)')
P('E = ellinit(ellminimalmodel(ellinit([0,0,0,-180*d^2,-432*d^3], bnfinit(y^2 - 2, 1))), K)')
P('Q = [Mod(-63/4 + 6*y, y^2 - 2), Mod(135/8 - 45/2*y, y^2 - 2)]')
assert int(P('ellisoncurve(E, Q)')) == 1
LMAX = 1000
todo = set(int(l) for l in P(f'primes([3, {LMAX}])'))
used = 0
for p in P('primes([3, 60000])'):
    p = int(p)
    if not todo: break
    if p == 2 or p == 7 or p == 3: continue          # skip the bad primes of E1 (2, 3, 7) and their neighbours
    for pr in P(f'idealprimedec(K, {p})'):
        P.setrand(1)
        P('pr = %s; mp = nfmodprinit(K, pr)' % pr)
        try:
            P('ab = [nfmodpr(K, c, mp) | c <- [E.a1, E.a2, E.a3, E.a4, E.a6]]; Eb = ellinit(ab)')
            if int(P('Eb.disc == 0')): continue
            P('Qb = [nfmodpr(K, Q[1], mp), nfmodpr(K, Q[2], mp)]; n = ellcard(Eb); G = ellgroup(Eb)')
        except cypari2.PariError:
            continue
        n = int(P('n')); d2 = int(P('if(#G > 1, G[2], 1)'))
        for l in [l for l in list(todo) if n % l == 0 and d2 % l != 0]:
            if str(P(f'ellmul(Eb, Qb, {n // l})')) != '[0]':
                todo.discard(l); used += 1
check('(1) Q is not divisible by any odd prime l <= %d in E1(Q(sqrt 2)) (reduction sieve; %d witnesses; open: %s)' % (LMAX, used, sorted(todo)[:10]), not todo)
print('%d/%d passed' % (sum(ok), len(ok)))
assert all(ok)
