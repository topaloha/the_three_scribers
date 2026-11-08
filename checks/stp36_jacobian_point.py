"""STP.36: the point of J_{2,3,7}(Q) = E1(Q(sqrt 2)), E1 = E0^(3 - sqrt 2). Run: python3 checks/stp36_jacobian_point.py"""
import cypari2
P = cypari2.Pari(); P.allocatemem(3*10**9); P('default(realprecision, 38)')
ok = []
def check(name, cond): ok.append(bool(cond)); print(('PASS ' if cond else 'FAIL ') + name)
P('K = bnfinit(y^2 - 2, 1); d = Mod(3 - y, y^2 - 2); E1 = ellinit([0,0,0,-180*d^2,-432*d^3], K); E = ellminimalmodel(E1, &v)')
P('Q = [Mod(-63/4 + 6*y, y^2 - 2), Mod(135/8 - 45/2*y, y^2 - 2)]; T = elltors(E)')
check('(1) Q on the minimal model; torsion (Z/2)^2', int(P('ellisoncurve(E, Q)')) == 1 and str(P('T[2]')) == '[2, 2]')
def roots_of_division(R, n):
    P(f'X = ellxn(E, {n}); R0 = {R}')
    return int(P('#nfroots(K, lift(X[1] - R0[1]*X[2]))'))
tors = ['Q', 'elladd(E, Q, T[3][1])', 'elladd(E, Q, T[3][2])', 'elladd(E, Q, elladd(E, T[3][1], T[3][2]))']
check('(2) Q + t is not in 2E(K) for every 2-torsion t', all(roots_of_division(t, 2) == 0 for t in tors))
check('(2) Q is not in nE(K) for n = 3, 5, 7', all(roots_of_division('Q', n) == 0 for n in (3, 5, 7)))
P('L = lfuncreate(E1); r = lfun(L, 1, 1)/(ellbsd(E)*ellheight(E, Q))')
check('(3) L\'(E1/K, 1)/(ellbsd(E) h(Q)) = 1: |Sha| = index^2, = 1 if Q generates', abs(float(P('r')) - 1) < 1e-25)
print('%d/%d passed' % (sum(ok), len(ok)))
assert all(ok)
