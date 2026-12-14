"""STP.36, the lepton member (k = 3, (p, q, s) = (3, 5, 11)): L(J_3, s) = L(E1/K, s) with K = Q(sqrt 42), E1 = E0^(110(14 + sqrt 42)).
Checks: (1) root number +1 and the functional equation (lfuncheckfeq at t = 21/20, 48-bit precision, < -35 bits);
(2) L(J_3, 1) = 2.68191970475... != 0: analytic rank 0;
(3) BSD over K with PARI's constant (Tamagawa numbers, periods with real components, torsion (Z/2)^2, sqrt d_K): |Sha|_an = L(1)/ellbsd(E1) = 4 = 2^2.
Heavy: about 5 minutes and a 12 GB PARI stack (the lepton conductor is 2^12 3^3 5^4 7^2 11^3; 4 GB and 10 GB at 19 digits overflowed).
Run: OMP_NUM_THREADS=1 python3 checks/stp36_lepton_L.py"""
import cypari2
P = cypari2.Pari(); P.allocatemem(12 * 10**9); P('default(realbitprecision, 48)')
ok = []
def check(name, cond): ok.append(bool(cond)); print(('PASS ' if cond else 'FAIL ') + name, flush=True)
P('K = bnfinit(y^2 - 42, 1); a = Mod(110*(14 + y), y^2 - 42); E = ellinit([0, -56*a, 0, 616*a^2, 0], K); L = lfuncreate(E)')
fe = int(P('lfuncheckfeq(L, 21/20)'))
check('(1) root number +1; functional equation to %d bits' % fe, int(P('ellrootno(E)')) == 1 and fe < -35)
L1 = P('L1 = lfun(L, 1)')
check('(2) L(J_3, 1) = %s, nonzero: analytic rank 0' % L1, abs(float(L1) - 2.6819197047517) < 1e-9)
sha = float(P('L1/ellbsd(E)'))
check('(3) torsion %s, |Sha|_an = L(1)/ellbsd = %.10f = 4' % (P('elltors(E)[2]'), sha), str(P('elltors(E)[2]')) == '[2, 2]' and abs(sha - 4) < 1e-8)
print('%d/%d passed' % (sum(ok), len(ok)))
assert all(ok)
