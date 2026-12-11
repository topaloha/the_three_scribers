#!/usr/bin/env python3
"""BOD.64 — does the flow's harmonic D4 lift to a Frobenius-equivariant D4 on the CM orbit of disc -56? (12-11)
Flow (STP.01): r+ = 3/2, r- = -3/7, z0 = 3i/sqrt14, harmonic quadruple {z0, r+, -z0, r-}; CP phase w = e^{2i gamma} = (2+sqrt-14)/(2-sqrt-14).
Run: python3 checks/bod64_flow_class_d4.py   (about two minutes)
"""
import cypari2
pari = cypari2.Pari(); pari.allocatemem(4 * 10**9)
G = lambda s: pari(s)
ok = []
def check(name, cond):
    ok.append(bool(cond)); print(('PASS ' if cond else 'FAIL ') + name)
G('K = bnfinit(y^2+14, 1)'); G('Hp = bnrclassfield(K,,2)'); G('EP = x^4-36*x^3-18*x^2-116*x+233')
G('S32 = polredbest(nfsplitting((x^4-7)*(x^4+2*x^2-7)))')
pat = lambda p: str(G('vecsort([poldegree(lift(f)) | f <- factormod(EP, %d)[,1]~])' % p))
modes = {p: pat(p) for p in [19, 71, 79, 113, 127, 137, 233, 41]}
check('K2 prime modes of the CM orbit (EP quartic): %s' % modes,
      modes[19] == '[4]' and all(modes[p] == '[2, 2]' for p in (71, 79, 113)) and all(modes[p] == '[1, 1, 1, 1]' for p in (127, 137, 233)) and modes[41] == '[1, 1, 2]' and G('issquarefree(Mod(1,41)*EP)'))
G('ordw(p) = my(P = idealprimedec(K, p)[1], mo = nfmodprinit(K, P)); fforder(nfmodpr(K, (-5+2*y)/9, mo))')
cp = {p: int(G('ordw(%d)' % p)) for p in [19, 41, 137, 233]}
check('K3 CP orders = orders of w = (-5+2sqrt-14)/9 mod primes above p: %s' % cp, cp == {19: 6, 41: 21, 137: 68, 233: 29})
check('Galois-set obstruction: the flow quadruple has Q-orbits of sizes (2,1,1) (z0 in K, r+- in Q), the CM orbit is one Q-orbit of size 4 (EP irreducible)',
      G('polisirreducible(EP)') and G('poldegree(minpoly(Mod(y, y^2+14)))') == 2)
G('cls(p) = if(qfbsolve(Qfb(1,0,14), p) != [], 0, if(qfbsolve(Qfb(2,0,7), p) != [], 2, 1))')
G('symb(p, n) = my(P = idealprimedec(K, p)[1], mo = nfmodprinit(K, P)); nfmodpr(K, (-5+2*y)/9, mo)^((p-1)/n)')
gen = G('my(b = 0, n = 0); forprime(p = 3, 20000, if(p == 7 || kronecker(-56, p) != 1, next); n++; if((symb(p, 2) == 1) != (cls(p) != 1), b++)); [n, b]')
check('genus listener: (w/P)_2 = +1 exactly for P in the principal genus (split p < 20000: [primes, failures] = %s)' % gen, int(gen[1]) == 0 and int(gen[0]) > 1000)
q4 = G('my(T = [0,0;0,0]); forprime(p = 5, 20000, if(p % 4 != 1 || kronecker(-56, p) != 1, next); my(c = cls(p)); if(c == 1, next); T[1 + (c == 2), 1 + (lift(symb(p, 4)) == 1)]++); T')
check('quartic layer: (w/P)_4 is independent of class 1 vs sigma^2 (rows class 1, sigma^2; cols non-4th power, 4th power): %s' % q4,
      all(int(q4[i][j]) > 0.35 * (int(q4[i][0]) + int(q4[i][1])) for i in range(2) for j in range(2)))
G('A4 = polredbest(9*x^8+10*x^4+9)')
check('w^(1/4) generates a non-normal octic (Galois closure degree 16) that contains the genus field but not H and is not inside Q(E[4])',
      G('poldegree(nfsplitting(A4)) == 16 && #nfisincl(Hp, polredbest(polcompositum(A4, x^2+1)[1])) == 0 && #nfisincl(A4, S32) == 0 && #nfsubfields(A4, 4) > 0'))
G('Ew = polredbest(x^8-30*x^4+1)')
check('the CM D4 is the Kummer D4 of the wall unit: H(i) = Q(i, (15+4sqrt14)^(1/4)), and (15+4sqrt14)^(1/4) lies in Q(E[4]); 15 = q(s-p) is the middle coefficient of P(r) = 14r^2-15r-9 and 15^2-14*4^2 = 1',
      G('#nfisisom(polredbest(polcompositum(Hp, x^2+1)[1]), polredbest(polcompositum(Ew, x^2+1)[1])) > 0 && #nfisincl(Ew, S32) > 0') and 15**2 - 14*16 == 1)
print('%d/%d checks passed' % (sum(ok), len(ok)))
