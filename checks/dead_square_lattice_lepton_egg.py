#!/usr/bin/env python3
"""DEAD (12-11): withdraws BOD.63's verdict "the honeycomb is the only lattice with a room" and the DEAD entry
"the square lattice has a room". Checks that the lepton egg of the Object passport (OBJECT v1.19n, 11-23),
[1, 1, 0, -146, 621], sits on the square lattice x + 1/x + y + 1/y = k at the irrational point k^2 = 432/11,
outside the set BOD.63 scanned (integer k and k = a/b with b <= 8). Run: python3 checks/dead_square_lattice_lepton_egg.py (seconds)."""
import cypari2
pari = cypari2.Pari(); G = lambda s: pari(s)
ok = []
G('E0 = ellinit([1,1,0,-146,621])')
ok.append(int(G('ellglobalred(E0)[1]')) == 33); print('(1) conductor of [1,1,0,-146,621] = 33:', ok[-1], '; torsion', G('elltors(E0)[2]'))
G('jk = ellinit(ellfromeqn(x^2*y + y + x*y^2 + x - k*x*y)).j')
ok.append(G('jk == (k^4 - 16*k^2 + 16)^3/(k^2*(k^2 - 16))') == 1); print('(2) j(k) = (k^4 - 16k^2 + 16)^3/(k^2 (k^2 - 16)):', ok[-1])
ok.append(G('subst(substpol(jk, k^2, u), u, 432/11) == E0.j') == 1); print('(3) j at k^2 = 432/11 equals j(E0) =', G('E0.j'), ':', ok[-1])
ok.append(G('issquare(432/11)') == 0); print('(4) 432/11 is not a rational square (k = 12 sqrt(3/11) is irrational):', ok[-1])
print('%d/%d checks pass' % (sum(ok), len(ok)))
