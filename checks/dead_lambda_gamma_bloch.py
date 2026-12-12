#!/usr/bin/env python3
"""DEAD 12-12: the exhumation candidate "Lambda(gamma) = c zeta_K(2)/pi^2 with rational c" (the_new_Object_2, ~60%).
A single Bloch-Wigner value D(z) is forced into Q*|d|^{3/2} zeta_K(2)/pi^2 only when [z] lies in the Bloch group B(K) (Borel, Zagier),
i.e. when z ^ (1 - z) = 0 in wedge^2(K* (x) Q). For z = e^{2 i gamma} = (-5 + 2 sqrt-14)/9 it does not.
Run: python3 checks/dead_lambda_gamma_bloch.py (seconds)."""
import cypari2
pari = cypari2.Pari(); G = lambda s: pari(s)
G('K = bnfinit(y^2 + 14); z = (-5 + 2*y)/9; w = 1 - z; P = idealprimedec(K, 3); P2 = idealprimedec(K, 2)[1]; P7 = idealprimedec(K, 7)[1]')
vz = [int(G('idealval(K, z, %s)' % q)) for q in ('P[1]', 'P[2]', 'P2', 'P7')]
vw = [int(G('idealval(K, w, %s)' % q)) for q in ('P[1]', 'P[2]', 'P2', 'P7')]
# wedge in the basis (p3, p3bar, p2, p7) of the ideal group (x) Q; the units of K are torsion, so ideals carry K* (x) Q
wedge = {(i, j): vz[i]*vw[j] - vz[j]*vw[i] for i in range(4) for j in range(i + 1, 4)}
res = []
def chk(name, ok, extra=''):
    res.append(bool(ok)); print('(%d) %s: %s %s' % (len(res), name, bool(ok), extra))
chk('e^{2 i gamma} = (-5 + 2 sqrt-14)/9 has norm 1 and is not a root of unity', G('norm(Mod(-5 + 2*y, y^2 + 14))') == 81 and G('z^2') != G('1'))
chk('valuations at (p3, p3bar, p2, p7): z %s, 1 - z %s' % (vz, vw), sorted(vz[:2]) == [-2, 2] and vz[2:] == [0, 0] and vw[2:] == [2, 1] and 0 in vw[:2] and -2 in vw[:2])
chk('z ^ (1 - z) != 0 in wedge^2: nonzero coefficients %s, so [z] is not in B(K) (x) Q and Borel forces nothing on D(z) alone' % {k: v for k, v in wedge.items() if v}, any(wedge.values()))
print('%d/%d checks pass' % (sum(res), len(res)))
