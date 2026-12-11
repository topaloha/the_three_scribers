#!/usr/bin/env python3
"""BOD.67 — the two CP phases on the triple point Q(sqrt-462) (12-11): (2/l), (42/l), (21/l) are class functions on Cl(-1848) = (Z/2)^3, i.e. the genus characters chi_8, chi_168, chi_21; all three are +1 exactly on the trivial class and the room class [14x^2+33y^2]; class numbers of the channel partners. Run: python3 checks/bod67_triple_point_cp_channels.py (seconds)."""
import cypari2
pari = cypari2.Pari(); pari.allocatemem(2*10**9)
G = lambda s: pari(s)
G('K = bnfinit(y^2+462, 1)')
print('Cl(-1848) =', G('K.cyc'))
# for split primes l of K: class of P in (Z/2)^3 vs (2/l), (42/l), (21/l); check each symbol is a function of the class
res = G('my(T = Map(), bad = [0,0,0], n = 0); forprime(l = 13, 30000, if(kronecker(-1848, l) != 1, next); n++; my(c = bnfisprincipal(K, idealprimedec(K, l)[1], 0), v = [kronecker(2, l), kronecker(42, l), kronecker(21, l)]); if(mapisdefined(T, c), my(u = mapget(T, c)); for(j = 1, 3, if(u[j] != v[j], bad[j]++)), mapput(T, c, v))); [n, bad, Mat(T)]')
print('split primes, failures of "symbol is a class function" for (2/l), (42/l), (21/l):', res[0], res[1])
print('class -> [(2/l), (42/l), (21/l)]:', res[2])
for D1, D2 in [(8, -231), (168, -11), (21, -88)]:
    print('channel (%d, %d): h(%d) = %s, w = %s -> h/w*2 = %s ; real unit of Q(sqrt %s): %s' % (D1, D2, D2, G('qfbclassno(%d)' % D2), G('if(%d==-3,6,if(%d==-4,4,2))' % (D2, D2)), G('qfbclassno(%d)/if(%d==-3,6,if(%d==-4,4,2))*2' % (D2, D2, D2)), D1, G('quadunit(%d)' % D1)))
