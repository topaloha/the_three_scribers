#!/usr/bin/env python3
"""BOD.66 — the lepton flow (ladder k = 3: (p, q, s) = (3, 5, 11), ps = 33) and its CP phase w33 = (3+sqrt-33)/(3-sqrt-33) (12-11).
Prints: K(sqrt w33) = K(sqrt 42); the lepton class field is the genus field Q(i, sqrt-3, sqrt-11) and misses sqrt 42; the triple-point genus field contains sqrt 42 and sqrt 2;
(w33/P)_2 = (42/p) at every split p < 30000 and is independent of the lepton class. Run: python3 checks/bod66_lepton_cp_phase.py (seconds)."""
import cypari2
pari = cypari2.Pari(); pari.allocatemem(2*10**9)
G = lambda s: pari(s)
# ladder member k = 3: (p, q, s) = (3, 5, 11), ps = 33 (lepton room). CP phase w = (p - s + 2 sqrt(-ps))/(p + s) = beta/conj(beta), beta = p + sqrt(-ps)
G('K = bnfinit(y^2+33, 1)')
print('Cl(Q(sqrt-33)) =', G('K.cyc'), ' w33 = (-4 + sqrt-33)/7, norm', G('norm(Mod((-4+y)/7, y^2+33))'), ' beta = 3 + sqrt-33, N(beta) =', G('norm(Mod(3+y, y^2+33))'))
G('Kw = polredbest(polcompositum(x^2+33, 49*x^4 + 8*7*x^2 + 49)[1])')     # field of sqrt(w33) over Q: x^2 = w -> 49x^4 + 56x^2 + 49? check below
print('K(sqrt w33) = K(sqrt 42):', G('my(A = polredbest(rnfequation(nfinit(y^2+33), x^2 - Mod((-4+y)/7, y^2+33)))); #nfisisom(A, polredbest(polcompositum(x^2+33, x^2-42)[1])) > 0'))
G('Hl = bnrclassfield(K,,2)')
print('lepton class field = genus field Q(i, sqrt-3, sqrt-11):', G('#nfisisom(Hl, polredbest(polcompositum(polcompositum(x^2+1, x^2+3)[1], x^2+11)[1])) > 0'),
      '; sqrt 42 in it:', G('#nfisincl(x^2-42, Hl) > 0'))
G('G462 = polredbest(polcompositum(polcompositum(polcompositum(x^2-2, x^2+3)[1], x^2+7)[1], x^2+11)[1])')
print('triple-point genus field Q(sqrt2, sqrt-3, sqrt-7, sqrt-11) contains sqrt42:', G('#nfisincl(x^2-42, G462) > 0'), '; contains sqrt2 (quark listener):', G('#nfisincl(x^2-2, G462) > 0'))
# Legendre symbol of w33 at split primes vs lepton classes and vs (42/l)
G('cl(p) = my(P = idealprimedec(K, p)[1]); bnfisprincipal(K, P, 0)')
G('leg(p) = my(P = idealprimedec(K, p)[1], mo = nfmodprinit(K, P)); nfmodpr(K, (-4+y)/7, mo)^((p-1)/2) == 1')
res = G('my(T = Map(), r); forprime(p = 13, 30000, if(kronecker(-132, p) != 1 || 42 % p == 0, next); r = [cl(p), leg(p), kronecker(42, p) == 1]; if(mapisdefined(T, r), mapput(T, r, mapget(T, r)+1), mapput(T, r, 1))); Mat(T)')
print('split p < 30000: [lepton class in (Z/2)^2, w33 square mod P, (42/p) = 1] : count')
print(res)
