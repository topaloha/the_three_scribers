#!/usr/bin/env python3
"""BOD.69 — where cos(gamma/2) = sqrt((3+sqrt2)/6) lives (12-11): f = 36x^4 - 36x^2 + 7 has D4 closure; K(cos)/K is not abelian for K = Q(sqrt-14) (no ray class field of K contains it), but it is abelian over Q(sqrt14) (cyclic quartic, conductor p2^4*(3), norm 144) and over Q(sqrt7). Run: python3 checks/bod69_half_angle_ray_class.py (seconds)."""
import cypari2
pari = cypari2.Pari(); pari.allocatemem(2*10**9)
G = lambda s: pari(s)
G('f = 36*x^4 - 36*x^2 + 7')            # minimal polynomial of cos(gamma/2) = sqrt((3+sqrt2)/6)
print('cos(gamma/2) root of f:', G('abs(subst(f, x, sqrt((3+sqrt(2))/6)))') < 1e-30, '; Galois closure degree:', G('poldegree(nfsplitting(f))'),
      '; abelian over Q:', G('galoisisabelian(galoisinit(nfsplitting(f)))'))
for d in [-14, 14, 2, 7, -7, -2, -1]:
    print('  over Q(sqrt %3d): f irreducible: %s, K(root)/K abelian: %s' % (d, G('polisirreducible(subst(f,x,x)) && #nffactor(nfinit(y^2-(%d)), f)[,1] == 1' % d), G('rnfisabelian(nfinit(y^2-(%d)), f)' % d)))
G('F = bnfinit(y^2-14, 1)')
c = G('rnfconductor(F, f)')
print('over Q(sqrt14): conductor ideal factorisation:', G('idealfactor(F, %s[1][1])' % 'rnfconductor(F, f)'), ' infinite part:', G('rnfconductor(F, f)[1][2]'), ' norm of finite conductor:', G('idealnorm(F, rnfconductor(F, f)[1][1])'))
print('ray class group of that modulus:', G('rnfconductor(F, f)[2].cyc'), '; fundamental unit of Q(sqrt14):', G('F.fu'))
