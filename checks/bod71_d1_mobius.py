import cypari2, itertools
pari = cypari2.Pari(); pari.allocatemem(2*10**9)
G = lambda s: pari(s)
G('P = x^4 - 36*x^3 - 18*x^2 - 116*x + 233')
print('j(Jac(y^2 = P(x))) =', G('ellinit(ellfromeqn(y^2 - P)).j'), ' (a harmonic quadruple has j = 1728)')
G('Hp = subst(polredabs(nfsplitting(P)), x, t)'); G('H = nfinit(Hp)')
G('R = nfroots(H, subst(P, x, y))')                                   # the four roots of P in H
G('s14 = nfroots(H, y^2 + 14)[1]')                                    # sqrt(-14) in H
G('F = [3/2, -3/7, 3*s14/14, -3*s14/14]')                             # r+, r-, z0, -z0
G('cr(a, b, c, d) = (a - c)*(b - d)/((a - d)*(b - c))')
crF = G('cr(F[1], F[2], F[3], F[4])')
print('cross-ratio of the flow quadruple (r+, r-; z0, -z0) =', crF)
hits = [p for p in itertools.permutations(range(1, 5)) if G('cr(R[%d], R[%d], R[%d], R[%d]) == cr(F[1], F[2], F[3], F[4])' % p)]
print('bijections flow -> roots with a Moebius map (exact, in H): %d of 24' % len(hits))
print('the six cross-ratios of the roots (numerically):', G('my(r = [subst(lift(R[i]), t, polroots(Hp)[1]) | i <- [1..4]]); [cr(r[1],r[2],r[3],r[4]), cr(r[1],r[3],r[2],r[4]), cr(r[1],r[4],r[2],r[3])]'))
G('auts = nfgaloisconj(H)'); G('pm(s) = vector(4, i, my(v = Mod(subst(lift(R[i]), t, s), Hp)); my(k = 0); for(j = 1, 4, if(R[j] == v, k = j)); k)')
print('Galois group on the roots of P (8 permutations):', G('vector(#auts, a, pm(auts[a]))'))
