import cypari2
pari = cypari2.Pari(); pari.allocatemem(2*10**9)
G = lambda s: pari(s)
G('F = bnfinit(y^2-14, 1); f = 36*x^4 - 36*x^2 + 7; rc = rnfconductor(F, f)')
G('bnr = bnrinit(F, rc[1], 1)')
try:
    G('S = bnrstark(bnr, rc[3])')
    print('bnrstark polynomial:', G('S'))
    print('same field as Q(sqrt14)(cos(gamma/2)):', G('#nfisisom(polredbest(rnfequation(F, S)), polredbest(rnfequation(F, f))) > 0'))
except Exception as e:
    print('bnrstark failed:', str(e)[:200])
# is alpha = (3+sqrt2)/6 a unit? valuations: norm 7/36
print('N(alpha) =', G('norm(Mod((3+y)/6, y^2-2))'), ' -> alpha is not a unit (primes 2, 3, 7)')
