# STP.34 (v12, 2026-11-02): explicit elliptic factors of the six-point (Z/2)^3 cover: j(E_ab) = j(-s/p), E_bc ~ x^3 + ps(p+s)^2 x, E_ac ~ x^3 + ps q^2 x.
import cypari2
pari = cypari2.Pari()
def quartic_to_E(P, root):
    t = pari('t'); Q = pari.simplify(pari.substpol(P, 'r', root + 1/t) * t**4)
    a3, a2, a1, a0 = [pari.polcoef(Q, k, 't') for k in (3, 2, 1, 0)]
    return pari.ellinit([0, a2, 0, a1*a3, a0*a3**2])
def mod4(D):
    red = pari.sign(D)
    for part, sgn in ((pari.numerator(D), 1), (pari.denominator(D), -1)):
        M = pari.factor(abs(part))
        for k in range(len(M[0])): red *= M[0][k] ** ((sgn * int(M[1][k])) % 4)
    return red
for (p, q, s) in [(2, 3, 7), (1, 1, 3), (3, 5, 11), (4, 7, 15), (1, 2, 3), (5, 3, 4), (2, 5, 23), (1, 1, 1), (3, 2, 1)]:
    bc = pari('(%d*r-%d)*(%d*r+%d)*(%d*r^2+%d)' % (p, q, s, q, p*s, q*q))
    Ebc = quartic_to_E(bc, pari(q)/p)
    D = mod4(-Ebc[9]/48)
    W = pari(-s)/p; jW = 256*(W**2 - W + 1)**3/(W**2*(W - 1)**2)
    Eab = pari.ellinit([0, -(pari(q)/p - pari(q)/s), 0, -(pari(q)/p)*(pari(q)/s), 0])
    print((p, q, s), ' j(E_bc) =', Ebc[12], ' D_bc mod 4th powers =', D, ' vs ps =', mod4(pari(p*s)), ', -4ps =', mod4(pari(-4*p*s)),
          ' | E_ac: D =', mod4(pari(p*s*q*q)), ' | j(E_ab) == j(lambda = -s/p):', Eab[12] == jW)
