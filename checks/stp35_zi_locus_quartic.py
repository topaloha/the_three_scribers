# STP.35 (v12, 2026-11-02): on the Z[i]-locus the twist field is cyclic quartic and eta is its quartic character.
# Run: python3 checks/stp35_zi_locus_quartic.py  (cypari2, ~1 min)
# R1: on the Z[i]-locus p = a^2, s = b^2 the twist field K(sqrt(mu)), mu = 2qs(m + a sqrt m), m = a^2+b^2,
# should be the cyclic quartic field L: x^4 - 4 q m x^2 + 4 q^2 m b^2, and J ~ A_f, f = E0 (x) psi, psi the
# quartic character of L. Test: (1) Gal(L/Q) = C4; (2) for l split in K: a_l(f) = psi(l) a_l(E0) with psi(l) = +-1
# given by the splitting of l in L; (3) for l inert in K: charpoly = (T^2 - l)^2 + a^2 T^2.
import cypari2
pari = cypari2.Pari(); pari.allocatemem(4*10**8)
X = pari('x')
def leg(a, l): return int(pari.kronecker(a % l, l))
for (a, b, q) in [(1, 2, 1), (1, 2, 3), (2, 1, 3), (1, 3, 5), (2, 3, 1), (2, 5, 7), (3, 2, 5), (1, 4, 3)]:
    p, s = a*a, b*b; m = p + s
    if int(pari.issquare(m)): continue
    L = pari('x^4 - %d*x^2 + %d' % (4*q*m, 4*q*q*m*b*b))
    gal = pari.polgalois(pari.polredabs(L))
    f = pari('-x*(%d*x-%d)*(%d*x+%d)*(%d*x^2+%d)' % (p, q, s, q, p*s, q*q))
    E0 = pari.ellinit([0, -4*m, 0, 4*s*m, 0]); nf = pari.nfinit(pari.polredabs(L))
    ok_s = ok_i = n_s = n_i = 0
    for l in pari.primes([5, 900]):
        l = int(l)
        if (2*a*b*q*m) % l == 0 or pari.nfdisc(pari.polredabs(L)) % l == 0: continue
        ap = int(pari.ellap(E0, l)); cp = pari.hyperellcharpoly(pari.Mod(1, l)*f)
        if leg(m, l) == 1:
            # psi(l) = +1 iff l splits completely in L (residue degree 1), else -1
            dec = pari.idealprimedec(nf, l); fdeg = int(dec[0][3])
            psi = 1 if fdeg == 1 else -1
            n_s += 1; ok_s += (cp == (X**2 - psi*ap*X + l)**2)
        else:
            n_i += 1; ok_i += (cp == (X**2 - l)**2 + ap*ap*X**2)
    print((a, b, q), 'Gal(L) =', gal, ' split:', ok_s, '/', n_s, ' inert:', ok_i, '/', n_i, flush=True)
