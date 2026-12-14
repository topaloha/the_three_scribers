"""Ports of owed part3 checks (theory/MAP.md section 5), v12 2026-11-02.
OBS.30: the Hilbert class field H of K = Q(sqrt-14) equals K(u(F)) (u + 1/u = 1 + sqrt2) and G(sqrt(eps*varpi)),
        eps = 1 + sqrt2, varpi = sqrt2 + sqrt-7; Cl(G) = Z/2, h(H) = 1.
STP.30: E14: y^2 = x^3 + 14x has rank 2 with generators G1 = (2, 6), G2 = (18, 78); BSD gives |Sha| = 1.
Run: python3 checks/owed_ports_v1.py  (cypari2; ~1 minute)
"""
import cypari2
pari = cypari2.Pari(); pari.allocatemem(8 * 10**8)
ok = 0
def check(name, cond):
    global ok
    assert cond, name
    ok += 1
    print('ok  ', name)
# --- OBS.30 ---------------------------------------------------------------
bnfK = pari.bnfinit(pari('y^2 + 14'), 1)
check('Cl(Q(sqrt-14)) = Z/4', list(bnfK.bnf_get_cyc()) == [4])
Hrel = pari.bnrclassfield(bnfK, 0, 2)                      # absolute polynomial of the Hilbert class field
H = pari.polredabs(Hrel)
check('H has degree 8', pari.poldegree(H) == 8)
Ku = pari.polredabs(pari.polcompositum(pari('x^2 + 14'), pari('x^4 - 2*x^3 + x^2 - 2*x + 1'))[0])
check('H = K(u(F)), u a root of x^4 - 2x^3 + x^2 - 2x + 1 (u + 1/u = 1 + sqrt2)', pari.nfisisom(H, Ku) != 0)
# theta^2 = eps*varpi = (1 + sqrt2)(sqrt2 + sqrt-7) = 2 + sqrt2 + sqrt-7 + sqrt-14; minimal polynomial of theta over Q
G = pari.polredabs(pari('polcompositum(y^2 - 2, y^2 + 7)[1]'))          # G in the variable y
nfG = pari.nfinit(G)
s2 = pari.nfroots(nfG, pari('x^2 - 2'))[0]; m7 = pari.nfroots(nfG, pari('x^2 + 7'))[0]
epsvarpi = pari.lift((1 + s2) * (s2 + m7))                                  # a polynomial in y
minpoly = pari.polredabs(pari.rnfequation(nfG, pari('x^2') - epsvarpi))
check('H = G(sqrt(eps*varpi))', pari.nfisisom(H, minpoly) != 0)
bnfG = pari.bnfinit(G, 1)
check('Cl(G) = Z/2, G = Q(sqrt2, sqrt-7)', list(bnfG.bnf_get_cyc()) == [2])
bnfH = pari.bnfinit(H, 1)
check('h(H) = 1 (the tower stops)', list(bnfH.bnf_get_cyc()) == [])
# --- STP.30 ---------------------------------------------------------------
E = pari.ellinit([0, 0, 0, 14, 0])
check('E14: analytic rank 2', int(pari.ellanalyticrank(E)[0]) == 2)
P1, P2 = pari('[2, 6]'), pari('[18, 78]')
check('G1 = (2,6), G2 = (18,78) lie on E14', pari.ellisoncurve(E, P1) and pari.ellisoncurve(E, P2))
reg = pari.matdet(pari.ellheightmatrix(E, pari([P1, P2])))
sat = pari.ellsaturation(E, pari([P1, P2]), 50)
check('G1, G2 independent and saturated (height matrix det > 0; saturation leaves them unchanged up to sign)',
      reg > 0 and abs(float(pari.matdet(pari.ellheightmatrix(E, sat)) / reg) - 1) < 1e-12)
r, L2 = pari.ellanalyticrank(E)                      # L''(1) (PARI returns the r-th derivative)
bsd = pari.ellbsd(E)                                 # Omega * prod c_p / |E_tors|^2, the BSD constant without Reg, Sha
sha = (L2 / 2) / (bsd * reg)                         # L^(r)(1)/r! = bsd * Reg * Sha
check('BSD for E14: |Sha| = 1 (value %.12f; L\'\'(1) halved)' % float(sha), abs(float(sha) - 1) < 1e-8)
print('%d checks, 0 failed' % ok)
