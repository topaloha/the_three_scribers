"""BOD.31 (11-02): the room's tone heard by the four listeners, channel by channel.

For E = 14a1 (X0(14) itself) and K = Q(sqrt -14), Cl(K) = Z/4 = <p3>, compute the central values L(E/K x chi, 1)
for the class-group characters chi0 (trivial), chi2 (genus), chi4 (quartic, chi4(p3) = i), as degree-4 L-functions
of conductor 2^7 7^3 built from Euler factors. Checks:
  - functional equations hold (lfuncheckfeq < -60), root numbers +1;
  - chi0 = L(E) L(E x chi_-56) and chi2 = L(E x chi_-7) L(E x chi_8) (independent cross-checks);
  - ratios chi0 : chi2 : chi4 = 1 : 9 : 9 exactly at level 14;
  - PREREGISTERED family law "L(chi2)/L(chi0) = q^2, L(chi4) = L(chi2)" is DEAD: at (2, 5, 23), level 46, the ratios are 9 : 1 : 5.
Run: python3 checks/bod31_tone_channels.py   (about 1 minute)
"""
import cypari2

P = cypari2.Pari()
P.allocatemem(4*10**9)
P.set_real_precision(25)
ok = []


def check(name, cond):
    ok.append(bool(cond))
    print(('PASS ' if cond else 'FAIL ') + name)


def channels(p, q, s):
    N = p*s
    P('N = %d; qq = %d; bnf = bnfinit(y^2 + N, 1); D = bnf.disc;' % (N, q))
    assert list(P('bnf.cyc')) == [4]
    P('cq = bnfisprincipal(bnf, idealprimedec(bnf, qq)[1], 0)[1]; inv = lift(Mod(cq, 4)^(-1));')
    P('cls(l) = bnfisprincipal(bnf, idealprimedec(bnf, l)[1], 0)[1]')
    P('chiv(k, c) = I^(k*((c*inv) % 4))')
    P('mf = mfinit([N, 2], 0); B = mfeigenbasis(mf); F = mffields(mf);')
    idx = [i for i in range(1, int(P('#B')) + 1) if int(P('poldegree(F[%d])' % i)) == 1][0]
    P('f = B[%d]; co = mfcoefs(f, 120000);' % idx)
    P("locpol(l, k) = my(a = co[l + 1], X = 'X, ks = kronecker(D, l), z); if (N % l == 0, return(1 - a*chiv(k, cls(l))*X)); "
      "if (ks == -1, return(1 - (a^2 - 2*l)*X^2 + l^2*X^4)); z = chiv(k, cls(l)); "
      "real((1 - a*z*X + l*z^2*X^2)*(1 - a*conj(z)*X + l*conj(z)^2*X^2));")
    P('cond = prod(i = 1, #factor(N)[,1], my(l = factor(N)[i,1]); l^(1 + 2*valuation(D, l)));')
    need = int(P('lfuncost(lfuncreate([direuler(l = 2, 3000, 1/locpol(l, 1)), 0, [0,1,0,1], 2, cond, 0]), [1, 0], 0)[1]'))
    out = {}
    for k in (0, 2, 1):
        P('L = lfuncreate([direuler(l = 2, %d, 1/locpol(l, %d)), 0, [0,1,0,1], 2, cond, 0]);' % (need + 100, k))
        out[k] = (P('lfun(L, 1)'), int(P('lfuncheckfeq(L)')), int(P('lfunrootres(L)[3]')))
    return out


def close(a, b, tol=1e-18):
    return abs(float(P(a) - P(b))) < tol*max(1, abs(float(P(b))))


v = channels(2, 3, 7)
check('level 14: functional equations hold (checkfeq < -60), root numbers +1', all(x[1] < -60 and x[2] == 1 for x in v.values()))
check('level 14: chi0 channel = L(E,1) L(E x chi_-56, 1)', close(v[0][0], P('E = ellinit([1,0,1,4,-6]); lfun(lfuncreate(E),1)*lfun(lfuncreate(ellinit(elltwist(E,-56))),1)')))
check('level 14: chi2 channel = L(E x chi_-7, 1) L(E x chi_8, 1)', close(v[2][0], P('lfun(lfuncreate(ellinit(elltwist(E,-7))),1)*lfun(lfuncreate(ellinit(elltwist(E,8))),1)')))
check('level 14: L(chi2)/L(chi0) = 9 exactly', close(P(v[2][0])/P(v[0][0]), 9))
check('level 14: L(chi4) = L(chi2) exactly (different L-functions: they differ at s = 1.3)', close(v[1][0], v[2][0]))
w = channels(2, 5, 23)
check('level 46: functional equations hold, root numbers +1', all(x[1] < -60 and x[2] == 1 for x in w.values()))
check('PREREGISTERED family law dead: level 46 gives chi0 : chi2 : chi4 = 9 : 1 : 5, not 1 : 25 : 25',
      close(P(w[0][0])/P(w[2][0]), 9) and close(P(w[1][0])/P(w[2][0]), 5))
print('\n%d/%d passed' % (sum(ok), len(ok)))
assert all(ok)
