"""BOD.31 (11-02): the overtones of the room heard at the four listeners, and the sky rule.

For the rational newforms f of level 14, weights 2..8, and the class-group characters chi0, chi2, chi4 of Q(sqrt -14),
build L(f/K x chi, s) (degree 4, conductor 2^7 7^3) and check:
  - the sky rule: the definite algebra of the chi-channel is ramified at oo and at p in {2, 7} with
    sign(a_p(f)) * chi(p_p) = +1 (chi(p_2) = chi(p_7) = +1 for chi0, chi2 and -1 for chi4); the root number is +1 iff
    exactly one such p - reproduced for all 21 channels; tones with w14 = +1 are silent at the listeners;
  - exact central ratios: weight 2 (14a): chi0 : chi2 : chi4 = 1 : 9 : 9; weight 6 (signs of 14a): 81 : 1 : 43;
    weight 6 (opposite signs): chi2 = 0, chi4/chi0 = 7/11; weight 8 (opposite signs): chi0 = 0, chi4/chi2 = 1/62.
Run: python3 checks/bod31_overtones.py   (a few minutes)
"""
import cypari2, time
P = cypari2.Pari(); P.allocatemem(4*10**9); P.set_real_precision(30)
P('bnf = bnfinit(y^2 + 14, 1); D = -56; cq = bnfisprincipal(bnf, idealprimedec(bnf, 3)[1], 0)[1]; inv = lift(Mod(cq, 4)^(-1));')
P('cls(l) = bnfisprincipal(bnf, idealprimedec(bnf, l)[1], 0)[1]')
P('chiv(k, c) = I^(k*((c*inv) % 4))')

res = []
def check(name, cond):
    res.append(bool(cond)); print(('PASS ' if cond else 'FAIL ') + name)
rule_ok = True
ratios = {}
for k in (2, 4, 6, 8):
    P('wt = %d; mf = mfinit([14, wt], 0); B = mfeigenbasis(mf); F = mffields(mf);' % k)
    for idx in range(1, int(P('#B')) + 1):
        if int(P('poldegree(F[%d])' % idx)) != 1: continue
        P('co = mfcoefs(B[%d], 2000);' % idx)
        P("locpol(l, j) = my(a = co[l + 1], X = 'X, ks = kronecker(D, l), z, w = l^(wt - 1)); if (14 % l == 0, return(1 - a*chiv(j, cls(l))*X)); "
          "if (ks == -1, return(1 - (a^2 - 2*w)*X^2 + w^2*X^4)); z = chiv(j, cls(l)); "
          "real((1 - a*z*X + w*z^2*X^2)*(1 - a*conj(z)*X + w*conj(z)^2*X^2));")
        need = int(P('lfuncost(lfuncreate([direuler(l = 2, 1500, 1/locpol(l, 1)), 0, [0,1,0,1], wt, 2^7*7^3, 0]), [wt/2, 0], 0)[1]'))
        P('co = mfcoefs(B[%d], %d);' % (idx, need + 200))
        sg = {l: int(P('sign(co[%d])' % (l + 1))) for l in (2, 7)}
        vals = {}
        for j in (0, 2, 1):
            P('L = lfuncreate([direuler(l = 2, %d, 1/locpol(l, %d)), 0, [0,1,0,1], wt, 2^7*7^3, 0]);' % (need + 50, j))
            rn = int(P('lfunrootres(L)[3]')); c = 1 if j in (0, 2) else -1
            rule_ok &= ((sum(1 for l in (2, 7) if sg[l]*c == 1) == 1) == (rn == 1)) and int(P('lfuncheckfeq(L)')) < -60
            vals[j] = P('lfun(L, wt/2)') if rn == 1 else None
        ratios[(k, sg[2], sg[7])] = vals
check('sky rule reproduces all channel root numbers (weights 2..8, all rational newforms)', rule_ok)
z = lambda v: v is not None and abs(float(v)) < 1e-20
q = lambda a, b: float(P(a)/P(b))
v = ratios[(2, -1, 1)]; check('weight 2 (14a): chi0 : chi2 : chi4 = 1 : 9 : 9', abs(q(v[2], v[0]) - 9) < 1e-15 and abs(q(v[1], v[2]) - 1) < 1e-15)
v = ratios[(6, -1, 1)]; check('weight 6, signs of 14a: chi0 : chi2 : chi4 = 81 : 1 : 43', abs(q(v[0], v[2]) - 81) < 1e-12 and abs(q(v[1], v[2]) - 43) < 1e-12)
v = ratios[(6, 1, -1)]; check('weight 6, opposite signs: chi2 = 0, chi4/chi0 = 7/11', z(v[2]) and abs(q(v[1], v[0]) - 7/11) < 1e-15)
v = ratios[(8, 1, -1)]; check('weight 8, opposite signs: chi0 = 0, chi4/chi2 = 1/62', z(v[0]) and abs(q(v[1], v[2]) - 1/62) < 1e-15)
check('weight 4 and the weight-8 form with equal signs: root number -1 in every channel (silent)', all(all(x is None for x in ratios[key].values()) for key in ratios if key[1] == key[2]))
print('\n%d/%d passed' % (sum(res), len(res)))
assert all(res)
