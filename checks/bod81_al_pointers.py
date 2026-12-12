#!/usr/bin/env python3
"""BOD.81 (12-12) — the rooms' second pointers. For d || N with eps_d = -1, phi(w_d tau) = phi(w_d oo) - phi(tau), so every
fixed point of w_d lands on T_d = 1/2 phi(w_d oo), a torsor under E[2]. Room 14 (14a1): w_7, cusp 1/2; room 33 (33a1): w_11, cusp 1/3.
Frozen: 793d83afe87e083c (checks/data/frozen_al_pointers_pred.txt).
Run: python3 checks/bod81_al_pointers.py (about ten seconds)."""
import cypari2
pari = cypari2.Pari(); pari.allocatemem(10**9); G = lambda s: pari(s)
G('default(realprecision, 80)')
res = []
def chk(name, ok, extra=''):
    res.append(bool(ok)); print('(%d) %s: %s %s' % (len(res), name, bool(ok), extra))
def setup(N, co):
    G('E = ellinit(%s); mf = mfinit([%d, 2], 0); L = mfeigenbasis(mf); F = mffields(mf)' % (co, N))
    for i in range(int(G('#L'))):
        if int(G('poldegree(F[%d])' % (i + 1))) == 1 and G('my(v = mfcoefs(L[%d], 40)); vector(10, k, my(p = prime(k + 1)); if(%d %% p, ellap(E, p) == v[p + 1], 1)) == vector(10, k, 1)' % (i + 1, N)):
            G('FS = mfsymbol(mf, L[%d]); an = ellan(E, 8000)' % (i + 1)); return
def cusp(c):
    G('Pc = ellztopoint(E, 2*Pi*I*simplify(mfsymboleval(FS, [oo, %s])))' % c)
    return str(G('if(#Pc == 1, [0], [bestappr(real(Pc[1]), 10^9), bestappr(real(Pc[2]), 10^9)])')).replace(' ', '')
def point(tau, target):
    G('tau = %s; z = sum(n = 1, 8000, an[n]/n*exp(2*Pi*I*n*tau)); Pt = ellztopoint(E, z); T2 = elladd(E, Pt, Pt); Ct = %s' % (tau, target))
    on = bool(G('if(Ct == [0], abs(2*Pt[2] + E.a1*Pt[1] + E.a3) < 1e-40, abs(T2[1] - Ct[1]) + abs(T2[2] - Ct[2]) < 1e-40)'))
    return on, G('Pt')

# room 14
setup(14, '[1,0,1,4,-6]')
eps = [-int(G('ellap(E, %d)' % p)) for p in (2, 7)]
cim = {c: cusp(c) for c in ('1/2', '1/7', '0')}
chk('room 14: eps_2 = +1 (w_2 a glide), eps_7 = -1 (w_7 a reflection); the cusps 1/2, 1/7, 0 go to (2, 2), (1, -1), (9, -33) of orders 3, 2, 6: the cuspidal group is Z/6 = E(Q)',
    eps == [1, -1] and cim == {'1/2': '[2,2]', '1/7': '[1,-1]', '0': '[9,-33]'}, '| %s' % cim)
pts = {}
for name, tau in (('R = (7 + i sqrt7)/14, D = -7', '(7 + I*sqrt(7))/14'), ('P7 = (7 + i sqrt7)/28, D = -7', '(7 + I*sqrt(7))/28'), ('(7 + i sqrt7)/56, D = -28', '(7 + I*sqrt(7))/56')):
    pts[name] = point(tau, '[2, 2]')
chk('the w_7-fixed points land on T_7 = 1/2 phi(1/2) = 1/2 (2, 2)', all(v[0] for v in pts.values()))
R, P7, Q28 = (pts[k][1] for k in pts)
chk('R lands on the rational point (9, 23) = -phi(0)', abs(complex(R[0]) - 9) + abs(complex(R[1]) - 23) < 1e-40)
chk('P7 lands on ((-3 + sqrt-7)/2, 2 + sqrt-7) or its conjugate: the step\'s Frobenius field Q(sqrt-7)',
    min(abs(complex(P7[0]) - (-3 + s*7**0.5*1j)/2) + abs(complex(P7[1]) - (2 + s*7**0.5*1j)) for s in (1, -1)) < 1e-12)
chk('the D = -28 point (7 + i sqrt7)/56 lands on the rational point (2, -5) = 2 phi(1/2), the half of (2, 2) inside <(2, 2)>',
    abs(complex(Q28[0]) - 2) + abs(complex(Q28[1]) + 5) < 1e-40)
G('E14 = E')
# room 33
setup(33, '[1,1,0,-11,0]')
eps = [-int(G('ellap(E, %d)' % p)) for p in (3, 11)]
cim = {c: cusp(c) for c in ('1/3', '1/11', '0')}
chk('room 33: eps_3 = +1 (w_3 a glide, the lepton analog of w_2), eps_11 = -1; the cusps 1/3, 1/11, 0 go to the three points of order 2: phi(cusps) = E[2] = E(Q)',
    eps == [1, -1] and sorted(cim.values()) == sorted(['[0,0]', '[-4,2]', '[11/4,-11/8]']) and G('elltors(E)[2]') == G('[2, 2]'), '| %s' % cim)
p44a = point('(11 + I*sqrt(11))/33', '[0, 0]'); p44b = point('(11 + I*sqrt(11))/132', '[0, 0]'); p11 = point('(11 + I*sqrt(11))/66', '[0, 0]')
chk('the w_11-fixed points of discriminants -44 and -11 land on T_11 = 1/2 phi(1/3) = 1/2 (0, 0)', p44a[0] and p44b[0] and p11[0])
s11 = 11**0.5
same = abs(complex(p44a[1][0]) - complex(p44b[1][0])) + abs(complex(p44a[1][1]) - complex(p44b[1][1])) < 1e-40
chk('A2 (frozen 85%): both D = -44 points land on one point (sqrt-11, -11/2 + (3/2) sqrt-11) of E(Q(sqrt-11)), so Cl(-44) = Z/3 is silent to the w_11 pointer; the D = -11 point lands on (sqrt-11, 11/2 - (5/2) sqrt-11)',
    same and abs(complex(p44a[1][0]) - s11*1j) < 1e-12 and abs(complex(p44a[1][1]) - (-5.5 + 1.5*s11*1j)) < 1e-12 and abs(complex(p11[1][0]) - s11*1j) < 1e-12 and abs(complex(p11[1][1]) - (5.5 - 2.5*s11*1j)) < 1e-12)
G('M = polcompositum(polcompositum(x^2 + 1, x^2 + 3)[1], x^2 + 11)[1]; nfM = nfinit(M); EM = ellinit(E, nfM); tM = elltors(EM)')
chk('structure: over Q(i, sqrt-3, sqrt-11) (Galois group (Z/2)^3) the torsion of 33a1 is %s, so Q(E[4]) lies in a multiquadratic field, which has no cubic subfield: no torsor of 33a1 inside Q(E[4]) can carry Cl(-44) = Z/3' % G('tM[2]'),
    G('poldegree(M)') == 8 and G('#galoisinit(M).group') == 8 and all(int(c) % 4 == 0 for c in G('tM[2]')) and len(G('tM[2]')) == 2)
# the angle
chk('the lepton room\'s non-mirror corner (cos = -1/sqrt3, 125.2644 deg) equals the Frobenius angle of 14a1 at 3 (a_3 = -2, cos = a_3/(2 sqrt3))',
    G('ellap(E14, 3)') == -2 and abs(float(G('acos(-1/sqrt(3))*180/Pi')) - 125.26438968) < 1e-6)
print('%d/%d checks pass' % (sum(res), len(res)))
