"""DEAD 11-02 (preregistered, hash e08d0c27e16a7660): the weight law of the CP tone's genus contrast.
At weight 3, L(lepton)/L(quark) = (5 sqrt2 - 1)/7 = tanh(3 ln(eps)/2). The law "tanh(k ln(eps)/2) in weight k" fails at k = 5:
the two rational CM forms with a3 = -+10 (gauges psi(p3) = +-varpi^2) have L(lepton)/L(quark) = 5 sqrt2/6 at s = 1, 4 and 21 sqrt2/22 at s = 2, 3.
Run: python3 checks/bod31_cp_weight_law.py 5   (a few minutes)
"""
import cypari2, sys
P = cypari2.Pari()
P.allocatemem(3*10**9)
P('default(realprecision, 60)')
k = int(sys.argv[1])
P(f'mf = mfinit([56, {k}, -56], 0); B = mfeigenbasis(mf); F = mffields(mf);')
degs = [int(x) for x in P('apply(poldegree, F)')]
print('k', k, 'orbit degrees', degs)
Ls = {}
for i, d in enumerate(degs, 1):
    if d > 4: continue
    P(f'Lo = lfunmf(mf, B[{i}]);')
    embs = ['Lo'] if d == 1 else [f'Lo[{e}]' for e in range(1, d + 1)]
    for e, name in enumerate(embs, 1):
        a = P(f'lfunan({name}, 13)')
        a3, a11 = complex(a[2]), complex(a[10])
        if abs(a11) > 1e-20: continue
        P(f'L_{i}_{e} = {name};')
        Ls[(i, e)] = a3
        print(f'orbit {i} emb {e}: a3 = {a3.real:.6f}{a3.imag:+.6f}i  root number', P(f'lfunrootres(L_{i}_{e})[3]'))
import pickle
# quark gauge: psi(p3) = varpi^m, a3 = 2 Re varpi^m ; lepton: -a3
m = (k - 1)//2
vm = P(f'(sqrt(2) + sqrt(-7))^{m}')
a3q = 2*float(P(f'real({vm})'))
print('expected quark a3', a3q)
q = [key for key, v in Ls.items() if abs(v.real - a3q) < 1e-6 and abs(v.imag) < 1e-6]
l = [key for key, v in Ls.items() if abs(v.real + a3q) < 1e-6 and abs(v.imag) < 1e-6]
print('quark', q, 'lepton', l)
qi, li = q[0], l[0]
for s in range(1, k):
    r = P(f'lfun(L_{li[0]}_{li[1]}, {s})/lfun(L_{qi[0]}_{qi[1]}, {s})')
    pred = P(f'tanh({k}*log(1 + sqrt(2))/2)')
    print(f's = {s}: L(lep)/L(q) = {float(r):.15f}   tanh(k ln eps/2) = {float(pred):.15f}   algdep4:', P(f'algdep({r}, 4)'))
    if k == 5:
        exact = '5*sqrt(2)/6' if s in (1, 4) else '21*sqrt(2)/22'
        assert float(P(f'abs({r} - {exact})')) < 1e-40 and float(P(f'abs({r} - {pred})')) > 0.1
if k == 5: print('PASS weight 5: ratios 5 sqrt2/6 (s = 1, 4) and 21 sqrt2/22 (s = 2, 3); the weight law tanh(k ln eps/2) is dead')
