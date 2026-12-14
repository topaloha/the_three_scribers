"""STP.36: cond J_k = d_K^2 N(f(E1/K)) and the root number on the ladder k = 2..12 (Tate's algorithm over K = Q(sqrt(p m))).
Run: python3 checks/stp36_ladder_conductors.py"""
import cypari2
P = cypari2.Pari(); P.allocatemem(2*10**9)
e2 = {2: 13, 3: 12, 4: 8, 5: 11, 6: 13, 7: 12, 8: 11, 9: 10, 10: 13, 11: 12, 12: 6}
w = {2: -1, 3: 1, 4: -1, 5: -1, 6: 1, 7: -1, 8: 1, 9: 1, 10: -1, 11: 1, 12: 1}
ok = True
for k in range(2, 13):
    p, q, s = k, 2*k-1, 4*k-1
    m = p + s
    D = int(P(f'core({p*m})')); c = int(P(f'sqrtint({p*m}/{D})'))
    P(f'K = nfinit(y^2-{D}); a = Mod(2*{q}*{s}*({m}+{c}*y), y^2-{D}); E = ellinit([0,-4*{m}*a,0,4*{s}*{m}*a^2,0], K)')
    N = int(P(f'nfdisc(y^2-{D})^2*idealnorm(K, ellglobalred(E)[1])'))
    ok &= int(P(f'valuation({N}, 2)')) == e2[k] and int(P('ellrootno(E)')) == w[k]
print(('PASS' if ok else 'FAIL') + ' 2-part of cond J_k and root numbers, k = 2..12 (the 2-adic rule by k mod 16 holds)')
assert ok
