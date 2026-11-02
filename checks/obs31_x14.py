# OBS.31 (v12, 2026-11-02): the X14 (B_{2,7}) hearing cells by enumeration in a PARI maximal order.
# R9: hearing on the Shimura curve X^14: B = (-14, 3) (ramified at 2, 7), maximal order from PARI.
# For pure elements u, v with N > 0 (elliptic), cosh d = |<u,v>|/sqrt(N(u)N(v)), <u,v> = -(uv + vu)/2.
import cypari2, itertools, math
pari = cypari2.Pari(); pari.allocatemem(4*10**8)
A = pari('alginit(nfinit(y), [-14, 3])')
print('ramification:', pari.algramifiedplaces(A), ' disc:', pari.algdisc(A))
n = 4; R = 8
basis = [pari.vectorv(4, lambda k: 1 if k == i else 0) for i in range(4)] if False else None
els = {}
for c in itertools.product(range(-R, R+1), repeat=4):
    x = pari('[%d,%d,%d,%d]~' % c)
    tr = pari.algtrace(A, x)
    if tr != 0: continue
    N = pari.algnorm(A, x)
    if N in (14, 1, 2, 3, 7):
        els.setdefault(int(N), []).append(x)
print({k: len(v) for k, v in els.items()})
def pair(u, v):
    s = pari.algadd(A, pari.algmul(A, u, v), pari.algmul(A, v, u))
    return -pari.algtrace(A, s) / 4          # reduced trace of a scalar c is 2c; (uv+vu) = -2<u,v> as a scalar
for Nv, name in ((1, '(F, i)  [D = -4]'), (2, '(F, -8) [D = -8]'), (14, '(F, F\') [D = -56]')):
    best = None
    for u in els.get(14, [])[:4]:
        for v in els.get(Nv, []):
            x = abs(pair(u, v))
            if Nv == 14 and x == 14: continue                        # skip u = +-v
            if x > 0 and (best is None or x < best): best = x
    if best is not None:
        ch = float(best)/math.sqrt(14*Nv)
        print('%-22s min <u,v> = %s   cosh d = %.6f  %s' % (name, best, ch, ('d = %.6f, e^d = %.6f' % (math.acosh(ch), ch + math.sqrt(ch*ch-1))) if ch >= 1 else '(spacelike / angle: cos = %.6f)' % ch))
for Nv, name in ((3, '(F, -3)? [N = 3]'), (7, '(F, -7/-28)? [N = 7]')):
    print(name, 'elements found:', len(els.get(Nv, [])))
