# OBS.31 (v12, 2026-11-02): vision (flavour, gravity) and hearing (body) cells of the four-observer table.
# R5: pairings of CM points in the observers. Vision (definite algebra): cos = <u,v>/sqrt(|D1 D2|) over optimal
# embeddings; hearing (body, M2(Q)): cosh d = x/sqrt(D1 D2) with x = -(B1B2 - 2A1C2 - 2A2C1), minimal over forms.
from fractions import Fraction as Fr
from itertools import product
from math import sqrt, acos, degrees, log, acosh
def pure_elements(order_gens, form, D, R=8):
    """pure v = 2x - tr x for x in the Z-span of order_gens (coords in basis 1,i,j,k), with v^2 = D, i.e. N(v) = -D.
    form = (n_i, n_j, n_k): N(bi+cj+dk) = n_i b^2 + n_j c^2 + n_k d^2. Returns set of (b,c,d) and the x."""
    out = {}
    rng = range(-R, R+1)
    for coeffs in product(rng, repeat=4):
        x = [sum(Fr(c)*g[t] for c, g in zip(coeffs, order_gens)) for t in range(4)]
        v = (2*x[1], 2*x[2], 2*x[3])
        if form[0]*v[0]**2 + form[1]*v[1]**2 + form[2]*v[2]**2 == -D:
            out[v] = x
    return out
def in_order(x, order_gens):
    # solve x = sum c_t g_t with integer c_t (gens form a Z-basis) via exact 4x4 solve
    import sympy as sp
    M = sp.Matrix([[g[t] for g in order_gens] for t in range(4)]); sol = M.solve(sp.Matrix(x))
    return all(s.is_integer for s in sol)
def optimal(vs, D, order_gens):
    """keep v with x = (t+v)/2 optimally embedding O_D: for D = -28 drop v with (1 + v/2)/2 in the order."""
    keep = {}
    for v, x in vs.items():
        if D == -28:
            y = [Fr(1, 2), v[0]/4, v[1]/4, v[2]/4]            # (1 + v/2)/2
            if in_order(y, order_gens): continue
        keep[v] = x
    return keep
def bil(form, u, v): return sum(f*a*b for f, a, b in zip(form, u, v))
def table(name, gens, form, Ds):
    print('==', name)
    vecs = {D: optimal(pure_elements(gens, form, D), D, gens) for D in Ds}
    for D in Ds: print('  D =', D, ': %d pure optimal elements' % len(vecs[D]))
    F = vecs[-56]
    for D in [d for d in Ds if d != -56]:
        cos2 = {}
        for u in F:
            for v in vecs[D]:
                c2 = Fr(bil(form, u, v))**2/(56*abs(D)); cos2[c2] = cos2.get(c2, 0) + 1
        print('  (F, %d): cos^2 values ->' % D, ', '.join('%s (%.2f deg, x%d)' % (c, degrees(acos(sqrt(c))), n) for c, n in sorted(cos2.items())))
h = Fr(1, 2)
flav_gens = [(1, 0, 0, 0), (0, 1, 0, 0), (h, 0, h, 0), (0, h, 0, h)]          # (-1,-7): 1, i, (1+j)/2, (i+k)/2
table('flavour B_{7,inf} = (-1,-7)', flav_gens, (1, 7, 7), [-56, -4, -7, -8, -28])
hur_gens = [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (h, h, h, h)]            # Hurwitz in (-1,-1)
table('gravity B_{2,inf} = (-1,-1) Hurwitz', hur_gens, (1, 1, 1), [-56, -4, -8, -3])
# body: minimal x over primitive forms [A,B,C] of disc D2 paired with a fixed form
def body_min(f1, D2, N=60):
    A1, B1, C1 = f1; D1 = B1*B1 - 4*A1*C1; best = None
    for A in range(1, N):
        for B in range(-N, N):
            if (B*B - D2) % (4*A): continue
            C = (B*B - D2)//(4*A)
            if C <= 0: continue
            from math import gcd
            if gcd(gcd(A, abs(B)), C) != 1: continue
            x = -(B1*B - 2*A1*C - 2*A*C1)
            if x > 0 and (best is None or x < best[0]): best = (x, (A, B, C))
    x, f = best; ch = x/sqrt(D1*D2)
    return x, f, ch, acosh(ch)
print('== body M2(Q): minimal pairing over all primitive forms of the second discriminant')
for nm, f1, D2 in [('(F, -4)', (14, 0, 1), -4), ('(F, -8)', (14, 0, 1), -8), ('(F, -28)', (14, 0, 1), -28), ('(F, -7)', (14, 0, 1), -7),
                   ('(phi=[14,7,1], -4)', (14, 7, 1), -4), ('(phi, -8)', (14, 7, 1), -8), ('(phi, -28)', (14, 7, 1), -28)]:
    x, f, ch, d = body_min(f1, D2)
    print('  %-20s x = %3d at %-12s cosh d = %.6f  d = %.6f  e^d = %.6f' % (nm, x, f, ch, d, ch + sqrt(ch*ch - 1)))
