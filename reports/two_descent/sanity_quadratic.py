"""Sanity tests of the 2-descent over quadratic fields (dyadic primes ramified / inert / split, real and imaginary,
class number 1, 2, 4; one field where Cl_S[2] != 0 so K(S,2) needs a class-group element).
(a) base changes y^2 = x(x-a)(x-b) from Q to K = Q(sqrt D): the images in E(K)/2E(K) of the points of E(Q) and of
    E^D(Q) (found by PARI's ellrank over Q) must lie in Sel_2(E/K); 2-parity (-1)^(dim Sel_2 - 2) = w(E/Q) w(E^D/Q);
    and dim Sel_2(E/K) - 2 is compared with rk E(Q) + rk E^D(Q) when ellrank pins both ranks down.
(b) curves over K built to contain a point P = (x0, x0 (x0 - e2) t): e1 = 0, e3 = x0 - x0 (x0 - e2) t^2, with x0, e2,
    t random in O_K: image of P in Sel_2, 2-parity against PARI's ellrootno(E/K).
(c) model invariance: the same curve with the roots permuted and translated, x -> x + c, gives the same dimension.
Every descent also checks internally: dlog vs nfislocalpower, dim W_v = theory, W_v isotropic (nfhilbert), Selmer
via discrete logs = Selmer via Hilbert symbols.
Run: OMP_NUM_THREADS=1 python3 reports/two_descent/sanity_quadratic.py"""
import os
import random
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import two_descent_lib as L

pari = L.pari
rnd = random.Random(42)
summary = []
FIELDS = [2, 42, 3, 5, 17, 34, -1, -14]
N_BC, N_PT = 12, 6

for D in FIELDS:
    F = L.Field('y^2 - (%d)' % D)
    stats = dict(bc=0, bc_pts=0, bc_par=0, bc_rank_known=0, bc_rank_eq=0, pt=0, pt_in=0, pt_par=0, mi=0, clS=0)
    # ---- (a) base changes
    done = 0
    while done < N_BC:
        a, b = rnd.randint(-30, 30), rnd.randint(-30, 30)
        if a == 0 or b == 0 or a == b:
            continue
        E = pari.ellinit([0, -(a + b), 0, a * b, 0])
        ED = pari.ellinit([0, -D * (a + b), 0, D * D * a * b, 0])
        if pari.ellglobalred(E)[0] > 10**7 or pari.ellglobalred(ED)[0] > 10**8:
            continue
        done += 1
        Dsc = L.TwoDescent(F, [0, a, b], seed=1, verbose=False)
        stats['bc'] += 1
        stats['clS'] += any('class-group element' in s for s in Dsc.log)
        r, rD = pari.ellrank(E), pari.ellrank(ED)
        imgs = [L.kummer(F.elt('0'), Dsc.roots), L.kummer(F.elt(str(a)), Dsc.roots)]
        imgs += [L.kummer(F.elt(str(P[0])), Dsc.roots) for P in r[3]]
        imgs += [L.kummer(F.elt(str(P[0] / D)), Dsc.roots) for P in rD[3]]
        zs, ok = [], True
        for im in imgs:
            inS, z = Dsc.in_selmer(im)
            ok &= inS
            zs.append(z)
        stats['bc_pts'] += ok
        w = int(pari.ellrootno(E)) * int(pari.ellrootno(ED))
        stats['bc_par'] += ((-1) ** (Dsc.dim - 2) == w)
        if r[0] == r[1] and rD[0] == rD[1]:
            stats['bc_rank_known'] += 1
            stats['bc_rank_eq'] += (Dsc.dim - 2 == int(r[0]) + int(rD[0]))
        if not ok or (-1) ** (Dsc.dim - 2) != w:
            print('  FAIL bc D=%d a=%d b=%d dim=%d w=%d pts_ok=%s' % (D, a, b, Dsc.dim, w, ok), flush=True)
        print('  D=%3d  x(x%+d)(x%+d): dim Sel2(E/K)=%d  rk E(Q) in [%d,%d], rk E^D(Q) in [%d,%d], span of known images %d, w=%+d' % (
            D, -a, -b, Dsc.dim, r[0], r[1], rD[0], rD[1], L.f2_rank(zs), w), flush=True)
    # ---- (b) curves over K with a constructed point
    done = 0
    while done < N_PT:
        def re(B):
            return F.elt('%d + %d*y' % (rnd.randint(-B, B), rnd.randint(-B, B)))
        x0, e2, t = re(6), re(6), re(2)
        if x0 == 0 or t == 0 or e2 == 0 or x0 == e2:
            continue
        e3 = x0 - x0 * (x0 - e2) * t * t
        if e3 == 0 or e3 == e2:
            continue
        roots = [F.elt('0'), e2, e3]
        a2, a4 = -(e2 + e3), e2 * e3
        EK = pari.ellinit([0, a2, 0, a4, 0], F.nf)
        if abs(pari.idealnorm(F.nf, pari.ellglobalred(EK)[0])) > 10**12:
            continue
        done += 1
        Dsc = L.TwoDescent(F, roots, seed=2, verbose=False)
        stats['pt'] += 1
        inS, _ = Dsc.in_selmer(L.kummer(x0, Dsc.roots))
        stats['pt_in'] += inS
        w = int(pari.ellrootno(EK))
        stats['pt_par'] += ((-1) ** (Dsc.dim - 2) == w)
        # (c) model invariance: permute roots and translate by c
        c = re(3)
        Dsc2 = L.TwoDescent(F, [e3 + c, roots[0] + c, e2 + c], seed=3, verbose=False)
        stats['mi'] += (Dsc2.dim == Dsc.dim)
        if not inS or (-1) ** (Dsc.dim - 2) != w or Dsc2.dim != Dsc.dim:
            print('  FAIL pt D=%d x0=%s e2=%s e3=%s dim=%d/%d w=%d inS=%s' % (D, x0, e2, e3, Dsc.dim, Dsc2.dim, w, inS), flush=True)
        print('  D=%3d  e=(0, %s, %s): dim Sel2=%d (model 2: %d), P in Sel2: %s, w(E/K)=%+d' % (
            D, pari.lift(e2), pari.lift(e3), Dsc.dim, Dsc2.dim, inS, w), flush=True)
    summary.append((D, stats))
    print('D = %d: %s' % (D, stats), flush=True)

print('\nSUMMARY')
tot_fail = 0
for D, s in summary:
    fails = (s['bc'] - s['bc_pts']) + (s['bc'] - s['bc_par']) + (s['pt'] - s['pt_in']) + (s['pt'] - s['pt_par']) + (s['pt'] - s['mi'])
    tot_fail += fails
    print('Q(sqrt %3d): %2d base changes (known points in Sel %d, parity %d, ranks pinned %d of which dim-2 = rk sum %d); '
          '%d constructed (P in Sel %d, parity %d, model-invariant %d); K(S,2) with class element in %d' % (
              D, s['bc'], s['bc_pts'], s['bc_par'], s['bc_rank_known'], s['bc_rank_eq'], s['pt'], s['pt_in'], s['pt_par'], s['mi'], s['clS']))
print('failures:', tot_fail)
assert tot_fail == 0
