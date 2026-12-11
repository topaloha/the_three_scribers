#!/usr/bin/env python3
"""BOD.68 — is the 8-torsion deck of 14a1 a native observer? (12-11) Exact local obstructions + the action on the four Fricke halves.
Run: python3 checks/bod68_e8_observer.py   (about half a minute)"""
import cypari2
pari = cypari2.Pari(); pari.allocatemem(2 * 10**9)
G = lambda s: pari(s)
ok = []
def check(name, cond):
    ok.append(bool(cond)); print(('PASS ' if cond else 'FAIL ') + name)
G('E = ellinit([1,0,1,4,-6])')
p = 3529
check('E[8] is inside E(F_3529) (group %s), so 3529 splits completely in Q(E[8])' % G('ellgroup(E, %d)' % p), int(G('ellgroup(E, %d)[2] %% 8' % p)) == 0)
check('3529 = 9 (mod 16): F_3529 has no primitive 16th root of unity, so zeta16 is NOT in Q(E[8])', p % 16 == 9)
check('(3 + s)/6 and (3 - s)/6 (s^2 = 2) are both non-squares mod 3529: cos(gamma/2) = sqrt((3+sqrt2)/6) is NOT in Q(E[8])',
      not G('issquare((3 + sqrt(Mod(2, %d)))/6)' % p) and not G('issquare((3 - sqrt(Mod(2, %d)))/6)' % p))
G('Hp = subst(polredabs(nfsplitting(x^4-36*x^3-18*x^2-116*x+233)), x, t)'); G('H = nfinit(Hp)'); G('Ex = ellinit(E, H)')
G('X = nfroots(H, subst(x^4-36*x^3-18*x^2-116*x+233, x, y))'); G('pts = []')
G('for(i = 1, #X, my(ys = nfroots(H, y^2 + (X[i] + 1)*y - (X[i]^3 + 4*X[i] - 6))); for(j = 1, #ys, my(Pt = [X[i], ys[j]]); if(elladd(Ex, Pt, Pt) == [9, -33], pts = concat(pts, [Pt]))))')
G('idx(Q) = my(m = 0); for(j = 1, 4, if(pts[j] == Q, m = j)); m')
G('r1 = polroots(Hp)[1]'); G('xr = vector(4, i, subst(lift(pts[i][1]), t, r1))')
G('iA = 0'); G('for(i = 1, 4, if(abs(imag(xr[i])) < 1e-10 && real(xr[i]) > 30, iA = i))'); G('iB = idx(elladd(Ex, pts[iA], [1, -1]))')
G('auts = nfgaloisconj(H)'); G('ap(s, z) = Mod(subst(lift(z), t, s), Hp)'); G('pm(s) = vector(4, i, idx([ap(s, pts[i][1]), ap(s, pts[i][2])]))')
G('cc = 0'); G('for(a = 1, #auts, if(abs(subst(auts[a], t, r1) - conj(r1)) < 1e-10, cc = a))')
cperm = [int(v) for v in G('pm(auts[cc])')]; iA = int(G('iA')); iB = int(G('iB'))
check('complex conjugation fixes exactly the two real halves A = P0 (x = 36.574...) and B = P0 + (1,-1), and swaps C, D: %s' % cperm,
      cperm[iA-1] == iA and cperm[iB-1] == iB and sorted(i for i in range(1, 5) if cperm[i-1] != i) == sorted(set(range(1, 5)) - {iA, iB}))
G('Gl = galoisinit(H)'); fr = [int(v) for v in G('pm(galoispermtopol(Gl, idealfrobenius(H, Gl, idealprimedec(H, 3)[1])))')]
cyc = [iA]; [cyc.append(fr[cyc[-1]-1]) for _ in range(3)]
check('Frobenius at a prime above 3 (class [3,+-2,5]) is the 4-cycle A -> C -> B -> D through the halves: %s' % cyc, len(set(cyc)) == 4 and cyc[2] == iB and fr[cyc[-1]-1] == iA)
t2 = [int(v) for v in G('vector(4, i, idx(elladd(Ex, pts[i], [1,-1])))')]
check('g^2 = translation by (1,-1) = w2 = w7 on the halves (A<->B, C<->D): %s' % t2, t2[iA-1] == iB and t2 == [fr[fr[i]-1] for i in range(4)])
w14 = [int(v) for v in G('vector(4, i, idx(elladd(Ex, [9,-33], ellneg(Ex, pts[i]))))')]
check('w14 (P -> (9,-33) - P), i.e. the flow involution f(r) = z0^2/r in the coordinate tau = r/q, fixes all four halves: %s' % w14, w14 == [1, 2, 3, 4])
print('%d/%d checks passed' % (sum(ok), len(ok)))
