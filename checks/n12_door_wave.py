"""DEAD 11-03 (post hoc): "the complex 13-block is the CP tone heard at the phase listener" (NEXT N12, echolocation reading).
The partial value of the CP tone (weight-3 CM forms of level 56, gauge psi(p3) = varpi) over the class p3 (the Q3 listener) is
l1 = (1/4)[L(psi) - L(psi chi2) - i L(psi chi4) + i L(psi conj chi4)]. Its phase is 63.8390 deg at both critical points
(+-26.161 deg modulo the 90-deg gauge), not gamma = 61.8745 deg (+-28.126 deg). No identity.
Run: python3 checks/n12_door_wave.py   (about a minute)
"""
import cypari2
P = cypari2.Pari(); P.allocatemem(2*10**9); P('default(realprecision, 60)')
P('mf = mfinit([56, 3, -56], 0); B = mfeigenbasis(mf); L2 = lfunmf(mf, B[2]); L3 = lfunmf(mf, B[3]); sg(L) = sign(real(lfunan(L, 3)[3]));')
ok = []
for s in (1, 2):
    P(f'Gq = if (sg(L2[1]) > 0, lfun(L2[1], {s}), lfun(L2[2], {s})); Gl = if (sg(L2[1]) > 0, lfun(L2[2], {s}), lfun(L2[1], {s}));')
    P(f'Gp = if (sg(L3[1]) > 0, lfun(L3[1], {s}), lfun(L3[2], {s})); Gm = if (sg(L3[1]) > 0, lfun(L3[2], {s}), lfun(L3[1], {s}));')
    a = float(P('arg(((Gq - Gl) + I*(Gp - Gm))/4)*180/Pi')); g = float(P('atan(sqrt(7/2))*180/Pi'))
    cond = abs(a - 63.838979) < 1e-5 and min(abs((a - g) % 90), abs((a + g) % 90), 90 - abs((a - g) % 90), 90 - abs((a + g) % 90)) > 1.0
    ok.append(cond); print(('PASS ' if cond else 'FAIL ') + f's = {s}: arg l1 = {a:.6f} deg, gamma = {g:.6f} deg: no identity mod the gauge')
print('\n%d/%d passed' % (sum(ok), len(ok))); assert all(ok)
