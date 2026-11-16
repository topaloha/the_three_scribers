"""OBS.35 (11-17). Weight-2 CM forms of K = Q(sqrt-14) read the half angle.  Derived by hand before the run (claude/sign_law_cm_weight2_v1.md):
level 392 = 56*7, nebentypus (8/.), conductor p_7: a_3^2 = -2(3 -+ sqrt2), minimal polynomial x^4 + 12x^2 + 28   (prereg H02 of tod_pack);
level 448 = 56*8, nebentypus (56/.), conductor p_2^3: a_3^2 = -2(3 -+ sqrt7), minimal polynomial x^4 + 12x^2 + 8   (prereg H03).
Also numerically: psi(p_3) = sqrt3 e^{-i gamma/2} i^k gives a_3 = -2i sqrt3 sin(gamma/2), 2i sqrt3 cos(gamma/2).   PARI mf via cypari2."""
import math, cmath, hashlib, cypari2
frozen = "OBS.35 frozen: a_3 minpoly x^4+12x^2+28 at (392, chi_8); x^4+12x^2+8 at (448, chi_56); CM by -56"
print("FROZEN", hashlib.sha256(frozen.encode()).hexdigest()[:16], frozen, flush=True)
ok = []
def check(name, cond): ok.append(bool(cond)); print(('PASS ' if cond else 'FAIL ') + name, flush=True)
g = math.atan(math.sqrt(3.5))
for k in range(4):
    Th = math.sqrt(3)*cmath.exp(-1j*g/2)*(1j)**k; a3 = Th - 3/Th
    check('k=%d: a_3^2 = %.9f is -2(3 -+ sqrt2)' % (k, (a3*a3).real), min(abs(a3*a3 + 2*(3 - math.sqrt(2))), abs(a3*a3 + 2*(3 + math.sqrt(2)))) < 1e-12)
    ph = math.pi/4 - g/2 + k*math.pi/2; b3 = 2j*math.sqrt(3)*math.sin(ph)
    check('k=%d mirror: a_3^2 = %.9f is -2(3 -+ sqrt7)' % (k, (b3*b3).real), min(abs(b3*b3 + 2*(3 - math.sqrt(7))), abs(b3*b3 + 2*(3 + math.sqrt(7)))) < 1e-12)
pari = cypari2.Pari(); pari.allocatemem(3*10**9)
pari('chk(N, D) = { my(mf = mfinit([N,2,D],0), B = mfeigenbasis(mf), out = List()); for(i=1,#B, my(f=B[i], cm = mfisCM(f), a3 = mfcoef(f,3)); if(cm, listput(out, [cm, poldegree(mfparams(f)[4]), if(type(a3)=="t_POLMOD", minpoly(a3), a3)]))); [mfdim(mf), Vec(out)] }')
for N, D, target in ((392, 8, 'x^4 + 12*x^2 + 28'), (448, 56, 'x^4 + 12*x^2 + 8')):
    res = pari('chk(%d, %d)' % (N, D)); print('level %d, character (%d/.): new dimension %s, CM orbits [disc, degree, minpoly a_3]: %s' % (N, D, res[0], res[1]), flush=True)
    hits = [str(o[2]) for o in res[1] if int(o[0]) == -56]
    check('level %d: a CM form of K with a_3 minimal polynomial %s' % (N, target), target in hits)
print('%d/%d checks pass' % (sum(ok), len(ok))); assert all(ok)
