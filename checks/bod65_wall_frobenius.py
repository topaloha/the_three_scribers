#!/usr/bin/env python3
"""BOD.65 — the wall unit eps = 15+4sqrt14 reads every Frobenius on the CM orbit; Pell is not the step (12-11).
Run: python3 checks/bod65_wall_frobenius.py   (about a minute)
"""
import cypari2, collections
pari = cypari2.Pari(); pari.allocatemem(2 * 10**9)
G = lambda s: pari(s)
ok = []
def check(name, cond):
    ok.append(bool(cond)); print(('PASS ' if cond else 'FAIL ') + name)
G('EP = x^4-36*x^3-18*x^2-116*x+233; Oe = x^8-30*x^4+1')
G('mode(f, p) = vecsort([poldegree(lift(g)) | g <- factormod(f, p)[,1]~])')
G('L = nfinit(polcompositum(y^2+1, y^2-14)[1])')
G('ri = nfroots(L, x^2+1)[1]; r14 = nfroots(L, x^2-14)[1]; ep = 15 + 4*r14')
G('tw(p) = my(P = idealprimedec(L, p)[1], mo = nfmodprinit(L, P), e = nfmodpr(L, ep, mo), I = nfmodpr(L, ri, mo), c = e^((p+1)/4)); for(t = 0, 3, if(c == I^t, return(t))); -1')
G('pred(p) = my(a = kronecker(-1, p), b = kronecker(-14, p)); if(a == 1 && b == 1, my(o = znorder((Mod(15, p) + 4*sqrt(Mod(14, p)))^((p-1)/4))); if(o == 1, [1,1,1,1], if(o == 2, [2,2], [4])), if(a == -1 && b == 1, my(t = tw(p)); if(t == 2, [1,1,1,1], if(t == 0, [2,2], [4])), if(a == 1, if(kronecker(2, p) == 1, [1,1,2], [2,2]), if(mode(Oe, p) == [2,2,2,2], [2,2], [1,1,2]))))')
bad = G('my(n = 0, b = 0); forprime(p = 3, 30000, if(p == 7, next); n++; if(pred(p) != mode(EP, p), b++)); [n, b]')
check('every prime 3 <= p < 30000 (p != 7): the Kummer reading of eps predicts the CM mode; [primes, failures] = %s' % bad, int(bad[1]) == 0 and int(bad[0]) > 3000)
k2 = {p: (str(G('pred(%d)' % p)), str(G('mode(EP, %d)' % p))) for p in [19, 71, 79, 113, 127, 137, 233, 41]}
check('K2 primes reproduced: %s' % k2, all(a == b for a, b in k2.values()))
plain = G('my(T = [0,0,0]); forprime(p = 3, 30000, if(p == 7 || kronecker(-1, p) != -1 || kronecker(-14, p) != 1, next); my(m = mode(EP, p), c = if(m == [1,1,1,1], 1, if(m == [2,2], 2, 3))); T[c]++); T')
check('the plain quartic symbol is blind at p = 3 mod 4: there the residue field of a prime of Q(i, sqrt14) above p is F_{p^2} and the twisted symbol eps^((p+1)/4) is needed (all three modes occur in that class: %s)' % plain,
      all(int(plain[j]) > 0 for j in range(3)))
G('beta(r) = -r*(p*r-q)*(s*r+q)/(p*s*r^2+q^2)')
check('step equation is universal: beta\'(q/p) = beta\'(-q/s) = -1 for all (p, q, s)',
      G('subst(deriv(beta(r), r), r, q/p) + 1') == 0 and G('subst(deriv(beta(r), r), r, -q/s) + 1') == 0)
f1 = str(G('factor((2*k-1)^2*(3*k-1)^2 - 16*k*(4*k-1) - 1)')); f2 = str(G('factor((2*k-1)^2 - (5*k-1))'))
check('on the ladder (k, 2k-1, 4k-1): Pell - 1 = %s and q^2 - (p+s) = %s share only k = 2' % (f1, f2),
      f1 == '[k - 2, 1; k, 1; 2*k + 1, 1; 6*k - 1, 1]' and f2 == '[k - 2, 1; 4*k - 1, 1]')
sols = G('my(v = List()); for(pp = 1, 60, for(ss = pp+1, 60, my(t = 16*pp*ss + 1, d = (ss-pp)^2); if(t % d == 0 && issquare(t/d), listput(v, [pp, sqrtint(t/d), ss])))); Vec(v)')
check('off the ladder Pell has other solutions, and (2,3,7) is the only one with q^2 = p + s (p < s <= 60): %s' % sols,
      str(sols) == '[[1, 1, 18], [2, 3, 7], [11, 5, 24], [33, 7, 58]]')
print('%d/%d checks passed' % (sum(ok), len(ok)))
