import json, sys, time, math
import cypari2
from mpmath import mp, mpf, mpc, log, pi, quad, exp, sqrt, polyroots, fabs
pari = cypari2.Pari(); pari.allocatemem(2*10**9); pari.set_real_precision(45)
G = lambda s: pari(s)
mp.dps = 30
polys = json.load(open('polys.json'))
idxs = [int(a) for a in sys.argv[1].split(',')]
krange = list(range(-15, 16))
out = open('atlas_%s.jsonl' % sys.argv[1].replace(',', '_'), 'w')
def lstr(W):  # Laurent polynomial string of sum of vertices
    return '+'.join('x^(%d)*y^(%d)' % (a, b) for a, b in W)
for i in idxs:
    W = [tuple(v) for v in polys[i]['vertices']]
    xmin = min(a for a, b in W); ymin = min(b for a, b in W); ymax = max(b for a, b in W)
    Lstr = lstr(W)
    G('Lk = %s' % Lstr)
    if polys[i]['ywidth'] == 3:
        G('mk(kv) = ellfromeqn(1 + x^3 + y^3 - kv*x*y)')
    else:
        c2 = '+'.join('x^(%d)' % a for a, b in W if b == ymin + 2) or '0'
        c0 = '+'.join('x^(%d)' % a for a, b in W if b == ymin) or '0'
        c1 = '+'.join('x^(%d)' % a for a, b in W if b == ymin + 1) or '0'
        # P*y^(-ymin) = -(c2) y^2 + (kv - c1) y - c0  ->  disc = (kv - c1)^2 - 4*c2*c0
        G('mk(kv) = my(D = (kv - (%s))^2 - 4*(%s)*(%s), f, F, g); D = D*x^(2*%d); D = D/x^(2*(valuation(D, x)\\2)); F = factor(D); g = prod(j=1, #F~, F[j,1]^(F[j,2]%%2)) * pollead(D)/prod(j=1, #F~, pollead(F[j,1])^F[j,2]); ellfromeqn(y^2 - g)' % (c1, c2, c0, max(0, -xmin)*1 + 2))
    try:
        dfac = str(G('factor(ellinit(mk(kk)).disc)')) if polys[i]['ywidth'] == 3 else 'n/a'
    except Exception as e:
        dfac = 'ERR ' + str(e)[:60]
    # coefficient polynomials c_j(x) for y^j, j = 0..d after multiplying P by y^(-ymin)
    d = ymax - ymin
    cj = []
    for j in range(d + 1):
        b = j + ymin
        terms = [(a, -1) for (a, bb) in W if bb == b]
        cj.append(terms)        # list of (exponent of x, coefficient); k added to b = 0 term
    hermit = polys[i]['central_sym']
    # band: values of L on the torus (real part range if hermitian)
    def Lval(t1, t2):
        x = exp(1j*t1); y = exp(1j*t2); return sum(x**a * y**b for a, b in W)
    import random
    random.seed(1)
    samp = [Lval(2*math.pi*random.random(), 2*math.pi*random.random()) for _ in range(4000)]
    band = (float(min(v.real for v in samp)), float(max(v.real for v in samp)))
    print('== poly', i, W, 'b=%d hermit=%s band~%s disc(k)=%s' % (polys[i]['b'], hermit, band, dfac)); sys.stdout.flush()
    for k in krange:
        rec = {'poly': i, 'k': k, 'hermit': hermit, 'b': polys[i]['b']}
        try:
            G('e = mk(%d)' % k)
            if G('ellinit(e)') == G('[]') or G('ellinit(e).disc') == 0: rec['singular'] = True; out.write(json.dumps(rec) + '\n'); continue
            G('E = ellinit(ellminimalmodel(ellinit(e)))')
            N = int(G('ellglobalred(E)[1]')); rec['N'] = N
            rec['tors'] = str(G('elltors(E)[2]')); rec['fp'] = str(G('[ellap(E,p) | p <- primes([2, 50])]'))
            rec['j'] = str(G('E.j'))
            if N > 60000: out.write(json.dumps(rec) + '\n'); continue
            w = int(G('ellrootno(E)')); rec['w'] = w
            Lp = mpf(str(G('ellglobalred(E)[1]*lfun(E, 2)/(4*Pi^2)')).replace(' E', 'E'))
            # Jensen integrand
            def coeffs(th):
                x = exp(1j*th); cs = []
                for j in range(d + 1):
                    v = sum(c * x**a for a, c in cj[j])
                    if j + ymin == 0: v += k
                    cs.append(v)
                return cs
            def roots_of(cs):
                if d == 2:
                    c2, c1, c0 = cs[2], cs[1], cs[0]
                    if fabs(c2) < mpf(10)**-25: return [-c0/c1] if fabs(c1) > 0 else []
                    s = sqrt(c1*c1 - 4*c2*c0); return [(-c1 + s)/(2*c2), (-c1 - s)/(2*c2)]
                return polyroots(list(reversed(cs)), maxsteps=200, extraprec=40)
            def integrand(th):
                cs = coeffs(th); top = cs[-1]
                val = log(fabs(top)) if fabs(top) > 0 else mpf(0)
                for r in roots_of(cs):
                    ar = fabs(r)
                    if ar > 1: val += log(ar)
                return val
            # kinks
            brk = [mpf(0), 2*mp.pi]
            if hermit and d == 2:
                def hfun(th):
                    x = exp(1j*th)
                    A = sum(x**a for a, bb in W if bb == 0); B = sum(x**a for a, bb in W if bb == 1)
                    return float(((k - A.real)**2 - 4*fabs(B)**2))
                def hmp(th):
                    x = exp(1j*th)
                    A = sum(x**a for a, bb in W if bb == 0); B = sum(x**a for a, bb in W if bb == 1)
                    return (k - mp.re(A))**2 - 4*fabs(B)**2
                Mg = 2000; prevv = hfun(0.0)
                for s_ in range(1, Mg + 1):
                    t = 2*math.pi*s_/Mg; cur = hfun(t)
                    if (prevv > 0) != (cur > 0):
                        a, bnd = mpf(2*math.pi*(s_-1)/Mg), mpf(t)
                        for _ in range(110):
                            mid = (a + bnd)/2
                            if (hmp(mid) > 0) == (prevv > 0): a = mid
                            else: bnd = mid
                        brk.append((a + bnd)/2)
                    prevv = cur
            else:
                M = 600; ths = [2*mp.pi*s_/M for s_ in range(M + 1)]
                def sorted_logs(th):
                    return sorted(float(log(fabs(r))) for r in roots_of(coeffs(th)))
                prev = sorted_logs(ths[0])
                for s_ in range(1, M + 1):
                    cur = sorted_logs(ths[s_])
                    for jj in range(min(len(prev), len(cur))):
                        if (prev[jj] > 0) != (cur[jj] > 0):
                            a, bnd = ths[s_-1], ths[s_]
                            for _ in range(100):
                                mid = (a + bnd)/2
                                if (sorted(log(fabs(r)) for r in roots_of(coeffs(mid)))[jj] > 0) == (prev[jj] > 0): a = mid
                                else: bnd = mid
                            brk.append((a + bnd)/2)
                    prev = cur
            # zeros of the top coefficient on the unit circle
            tc = cj[-1]
            if len(tc) > 1:
                amin = min(a for a, c in tc); poly = [0]*(max(a for a, c in tc) - amin + 1)
                for a, c in tc: poly[a - amin] += c
                for z in polyroots(list(reversed(poly)), extraprec=60):
                    if abs(fabs(z) - 1) < mpf(10)**-20:
                        t = mp.arg(z) % (2*mp.pi); brk.append(t)
            brk = sorted(set(brk)); rec['nkinks'] = len(brk) - 2
            m = quad(integrand, brk) / (2*mp.pi)
            ratio = m / Lp
            r = G('bestappr(%s, 600)' % mp.nstr(ratio, 28))
            rq = mpf(str(r).split('/')[0]) / (mpf(str(r).split('/')[1]) if '/' in str(r) else 1)
            rec['m'] = mp.nstr(m, 25); rec['ratio'] = mp.nstr(ratio, 22)
            rec['rational'] = str(r) if fabs(ratio - rq) < mpf(10)**-20 else None
        except Exception as e:
            rec['err'] = str(e)[:120]
        out.write(json.dumps(rec) + '\n'); out.flush()
        print('  k=%3d N=%s ratio=%s rational=%s kinks=%s %s' % (k, rec.get('N'), rec.get('ratio'), rec.get('rational'), rec.get('nkinks'), rec.get('err', '')))
        sys.stdout.flush()
