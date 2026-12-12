#!/usr/bin/env python3
"""Census analyser (BOD.80). Reads builder lines {"N":..., "curves": [[E, cond, ok, err], ...]} on stdin and prints one JSON row
per curve: class group of D = -4N (or -N for N = 3 mod 4), root number, Atkin-Lehner signs, torsion, ord phi(0); for root number
+1 the observer kernel S (classes whose split primes see all four F_p-rational halves of phi(0)); local containment tests of
H = ring class field, K = Q(sqrt D) and the genus field in Q(E[2]), Q(E[4]) (no violation among p < 40000 with E[2] resp.
E[4] in E(F_p)); whether S meets Cl^2; and for v2(ord phi0) >= 2 the test at E[2^(k+1)] (p < 300000).
python3 checks/observer_census.py < curves.jsonl > rows.jsonl ;  python3 checks/observer_census.py augment < rows.jsonl adds the
two late fields (S meets Cl^2, genus in Q(E[4])) to rows made before they existed."""
import cypari2, sys, json, collections
pari = cypari2.Pari(); pari.allocatemem(6*10**8); G = lambda s: pari(s)
G('default(realprecision, 60)')
G('ordq(f) = my(v = Vec(f), D = v[2]^2 - 4*v[1]*v[3], e = qfbred(Qfb(1, D % 2, (D % 2 - D)/4)), g = qfbred(f), k = 1); while(g != e, g = qfbred(g*f); k++); k')
def principal(D, p):
    return int(G('kronecker(%d, %d)' % (D, p))) == 1 and bool(G('qfbred(qfbprimeform(%d, %d)) == qfbred(Qfb(1, %d, %d))' % (D, p, D % 2, (D % 2 - D)//4)))
def genus_discs(D):
    pd = [int(x) for x in G('[if(q %% 4 == 1, q, -q) | q <- factor(%d)[,1]~, q > 2]' % abs(D))]
    odd = 1
    for x in pd: odd *= x
    return pd + ([D // odd] if D % 4 == 0 else [])
def squares_meet(D, S):
    G('cg = quadclassunit(%d); gens = cg.gen; cyc = cg.cyc' % D)
    G('allc = [qfbred(Qfb(1, %d, %d))]; for(i = 1, #gens, my(newl = []); foreach(allc, c, my(g = c); for(k = 1, cyc[i] - 1, g = qfbred(g*gens[i]); newl = concat(newl, [g]))); allc = concat(allc, newl))' % (D % 2, (D % 2 - D)//4))
    G('sq = Set(apply(c -> Vec(qfbred(c^2)), allc))')
    pr = [1, D % 2, (D % 2 - D)//4]
    return any(c != pr and (bool(G('setsearch(sq, %s)' % str(c))) or bool(G('setsearch(sq, %s)' % str([c[0], -c[1], c[2]])))) for c in (json.loads(x) for x in S))
def late_fields(r, pmax=40000):
    N, D = r['N'], r['D']; G('E = ellinit(%s)' % r['E']); pd = genus_discs(D)
    if r['rootno'] == 1 and 'classes fixing all halves' in r:
        pr = str([1, D % 2, (D % 2 - D)//4]).replace(' ', '')
        r['readout class-determined'] = any(c.replace(' ', '') == pr for c in r['classes fixing all halves'])
        r['S meets Cl^2'] = squares_meet(D, r['classes fixing all halves'])
    tot = bad = 0
    for p in [int(x) for x in G('primes([3, %d])' % pmax)]:
        if N % p == 0: continue
        g = G('ellgroup(E, %d)' % p)
        if len(g) == 2 and int(g[1]) % 4 == 0:
            tot += 1; bad += any(int(G('kronecker(%d, %d)' % (d, p))) != 1 for d in pd)
    r['genus in Q(E[4]) (local)'] = (tot > 0 and bad == 0)
    if 'E[2^(k+1)] test: n, #p, H viol, K viol' in r and len(r['E[2^(k+1)] test: n, #p, H viol, K viol']) == 4:
        n = r['E[2^(k+1)] test: n, #p, H viol, K viol'][0]; bg = 0
        for p in [int(x) for x in G('primes([3, 300000])')]:
            if N % p == 0: continue
            g = G('ellgroup(E, %d)' % p)
            if len(g) == 2 and int(g[1]) % n == 0: bg += any(int(G('kronecker(%d, %d)' % (d, p))) != 1 for d in pd)
        r['E[2^(k+1)] genus viol'] = bg
    return r
def analyse(N, co, pmax=40000, rmax=4000):
    G('E = ellinit(%s)' % co)
    D = -4*N if N % 4 in (1, 2) else -N
    r = {'N': N, 'E': co, 'D': D, 'Cl': [int(c) for c in G('quadclassunit(%d).cyc' % D)], 'h': int(G('quadclassunit(%d).no' % D)),
         'rootno': int(G('ellrootno(E)')), 'eps': {int(p): -int(G('ellap(E, %s)' % p)) for p in G('factor(%d)[,1]' % N)},
         'tors': [int(c) for c in G('elltors(E)[2]')], 'disc_core': int(G('core(E.disc)'))}
    if r['rootno'] == 1:
        G('L1 = lfun(E, 1); P0 = ellztopoint(E, L1)')
        if int(G('#P0')) == 1: r['ord_phi0'] = 1; G('R0 = [0]')
        else:
            G('R0 = [bestappr(P0[1], 10^12), bestappr(P0[2], 10^12)]'); r['ord_phi0'] = int(G('ellorder(E, R0)'))
        # rational halves of phi(0) mod p for split primes, by class: kernel of the observer
        cnt = collections.defaultdict(collections.Counter)
        for p in [int(x) for x in G('primes([3, %d])' % rmax)]:
            if N % p == 0 or int(G('kronecker(%d, %d)' % (D, p))) != 1: continue
            if r['ord_phi0'] == 1:
                c = int(G('my(g = ellgroup(ellinit(E, %d))); if(#g == 2 && g[2] %% 2 == 0, 4, if(#g >= 1 && g[1] %% 2 == 0, 2, 1))' % p))
            else:
                if int(G('denominator(content(R0))')) % p == 0: continue
                c = int(G('my(c = 0, Ep = ellinit(E, %d), b = [E.b2, E.b4, E.b6, E.b8], Q0 = x^4 - b[2]*x^2 - 2*b[3]*x - b[4] - R0[1]*(4*x^3 + b[1]*x^2 + 2*b[2]*x + b[3])); Q0 = Q0*denominator(content(Q0)); foreach(polrootsmod(Q0, %d), rr, my(X = lift(rr)); foreach(polrootsmod(y^2 + (E.a1*X + E.a3)*y - (X^3 + E.a2*X^2 + E.a4*X + E.a6), %d), s, if(ellmul(Ep, [Mod(X, %d), s], 2) == [Mod(R0[1], %d), Mod(R0[2], %d)], c++))); c' % (p, p, p, p, p, p)))
            v = [int(t) for t in G('Vec(qfbred(qfbprimeform(%d, %d)))' % (D, p))]
            cnt[str([v[0], abs(v[1]), v[2]])][c] += 1
        full = [k for k, v in cnt.items() if set(v) == {4}]
        r['classes fixing all halves'] = full; r['n_classes_seen'] = len(cnt)
    e4 = bad4 = e2 = bad2 = badK4 = 0; first = None
    for p in [int(x) for x in G('primes([3, %d])' % pmax)]:
        if N % p == 0: continue
        g = G('ellgroup(E, %d)' % p)
        if len(g) == 2 and int(g[1]) % 2 == 0:
            pr = principal(D, p)
            e2 += 1; bad2 += (not pr)
            if int(g[1]) % 4 == 0:
                e4 += 1
                badK4 += (int(G('kronecker(%d, %d)' % (D, p))) != 1)
                if not pr:
                    bad4 += 1; first = first or p
    r['E2: #p, #nonprincipal'] = (e2, bad2); r['E4: #p, #nonprincipal, first'] = (e4, bad4, first)
    r['H in Q(E[4]) (local)'] = (e4 > 0 and bad4 == 0); r['H in Q(E[2]) (local)'] = (e2 > 0 and bad2 == 0); r['K in Q(E[4]) (local)'] = (e4 > 0 and badK4 == 0)
    r['C: h in {3,6} and core(Delta) = core(-N)'] = (r['h'] in (3, 6) and int(G('core(%d)' % (-N))) == r['disc_core'])
    r['G: Cl 2-elementary'] = all(c == 2 for c in r['Cl'])
    if r['rootno'] == 1 and r.get('ord_phi0', 1) % 4 == 0:
        k = (r['ord_phi0'] & -r['ord_phi0']).bit_length() - 1; n = 2**(k + 1)
        tot = bH = bK = 0
        for p in [int(x) for x in G('primes([3, 300000])')]:
            if N % p == 0: continue
            g = G('ellgroup(E, %d)' % p)
            if len(g) == 2 and int(g[1]) % n == 0:
                tot += 1; bK += (int(G('kronecker(%d, %d)' % (D, p))) != 1); bH += (not principal(D, p))
        r['E[2^(k+1)] test: n, #p, H viol, K viol'] = (n, tot, bH, bK)
    return late_fields(r, pmax)
if __name__ == '__main__' and sys.argv[1:] == ['augment']:
    for line in sys.stdin:
        if not line.startswith('{'): continue
        r = json.loads(line)
        if 'error' in r or 'genus in Q(E[4]) (local)' in r: print(json.dumps(r), flush=True); continue
        try: print(json.dumps(late_fields(r)), flush=True)
        except Exception as e: r['augment error'] = repr(e)[:200]; print(json.dumps(r), flush=True)
elif __name__ == '__main__':
    for line in sys.stdin:
        d = json.loads(line)
        for c in d.get('curves', []):
            if not c[2]: continue
            try: print(json.dumps(analyse(d['N'], c[0])), flush=True)
            except Exception as e: print(json.dumps({'N': d['N'], 'E': c[0], 'error': repr(e)[:200]}), flush=True)
