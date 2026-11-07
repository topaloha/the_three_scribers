"""BOD.34, external validation (11-07): the room's tone table against LMFDB's Maass forms with R < 10.
Data: checks/data/lmfdb_maass_R10.json (LMFDB Maass form API, 2026-11-07). Levels 1 and 2 were fetched by script; levels 7 and 14 were
downloaded by the user in a browser, because the API answers automated requests for them with a reCAPTCHA page. Levels 1, 2 and 7 are
complete for R < 10. Level 14 is partial: the user's file breaks off after 41 records (sorted by R, up to R = 9.17099173626).
  Forward: every LMFDB form of level M | 14 in the file must be in checks/data/maass14_tones.json as an old form (M < 14) or a newform
  (M = 14) with the same R (to 1e-6; the table keeps 7 digits), the same parity, and the right Atkin-Lehner signs:
    level 1: in all four (w2, w7) classes of its parity;  level 2: w2 = its Fricke sign, in both w7 classes;
    level 7: w7 = its Fricke sign, in both w2 classes;    level 14: Fricke sign = w2 w7, in exactly one of the two classes with
    that product (LMFDB lists only the Fricke sign, so for newforms the signs are compared through the product w2 w7).
  Converse: every distinct r of the table from that level must be on LMFDB's list, up to 10 for a complete level and up to the last
  listed R for a partial one.
History: the comparison found one newform missing from the table, r = 9.1709917 (odd, w2 = -1, w7 = +1). The scans of 11-04 had found it
and then dropped it as "not reproduced"; targeted refinement reproduces it at both height pairs with the newform signature and the Hecke
relations to 1e-9, and it was reinstated on 11-07 (DEAD section 0, death by the instrument).
Run: python3 checks/bod34_lmfdb_validation.py   (instant)
"""
import json, os
here = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data')
T = json.load(open(os.path.join(here, 'maass14_tones.json')))
L = json.load(open(os.path.join(here, 'lmfdb_maass_R10.json')))
ok = []
def check(name, cond): ok.append(bool(cond)); print(('PASS ' if cond else 'FAIL ') + name)
origin = {1: 'old1', 2: 'old2', 7: 'old7', 14: 'new14'}
def classes(rec):
    f = rec['fricke']
    return {1: [(1, 1), (1, -1), (-1, 1), (-1, -1)], 2: [(f, 1), (f, -1)], 7: [(1, f), (-1, f)],
            14: [(a, b) for a in (1, -1) for b in (1, -1) if a*b == f]}[rec['level']]
complete = set(L['complete_levels']); levels = sorted({r['level'] for r in L['records']})
worst = 0.0; fwd = True
for rec in L['records']:
    R = float(rec['R']); par = 'even' if rec['symmetry'] > 0 else 'odd'
    hits = []
    for w2, w7 in classes(rec):
        hit = [x for x in T if x['origin'] == origin[rec['level']] and x['parity'] == par and x['w2'] == w2 and x['w7'] == w7
               and abs(x['r'] - R) < 1e-6]
        if rec['level'] < 14: fwd &= len(hit) == 1
        hits += hit
    if rec['level'] == 14: fwd &= len(hits) == 1
    if not hits: print(f'   MISSING in the table: level {rec["level"]}, R = {rec["R"]}, {par}, Fricke {rec["fricke"]:+d}')
    for h in hits: worst = max(worst, abs(h['r'] - R))
check(f'forward: all {len(L["records"])} LMFDB forms (levels {levels}) are in the table with their R, parity and Atkin-Lehner signs '
      f'(max |dR| = {worst:.1e}, the table\'s rounding)', fwd)
back = True
for lev in levels:
    theirs = [float(r['R']) for r in L['records'] if r['level'] == lev]
    top = 10.0 if lev in complete else max(theirs) + 1e-6
    ours = sorted({round(x['r'], 6) for x in T if x['origin'] == origin[lev] and x['r'] <= top})
    extra = [r for r in ours if not any(abs(r - R) < 2e-6 for R in theirs)]
    back &= not extra
    print(f'   level {lev} ({"complete" if lev in complete else "partial, up to R = %.5f" % (top - 1e-6)}): table {len(ours)} distinct r, '
          f'LMFDB {len(theirs)} forms' + (f'; NOT on LMFDB: {extra}' if extra else ''))
check('converse: every table tone from these levels, up to the end of each LMFDB list, is on LMFDB\'s list', back)
if L.get('missing_levels'): print('   still partial or missing: ' + '; '.join(f'level {k}: {v}' for k, v in sorted(L['missing_levels'].items())))
print('\n%d/%d passed' % (sum(ok), len(ok)))
assert all(ok)
