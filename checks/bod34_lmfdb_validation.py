"""BOD.34, external validation (11-07): the room's tone table against LMFDB's Maass forms with R < 10.
Data: checks/data/lmfdb_maass_R10.json (LMFDB Maass form API, fetched 2026-11-07). Levels 1 and 2 are complete there; levels 7 and 14
are missing, because LMFDB answered automated requests for them with a reCAPTCHA page. The script checks whatever levels the data file
lists as complete, so adding levels 7 and 14 later extends it without changes.
  For each LMFDB form of level M | 14 with R < 10, the table checks/data/maass14_tones.json must hold it as an old form (M < 14) or a
  newform (M = 14) with the same R (to 1e-6; the table keeps 7 digits), the same parity, and the right Atkin-Lehner signs:
    level 1: in all four (w2, w7) classes of its parity;  level 2: w2 = its Fricke sign, in both w7 classes;
    level 7: w7 = its Fricke sign, in both w2 classes;    level 14: Fricke sign = w2 w7.
  Conversely, every distinct r of the table that comes from a complete level must be on LMFDB's list.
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
complete = set(L['complete_levels']); worst = 0.0; fwd = True
for rec in L['records']:
    if rec['level'] not in complete: continue
    R = float(rec['R']); par = 'even' if rec['symmetry'] > 0 else 'odd'
    for w2, w7 in classes(rec):
        hit = [x for x in T if x['origin'] == origin[rec['level']] and x['parity'] == par and x['w2'] == w2 and x['w7'] == w7
               and abs(x['r'] - R) < 1e-6]
        fwd &= len(hit) == 1
        if hit: worst = max(worst, abs(hit[0]['r'] - R))
n = sum(1 for r in L['records'] if r['level'] in complete)
check(f'every LMFDB form of a complete level ({sorted(complete)}; {n} forms) is in the table with its R, parity and Atkin-Lehner signs '
      f'(max |dR| = {worst:.1e}, the table\'s rounding)', fwd and n > 0)
back = True
for lev in complete:
    ours = sorted({round(x['r'], 6) for x in T if x['origin'] == origin[lev]})
    theirs = [float(r['R']) for r in L['records'] if r['level'] == lev]
    back &= all(any(abs(r - R) < 2e-6 for R in theirs) for r in ours)
    print(f'   level {lev}: table {len(ours)} distinct r, LMFDB {len(theirs)} forms with R < 10')
check('conversely, every table tone from a complete level is on LMFDB\'s list (no spurious old forms)', back)
print('   not compared yet: levels %s (%s)' % (', '.join(sorted(L['missing_levels'])), '; '.join(sorted(set(L['missing_levels'].values())))))
print('\n%d/%d passed' % (sum(ok), len(ok)))
assert all(ok)
