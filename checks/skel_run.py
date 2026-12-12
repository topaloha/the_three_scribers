#!/usr/bin/env python3
"""
skel_run.py -- run every script that theory/SKELETON.txt cites after '▸', once each.

A token after '▸' counts when checks/<token>.py exists; 'skel:ID' means checks/skel_core.py.
Reports, per script: PASS/FAIL (exit code 0 and no 'FAIL' in the last line), seconds,
the last line it printed, and the blocks that cite it.
Usage: python3 checks/skel_run.py [name ...]   (no names: all of them; about 10 minutes)
Note: bod40_periodic_table ends '4/5': its fifth check is the dead frozen claim X1, by design.
"""
import os, re, subprocess, sys, time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CHK = os.path.join(ROOT, 'checks')
text = open(os.path.join(ROOT, 'theory', 'SKELETON.txt'), encoding='utf-8').read()

cites, block = {}, None
for line in text.splitlines():
    m = re.match(r'\[([A-ZΩ][0-9]+[a-z]?)\]', line)
    if m:
        block = m.group(1)
    if '▸' not in line:
        continue
    tail = line.split('▸', 1)[1]
    names = ['skel_core'] if 'skel:' in tail else []
    names += [t for t in re.findall(r'[a-z][a-z0-9_]+', tail) if os.path.exists(os.path.join(CHK, t + '.py'))]
    for n in names:
        cites.setdefault(n, [])
        if block not in cites[n]:
            cites[n].append(block)

want = sys.argv[1:] or sorted(cites)
env = dict(os.environ, OMP_NUM_THREADS='1')
bad = []
for n in want:
    t0 = time.time()
    try:
        r = subprocess.run([sys.executable, os.path.join(CHK, n + '.py')], cwd=ROOT, env=env,
                           capture_output=True, text=True, timeout=1200)
        lines = [l for l in (r.stdout + r.stderr).splitlines() if l.strip() and 'stack size' not in l and 'Warning' not in l]
        last = lines[-1][:110] if lines else ''
        ok = r.returncode == 0 and 'FAIL' not in last
    except subprocess.TimeoutExpired:
        ok, last = False, 'timeout'
    if not ok:
        bad.append(n)
    print(f"{'PASS' if ok else 'FAIL'} {n:34s} {time.time() - t0:6.1f}s  {last}  [{', '.join(cites.get(n, []))}]", flush=True)
print(f"\n{len(want) - len(bad)}/{len(want)} scripts pass" + (f"; failing: {', '.join(bad)}" if bad else ''))
sys.exit(1 if bad else 0)
