#!/usr/bin/env python3
"""formulas_from_report.py: pull only the formulas out of a find_pi_ln_e report.

Usage
  python3 formulas_from_report.py pi_ln_e_report.tsv [--out formulas] [--min-count 1]

Reads the TSV that find_pi_ln_e.py wrote (score, file, line, tags, text).
From each text line it cuts the formula fragments: a stretch around '=', '≈',
'~', '→' or '∼' that holds a π / ln / log / e^ / exp / sinh-family / ζ / Γ /
√ / wall-number token. Plain prose and code lines without a relation are dropped.
Fragments are normalised (spaces, ascii pi -> π, sqrt -> √) and merged.

Writes
  formulas.txt   one unique formula per line, most frequent first:
                 count | best score | first place (file:line) | formula
  formulas.tsv   every fragment with its file and line, for looking a formula up
"""
import argparse, csv, re, sys, os

csv.field_size_limit(10**9)
TOKEN = re.compile(r'π|\bpi\b|\\pi|\bln\b|\blog|e\^|\bexp\b|sinh|cosh|tanh|coth|sech|arsinh|arcsinh|\bgd\b|ζ|Γ|√|sqrt|1\.4142|2\.4142|3\.1415|2\.7182|0\.6931|0\.8813', re.I)
REL = re.compile(r'\s(?:=|≈|≃|~|∼|→|≡)\s?|(?<=[\w\)\]])=(?=[\w\(\[√π-])')
CODEISH = re.compile(r'^\s*(?:def |import |from |return |print\(|for |if |elif |else|while |#|//|@chk|check\()')

def norm(s):
    s = s.replace('\\pi', 'π').replace('sqrt(', '√(')
    s = re.sub(r'\bpi\b', 'π', s)
    s = re.sub(r'\s+', ' ', s).strip(' ,;:.·')
    return s

CODE_EXT = ('.py', '.js', '.ts', '.c', '.cpp', '.h', '.jl', '.r', '.m', '.sage', '.gp', '.sh', '.bat', '.json', '.ipynb', '.html', '.htm', '.xml', '.yaml', '.yml')

def split_top(text):
    """split at ' · ', '; ', ', ', ': ', '. ', tabs, only outside brackets"""
    parts, buf, depth, i, n = [], [], 0, 0, len(text)
    while i < n:
        ch = text[i]
        if ch in '([{':
            depth += 1
        elif ch in ')]}' and depth:
            depth -= 1
        if depth == 0 and (ch in ';,:|\t·' or (ch == '.' and i + 1 < n and text[i + 1] == ' ' and i + 2 < n and text[i + 2].isupper())):
            nxt = text[i + 1] if i + 1 < n else ' '
            if ch in '\t|' or nxt == ' ':
                parts.append(''.join(buf)); buf = []; i += 1; continue
        buf.append(ch); i += 1
    parts.append(''.join(buf))
    return parts

def fragments(text):
    out = []
    for clause in split_top(text):
        if not REL.search(clause) or not TOKEN.search(clause):
            continue
        if len(clause) > 200:
            m = REL.search(clause)
            clause = clause[max(0, m.start() - 100): m.end() + 100]
        out.append(clause)
    return out

def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('report')
    ap.add_argument('--out', default=None, help='output prefix (default: next to the report)')
    ap.add_argument('--min-count', type=int, default=1)
    ap.add_argument('--keep-code', action='store_true', help='keep code files and lines that look like code')
    a = ap.parse_args()
    out = a.out or os.path.join(os.path.dirname(os.path.abspath(a.report)), 'formulas')
    os.makedirs(os.path.dirname(os.path.abspath(out)) or '.', exist_ok=True)

    seen = {}
    nrows = 0
    with open(a.report, encoding='utf-8', errors='replace', newline='') as f, \
         open(out + '.tsv', 'w', encoding='utf-8') as o:
        o.write('score\tfile\tline\tformula\n')
        r = csv.reader(f, delimiter='\t', quoting=csv.QUOTE_NONE)
        next(r, None)
        for row in r:
            if len(row) < 5:
                continue
            nrows += 1
            score, path, line, text = row[0], row[1], row[2], '\t'.join(row[4:])
            if not a.keep_code and (CODEISH.search(text) or path.lower().endswith(CODE_EXT)):
                continue
            for fr in fragments(text):
                k = norm(fr)
                if len(k) < 5:
                    continue
                o.write(f'{score}\t{path}\t{line}\t{k}\n')
                e = seen.get(k)
                s = int(score) if score.isdigit() else 0
                if e is None:
                    seen[k] = [1, s, f'{path}:{line}']
                else:
                    e[0] += 1; e[1] = max(e[1], s)
    rows = sorted(seen.items(), key=lambda kv: (-kv[1][0], -kv[1][1], kv[0]))
    with open(out + '.txt', 'w', encoding='utf-8') as o:
        o.write('count | best score | first place | formula\n')
        for k, (c, s, place) in rows:
            if c >= a.min_count:
                o.write(f'{c} | {s} | {place} | {k}\n')
    print(f'read {nrows} report lines, kept {len(seen)} unique formulas')
    print(f'wrote {out}.txt and {out}.tsv')

if __name__ == '__main__':
    main()
