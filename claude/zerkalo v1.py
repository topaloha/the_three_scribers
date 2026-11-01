#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
ZERKALO v1.0 — сеть как зеркало с известной передаточной функцией.
 
Сеть с одним скрытым слоем учит таблицу операции T: X × X → X. Для групп доказано
(Morwani et al., ICLR 2024; эмпирически Chughtai–Chan–Nanda, ICML 2023), что выученные
признаки — неприводимые представления группы задачи. Значит сеть видит структуру
задачи, а не теории: какие «частоты» положили в таблицу, те и вернутся. Аппарат
использует это как известную передаточную функцию и меряет три вещи:
 
  1. сжимаемость — какая доля таблицы нужна, чтобы сеть восстановила остальное;
  2. изотипический состав выученных признаков относительно точно вычисленной
     группы симметрий задачи (линза);
  3. вакуум — минимумы функционала E[θ] на полной таблице: какие куски структуры
     занимают отдельные нейроны (нарушение симметрии нейронами).
 
Нулевые модели той же грамматики встроены: латинские квадраты того же порядка,
петли с той же факторгруппой F₂³ и другими знаками, квазиоктонионы.
 
Движки:
  variational (по умолчанию) — L-BFGS до сходимости функционала
      E[θ] = (1/N) Σ_train Σ_c (f_θ(a,b)_c − δ_{c,T(a,b)})² + λ‖θ‖²,
      f_θ(a,b)_c = Σ_i W[i,c]·(U[a,i] + V[b,i])²;
  dynamics — AdamW с распадом весов (гроккинг; гиперпараметры хрупкие).
 
Только numpy + scipy. CPU. Задания раздаются процессам по одному потоку BLAS:
для матриц такого размера это примерно вдвое быстрее многопоточного BLAS.
 
Эксперименты: trap (ловушка), calib (группы теории), octo (вакуум октонионов среди петель
своей грамматики), ladder (лестница Гурвица: сжимаемость против σ = max|AB|/(|A||B|)).
 
Запуск:
  python zerkalo.py selftest
  python zerkalo.py trap    --preset quick
  python zerkalo.py ladder  --preset std --jobs 6
  python zerkalo.py all     --preset std --jobs 8
"""
import os
import sys
 
 
def _early_threads():
    """Потоки BLAS задаются до импорта numpy. По умолчанию — 1 поток на процесс."""
    n = "1"
    for i, a in enumerate(sys.argv):
        if a == "--threads" and i + 1 < len(sys.argv):
            n = sys.argv[i + 1]
        elif a.startswith("--threads="):
            n = a.split("=", 1)[1]
    for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
              "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
        os.environ.setdefault(k, str(n))
 
 
_early_threads()
 
import json
import time
import math
import argparse
import itertools
from collections import defaultdict
import numpy as np
 
try:
    from scipy.optimize import minimize as _sp_minimize
except Exception:  # pragma: no cover
    _sp_minimize = None
 
VERSION = "zerkalo-1.0"
F32 = np.float32
 
 
# ============================================================================
# 1. ТАБЛИЦЫ ЗАДАЧ
# ============================================================================
 
class Task:
    """Таблица операции T[a, b] = c на элементах 0..n−1.
    kind: 'group' | 'loop' | 'quasigroup' | 'latin'."""
    def __init__(self, name, T, kind, meta=None):
        self.name = name
        self.T = np.asarray(T, dtype=np.int64)
        self.n = self.T.shape[0]
        self.kind = kind
        self.meta = meta or {}
 
 
def task_cyclic(n):
    a = np.arange(n)
    return Task(f"Z{n}", (a[:, None] + a[None, :]) % n, "group", {"desc": f"сложение по модулю {n}"})
 
 
def task_units_mod(p):
    """(Z/p)^×: элемент i ↔ вычет i+1."""
    r = np.arange(1, p)
    return Task(f"U{p}", (r[:, None] * r[None, :]) % p - 1, "group",
                {"desc": f"умножение по модулю {p} (группа порядка {p - 1})"})
 
 
def _closure_perms(gens):
    gens = [tuple(g) for g in gens]
    deg = len(gens[0])
    e = tuple(range(deg))
    elems, index, frontier = [e], {e: 0}, [e]
    while frontier:
        new = []
        for h in frontier:
            for g in gens:
                c = tuple(g[h[x]] for x in range(deg))
                if c not in index:
                    index[c] = len(elems); elems.append(c); new.append(c)
        frontier = new
    return elems, index
 
 
def task_perm_group(name, gens, desc=""):
    elems, index = _closure_perms(gens)
    n = len(elems)
    E = np.array(elems)
    T = np.empty((n, n), dtype=np.int64)
    for i in range(n):
        comp = E[i][E]
        for j in range(n):
            T[i, j] = index[tuple(comp[j])]
    return Task(name, T, "group", {"desc": desc})
 
 
def task_S4():
    return task_perm_group("S4", [(1, 0, 2, 3), (1, 2, 3, 0)], "S4 = B̂i(14) mod 2")
 
 
def task_PSL27():
    INF = 7
    def mob(a, b, c, d):
        out = []
        for x in range(8):
            if x == INF:
                y = INF if c % 7 == 0 else (a * pow(c, -1, 7)) % 7
            else:
                num, den = (a * x + b) % 7, (c * x + d) % 7
                y = INF if den == 0 else (num * pow(den, -1, 7)) % 7
            out.append(y)
        return tuple(out)
    return task_perm_group("PSL27", [mob(1, 1, 0, 1), mob(0, 6, 1, 0)], "PSL(2,7): линзы / коллинеации Фано")
 
 
def _closure_matrices(gens, digits=9):
    gens = [np.asarray(g, dtype=complex) for g in gens]
    d = gens[0].shape[0]
    key = lambda M: tuple(np.round(M.real, digits).ravel()) + tuple(np.round(M.imag, digits).ravel())
    e = np.eye(d, dtype=complex)
    elems, index, frontier = [e], {key(e): 0}, [e]
    while frontier:
        new = []
        for h in frontier:
            for g in gens:
                c = g @ h
                k = key(c)
                if k not in index:
                    index[k] = len(elems); elems.append(c); new.append(c)
        frontier = new
        if len(elems) > 5000:
            raise RuntimeError("группа слишком велика")
    return elems, index, key
 
 
def task_matrix_group(name, gens, desc=""):
    elems, index, key = _closure_matrices(gens)
    n = len(elems)
    T = np.empty((n, n), dtype=np.int64)
    for i in range(n):
        for j in range(n):
            T[i, j] = index[key(elems[i] @ elems[j])]
    return Task(name, T, "group", {"desc": desc})
 
 
def task_Q8():
    return task_matrix_group("Q8", [np.array([[1j, 0], [0, -1j]]), np.array([[0, 1], [-1, 0]], dtype=complex)],
                             "кватернионная группа Q8")
 
 
def task_groups16():
    a = np.arange(16)
    out = [Task("Z2^4", a[:, None] ^ a[None, :], "group", {"desc": "(Z/2)^4"}), task_cyclic(16)]
    X = np.array([[0, 1], [1, 0]], dtype=complex); Zm = np.array([[1, 0], [0, -1]], dtype=complex)
    out.append(task_matrix_group("Pauli", [X, Zm, 1j * np.eye(2)], "группа Паули"))
    w = np.exp(2j * np.pi / 8)
    R = np.array([[w, 0], [0, w.conjugate()]])
    out.append(task_matrix_group("Q16", [R, np.array([[0, 1], [-1, 0]], dtype=complex)], "обобщённая кватернионная"))
    out.append(task_matrix_group("D8", [R, np.array([[0, 1], [1, 0]], dtype=complex)], "диэдральная порядка 16"))
    qi = np.array([[1j, 0], [0, -1j]]); qj = np.array([[0, 1], [-1, 0]], dtype=complex)
    out.append(task_matrix_group("Q8xZ2", [np.kron(qi, np.eye(2)), np.kron(qj, np.eye(2)),
                                           np.kron(np.eye(2), np.diag([1, -1]))], "Q8 × Z2"))
    return out
 
 
# --- алгебры Кэли–Диксона и петли {±e_x} ------------------------------------
 
def cayley_dickson_signs(dim):
    """e_x e_y = sgn[x,y]·e_{x⊕y} в алгебре Кэли–Диксона размерности dim (1, 2, 4, 8, 16, 32)."""
    def conj(v):
        w = -v.copy(); w[0] = v[0]; return w
    def mult(a, b):
        if len(a) == 1:
            return a * b
        h = len(a) // 2
        a1, a2, b1, b2 = a[:h], a[h:], b[:h], b[h:]
        return np.concatenate([mult(a1, b1) - mult(conj(b2), a2), mult(b2, a1) + mult(a2, conj(b1))])
    sgn = np.zeros((dim, dim), dtype=np.int64)
    E = np.eye(dim)
    for x in range(dim):
        for y in range(dim):
            p = mult(E[x], E[y])
            k = int(np.argmax(np.abs(p)))
            assert k == (x ^ y) and abs(abs(p[k]) - 1) < 1e-12
            sgn[x, y] = int(round(p[k]))
    return sgn
 
 
def task_sign_loop(name, sgn, desc="", extra=None):
    """Петля {±e_x}: элемент (s, x) ↦ индекс x + D·s; (s1,x)(s2,y) = (s1⊕s2⊕[sgn<0], x⊕y)."""
    D = sgn.shape[0]
    n = 2 * D
    x = np.arange(D)
    T = np.empty((n, n), dtype=np.int64)
    neg = (sgn < 0).astype(np.int64)
    for s1 in range(2):
        for s2 in range(2):
            T[np.ix_(x + D * s1, x + D * s2)] = (x[:, None] ^ x[None, :]) + D * ((s1 ^ s2) ^ neg)
    meta = {"desc": desc, "D": D, "sgn": sgn}
    if extra:
        meta.update(extra)
    return Task(name, T, "group" if associativity_defect(T) == 0 else "loop", meta)
 
 
FANO_LINES = sorted({tuple(sorted((x, y, x ^ y))) for x in range(1, 8) for y in range(1, 8) if x != y})
 
 
def octonion_sign():
    return cayley_dickson_signs(8)
 
 
def task_octonions():
    return task_sign_loop("O16", octonion_sign(), "петля октонионов {±1, ±e1..±e7}")
 
 
def flip_lines(sgn, mask):
    """Обратить ориентацию прямых Фано из 7-битной маски; каждая прямая остаётся Q8."""
    s = sgn.copy()
    for li, L in enumerate(FANO_LINES):
        if (mask >> li) & 1:
            for x in L:
                for y in L:
                    if x != y:
                        s[x, y] = -s[x, y]
    return s
 
 
def random_sign_table(rng, D=8):
    """Та же грамматика: e_0 = 1, e_x² = −1, мнимые единицы антикоммутируют, знаки случайны."""
    s = np.ones((D, D), dtype=np.int64)
    for x in range(1, D):
        s[x, x] = -1
        for y in range(x + 1, D):
            v = 1 if rng.random() < 0.5 else -1
            s[x, y], s[y, x] = v, -v
    return s
 
 
def task_fano_steiner():
    T = np.empty((7, 7), dtype=np.int64)
    for x in range(1, 8):
        for y in range(1, 8):
            T[x - 1, y - 1] = x - 1 if x == y else (x ^ y) - 1
    return Task("Fano7", T, "quasigroup", {"desc": "квазигруппа Штейнера плоскости Фано"})
 
 
def random_latin_square(n, rng, steps=None):
    """Почти равномерный латинский квадрат (цепь Джейкобсона–Мэтьюза)."""
    M = np.zeros((n, n, n), dtype=np.int8)
    for r in range(n):
        for c in range(n):
            M[r, c, (r + c) % n] = 1
    steps = steps or 20 * n ** 3
    def move(r, c, s, r1, c1, s1):
        M[r, c, s] += 1; M[r, c1, s1] += 1; M[r1, c, s1] += 1; M[r1, c1, s] += 1
        M[r, c, s1] -= 1; M[r, c1, s] -= 1; M[r1, c, s] -= 1; M[r1, c1, s1] -= 1
        return (r1, c1, s1) if M[r1, c1, s1] < 0 else None
    improper, t = None, 0
    while t < steps or improper is not None:
        t += 1
        if improper is None:
            while True:
                r, c, s = rng.integers(0, n, 3)
                if M[r, c, s] == 0:
                    break
            r1 = int(np.nonzero(M[:, c, s] == 1)[0][0])
            c1 = int(np.nonzero(M[r, :, s] == 1)[0][0])
            s1 = int(np.nonzero(M[r, c, :] == 1)[0][0])
        else:
            r, c, s = improper
            r1 = int(rng.choice(np.nonzero(M[:, c, s] == 1)[0]))
            c1 = int(rng.choice(np.nonzero(M[r, :, s] == 1)[0]))
            s1 = int(rng.choice(np.nonzero(M[r, c, :] == 1)[0]))
        improper = move(r, c, s, r1, c1, s1)
    return np.argmax(M, axis=2).astype(np.int64)
 
 
def task_latin(n, seed):
    return Task(f"Latin{n}", random_latin_square(n, np.random.default_rng(seed)), "latin",
                {"desc": f"случайный латинский квадрат порядка {n} (нуль той же грамматики)"})
 
 
# ============================================================================
# 2. СТРУКТУРА ТАБЛИЦЫ, АВТОМОРФИЗМЫ, ЛИНЗЫ
# ============================================================================
 
def is_latin(T):
    n = T.shape[0]
    return bool(np.all(np.sort(T, 0) == np.arange(n)[:, None]) and np.all(np.sort(T, 1) == np.arange(n)[None, :]))
 
 
def identity_of(T):
    n = T.shape[0]
    for e in range(n):
        if np.all(T[e] == np.arange(n)) and np.all(T[:, e] == np.arange(n)):
            return e
    return None
 
 
def associativity_defect(T, max_n=200):
    """Доля троек с (ab)c ≠ a(bc)."""
    n = T.shape[0]
    if n <= max_n:
        return float(np.mean(T[T, :] != T[:, T]))
    rng = np.random.default_rng(0)
    a, b, c = rng.integers(0, n, (3, 200000))
    return float(np.mean(T[T[a, b], c] != T[a, T[b, c]]))
 
 
def moufang_defect(T):
    n = T.shape[0]
    x = np.arange(n)[:, None, None]; y = np.arange(n)[None, :, None]; z = np.arange(n)[None, None, :]
    return float(np.mean(T[z, T[x, T[z, y]]] != T[T[T[z, x], z], y]))
 
 
def generating_set(T):
    n = T.shape[0]
    def closure(S):
        cur = set(S)
        while True:
            A = np.array(sorted(cur))
            prods = set(T[A[:, None], A[None, :]].ravel().tolist())
            if prods <= cur:
                return cur
            cur |= prods
    gens, cur, e = [], set(), identity_of(T)
    while len(cur) < n:
        best = None
        for g in range(n):
            if g in cur or g == e:
                continue
            c = closure(gens + [g])
            if best is None or len(c) > len(best[1]):
                best = (g, c)
        gens.append(best[0]); cur = best[1]
    return gens
 
 
def _derivation(T, gens):
    n = T.shape[0]
    known = list(dict.fromkeys(gens)); seen = set(known); steps = []
    while len(seen) < n:
        progress = False
        for a in list(known):
            for b in list(known):
                c = int(T[a, b])
                if c not in seen:
                    seen.add(c); known.append(c); steps.append((c, a, b)); progress = True
        if not progress:
            raise RuntimeError("набор не порождает таблицу")
    return steps
 
 
def automorphisms(T, limit=500000):
    """Все автоморфизмы магмы с латинской таблицей (перебор образов порождающих)."""
    n = T.shape[0]
    gens = generating_set(T)
    steps = _derivation(T, gens)
    e = identity_of(T)
    inv = [(int(T[x, x]) == x, int(T[T[x, x], T[x, x]] == x)) for x in range(n)]
    cands = [[y for y in range(n) if inv[y] == inv[g] and y != e] for g in gens]
    auts = []
    for imgs in itertools.product(*cands):
        if len(set(imgs)) < len(imgs):
            continue
        phi = -np.ones(n, dtype=np.int64)
        if e is not None:
            phi[e] = e
        for g, y in zip(gens, imgs):
            phi[g] = y
        ok = True
        for c, a, b in steps:
            v = T[phi[a], phi[b]]
            if phi[c] >= 0 and phi[c] != v:
                ok = False; break
            phi[c] = v
        if ok and len(set(phi.tolist())) == n and np.all(phi[T] == T[phi[:, None], phi[None, :]]):
            auts.append(phi.copy())
            if len(auts) >= limit:
                break
    return auts
 
 
def _orbitals(n, perms):
    """Орбиты группы на X×X (union-find): метки n×n."""
    parent = np.arange(n * n)
    def find(x):
        root = x
        while parent[root] != root:
            root = parent[root]
        while parent[x] != root:
            parent[x], x = root, parent[x]
        return root
    src = (np.arange(n)[:, None] * n + np.arange(n)[None, :]).ravel()
    for g in perms:
        g = np.asarray(g)
        dst = (g[:, None] * n + g[None, :]).ravel()
        for s, d in zip(src.tolist(), dst.tolist()):
            rs, rd = find(s), find(d)
            if rs != rd:
                parent[rs] = rd
    roots = np.array([find(x) for x in range(n * n)])
    return np.unique(roots, return_inverse=True)[1].reshape(n, n)
 
 
class Lens:
    """Изотипическое разложение R^X под группой перестановок (по порождающим).
    Общий симметричный элемент коммутанта (комбинация орбитальных матриц) → собственные
    подпространства = неприводимые куски; одинаковые характеры → изотипическая компонента.
    Контроль: утечка кусков под порождающими (max_leak) должна быть ~1e-14."""
    def __init__(self, n, gens, name, sample_elems=None, seed=0, tol=1e-4):
        self.n, self.name = n, name
        gens = [np.asarray(g, dtype=np.int64) for g in gens]
        lab = _orbitals(n, gens)
        self.n_orbitals = int(lab.max() + 1)
        rng = np.random.default_rng(seed)
        M = rng.standard_normal(self.n_orbitals)[lab]
        w, Q = np.linalg.eigh(0.5 * (M + M.T))
        scale = max(1.0, float(np.max(np.abs(w))))
        cuts = np.nonzero(np.diff(w) > tol * scale)[0]
        pieces = [Q[:, b] for b in np.split(np.arange(n), cuts + 1)]
        self.max_leak = 0.0
        for P in pieces:
            for g in gens[:64]:
                Pg = P[g, :]
                self.max_leak = max(self.max_leak, float(np.linalg.norm(Pg - P @ (P.T @ Pg))))
        if sample_elems is None:
            sample_elems = []
            for _ in range(24):
                p = np.arange(n)
                for _ in range(int(rng.integers(1, 30))):
                    p = gens[int(rng.integers(0, len(gens)))][p]
                sample_elems.append(p)
        self.sample = [np.arange(n)] + [np.asarray(s) for s in sample_elems]
        chars = [np.array([np.trace(P.T @ P[s, :]) for s in self.sample]) for P in pieces]
        comps, used = [], [False] * len(pieces)
        for i in range(len(pieces)):
            if used[i]:
                continue
            grp = [i]; used[i] = True
            for j in range(i + 1, len(pieces)):
                if not used[j] and pieces[j].shape[1] == pieces[i].shape[1] and np.allclose(chars[i], chars[j], atol=1e-6):
                    grp.append(j); used[j] = True
            Qc = np.concatenate([pieces[k] for k in grp], axis=1)
            comps.append({"Q": Qc, "D": Qc.shape[1], "piece_dim": pieces[i].shape[1], "mult": len(grp), "char": chars[i]})
        comps.sort(key=lambda d: (d["piece_dim"], d["D"]))
        for k, c in enumerate(comps):
            c["label"] = f"{c['piece_dim']}" + (f"x{c['mult']}" if c["mult"] > 1 else "") + f"#{k}"
        self.components = comps
 
    def summary(self):
        return [{"label": c["label"], "D": c["D"], "piece_dim": c["piece_dim"], "mult": c["mult"]} for c in self.components]
 
 
def regular_lens(task):
    """Групповая задача: L²(G) под G×G. Компоненты = блоки матричных коэффициентов ρ
    (вещественная размерность d² или 2d² для комплексной пары)."""
    T, n = task.T, task.n
    gens = generating_set(T)
    perms = [T[g, :] for g in gens] + [T[:, g] for g in gens]
    L = Lens(n, perms, f"regular({task.name})", sample_elems=[T[g, :] for g in range(n)] if n <= 256 else None)
    abelian = bool(np.all(T == T.T))
    for ci, c in enumerate(L.components):
        D = c["D"]; d = int(round(math.sqrt(D)))
        if d * d == D:
            c["irrep_dim"], c["type"], c["chi"] = d, "R/H", c["char"] / d
        else:
            d = int(round(math.sqrt(D / 2)))
            c["irrep_dim"], c["type"], c["chi"] = d, "C", c["char"] / (2 * d)
        c["label"] = f"ρ{c['irrep_dim']}{'c' if c['type'] == 'C' else ''}#{ci}"
        if abelian and n <= 256:
            th = np.arccos(np.clip(c["chi"], -1, 1))
            for k in range(1, n + 1):
                if np.allclose(np.cos(k * th), 1, atol=1e-6):
                    c["order"] = k; break
            c["label"] = f"ord{c.get('order', '?')}{'±' if c['type'] == 'C' else ''}"
    return L
 
 
def aut_lens(task, auts=None, seed=0):
    auts = auts if auts is not None else automorphisms(task.T)
    rng = np.random.default_rng(seed)
    gens = auts if len(auts) <= 4096 else [auts[i] for i in rng.choice(len(auts), 256, replace=False)]
    sample = [auts[i] for i in rng.choice(len(auts), size=min(len(auts), 200), replace=False)]
    L = Lens(task.n, gens, f"Aut({task.name})", sample_elems=sample)
    L.aut_order = len(auts)
    return L
 
 
# ============================================================================
# 3. ДВИЖКИ
# ============================================================================
 
def make_splits(n, K, alpha, rng):
    N = n * n
    Ntr = max(1, int(round(alpha * N)))
    tr = np.empty((K, Ntr), dtype=np.int64); te = np.empty((K, N - Ntr), dtype=np.int64)
    for k in range(K):
        p = rng.permutation(N)
        tr[k] = np.sort(p[:Ntr]); te[k] = np.sort(p[Ntr:])
    return tr, te
 
 
def _accuracy(task, U, V, W, idx, act="quad", chunk=16384):
    K = U.shape[0]
    if idx.shape[1] == 0:
        return np.ones(K)
    n = task.n
    kk = np.arange(K)[:, None]
    correct = np.zeros(K)
    for s in range(0, idx.shape[1], chunk):
        sl = idx[:, s:s + chunk]
        a, b = sl // n, sl % n
        S = U[kk, a] + V[kk, b]
        H = S * S if act == "quad" else np.maximum(S, 0)
        correct += np.sum(np.argmax(np.matmul(H, W), axis=2) == task.T[a, b], axis=1)
    return correct / idx.shape[1]
 
 
def fit_variational(task, K=8, m=64, alpha=0.5, lam=1e-3, maxiter=3000, act="quad", seed=0,
                    init_scale=0.5, splits=None):
    """Для каждого сида — минимум E[θ] методом L-BFGS (float64). U (K,n,m), V (K,n,m), W (K,m,n)."""
    if _sp_minimize is None:
        raise RuntimeError("нужен scipy: pip install scipy")
    T, n = task.T, task.n
    rng = np.random.default_rng(seed)
    tr, te = splits if splits is not None else make_splits(n, K, alpha, rng)
    sz = n * m
    Us, Vs, Ws, info = [], [], [], []
    t0 = time.time()
    for k in range(K):
        a, b = tr[k] // n, tr[k] % n
        N = len(a)
        Y = np.zeros((N, n)); Y[np.arange(N), T[a, b]] = 1.0
        Oa = np.zeros((N, n)); Oa[np.arange(N), a] = 1.0
        Ob = np.zeros((N, n)); Ob[np.arange(N), b] = 1.0
        def fg(th):
            U = th[:sz].reshape(n, m); V = th[sz:2 * sz].reshape(n, m); W = th[2 * sz:].reshape(m, n)
            S = U[a] + V[b]
            H = S * S if act == "quad" else np.maximum(S, 0)
            R = H @ W - Y
            G = (2.0 / N) * R
            dH = G @ W.T
            dS = dH * (2 * S) if act == "quad" else dH * (S > 0)
            g = np.concatenate([(Oa.T @ dS).ravel(), (Ob.T @ dS).ravel(), (H.T @ G).ravel()]) + 2 * lam * th
            return float(np.sum(R * R) / N + lam * np.dot(th, th)), g
        th0 = np.concatenate([rng.standard_normal(sz) * init_scale, rng.standard_normal(sz) * init_scale,
                              rng.standard_normal(sz) * init_scale / math.sqrt(m)])
        r = _sp_minimize(fg, th0, jac=True, method="L-BFGS-B",
                         options={"maxiter": maxiter, "gtol": 1e-9, "ftol": 1e-15, "maxcor": 30})
        Us.append(r.x[:sz].reshape(n, m)); Vs.append(r.x[sz:2 * sz].reshape(n, m)); Ws.append(r.x[2 * sz:].reshape(m, n))
        info.append({"E": float(r.fun), "nit": int(r.nit)})
    U, V, W = np.stack(Us), np.stack(Vs), np.stack(Ws)
    return {"U": U, "V": V, "W": W, "final_test": _accuracy(task, U, V, W, te, act),
            "final_train": _accuracy(task, U, V, W, tr, act), "info": info,
            "seconds": time.time() - t0, "K": K, "m": m, "alpha": alpha, "lam": lam, "act": act}
 
 
def train_dynamics(task, K=8, m=96, alpha=0.5, steps=12000, lr=1e-2, wd=3.0, act="quad", seed=0,
                   eval_every=250, init_scale=1.0, beta1=0.9, beta2=0.98, loss="mse"):
    """AdamW, полный батч, K сетей одним тензором (float32) — для изучения гроккинга.
    Окно гиперпараметров узкое: wd=3, lr=1e-2, m=96 грокнули Z14 и Z16; при wd=4 или m=192
    те же задачи схлопываются в тривиальный ответ. Для измерений используйте fit_variational."""
    T, n = task.T, task.n
    rng = np.random.default_rng(seed)
    tr, te = make_splits(n, K, alpha, rng)
    Ntr = tr.shape[1]
    a_tr, b_tr = tr // n, tr % n
    y_tr = T[a_tr, b_tr]
    kk = np.arange(K)[:, None]
    U = (rng.standard_normal((K, n, m)) * init_scale).astype(F32)
    V = (rng.standard_normal((K, n, m)) * init_scale).astype(F32)
    W = (rng.standard_normal((K, m, n)) * (init_scale / m)).astype(F32)
    params = [U, V, W]; mom = [np.zeros_like(p) for p in params]; vel = [np.zeros_like(p) for p in params]
    rows = np.arange(Ntr)[None, :]
    Oa = np.zeros((K, Ntr, n), F32); Oa[kk, rows, a_tr] = 1
    Ob = np.zeros((K, Ntr, n), F32); Ob[kk, rows, b_tr] = 1
    Y = np.zeros((K, Ntr, n), F32); Y[kk, rows, y_tr] = 1
    hist = {"step": [], "train": [], "test": []}
    grok = np.full(K, -1)
    t0 = time.time()
    for t in range(1, steps + 1):
        S = U[kk, a_tr] + V[kk, b_tr]
        H = S * S if act == "quad" else np.maximum(S, 0)
        Z = np.matmul(H, W)
        if loss == "ce":
            Zs = np.maximum(Z - Z.max(axis=2, keepdims=True), -60.0)
            P = np.exp(Zs); P /= P.sum(axis=2, keepdims=True)
            G = (P - Y) / Ntr
        else:
            G = (2.0 / (Ntr * n)) * (Z - Y)
        dW = np.matmul(H.transpose(0, 2, 1), G)
        dS = np.matmul(G, W.transpose(0, 2, 1))
        dS = dS * (2 * S) if act == "quad" else dS * (S > 0)
        grads = [np.matmul(Oa.transpose(0, 2, 1), dS), np.matmul(Ob.transpose(0, 2, 1), dS), dW]
        bc1, bc2 = 1 - beta1 ** t, 1 - beta2 ** t
        for p, g, m1, v1 in zip(params, grads, mom, vel):
            m1 *= beta1; m1 += (1 - beta1) * g
            v1 *= beta2; v1 += (1 - beta2) * (g * g)
            p -= lr * ((m1 / bc1) / (np.sqrt(v1 / bc2) + 1e-8) + wd * p)
        if t % 25 == 0:   # денормалы float32 тормозят CPU в десятки раз
            for arr in params + mom:
                np.putmask(arr, np.abs(arr) < 1e-25, 0.0)
            for arr in vel:
                np.putmask(arr, arr < 1e-30, 0.0)
        if t % eval_every == 0 or t == steps:
            tra = np.mean(np.argmax(Z, axis=2) == y_tr, axis=1)
            tea = _accuracy(task, U, V, W, te, act)
            hist["step"].append(t); hist["train"].append(tra.tolist()); hist["test"].append(tea.tolist())
            grok[(grok < 0) & (tea >= 0.999)] = t
            if np.all(grok >= 0) and t >= 4 * eval_every:
                break
    return {"U": U, "V": V, "W": W, "final_test": _accuracy(task, U, V, W, te, act),
            "final_train": _accuracy(task, U, V, W, tr, act), "hist": hist, "grok_step": grok,
            "seconds": time.time() - t0, "K": K, "m": m, "alpha": alpha, "act": act}
 
 
# ============================================================================
# 4. ЗОНДЫ
# ============================================================================
 
def neuron_weights(res):
    """Вклад нейрона ‖u_i‖·‖v_i‖·‖w_i‖ (масштаб члена u·v·w квадратичной сети)."""
    return np.linalg.norm(res["U"], axis=1) * np.linalg.norm(res["V"], axis=1) * np.linalg.norm(res["W"], axis=2)
 
 
def isotypic_profile(res, lens, which="U"):
    """Доли энергии признаков слоя по компонентам линзы, взвешенные вкладом нейронов."""
    F = (res[which] if which != "W" else res["W"].transpose(0, 2, 1)).astype(np.float64)
    E = np.stack([np.sum(np.einsum("nd,knm->kdm", c["Q"], F) ** 2, axis=1) for c in lens.components], axis=1)
    tot = E.sum(axis=1) + 1e-30
    w = neuron_weights(res)
    layer = (E * w[:, None, :]).sum(axis=2) / (tot * w).sum(axis=1)[:, None]
    imp = w >= 0.1 * w.max(axis=1, keepdims=True)
    return {"layer_frac": layer, "purity_important": (E.max(axis=1) / tot)[imp]}
 
 
def _odd_even(f, D):
    f = np.asarray(f, dtype=np.float64)
    return 0.5 * (f[:D] - f[D:]), 0.5 * (f[:D] + f[D:])
 
 
def _characters(D):
    return np.array([[(-1) ** bin(v & x).count("1") for x in range(D)] for v in range(D)], dtype=np.float64)
 
 
def sign_loop_product(sgn, A, B):
    """(AB)_z = Σ_{x⊕y=z} sgn[x,y]·A_x·B_y — произведение в скрученной групповой алгебре."""
    D = sgn.shape[0]
    x = np.arange(D)
    out = np.zeros(D)
    np.add.at(out, (x[:, None] ^ x[None, :]).ravel(), (sgn * np.outer(A, B)).ravel())
    return out
 
 
def spectral_norm_sign(sgn, starts=48, iters=300, seed=0):
    """σ = max |A·B| при |A| = |B| = 1 (спектральная норма тензора структуры).
    σ = 1 ⟺ алгебра нормирована (|AB| = |A||B|) ⟺ R, C, H, O (Гурвиц). Попеременный степенной метод."""
    D = sgn.shape[0]
    x = np.arange(D)
    idx = x[:, None] ^ x[None, :]
    def Lmat(A):            # B ↦ A·B
        M = np.zeros((D, D))
        np.add.at(M, (idx.ravel(), np.tile(x, D)), (sgn * A[:, None]).ravel())
        return M
    def Rmat(B):            # A ↦ A·B
        M = np.zeros((D, D))
        np.add.at(M, (idx.ravel(), np.repeat(x, D)), (sgn * B[None, :]).ravel())
        return M
    rng = np.random.default_rng(seed)
    best = 0.0
    for _ in range(starts):
        A = rng.standard_normal(D); A /= np.linalg.norm(A)
        B = rng.standard_normal(D); B /= np.linalg.norm(B)
        for _ in range(iters):
            u, s, vt = np.linalg.svd(Rmat(B)); A = vt[0]
            u, s, vt = np.linalg.svd(Lmat(A)); B = vt[0]
        best = max(best, float(np.linalg.norm(sign_loop_product(sgn, A, B))))
    return best
 
 
def maximizer_dimension(sgn, starts=24, iters=300, seed=0, tol=1e-6):
    """Локальная размерность множества M = {(A,B) ∈ S×S : |AB| = σ}: число нулевых собственных
    значений римановой гессианы f(A,B) = |AB|² на касательном пространстве (размерность 2D−2).
    Для нормированных алгебр M = S×S (полное вырождение); для групповой алгебры — точки.
    Возвращает (σ, dim M, 2D−2, сингулярные числа L_A в максимуме)."""
    D = sgn.shape[0]
    t = np.zeros((D, D, D))
    for x in range(D):
        t[x, np.arange(D), x ^ np.arange(D)] = sgn[x]
    rng = np.random.default_rng(seed)
    best = None
    for _ in range(starts):
        A = rng.standard_normal(D); A /= np.linalg.norm(A)
        B = rng.standard_normal(D); B /= np.linalg.norm(B)
        for _ in range(iters):
            A = np.linalg.svd(np.einsum('xyz,y->zx', t, B))[2][0]
            B = np.linalg.svd(np.einsum('xyz,x->zy', t, A))[2][0]
        f = float(np.sum(np.einsum('xyz,x,y->z', t, A, B) ** 2))
        if best is None or f > best[0] + 1e-9:
            best = (f, A, B)
    f, A, B = best
    R = np.einsum('xyz,y->zx', t, B); L = np.einsum('xyz,x->zy', t, A)
    M = np.einsum('xyz,z->xy', t, L @ B)
    H = np.zeros((2 * D, 2 * D))
    H[:D, :D] = 2 * R.T @ R; H[D:, D:] = 2 * L.T @ L
    H[:D, D:] = 2 * (R.T @ L + M); H[D:, :D] = H[:D, D:].T
    H -= 2 * f * np.eye(2 * D)
    P = np.zeros((2 * D, 2 * D)); P[:D, :D] = np.eye(D) - np.outer(A, A); P[D:, D:] = np.eye(D) - np.outer(B, B)
    Q = np.linalg.eigh(P)[1][:, 2:]
    ev = np.linalg.eigvalsh(Q.T @ H @ Q)
    dim = int(np.sum(np.abs(ev) < tol * max(1.0, float(np.max(np.abs(ev))))))
    return math.sqrt(f), dim, 2 * D - 2, np.linalg.svd(L, compute_uv=False)
 
 
def derivations_and_orbit(sgn, A=None, B=None, iters=400, seed=4):
    """Алгебра дифференцирований Der (решение D(xy) = D(x)y + xD(y)) и ранг касательных векторов
    её орбиты в точке максимума (A, B) функции |AB|. Для D ≥ 16 ранг = dim M означает: M локально — одна
    орбита группы автоморфизмов."""
    Dn = sgn.shape[0]
    t = np.zeros((Dn, Dn, Dn))
    for x in range(Dn):
        t[x, np.arange(Dn), x ^ np.arange(Dn)] = sgn[x]
    G = np.zeros((Dn * Dn, Dn * Dn))
    for x in range(Dn):
        for y in range(Dn):
            M = np.zeros((Dn, Dn * Dn))
            p = t[x, y]
            for j in np.nonzero(p)[0]:
                M[np.arange(Dn), np.arange(Dn) * Dn + j] += p[j]
            for i in range(Dn):
                M[:, i * Dn + x] -= t[i, y]
                M[:, i * Dn + y] -= t[x, i]
            G += M.T @ M
    w, V = np.linalg.eigh(G)
    der = [V[:, i].reshape(Dn, Dn) for i in range(int(np.sum(w < 1e-8 * w[-1])))]
    if A is None:
        rng = np.random.default_rng(seed)
        A = rng.standard_normal(Dn); A /= np.linalg.norm(A); B = rng.standard_normal(Dn); B /= np.linalg.norm(B)
        for _ in range(iters):
            A = np.linalg.svd(np.einsum('xyz,y->zx', t, B))[2][0]
            B = np.linalg.svd(np.einsum('xyz,x->zy', t, A))[2][0]
    if not der:
        return 0, 0
    Vt = np.array([np.concatenate([Dm @ A, Dm @ B]) for Dm in der])
    sv = np.linalg.svd(Vt, compute_uv=False)
    return len(der), int(np.sum(sv > 1e-8 * sv[0]))
 
 
def sign_family(D, n_random, seed=0):
    """Семейство грамматики «e_0 = 1, e_x² = −1, мнимые единицы антикоммутируют» размерности D:
    Кэли–Диксон, (для D=8) квазиоктонионы, случайные знаки; эталон — групповая алгебра F₂^k (все знаки +)."""
    names = {2: "C", 4: "H", 8: "O", 16: "S", 32: "T"}
    fam = [("CD%d%s" % (D, names.get(D, "")), cayley_dickson_signs(D), "Кэли–Диксон")]
    if D == 4:
        s = cayley_dickson_signs(4).copy()
        s[1, 2], s[2, 1] = -s[1, 2], -s[2, 1]          # одна пара с обратным знаком: петля, не Q8
        fam.append(("NA4", s, "та же грамматика, неассоциативная петля порядка 8"))
    if D == 8:
        fam.append(("QO1", flip_lines(cayley_dickson_signs(8), 1), "квазиоктонионы"))
    rng = np.random.default_rng(5000 + D + seed)
    for r in range(n_random):
        fam.append(("RS%d_%d" % (D, r), random_sign_table(rng, D), "случайные знаки"))
    fam.append(("GA%d" % D, np.ones((D, D), dtype=np.int64), "групповая алгебра F₂^k (эталон сжимаемости)"))
    return fam
 
 
def sign_loop_anatomy(res, sgn, top_frac=0.1, rng_seed=0):
    """Анатомия вакуума петли {±e_x} с факторгруппой F₂^k (D = 2^k).
    Нечётная часть признака f — вектор A ∈ R^D алгебры; чётная — функция класса x.
    Нечётный нейрон: |cos(C, A·B)| и ρ = |A·B|/(|A||B|). Чётный: чистота характера F₂^k."""
    D = sgn.shape[0]
    X = _characters(D)
    w = neuron_weights(res)
    out = {"odd": 0, "even": 0, "mixed": 0, "cos": [], "rho": [], "char_purity": [], "char_count_per_seed": [],
           "odd_count_per_seed": [], "line_frac": [], "pr": [], "char_contrast": []}
    for k in range(res["K"]):
        imp = np.nonzero(w[k] >= top_frac * w[k].max())[0]
        nchar = nodd = 0
        for i in imp:
            Au, Eu = _odd_even(res["U"][k][:, i], D)
            Bv, Ev = _odd_even(res["V"][k][:, i], D)
            Cw, Ew = _odd_even(res["W"][k][i, :], D)
            so = Au @ Au + Bv @ Bv + Cw @ Cw
            oddf = so / (so + Eu @ Eu + Ev @ Ev + Ew @ Ew + 1e-30)
            if oddf > 0.9:
                out["odd"] += 1; nodd += 1
                AB = sign_loop_product(sgn, Au, Bv)
                na, nb, nc, nab = (np.linalg.norm(v) for v in (Au, Bv, Cw, AB))
                out["cos"].append(float(abs(AB @ Cw) / (nab * nc + 1e-30)))
                out["rho"].append(float(nab / (na * nb + 1e-30)))
                q = Au ** 2 / (Au @ Au + 1e-30)
                out["pr"].append(float(1.0 / np.sum(q ** 2)))
                out["char_contrast"].append(float(np.max(np.abs(X[1:] @ q))))
                if D == 8:
                    qq = Au[1:] ** 2 / (Au[1:] @ Au[1:] + 1e-30)
                    out["line_frac"].append(float(max(sum(qq[p - 1] for p in L) for L in FANO_LINES)))
            elif oddf < 0.1:
                out["even"] += 1
                c = X @ Eu / D
                pur = float(np.max(c[1:] ** 2) / (np.sum(c ** 2) + 1e-30))
                out["char_purity"].append(pur)
                nchar += pur > 0.8
            else:
                out["mixed"] += 1
        out["char_count_per_seed"].append(int(nchar)); out["odd_count_per_seed"].append(int(nodd))
    rng = np.random.default_rng(rng_seed)
    G = rng.standard_normal((20000, D))
    base = {}
    if D == 8:
        g7 = G[:5000, 1:] ** 2; g7 /= g7.sum(1, keepdims=True)
        base["line_frac"] = float(np.median([max(sum(r[p - 1] for p in L) for L in FANO_LINES) for r in g7]))
    q = G ** 2 / np.sum(G ** 2, axis=1, keepdims=True)
    base["pr"] = float(np.median(1.0 / np.sum(q ** 2, axis=1)))
    base["char_contrast"] = float(np.median(np.max(np.abs(q @ X[1:].T), axis=1)))
    B2 = rng.standard_normal((500, D))
    base["rho"] = float(np.median([np.linalg.norm(sign_loop_product(sgn, G[i], B2[i])) /
                                   (np.linalg.norm(G[i]) * np.linalg.norm(B2[i])) for i in range(500)]))
    base["rho_max_sample"] = float(np.max([np.linalg.norm(sign_loop_product(sgn, G[i], B2[i])) /
                                           (np.linalg.norm(G[i]) * np.linalg.norm(B2[i])) for i in range(500)]))
    out["baseline"] = base
    return out
 
 
def summarize_anatomy(an):
    def med(x):
        return float(np.median(x)) if len(x) else float("nan")
    def q(x, p):
        return float(np.percentile(x, p)) if len(x) else float("nan")
    return {"odd": an["odd"], "even": an["even"], "mixed": an["mixed"],
            "char_neurons_per_seed": an["char_count_per_seed"], "odd_neurons_per_seed": an["odd_count_per_seed"],
            "cos_median": med(an["cos"]), "cos_p10": q(an["cos"], 10),
            "rho_median": med(an["rho"]), "rho_p10": q(an["rho"], 10), "rho_p90": q(an["rho"], 90),
            "char_purity_median": med(an["char_purity"]), "pr_median": med(an["pr"]),
            "char_contrast_median": med(an["char_contrast"]), "line_frac_median": med(an["line_frac"]),
            "baseline": an["baseline"]}
 
 
# ============================================================================
# 5. ЭКСПЕРИМЕНТЫ (задания для пула процессов)
# ============================================================================
 
PRESETS = {
    "quick": {"K": 3, "m": 48, "maxiter": 1500, "alphas": [0.5, 0.8], "nulls": 1, "big": False, "lam": 1e-3},
    "std":   {"K": 6, "m": 64, "maxiter": 3000, "alphas": [0.4, 0.5, 0.6, 0.7, 0.8], "nulls": 4, "big": False, "lam": 1e-3},
    "full":  {"K": 12, "m": 96, "maxiter": 5000, "alphas": [0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9], "nulls": 8, "big": True,
              "lam": 1e-3},
}
 
 
def build_task(spec):
    kind = spec["kind"]
    if kind == "cyclic":
        return task_cyclic(spec["n"])
    if kind == "units":
        return task_units_mod(spec["p"])
    if kind == "latin":
        return task_latin(spec["n"], spec["seed"])
    if kind == "S4":
        return task_S4()
    if kind == "Q8":
        return task_Q8()
    if kind == "PSL27":
        return task_PSL27()
    if kind == "group16":
        return [t for t in task_groups16() if t.name == spec["name"]][0]
    if kind == "octonions":
        return task_octonions()
    if kind == "quasioct":
        return task_sign_loop(f"QO{spec['mask']}", flip_lines(octonion_sign(), spec["mask"]),
                              "квазиоктонионы: одна прямая Фано обращена", {"mask": spec["mask"]})
    if kind == "randsign":
        return task_sign_loop(f"RS{spec['seed']}", random_sign_table(np.random.default_rng(1000 + spec["seed"])),
                              "случайные знаки той же грамматики")
    if kind == "family":
        for nm, s, desc in sign_family(spec["D"], spec.get("n_random", 4), spec.get("fseed", 0)):
            if nm == spec["name"]:
                return task_sign_loop(nm, s, desc)
        raise ValueError(spec)
    if kind == "cd":
        names = {2: "C", 4: "H", 8: "O", 16: "S", 32: "T"}
        return task_sign_loop(f"CD{spec['dim']}{names.get(spec['dim'], '')}", cayley_dickson_signs(spec["dim"]),
                              f"петля Кэли–Диксона размерности {spec['dim']}")
    raise ValueError(kind)
 
 
def run_job(job):
    """Выполняется в рабочем процессе; возвращает только компактные числа."""
    t0 = time.time()
    task = build_task(job["task"])
    res = fit_variational(task, K=job["K"], m=job["m"], alpha=job["alpha"], lam=job["lam"],
                          maxiter=job["maxiter"], seed=job["seed"])
    out = {"exp": job["exp"], "task": task.name, "D": task.meta.get("D"), "alpha": job["alpha"], "lam": job["lam"], "m": job["m"],
           "test": res["final_test"].tolist(), "train": res["final_train"].tolist(),
           "E": [d["E"] for d in res["info"]], "nit": [d["nit"] for d in res["info"]]}
    probes = job.get("probes", [])
    if "regular" in probes and task.kind == "group":
        lens = regular_lens(task)
        prof = isotypic_profile(res, lens, "U")
        out["lens"] = [{"label": c["label"], "D": c["D"], "order": c.get("order")} for c in lens.components]
        out["layer_frac"] = prof["layer_frac"].tolist()
        out["purity_important_median"] = float(np.median(prof["purity_important"]))
        out["lens_leak"] = lens.max_leak
    if "aut" in probes:
        auts = automorphisms(task.T)
        lens = aut_lens(task, auts)
        out["aut_order"] = len(auts)
        out["lens"] = lens.summary()
        out["layer_frac"] = {w: isotypic_profile(res, lens, w)["layer_frac"].tolist() for w in "UVW"}
        out["lens_leak"] = lens.max_leak
    if "anatomy" in probes:
        out["anatomy"] = summarize_anatomy(sign_loop_anatomy(res, task.meta["sgn"]))
    if "spec" in probes:
        sig, dimM, amb, _ = maximizer_dimension(task.meta["sgn"])
        out["sigma"], out["dimM"], out["ambient"] = sig, dimM, amb
        out["assoc"] = associativity_defect(task.T)
    out["seconds"] = round(time.time() - t0, 1)
    return out
 
 
def _job(exp, spec, alpha, P, seed, probes=(), m=None):
    return {"exp": exp, "task": spec, "alpha": alpha, "lam": P["lam"], "K": P["K"], "m": m or P["m"],
            "maxiter": P["maxiter"], "seed": seed, "probes": list(probes)}
 
 
def jobs_trap(P):
    J = []
    for spec in ({"kind": "cyclic", "n": 14}, {"kind": "units", "p": 43}):
        for a in (1.0, 0.5):
            J.append(_job("trap", spec, a, P, 1, ["regular"], m=max(P["m"], 64)))
    J.append(_job("trap", {"kind": "latin", "n": 42, "seed": 5}, 0.5, P, 2, [], m=max(P["m"], 64)))
    return J
 
 
def jobs_calib(P):
    J = []
    for spec in [{"kind": "Q8"}, {"kind": "S4"}] + ([{"kind": "PSL27"}] if P["big"] else []):
        for a in (1.0, 0.5):
            J.append(_job("calib", spec, a, P, 3, ["regular"], m=P["m"] if spec["kind"] != "PSL27" else 2 * P["m"]))
    return J
 
 
def octo_specs(P):
    return ([{"kind": "octonions"}, {"kind": "quasioct", "mask": 1}] +
            [{"kind": "randsign", "seed": s} for s in range(P["nulls"])])
 
 
def jobs_octo(P):
    J = [_job("octo_vac", spec, 1.0, P, 5, ["aut", "anatomy"]) for spec in octo_specs(P)]
    gspecs = [{"kind": "group16", "name": nm} for nm in ("Z2^4", "Z16", "Pauli", "Q16", "D8", "Q8xZ2")]
    for spec in octo_specs(P) + gspecs:
        for a in P["alphas"]:
            J.append(_job("octo_gen", spec, a, P, 21))
    return J
 
 
def jobs_ladder(P):
    """Лестница Гурвица: в каждой размерности D семейство одной грамматики; меряем
    σ (спектральная норма), энергию вакуума E* (α = 1) и сжимаемость (α = 0.6, 0.8)."""
    J = []
    for D, nr in ((2, 0), (4, 0), (8, P["nulls"]), (16, P["nulls"])) + (((32, 2),) if P["big"] else ()):
        m = max(P["m"], 8 * D)          # D = 16 требует ширины ≥ 128, иначе упор в ёмкость
        for nm, s, desc in sign_family(D, nr):
            spec = {"kind": "family", "D": D, "name": nm, "n_random": nr}
            group = [_job("ladder_vac", spec, 1.0, P, 41, ["spec", "anatomy"], m=m)]
            group += [_job("ladder_gen", spec, a, P, 42, m=m) for a in (0.6, 0.8)]
            if D >= 32:                       # таблица 64×64, ширина 256: ограничиваем число сидов
                for j in group:               # при λ = 1e-3 сеть на D = 32 схлопывается (E* ≈ 0.93, train ≈ 0.5)
                    j["K"] = min(j["K"], 4)
                    j["lam"] = min(j["lam"], 1e-4)
                    j["maxiter"] = max(j["maxiter"], 4000)
            J += group
    return J
 
 
# ============================================================================
# 6. ОТЧЁТЫ
# ============================================================================
 
def _mean(x):
    return float(np.mean(x))
 
 
def _factor_set(n):
    s, d = set(), 2
    while d * d <= n:
        while n % d == 0:
            s.add(d); n //= d
        d += 1
    if n > 1:
        s.add(n)
    return s
 
 
def report_trap(R):
    L = ["=== TRAP: сеть возвращает частоты, положенные в задачу ===", ""]
    for r in R:
        if r["task"].startswith("Latin"):
            L.append(f"[{r['task']}] нуль той же грамматики, α={r['alpha']}: тест {_mean(r['test']):.3f} "
                     f"(случай 1/42 = {1/42:.3f}), обучение {_mean(r['train']):.3f}")
            continue
        lf = np.array(r["layer_frac"])
        by_order = defaultdict(float)
        for j, c in enumerate(r["lens"]):
            by_order[c["order"]] += float(lf[:, j].mean())
        L.append(f"[{r['task']}] α={r['alpha']}: тест {_mean(r['test']):.3f}, обучение {_mean(r['train']):.3f}; "
                 f"утечка линзы {r['lens_leak']:.1e}")
        L.append("   энергия признаков по порядку характера: " +
                 ", ".join(f"{o}: {v:.3f}" for o, v in sorted(by_order.items(), key=lambda z: (z[0] is None, z[0]))))
    primes = [p for p in range(5, 400) if all(p % q for q in range(2, int(p ** 0.5) + 1))]
    smooth = [p for p in primes if _factor_set(p - 1) <= {2, 3, 5, 7, 13}]
    has7 = [p for p in primes if (p - 1) % 7 == 0]
    L.append("")
    L.append("Теорема-зеркало для умножения по модулю p: порядки выученных характеров — делители p − 1.")
    L.append(f"   из {len(primes)} простых p < 400 у {len(smooth)} ({len(smooth)/len(primes):.0%}) все простые делители p−1 "
             f"лежат в {{2, 3, 5, 7, 13}}; «увидит 7 и 14» — {len(has7)/len(primes):.0%} (по Дирихле 1/6)")
    return "\n".join(L)
 
 
def report_calib(R):
    L = ["=== CALIB: зеркало на группах теории ===", ""]
    for r in R:
        lf = np.array(r["layer_frac"])
        L.append(f"[{r['task']}] α={r['alpha']}: тест {_mean(r['test']):.3f}, обучение {_mean(r['train']):.3f}, "
                 f"чистота важных нейронов {r['purity_important_median']:.3f}")
        L.append("   " + ", ".join(f"{c['label']}(D={c['D']}): {lf[:, j].mean():.3f}" for j, c in enumerate(r["lens"])))
    return "\n".join(L)
 
 
def report_octo(R):
    L = ["=== OCTO: петля октонионов среди петель своей грамматики (порядок 16) ===", ""]
    L.append("Вакуум (α = 1): линза Aut, анатомия нейронов")
    for r in [r for r in R if r["exp"] == "octo_vac"]:
        an = r["anatomy"]
        L.append(f"[{r['task']}] |Aut| = {r['aut_order']}, обучение {_mean(r['train']):.3f}, E = {_mean(r['E']):.4e}")
        lfu = np.array(r["layer_frac"]["U"])
        L.append("   U по компонентам Aut: " + ", ".join(
            f"{c['label']}(D={c['D']}): {lfu[:, j].mean():.3f}" for j, c in enumerate(r["lens"])))
        L.append(f"   важные нейроны: нечётные {an['odd']}, чётные {an['even']}, смешанные {an['mixed']}; "
                 f"чётных-характеров F₂³ на сид {an['char_neurons_per_seed']}")
        L.append(f"   нечётные как тройки (A, B, C): |cos(C, A·B)| медиана {an['cos_median']:.4f}, 10% квантиль {an['cos_p10']:.4f}")
        L.append(f"   ρ = |A·B|/(|A||B|): медиана {an['rho_median']:.3f} [{an['rho_p10']:.3f}, {an['rho_p90']:.3f}] "
                 f"(случайные A,B: {an['baseline']['rho']:.3f})")
        L.append(f"   доля энергии A на лучшей прямой Фано {an['line_frac_median']:.3f} (гаусс {an['baseline'].get('line_frac', float('nan')):.3f}); "
                 f"эффективный носитель {an['pr_median']:.2f} из 8 (гаусс {an['baseline']['pr']:.2f})")
    gen = defaultdict(dict)
    for r in R:
        if r["exp"] == "octo_gen":
            gen[r["task"]][r["alpha"]] = _mean(r["test"])
    if gen:
        alphas = sorted({a for d in gen.values() for a in d})
        L += ["", "Сжимаемость: средний тест по сидам при доле таблицы α",
              "   " + " " * 8 + "".join(f" α={a:<5}" for a in alphas)]
        for t, d in gen.items():
            L.append(f"   {t:8s}" + "".join(f"  {d.get(a, float('nan')):.3f}" for a in alphas))
    return "\n".join(L)
 
 
def report_ladder(R):
    L = ["=== LADDER: сжимаемость таблиц умножения и стена Гурвица ===",
         "σ = max|AB|/(|A||B|); σ = 1 только у R, C, H, O. E* — энергия вакуума (α = 1).", ""]
    rows = defaultdict(dict)
    for r in R:
        key = r["task"]
        if r["exp"] == "ladder_vac":
            rows[key]["sigma"] = r.get("sigma"); rows[key]["assoc"] = r.get("assoc")
            rows[key]["dimM"] = r.get("dimM"); rows[key]["amb"] = r.get("ambient")
            rows[key]["E"] = float(np.median(r["E"])); rows[key]["n"] = len(r["test"])
            rows[key]["cos"] = r["anatomy"]["cos_median"]
        else:
            rows[key]["gen%.1f" % r["alpha"]] = _mean(r["test"])
    Dof = {r["task"]: r.get("D") for r in R}
    byD = defaultdict(list)
    for k, v in rows.items():
        byD[Dof[k]].append((k, v))
    for D in sorted(byD):
        L.append(f"D = {D} (таблица {2 * D}×{2 * D}):")
        L.append("   имя         σ     dim M    неассоц.   E*          |cos|   тест α=0.6  тест α=0.8")
        for k, v in sorted(byD[D], key=lambda kv: kv[1].get("gen0.8", 1)):
            L.append(f"   {k:10s} {v.get('sigma', float('nan')):6.3f}  {v.get('dimM', -1):2d}/{v.get('amb', -1):<2d}   {v.get('assoc', float('nan')):6.3f}   "
                     f"{v.get('E', float('nan')):.4e}   {v.get('cos', float('nan')):.3f}   "
                     f"{v.get('gen0.6', float('nan')):9.3f}  {v.get('gen0.8', float('nan')):9.3f}")
        L.append("")
    L.append("Башня Кэли–Диксона без обучения: σ и размерность множества максимумов M")
    for D in (1, 2, 4, 8, 16, 32):
        if D == 1:
            L.append("   D =  1 (R): σ = 1.0000, dim M = 0 из 0"); continue
        sig, dimM, amb, sv = maximizer_dimension(cayley_dickson_signs(D), starts=8, iters=200)
        kern = int(np.sum(sv < 1e-8))
        extra = ""
        if D in (8, 16):
            nd, rk = derivations_and_orbit(cayley_dickson_signs(D))
            extra = f"; dim Der = {nd}, ранг орбиты Aut в максимуме = {rk}"
        L.append(f"   D = {D:2d}: σ = {sig:.4f}, dim M = {dimM:2d} из {amb:3d}; ядро L_A в максимуме: {kern}{extra}")
    return "\n".join(L)
 
 
EXPERIMENTS = {"trap": (jobs_trap, report_trap), "calib": (jobs_calib, report_calib), "ladder": (jobs_ladder, report_ladder),
               "octo": (jobs_octo, report_octo)}
 
 
def run_experiment(name, P, jobs, out_dir):
    make, report = EXPERIMENTS[name]
    J = make(P)
    t0 = time.time()
    results = []
    print(f"[{name}] заданий: {len(J)}, процессов: {jobs}", flush=True)
    def show(r):
        print(f"   {r['exp']:12s} {r['task']:8s} α={r['alpha']:<4} тест {_mean(r['test']):.3f}  {r['seconds']} с", flush=True)
    if jobs > 1:
        from concurrent.futures import ProcessPoolExecutor, as_completed
        with ProcessPoolExecutor(max_workers=jobs) as ex:
            for f in as_completed([ex.submit(run_job, j) for j in J]):
                r = f.result(); results.append(r); show(r)
    else:
        for j in J:
            r = run_job(j); results.append(r); show(r)
    results.sort(key=lambda r: (r["exp"], r["task"], r["alpha"]))
    txt = report(results) + f"\n\n({VERSION}; пресет {P}; {time.time() - t0:.0f} с)"
    print("\n" + txt, flush=True)
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, f"{name}.txt"), "w", encoding="utf-8") as f:
        f.write(txt + "\n")
    with open(os.path.join(out_dir, f"{name}.json"), "w", encoding="utf-8") as f:
        json.dump(results, f, ensure_ascii=False, indent=1, default=float)
    return results
 
 
def selftest():
    """Быстрая проверка аппарата (~1 мин): линзы, автоморфизмы, обобщение."""
    ok = True
    O = task_octonions()
    auts = automorphisms(O.T)
    L = aut_lens(O, auts)
    dims = sorted(c["D"] for c in L.components)
    print(f"|Aut(O16)| = {len(auts)} (ожидается 1344); компоненты {dims} (ожидается [3, 6, 7]); утечка {L.max_leak:.1e}")
    ok &= len(auts) == 1344 and dims == [3, 6, 7]
    sd = sorted(c["D"] for c in regular_lens(task_S4()).components)
    print(f"S4: компоненты L²(G) {sd} (ожидается [1, 1, 4, 9, 9])")
    ok &= sd == [1, 1, 4, 9, 9]
    t0 = time.time()
    res = fit_variational(task_cyclic(16), K=2, m=48, alpha=0.6, lam=1e-3, maxiter=1500, seed=0)
    print(f"Z16, α = 0.6: тест {res['final_test'].mean():.3f} (ожидается > 0.9), {time.time() - t0:.1f} с")
    ok &= res["final_test"].mean() > 0.9
    print("САМОПРОВЕРКА:", "OK" if ok else "ЕСТЬ РАСХОЖДЕНИЯ")
    return ok
 
 
def main():
    ap = argparse.ArgumentParser(description="ZERKALO: сеть как зеркало с известной передаточной функцией")
    ap.add_argument("what", choices=["selftest", "trap", "calib", "octo", "ladder", "all"])
    ap.add_argument("--preset", default="quick", choices=list(PRESETS))
    ap.add_argument("--jobs", type=int, default=1, help="число процессов (по одному потоку BLAS)")
    ap.add_argument("--threads", type=int, default=1, help="потоков BLAS на процесс (обычно 1)")
    ap.add_argument("--out", default="zerkalo_out")
    args = ap.parse_args()
    if args.what == "selftest":
        sys.exit(0 if selftest() else 1)
    P = PRESETS[args.preset]
    for w in (list(EXPERIMENTS) if args.what == "all" else [args.what]):
        run_experiment(w, P, args.jobs, args.out)
 
 
if __name__ == "__main__":
    main()
