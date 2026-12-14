"""sigma_lab.py — непредсказуемость нормы в знаковых алгебрах (к zerkalo v1).
 
Знаковая алгебра: базис e_x, x ∈ F₂ⁿ, D = 2ⁿ, e_x e_y = s(x,y) e_{x⊕y}, s = ±1, e_0 = 1.
σ = max |AB|/(|A||B|). Среднее |AB|² по сферам равно 1 (tr L_xᵀL_y = D δ_xy), так что σ² — во сколько
раз произведение может превысить своё среднее. σ = 1 ⟺ композиционная алгебра (R, C, H, O).
 
Запуск (CPU, numpy):  python sigma_lab.py all          ~1–2 мин
                      python sigma_lab.py all --big    + D = 128 (ещё ~2 мин)
Части: lemma | square | minimum | coherent | random | aut
"""
import sys, time, itertools, argparse
import numpy as np
 
 
# ---------- таблицы знаков ----------
def cd_signs(D):
    """Кэли–Диксон: рекурсия удвоения, D = 1, 2, 4, …"""
    s = np.ones((1, 1), dtype=np.int64); d = 1
    while d < D:
        c = -np.ones(d, dtype=np.int64); c[0] = 1
        s2 = np.empty((2 * d, 2 * d), dtype=np.int64)
        s2[:d, :d] = s; s2[:d, d:] = s.T; s2[d:, :d] = s * c[None, :]; s2[d:, d:] = -(s.T) * c[None, :]
        s, d = s2, 2 * d
    return s
 
 
def tensor(s1, s2):
    """A⊗B: индекс x = x1 + D1·x2."""
    D1, D2 = s1.shape[0], s2.shape[0]
    s = np.empty((D1 * D2, D1 * D2), dtype=np.int64)
    for x2 in range(D2):
        for y2 in range(D2):
            s[x2 * D1:(x2 + 1) * D1, y2 * D1:(y2 + 1) * D1] = s1 * s2[x2, y2]
    return s
 
 
def m2r():
    """M₂(R) ≅ Cl₁,₁: e_x = X^{x1} Z^{x2}, s(x,y) = (−1)^{x2·y1}."""
    return np.array([[-1 if ((x >> 1) & 1 and y & 1) else 1 for y in range(4)] for x in range(4)], dtype=np.int64)
 
 
def clifford(n, q_minus=None):
    """Cl с q_minus образующими квадрата −1 (по умолчанию все), остальные +1."""
    D = 2 ** n; q_minus = n if q_minus is None else q_minus
    sq = [-1] * q_minus + [1] * (n - q_minus)
    s = np.ones((D, D), dtype=np.int64)
    for S in range(D):
        for T in range(D):
            inv = sum(((T >> j) & 1) * sum((S >> i) & 1 for i in range(j + 1, n)) for j in range(n))
            sign = -1 if inv % 2 else 1
            for i in range(n):
                if (S >> i) & 1 and (T >> i) & 1:
                    sign *= sq[i]
            s[S, T] = sign
    return s
 
 
def random_imag(D, rng):
    """Случайная таблица мнимой грамматики: e_x² = −1, e_x e_y = −e_y e_x (x ≠ y, оба ≠ 0)."""
    s = np.ones((D, D), dtype=np.int64)
    for a in range(1, D):
        s[a, a] = -1
        for b in range(a + 1, D):
            v = 1 if rng.random() < 0.5 else -1
            s[a, b], s[b, a] = v, -v
    return s
 
 
# ---------- σ ----------
def sigma(s, starts=8, iters=300, seed=0):
    """Чередующиеся SVD: A ← старший правый вектор R_B, B ← старший правый вектор L_A. Нижняя оценка σ
    (локальные максимумы); для алгебр из статьи все старты сходятся к одному значению."""
    D = s.shape[0]
    x = np.arange(D); Z = x[:, None] ^ x[None, :]
    sf = s.astype(float); S_L = sf[Z, x[None, :]]; S_R = sf[x[None, :], Z]
    rng = np.random.default_rng(seed); best = 0.0
    for _ in range(starts):
        A = rng.standard_normal(D); A /= np.linalg.norm(A)
        B = rng.standard_normal(D); B /= np.linalg.norm(B)
        try:
            for _ in range(iters):
                A = np.linalg.svd(S_R * B[Z])[2][0]
                B = np.linalg.svd(S_L * A[Z])[2][0]
        except np.linalg.LinAlgError:
            continue
        best = max(best, float(np.linalg.norm((S_L * A[Z]) @ B)))
    return best
 
 
# ---------- лемма о четвёрках ----------
def bad_quadruples(s):
    """a⊕b = c⊕d, a<b, c<d, с χ = s_ac s_bd s_ad s_bc = +1. Ноль ⟺ композиционная алгебра."""
    D = s.shape[0]; cnt = 0; sup = set()
    for a in range(D):
        for b in range(a + 1, D):
            t = a ^ b
            for c in range(D):
                d = c ^ t
                if d > c and s[a, c] * s[b, d] * s[a, d] * s[b, c] == 1:
                    cnt += 1; sup.add((a, b))
    return cnt, sup
 
 
# ---------- когерентные конфигурации ----------
def subspaces(n, k):
    seen = set(); out = []
    for basis in itertools.combinations(range(1, 2 ** n), k):
        span = [0]
        for b in basis:
            span = span + [x ^ b for x in span]
        if len(set(span)) != 2 ** k:
            continue
        key = frozenset(span)
        if key not in seen:
            seen.add(key); out.append(np.array(span))
    return out
 
 
def count_coherent(s, k, return_U=False):
    """A на a+U, B на c+U (dim U = k), s(x,y) = ε_x δ_y μ_{x⊕y}  ⟹  |AB|² = 2^k |A|²|B|².
    Критерий: χ = +1 для всех t ∈ U и всех t-пар внутри классов."""
    D = s.shape[0]; n = D.bit_length() - 1; q = 2 ** k; idx = np.arange(q)
    total, carriers = 0, []
    for U in subspaces(n, k):
        seen = np.zeros(D, bool); reps = []
        for a in range(D):
            if not seen[a]:
                reps.append(a); seen[a ^ U] = True
        X = np.array(reps)[:, None] ^ U[None, :]
        M = s[X[:, None, :, None], X[None, :, None, :]]
        ok = np.ones(M.shape[:2], bool)
        for t in range(1, q):
            ok &= np.all(M * M[:, :, idx ^ t][:, :, :, idx ^ t] * M[:, :, :, idx ^ t] * M[:, :, idx ^ t, :] == 1, axis=(2, 3))
        c = int(ok.sum()); total += c
        if c:
            carriers.append(sorted(int(u) for u in U if u))
    return (total, carriers) if return_U else total
 
 
def gauss_binom(n, k):
    num = den = 1
    for i in range(k):
        num *= 2 ** (n - i) - 1; den *= 2 ** (i + 1) - 1
    return num // den
 
 
# ---------- автоморфизмы знаковой петли (n ≤ 4) ----------
def loop_aut(s):
    """Aut петли {±e_x}: e_x ↦ g(x) e_{Ax}, s(Ax,Ay) = g(x)g(y)g(x⊕y)s(x,y). Возвращает образ в GL(n,2)."""
    D = s.shape[0]; n = D.bit_length() - 1
    def ap(cols, x):
        y = 0
        for i, c in enumerate(cols):
            if (x >> i) & 1: y ^= c
        return y
    def rec(cols, out):
        if len(cols) == n:
            out.append(tuple(cols)); return
        sp = {0}
        for c in cols:
            sp |= {x ^ c for x in sp}
        for v in range(1, D):
            if v not in sp:
                rec(cols + [v], out)
    G = []; rec([], G)
    image, total = [], 0
    for cols in G:
        Am = np.array([ap(cols, x) for x in range(D)])
        piv = {}; ok = True
        for x in range(1, D):
            for y in range(1, D):
                r = 0
                for z in (x, y, x ^ y):
                    if z: r ^= 1 << (z - 1)
                b = int(s[Am[x], Am[y]] != s[x, y])
                while r:
                    h = r.bit_length() - 1
                    if h in piv:
                        r ^= piv[h][0]; b ^= piv[h][1]
                    else:
                        piv[h] = (r, b); break
                if r == 0 and b == 1:
                    ok = False; break
            if not ok: break
        if ok:
            image.append(Am); total += 2 ** ((D - 1) - len(piv))
    return image, total
 
 
# ---------- части ----------
def part_lemma():
    print("== Лемма о четвёрках: χ = s_ac s_bd s_ad s_bc для a⊕b = c⊕d ==")
    C, H, O, S = cd_signs(2), cd_signs(4), cd_signs(8), cd_signs(16)
    for nm, s in [("C", C), ("H", H), ("O", O), ("S", S), ("C⊗O", tensor(C, O)), ("M2(H)", tensor(m2r(), H))]:
        c, sup = bad_quadruples(s)
        print(f"  {nm:6s} D={s.shape[0]:3d}: χ=+1 у {c:4d} четвёрок, опор {len(sup):3d}, σ² = {sigma(s, 6)**2:.4f}")
    _, sup = bad_quadruples(S)
    ass = {(a, b) for a in range(1, 8) for b in range(9, 16) if b != a + 8}
    print(f"  седенионы: опоры = 42 ассессора де Маррэ: {sup == ass}")
 
 
def part_square():
    print("== Магический квадрат: σ²(K⊗L) ==")
    K = {"R": cd_signs(1), "C": cd_signs(2), "H": cd_signs(4), "O": cd_signs(8)}
    print("       " + "      ".join(K))
    for a in K:
        row = []
        for b in K:
            s = tensor(K[a], K[b])
            row.append(f"{(sigma(s, 6) ** 2 if s.shape[0] > 1 else 1.0):6.3f}")
        print(f"  {a}  " + " ".join(row))
 
 
def part_minimum(big):
    print("== Минимум σ² за стеной ==")
    C, H, O, S, M2 = cd_signs(2), cd_signs(4), cd_signs(8), cd_signs(16), m2r()
    fam = [("S", S), ("C⊗O", tensor(C, O)), ("M2(H)", tensor(M2, H)), ("CD32", cd_signs(32)), ("M2(R)⊗O", tensor(M2, O)),
           ("H⊗O", tensor(H, O)), ("C⊗S", tensor(C, S)), ("Cl0,5", clifford(5)), ("CD64", cd_signs(64)),
           ("M2(R)⊗S", tensor(M2, S)), ("M2(C)⊗O", tensor(tensor(M2, C), O)), ("M4(H)", tensor(tensor(M2, M2), H)),
           ("O⊗O", tensor(O, O)), ("H⊗S", tensor(H, S))]
    if big:
        fam += [("CD128", cd_signs(128)), ("M4(R)⊗O", tensor(tensor(M2, M2), O))]
    for nm, s in fam:
        print(f"  {nm:9s} D={s.shape[0]:3d}: σ² = {sigma(s, 8) ** 2:.4f}")
 
 
def part_coherent(big):
    print("== Когерентные конфигурации в башне Кэли–Диксона: #(A_n, k) против 168·[n−1, n−3−k]₂ ==")
    for n in (4, 5, 6) + ((7,) if big else ()):
        s = cd_signs(2 ** n)
        for k in range(1, n - 2):
            c = count_coherent(s, k)
            print(f"  n={n} k={k}: {c:7d}   168·[{n-1},{n-3-k}]₂ = {168 * gauss_binom(n - 1, n - 3 - k):7d}")
        tot, U = count_coherent(s, n - 3, return_U=True)
        print(f"  n={n}: верхний ранг k={n-3}: {tot} конфигураций на {len(U)} подпространствах; ранг {n-2}: {count_coherent(s, n - 2)}")
 
 
def part_random(big):
    print("== Случайные таблицы мнимой грамматики (оценка снизу) против CD ==")
    rng = np.random.default_rng(5)
    for D in (16, 32, 64) + ((128,) if big else ()):
        v = [sigma(random_imag(D, rng), 6, 250, seed=r) ** 2 for r in range(4 if D < 128 else 2)]
        print(f"  D={D:3d}: CD σ² = {D / 8:5.1f};  случайные σ² ≈ {np.round(sorted(v), 2)}")
 
 
def _gauge_solvable(s, Amap, elems):
    idx = {z: i for i, z in enumerate(e for e in elems if e)}
    piv = {}
    for x in elems:
        if not x: continue
        for y in elems:
            if not y: continue
            r = 0
            for z in (x, y, x ^ y):
                if z: r ^= 1 << idx[z]
            b = int(s[Amap[x], Amap[y]] != s[x, y])
            while r:
                h = r.bit_length() - 1
                if h in piv:
                    r ^= piv[h][0]; b ^= piv[h][1]
                else:
                    piv[h] = (r, b); break
            if r == 0 and b == 1:
                return False, 0
    return True, len(piv)
 
 
def aut_search(s):
    """Aut петли {±e_x} поиском с отсечением (образы базисных векторов по одному). Возвращает [(A, число свободных g-битов)]."""
    D = s.shape[0]; n = D.bit_length() - 1; out = []
    def rec(j, Amap, img_span):
        if j == n:
            ok, rank = _gauge_solvable(s, Amap, list(range(D)))
            if ok: out.append((Amap, (D - 1) - rank))
            return
        bj = 1 << j
        for v in range(1, D):
            if v in img_span: continue
            A2 = dict(Amap)
            for x in list(Amap):
                A2[x ^ bj] = Amap[x] ^ v
            if _gauge_solvable(s, A2, list(A2))[0]:
                rec(j + 1, A2, img_span | {w ^ v for w in img_span})
    rec(0, {0: 0}, {0})
    return out
 
 
def top_configs(s, k):
    D = s.shape[0]; n = D.bit_length() - 1; q = 2 ** k; idx = np.arange(q); conf = []
    for U in subspaces(n, k):
        seen = np.zeros(D, bool); reps = []
        for a in range(D):
            if not seen[a]:
                reps.append(a); seen[a ^ U] = True
        X = np.array(reps)[:, None] ^ U[None, :]
        M = s[X[:, None, :, None], X[None, :, None, :]]
        ok = np.ones(M.shape[:2], bool)
        for t in range(1, q):
            ok &= np.all(M * M[:, :, idx ^ t][:, :, :, idx ^ t] * M[:, :, :, idx ^ t] * M[:, :, idx ^ t, :] == 1, axis=(2, 3))
        for i, j in zip(*np.nonzero(ok)):
            conf.append((frozenset(X[i].tolist()), frozenset(X[j].tolist())))
    return conf
 
 
def part_aut():
    print("== Aut знаковой петли A_n и верхние события ==")
    for n in (4, 5):
        s = cd_signs(2 ** n)
        auts = aut_search(s)
        conf = top_configs(s, n - 3); pos = {c: i for i, c in enumerate(conf)}
        orbit = {0}; fr = [0]
        while fr:
            i = fr.pop(); P, Q = conf[i]
            for Am, _ in auts:
                j = pos[(frozenset(Am[x] for x in P), frozenset(Am[x] for x in Q))]
                if j not in orbit:
                    orbit.add(j); fr.append(j)
        print(f"  n={n}: |Aut| = {sum(2 ** f for _, f in auts)}, образ в GL({n},2): {len(auts)}; "
              f"верхних событий {len(conf)}, орбита {len(orbit)}")
 
 
if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("part", nargs="?", default="all")
    ap.add_argument("--big", action="store_true")
    a = ap.parse_args()
    t0 = time.time()
    parts = ["lemma", "square", "minimum", "coherent", "random", "aut"] if a.part == "all" else [a.part]
    for p in parts:
        {"lemma": part_lemma, "square": part_square, "minimum": lambda: part_minimum(a.big),
         "coherent": lambda: part_coherent(a.big), "random": lambda: part_random(a.big), "aut": part_aut}[p]()
        sys.stdout.flush()
    print(f"готово за {time.time() - t0:.0f} с")
 
