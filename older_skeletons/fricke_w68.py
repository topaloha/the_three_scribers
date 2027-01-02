# The center law tested at a Fricke point: Eisenstein data against a newform at the same point, weights 8 and 6.
#   T_m(g, y) = sum_n a_n Gamma(m+1, 2 pi n y) / (2 pi n)^(m+1),  m = 0..w, w = 2k-2  (the Eichler coordinates at iy,
#   coordinate of X^(w-m) up to a rational and i^(m+1); pi-free in the data normalisation S_j/pi^j)
#   fold at the Fricke point i/sqrt(N) of a W_N-eigenform with sign eps:  T_m + eps (-1)^k N^(k-1-m) T_(w-m) = named
#   Eisenstein: the even-m half is single-valued, hence named (PR.A62.9 (vi)); newform: named span L(g,j)/pi^j only.
# Relations are found by LLL (python-flint) over Q(sqrt N).
import mpmath as mp, sys
from flint import fmpz_mat
DPS = 420
mp.mp.dps = DPS + 20

def sigma(n, p): return sum(d ** p for d in range(1, n + 1) if n % d == 0)

def eta_product(exps, L):            # q^{sum e*d/24} prod (1-q^{dn})^{e}, coefficients of the part after the leading power
    c = [0] * (L + 1); c[0] = 1
    for d, e in exps:
        for _ in range(e):
            for n in range(1, L // d + 1):
                for i in range(L, d * n - 1, -1):
                    c[i] -= c[i - d * n]
    return c

def T_list(a, y, w, L):
    out = []
    for m in range(w + 1):
        s = mp.mpf(0)
        fm = mp.factorial(m)
        for n in range(1, L + 1):
            if a[n] == 0: continue
            x = 2 * mp.pi * n * y
            g = fm * mp.exp(-x) * mp.fsum(x ** l / mp.factorial(l) for l in range(m + 1))
            s += a[n] * g / (2 * mp.pi * n) ** (m + 1)
        out.append(s)
    return out

def relations(xs, r, tag):
    """integer relations among xs and sqrt(r)*xs; returns the reduced short vectors that are relations"""
    v = list(xs) + [mp.sqrt(r) * x for x in xs]
    n = len(v); K = mp.mpf(10) ** DPS
    rows = []
    for i in range(n):
        row = [0] * (n + 1); row[i] = 1; row[n] = int(mp.nint(K * v[i])); rows.append(row)
    R = fmpz_mat(rows).lll()
    rels = []
    for i in range(n):
        c = [int(R[i, j]) for j in range(n)]; res = int(R[i, n])
        big = max(abs(t) for t in c)
        if big and abs(res) < 10 ** 6 * n * big and big < 10 ** (DPS // (n + 1) - 2):
            rels.append(c)
    return rels

def qrank(cand, named, r):
    """dimension over Q(sqrt r) of span(cand) modulo span(named), from the relation lattice"""
    rels = relations(cand + named, r, "")
    # project relations on the candidate coordinates (both copies) and take the rank over Q
    nc, nn = len(cand), len(named)
    Mrows = [c[:nc] + c[nc + nn: nc + nn + nc] for c in rels]
    import sympy as sp
    rk = sp.Matrix(Mrows).rank() if Mrows else 0
    # each Q(sqrt r)-relation appears twice over Q (itself and sqrt(r) times itself)
    return nc - rk // 2, len(rels)

def named_check(x, named, r):
    """is x in the Q(sqrt r)-span of named?"""
    f, _ = qrank([x], named, r)
    return f == 0

def run_eis(k, N, L):
    w = 2 * k - 2
    Bk = mp.bernoulli(2 * k); c0 = -4 * k / Bk
    a = [0] + [c0 * sigma(n, 2 * k - 1) for n in range(1, L + 1)]
    y = 1 / mp.sqrt(N)
    A = T_list(a, y, w, L)                 # E_2k at i/sqrt N
    B = T_list(a, N * y, w, L)             # E_2k at i sqrt N
    z = mp.zeta(2 * k - 1) / mp.pi ** (2 * k - 1)
    base = [mp.mpf(1), z]
    print("\n== E_%d family at the Fricke point i/sqrt(%d), k = %d, %d digits ==" % (2 * k, N, k, DPS))
    # level-1 S-relation  A_m + (-1)^k B_(w-m)  in the named span
    ok = all(named_check(A[m] + (-1) ** k * B[w - m], base, N) for m in range(w + 1))
    print("S-relation A_m + (-1)^k B_(w-m) in span{1, zeta(%d)/pi^%d} over Q(sqrt %d), m = 0..%d: %s" % (2*k-1, 2*k-1, N, w, ok))
    for eps in (1, -1):
        C = [A[m] + eps * mp.mpf(N) ** (k - m - 1) * B[m] for m in range(w + 1)]
        odd = [C[m] for m in range(1, w, 2)]
        ev = [C[m] for m in range(0, w + 1, 2)]
        f_fold, _ = qrank(odd, base, N)                      # odd coordinates modulo 1, zeta only: the fold
        f_all, _ = qrank(odd, base + ev, N)                  # and modulo the single-valued (even) half as well
        f_full, _ = qrank(C, base, N)                        # the fold-only count (no single-valued naming)
        print("eps = %+d: fold-only free count %d (mult = %d) | odd part modulo {1, zeta}: %d | modulo {1, zeta, even half}: %d (mult_O = %d)"
              % (eps, f_full, k if eps == (-1) ** (k - 1) else k - 1, f_fold, f_all, (k - 1) // 2 if eps == 1 else k // 2))
    return A

def run_cusp(k, N, exps, L, A_eis):
    w = 2 * k - 2
    c = eta_product(exps, L)
    a = [0] + [c[n - 1] for n in range(1, L + 1)]     # leading power q^1
    eps = -a[N] // N ** (k - 1) if a[N] % N ** (k - 1) == 0 else None
    y = 1 / mp.sqrt(N)
    T = T_list(a, y, w, L)
    P = [T[m] + eps * (-1) ** k * mp.mpf(N) ** (k - 1 - m) * T[w - m] for m in range(w + 1)]
    print("\n== newform eta-product %s, weight %d, level %d, a_%d = %d, eps = %+d, at i/sqrt(%d) ==" % (exps, 2 * k, N, N, a[N], eps, N))
    # Manin: P_m / P_m' rational for m = m' mod 2 (the named span is two numbers)
    ratios = []
    for m in range(w + 1):
        ref = P[0] if m % 2 == 0 else P[1]
        if abs(ref) < mp.mpf(10) ** (-DPS // 2): ratios.append((m, "ref 0")); continue
        ratios.append((m, mp.identify(P[m] / ref, tol=mp.mpf(10) ** (-DPS // 3)) if abs(P[m]) > mp.mpf(10) ** (-DPS // 2) else "0"))
    print("Manin ratios P_m/P_(m mod 2):", ratios)
    named = [mp.mpf(1)] + [P[m] for m in (0, 1) if abs(P[m]) > mp.mpf(10) ** (-DPS // 2)]
    f_full, _ = qrank(T, named, N)
    print("free count (named: 1, L(g, j)/pi^j): %d   fold prediction mult(eps) = %d   single-valued prediction mult_O = %d"
          % (f_full, k if eps == (-1) ** (k - 1) else k - 1, (k - 1) // 2 if eps == 1 else k // 2))
    if A_eis is not None:
        f_probe, _ = qrank(T, named + [A_eis[m] for m in range(0, w + 1, 2)], N)
        print("probe: with the Eisenstein single-valued half of the same point added to the named span: %d" % f_probe)

if __name__ == "__main__":
    A8 = run_eis(4, 2, 250)
    run_cusp(4, 2, [(1, 8), (2, 8)], 250, A8)
    A6 = run_eis(3, 3, 290)
    run_cusp(3, 3, [(1, 6), (3, 6)], 290, A6)
