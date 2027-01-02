# The center law at a Fricke point: counts, the two species of free number, and the hub table.
# Exact linear algebra on V_{2k-2} (sympy); no numerics.
#   (s^j)|W_N = (-1)^j N^(k-1-j) s^(2k-2-j)      (PR.A57.13 convention)
#   F_inf: s -> -s at a point of the imaginary axis, parity (-1)^j; W_N preserves it.
#   Eisenstein data: the F_inf-even half is single-valued, hence named (PR.A62.9 (vi)) -> free = mult_O(eps)
#   newforms: no single-valued half -> free = mult(eps)  (fold_law §5.4-5.5, clean real points)
import sympy as sp

def W(k, N):
    w = 2 * k - 2
    M = sp.zeros(w + 1, w + 1)
    for j in range(w + 1):
        M[w - j, j] = (-1) ** j * sp.Rational(N) ** (k - 1 - j)
    return M

def counts(k, N=6):
    M = W(k, N); w = 2 * k - 2
    assert M * M == sp.eye(w + 1)
    out = {}
    for eps in (1, -1):
        V = (M - eps * sp.eye(w + 1)).nullspace()
        full = len(V)
        odd = [j for j in range(w + 1) if j % 2 == 1]
        Mo = M.extract(odd, odd)                      # W preserves F_inf-parity
        odd_dim = len((Mo - eps * sp.eye(len(odd))).nullspace())
        out[eps] = (full, odd_dim)
    return out

print("k  weight | fold only  mult(+1) mult(-1) excess | single-valued  mult_O(+1) mult_O(-1) excess | pairs p(k)  center c(k)")
for k in range(2, 9):
    c = counts(k)
    p = (k - 1) // 2
    cen = 1 if k % 2 == 0 else 0
    assert c[1][1] == p and c[-1][1] == p + cen                     # the two species
    assert c[1][1] == (k - 1) // 2 and c[-1][1] == k // 2
    assert c[-1][0] - c[1][0] == (-1) ** k                          # fold excess sloshes
    assert c[-1][1] - c[1][1] == max(0, (-1) ** k)                  # single-valued excess is its rectified part
    print("%d  %2d     |           %d        %d      %+d   |                %d          %d       %+d   |     %d          %d"
          % (k, 2 * k, c[1][0], c[-1][0], c[-1][0] - c[1][0], c[1][1], c[-1][1], c[-1][1] - c[1][1], p, cen))

# the center s^(k-1): W and F_inf act on it by the same sign (-1)^(k-1)
for k in range(2, 9):
    M = W(k, 6); assert M[k - 1, k - 1] == (-1) ** (k - 1)
print("center: W|s^(k-1) = F_inf|s^(k-1) = (-1)^(k-1) for k = 2..8")

# the hub X0(6): four Atkin-Lehner Eisenstein eigenforms E(e2, e3), three special points with their folds
forms = {"E(+,+)": (1, 1), "E* = E(+,-)  conservative": (1, -1), "F- = E(-,+)  dissipative": (-1, 1), "E(-,-)": (-1, -1)}
def mO(k, e): return (k - 1) // 2 if e == 1 else k // 2
def mF(k, e): return k if e == (-1) ** (k - 1) else k - 1
print("\nhub, Eisenstein data (free = mult_O):   tau1 = W2 point (D=-8), tau3 = W3 point (D=-12), tau6 = W6 point (D=-24)")
for k in range(2, 7):
    row = []
    for name, (e2, e3) in forms.items():
        e6 = e2 * e3
        a, b, c6 = mO(k, e2), mO(k, e3), mO(k, e6)
        row.append("%s %d+%d+%d=%d" % (name.split()[0] if "=" in name else name, a, b, c6, a + b + c6))
    tot_c = mO(k, 1) + mO(k, -1) + mO(k, -1); tot_d = mO(k, -1) + mO(k, 1) + mO(k, -1)
    assert tot_c == tot_d
    print("weight %2d: " % (2 * k) + " | ".join(row) + "   -> E* and F- equal: %d" % tot_c)
print("\nat tau1 (time reversal = W2): conservative E* vs dissipative F-, Eisenstein and newform counts")
print("weight  Eis cons  Eis diss  Eis excess | cusp eps=+1  cusp eps=-1  cusp excess")
for k in range(2, 8):
    print("  %2d       %d         %d        %+d     |      %d            %d          %+d"
          % (2 * k, mO(k, 1), mO(k, -1), mO(k, -1) - mO(k, 1), mF(k, 1), mF(k, -1), mF(k, -1) - mF(k, 1)))
