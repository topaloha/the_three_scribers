"""Hejhal's method for Maass cusp forms on Gamma0(14)+ (one cusp) with Atkin-Lehner character (w2, w7) and parity eps0 under
z -> -conj(z). Used by checks/bod34_room_tones.py. Fundamental domain: the Ford domain of BOD.33 (arcs |z| = 1/sqrt14,
|z -+ 2/7| = sqrt2/14, |z -+ 1/2| = sqrt7/14); its lowest point is Q3 at height sqrt14/42 = 0.0891, so sample heights lie below it.
f(z) = sum_{n >= 1} c_n sqrt(y) K_{ir}(2 pi n y) cos(2 pi n x) (even) or sin (odd), with c_1 = 1.
Eigenvalues are the r where the solutions at two heights agree (c_2(Y1) = c_2(Y2)) and the Hecke relation c_15 = c_3 c_5 holds.
"""
import numpy as np, math
S2, S7, S14 = math.sqrt(2), math.sqrt(7), math.sqrt(14)
def elems(w2, w7):
    return [((0, -1/S14, 14/S14, 0), w2*w7),
            ((4/S2, 1/S2, 14/S2, 4/S2), w2), ((-4/S2, 1/S2, 14/S2, -4/S2), w2),
            ((7/S7, 3/S7, 14/S7, 7/S7), w7), ((7/S7, -4/S7, 14/S7, -7/S7), w7)]
def pullback(z, w2, w7):
    ch = 1; E = elems(w2, w7)
    for _ in range(200):
        z = complex(z.real - math.floor(z.real + 0.5), z.imag)
        best, bv = None, 1 - 1e-13
        for (a, b, c, d), cg in E:
            v = abs(c*z + d)
            if v < bv: best, bv = ((a, b, c, d), cg), v
        if best is None: return z, ch
        (a, b, c, d), cg = best
        z = (a*z + b)/(c*z + d); ch *= cg
    raise RuntimeError('no reduction')
_t = np.arange(0, 7.0, 0.05); _w = np.full(_t.size, 0.05); _w[0] = 0.025; _cosh = np.cosh(_t)
def Kir(r, x):
    """K_{ir}(x) by the trapezoid rule on int_0^inf exp(-x cosh t) cos(r t) dt (entire integrand; ~1e-10 relative for r <= 10)."""
    x = np.asarray(x, float)
    return (np.exp(-np.multiply.outer(x, _cosh))*(np.cos(r*_t)*_w)).sum(axis=-1)
def setup(Y, Q, w2, w7):
    xm = (np.arange(1, Q + 1) - 0.5)/(2*Q)
    pts = [pullback(complex(x, Y), w2, w7) for x in xm]
    return Y, xm, np.array([p[0] for p in pts]), np.array([p[1] for p in pts], float)
def coeffs(r, M, pre, parity):
    Y, xm, zs, ch = pre; Q = len(xm); l = np.arange(1, M + 1)
    trig = np.cos if parity > 0 else np.sin
    Wy = np.sqrt(Y)*Kir(r, 2*math.pi*l*Y)
    Ws = np.sqrt(zs.imag)[:, None]*Kir(r, 2*math.pi*np.outer(zs.imag, l))
    B = ch[:, None]*Ws*trig(2*math.pi*np.outer(zs.real, l))
    A = (2/Q)*trig(2*math.pi*np.outer(l, xm)) @ B - np.diag(Wy)
    return np.concatenate([[1.0], np.linalg.solve(A[1:, 1:], -A[1:, 0])])
class Room:
    def __init__(self, w2, w7, parity, Y1=0.06, Y2=0.05, rmax=10.0):
        self.w2, self.w7, self.parity = w2, w7, parity
        self.M = int((rmax + 28)/(2*math.pi*min(Y1, Y2))) + 1; Q = self.M + 16
        self.p1, self.p2 = setup(Y1, Q, w2, w7), setup(Y2, Q, w2, w7)
    def F(self, r):
        a = coeffs(r, self.M, self.p1, self.parity); b = coeffs(r, self.M, self.p2, self.parity)
        return a[1] - b[1], a, b
    def refine(self, r0, half=0.003, n=25):
        grid = np.linspace(r0 - half, r0 + half, n); vals = [self.F(r)[0] for r in grid]; best = None
        for i in range(n - 1):
            fa, fb = vals[i], vals[i + 1]
            if np.sign(fa) == np.sign(fb): continue
            a, b = grid[i], grid[i + 1]; side = 0
            for _ in range(40):
                c = (a*fb - b*fa)/(fb - fa); fc = self.F(c)[0]
                if np.sign(fc) == np.sign(fb):
                    b, fb = c, fc; fa = fa/2 if side == -1 else fa; side = -1
                else:
                    a, fa = c, fc; fb = fb/2 if side == 1 else fb; side = 1
                if abs(b - a) < 1e-10: break
            _, ca, cb = self.F(c)
            if abs(ca[1] - cb[1]) < 1e-6 and abs(ca[14] - ca[2]*ca[4]) < 1e-4 and (best is None or abs(c - r0) < abs(best[0] - r0)):
                best = (c, ca)
        return best
