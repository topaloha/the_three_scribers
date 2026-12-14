"""DEAD 11-09 (GRV): the Kerr photon-polarization route to the theory angles, made exact.
(1) Theorem (Penrose-Walker; the Killing-Yano frame). Kerr has the Killing-Yano 2-form
        Y = a cos(th) dr ^ (dt - a sin^2(th) dph) + r sin(th) dth ^ ((r^2 + a^2) dph - a dt),
    and along every null geodesic E1 = Y.k is parallel and E2 = *Y.k is parallel modulo k; |E1| = |E2| = sqrt(K) (Carter) and E1 . E2 = 0.
    So the screen of every photon carries a canonical parallel orthonormal frame, the polarization angle in it is constant (it is the
    phase of the Walker-Penrose constant), and no photon orbit in Kerr has a polarization holonomy, for any a, r0 or initial vector.
    Checked here on spherical orbits: transported E1(0) equals Y.k at the end of one theta-oscillation, and every transverse initial
    vector comes back with the same KY angle.
(2) The uploaded runs (09nov_addition files) that gave Psi = 35.52 deg at (a, r0) = (7/9, 3M) and the 'hits' Psi = gamma at r0 = 3.68668M
    and Psi = theta12 at a = 0.73198 come from three coding errors: the sign of g_tphi (their +2Mar sin^2/Sigma), the constant eta
    (their 4a^2 Delta in place of 4a^2 M; eta = 27 Delta = 97.33 at r0 = 3M instead of 27) and, away from r0 = 3M, the sign of the
    r^2(r - 3) term of lambda; plus an angle taken between vectors of two different screens. With their choices k is not null and
    r = r0 is not a geodesic (R(r0) < 0). Their number is reproduced here (35.5178 deg); with the errors removed the same contour gives 0.
Run: python3 checks/dead_kerr_polarization.py   (a few seconds)
"""
import itertools, math
import numpy as np
from scipy.integrate import solve_ivp, quad

ok = []
def check(name, cond): ok.append(bool(cond)); print(('PASS ' if cond else 'FAIL ') + name, flush=True)
M = 1.0

def metric(r, th, a, sgn=-1):
    S = r*r + a*a*math.cos(th)**2; D = r*r - 2*M*r + a*a; s2 = math.sin(th)**2
    g = np.zeros((4, 4))
    g[0, 0] = -(1 - 2*M*r/S); g[0, 3] = g[3, 0] = sgn*2*M*a*r*s2/S
    g[1, 1] = S/D; g[2, 2] = S; g[3, 3] = (r*r + a*a + 2*M*a*a*r*s2/S)*s2
    return g

def christoffel(r, th, a, sgn=-1, h=1e-5):
    gi = np.linalg.inv(metric(r, th, a, sgn)); dg = np.zeros((4, 4, 4))
    dg[:, :, 1] = (metric(r + h, th, a, sgn) - metric(r - h, th, a, sgn))/(2*h)
    dg[:, :, 2] = (metric(r, th + h, a, sgn) - metric(r, th - h, a, sgn))/(2*h)
    return 0.5*np.einsum('ms,snp->mnp', gi, dg.transpose(0, 2, 1) + dg - dg.transpose(2, 0, 1))

def consts(r0, a, which='correct'):
    if which == 'theirs':
        return ((r0*r0*(r0 - 3) - a*a*(r0 + 1))/(a*(r0 - 1)),
                r0**3*(4*a*a*(r0*r0 - 2*r0 + a*a) - r0*(r0 - 3)**2)/(a*a*(r0 - 1)**2))
    return (-(r0**3 - 3*r0*r0 + a*a*r0 + a*a)/(a*(r0 - 1)), r0**3*(4*a*a - r0*(r0 - 3)**2)/(a*a*(r0 - 1)**2))

def Theta(th, a, lam, eta):
    c = math.cos(th); return eta + a*a*c*c - lam*lam*c*c/math.sin(th)**2

def kvec(r0, th, a, lam, eta, V):          # V = d theta / d(Mino time) = Sigma k^theta
    S = r0*r0 + a*a*math.cos(th)**2; D = r0*r0 - 2*M*r0 + a*a; st2 = math.sin(th)**2; P = r0*r0 + a*a - a*lam
    return np.array([((r0*r0 + a*a)*P/D + a*(lam - a*st2))/S, 0.0, V/S, (a*P/D + lam/st2 - a)/S])

def KY(r, th, a):
    c, s = math.cos(th), math.sin(th); Y = np.zeros((4, 4))
    Y[1, 0] = a*c; Y[1, 3] = -a*a*c*s*s; Y[2, 3] = r*s*(r*r + a*a); Y[2, 0] = -a*r*s
    return Y - Y.T
EPS = np.zeros((4, 4, 4, 4))
for p in itertools.permutations(range(4)): EPS[p] = np.linalg.det(np.eye(4)[list(p)])
def dual(Y, g):
    gi = np.linalg.inv(g); return 0.5*math.sqrt(-np.linalg.det(g))*np.einsum('mnrs,rs->mn', EPS, gi @ Y @ gi.T)

def frame(r0, th, a, k):
    g = metric(r0, th, a); gi = np.linalg.inv(g); Y = KY(r0, th, a)
    E1 = gi @ (Y @ k); E2 = gi @ (dual(Y, g) @ k)                    # vectors (upper index)
    return g, E1, E2

def turning(a, lam, eta):
    A = a*a; B = eta + lam*lam - a*a; return math.acos(math.sqrt((-B + math.sqrt(B*B + 4*A*eta))/(2*A)))

def closed_oscillation(a, r0, deltas):
    """One full theta-oscillation from the equator back to the equator (same k), smooth ODE in Mino time."""
    lam, eta = consts(r0, a); thm = turning(a, lam, eta)
    per = 2*quad(lambda t: 1/math.sqrt(max(Theta(t, a, lam, eta), 1e-300)), thm, math.pi - thm, limit=400)[0]
    th0 = math.pi/2; V0 = -math.sqrt(Theta(th0, a, lam, eta)); k0 = kvec(r0, th0, a, lam, eta, V0)
    g0, E1, E2 = frame(r0, th0, a, k0); K = E1 @ g0 @ E1
    def rhs(t, y):
        th, V = y[0], y[1]; k = kvec(r0, th, a, lam, eta, V); S = r0*r0 + a*a*math.cos(th)**2; G = christoffel(r0, th, a)
        hh = 1e-7; dTh = (Theta(th + hh, a, lam, eta) - Theta(th - hh, a, lam, eta))/(2*hh)
        out = [V, 0.5*dTh]
        for j in range(2, len(y), 4): out += list(-S*np.einsum('mnp,n,p->m', G, k, y[j:j + 4]))
        return np.array(out)
    vecs = [E1/math.sqrt(K), E2/math.sqrt(K)] + [math.cos(math.radians(d))*E1/math.sqrt(K) + math.sin(math.radians(d))*E2/math.sqrt(K) for d in deltas]
    sol = solve_ivp(rhs, [0, per], np.concatenate([[th0, V0]] + vecs), method='DOP853', rtol=1e-11, atol=1e-13, max_step=per/400)
    th1, V1 = sol.y[0, -1], sol.y[1, -1]; k1 = kvec(r0, th1, a, lam, eta, V1); g1, F1, F2 = frame(r0, th1, a, k1)
    res = dict(lam=lam, eta=eta, K=K, dth=abs(th1 - th0), dV=abs(V1 - V0), nullk=abs(k0 @ g0 @ k0))
    T1, T2 = sol.y[2:6, -1], sol.y[6:10, -1]
    res['E1_parallel'] = np.max(np.abs(T1 - F1/math.sqrt(K)))                     # E1 transported = Y.k at the end
    t2 = T2 - F2/math.sqrt(K); res['E2_parallel_mod_k'] = max(abs(t2 @ g1 @ F1), abs(t2 @ g1 @ F2), abs(t2 @ g1 @ k1))/math.sqrt(K)   # = c k
    rots = []
    for j, d in enumerate(deltas):
        f = sol.y[10 + 4*j:14 + 4*j, -1]
        rots.append((math.degrees(math.atan2(f @ g1 @ F2, f @ g1 @ F1)) - d + 180) % 360 - 180)
    res['rot'] = rots
    return res

def their_contour(a, r0, sgn, which, eps=1e-7):
    """The uploaded code's contour and angle: theta_max - eps (k down) -> theta_min + eps -> theta_max - eps (k up), f0 = e_r."""
    lam, eta = consts(r0, a, which); thm = turning(a, lam, eta); th0 = math.pi - thm - eps
    def kk(th, s):
        S = r0*r0 + a*a*math.cos(th)**2; return kvec(r0, th, a, lam, eta, s*math.sqrt(max(Theta(th, a, lam, eta), 0.0)))*1.0
    def rhs(t, y, s):
        k = kk(y[0], s); return np.concatenate([[k[2]], -np.einsum('mnp,n,p->m', christoffel(r0, y[0], a, sgn), k, y[1:])])
    g0 = metric(r0, th0, a, sgn); f0 = np.array([0, 1.0, 0, 0])/math.sqrt(g0[1, 1]); k0 = kk(th0, -1)
    e1 = lambda t, y: y[0] - (thm + eps); e1.terminal = True; e1.direction = -1
    s1 = solve_ivp(lambda t, y: rhs(t, y, -1), [0, 800], np.concatenate([[th0], f0]), events=e1, rtol=1e-11, atol=1e-13, max_step=0.1, method='DOP853')
    e2 = lambda t, y: y[0] - th0; e2.terminal = True; e2.direction = 1
    s2 = solve_ivp(lambda t, y: rhs(t, y, +1), [0, 800], s1.y[:, -1], events=e2, rtol=1e-11, atol=1e-13, max_step=0.1, method='DOP853')
    f1 = s2.y[1:, -1]; g1 = metric(r0, s2.y[0, -1], a, sgn)
    Rr = (r0*r0 + a*a - a*lam)**2 - (r0*r0 - 2*r0 + a*a)*(eta + (lam - a)**2)
    return math.degrees(math.acos(min(1.0, abs(f1 @ g1 @ f0)/math.sqrt(abs(f1 @ g1 @ f1))))), k0 @ g0 @ k0, Rr, lam, eta

if __name__ == '__main__':
    deltas = (0, 30, 60, 90, 120, 150)
    print('(1) Correct Kerr, one closed theta-oscillation, polarization in the Killing-Yano frame')
    allrot, allpar = [], []
    for a, r0 in ((7/9, 3.0), (7/9, 3.68668), (2/9, 3.0), (0.73198, 3.0), (0.999, 2.4)):
        R = closed_oscillation(a, r0, deltas)
        allrot += R['rot']; allpar.append((R['E1_parallel'], R['E2_parallel_mod_k']))
        print('  a=%.5f r0=%.5f lam=%+.5f eta=%.5f K=%.4f  |dtheta|=%.0e |dV|=%.0e  E1 vs Y.k: %.1e  E2 vs *Y.k mod k: %.1e  rotations (deg): %s' % (
            a, r0, R['lam'], R['eta'], R['K'], R['dth'], R['dV'], R['E1_parallel'], R['E2_parallel_mod_k'], ' '.join('%+.1e' % x for x in R['rot'])))
    check('(1a) Y.k and *Y.k are parallel along every orbit tested (transported vs recomputed, 1e-7)', all(p < 1e-7 and q < 1e-7 for p, q in allpar))
    check('(1b) every transverse initial vector returns with the same KY angle: rotation 0 to 1e-6 deg, 30 cases', max(abs(x) for x in allrot) < 1e-6)
    print('(2) The uploaded contour and angle, with and without the three errors (a = 7/9, r0 = 3M; f0 = e_r)')
    rows = {}
    for sgn, which, label in ((+1, 'theirs', 'their code: metric sign + constants'), (-1, 'theirs', 'metric fixed, constants theirs'),
                              (+1, 'correct', 'constants fixed, metric theirs'), (-1, 'correct', 'all fixed')):
        ang, kk2, Rr, lam, eta = their_contour(7/9, 3.0, sgn, which)
        rows[label] = ang
        print('  %-38s lam=%+.6f eta=%10.6f  g(k,k)=%+.3e  R(r0)=%+.3e  their angle %.4f deg' % (label, lam, eta, kk2, Rr, ang))
    check('(2a) their code reproduces their 35.52 deg', abs(rows['their code: metric sign + constants'] - 35.5178) < 2e-3)
    check('(2b) with the three errors removed, the same contour and angle give 0', rows['all fixed'] < 1e-3)
    ang, kk2, Rr, lam, eta = their_contour(7/9, 3.68668, +1, 'theirs')
    lamc, etac = consts(3.68668, 7/9)
    print('  their gamma "hit" r0 = 3.68668M: their lam=%+.4f eta=%.4f (correct %+.4f, %.4f), R(r0)=%.1f, their angle %.4f deg' % (lam, eta, lamc, etac, Rr, ang))
    check('(2c) the gamma "hit" sits on wrong constants (lambda of the wrong sign, R(r0) < 0)', lam*lamc < 0 and Rr < 0)
    print('%d/%d passed' % (sum(ok), len(ok)))
    assert all(ok)
