# DEAD (v12, 2026-11-02): theta13 and delta from a charged-lepton 12-rotation do not give delta = gamma + pi for any natural theta12_nu.
# U = R12(th_e, phi)^dag * R23(45) * R12(th_nu): given the dictionary s12^2 = 25/81, s13^2 = 25/1134,
# find (th_nu, phi) and the resulting delta, theta23; then ask which th_nu reproduces delta = gamma + pi.
import numpy as np
from scipy.optimize import brentq
def R12(t, ph=0.0):
    c, s = np.cos(t), np.sin(t); return np.array([[c, s*np.exp(-1j*ph), 0], [-s*np.exp(1j*ph), c, 0], [0, 0, 1]])
def R23(t):
    c, s = np.cos(t), np.sin(t); return np.array([[1, 0, 0], [0, c, s], [0, -s, c]])
def pdg(U):
    s13 = abs(U[0, 2]); c13 = np.sqrt(1 - s13**2)
    s12 = abs(U[0, 1])/c13; s23 = abs(U[1, 2])/c13
    J = np.imag(U[0, 0]*U[1, 1]*np.conj(U[0, 1])*np.conj(U[1, 0]))
    c12, c23 = np.sqrt(1-s12**2), np.sqrt(1-s23**2)
    sd = J/(s12*c12*s23*c23*s13*c13**2)
    # cos delta from |U_mu1|^2 = s12^2 c23^2 + c12^2 s23^2 s13^2 + 2 s12 c12 s23 c23 s13 cos d
    cd = (abs(U[1, 0])**2 - s12**2*c23**2 - c12**2*s23**2*s13**2)/(2*s12*c12*s23*c23*s13)
    return s12**2, s13**2, s23**2, np.degrees(np.arctan2(sd, cd)) % 360
g = np.arctan(np.sqrt(3.5)); target = (np.degrees(g) + 180) % 360
se = np.sqrt(2*25/1134)                       # |U_e3| = s_e/sqrt2
the = np.arcsin(se)
print('theta_e = %.4f deg, sin theta_e = %.6f = sin(th12)/sqrt7 = %.6f' % (np.degrees(the), se, 5/9/np.sqrt(7)))
def solve(thnu):
    # choose phi so that sin^2 th12 = 25/81
    f = lambda ph: pdg(R12(the, ph).conj().T @ R23(np.pi/4) @ R12(thnu))[0] - 25/81
    out = []
    phs = np.linspace(0, 2*np.pi, 721); vals = [f(p) for p in phs]
    for a, b, va, vb in zip(phs[:-1], phs[1:], vals[:-1], vals[1:]):
        if va*vb < 0: out.append(brentq(f, a, b))
    return out
for name, th in [('TBM 35.264', np.arcsin(1/np.sqrt(3))), ('BM 45', np.pi/4), ('GR 31.717', np.arctan(2/(1+np.sqrt(5)))),
                 ('HEX 30', np.pi/6), ('theta12 33.749', np.arcsin(5/9)), ('90-gamma 28.13', np.pi/2-g), ('gamma/2 30.94', g/2),
                 ('alpha/2 28.125', np.arccos(5/9)/2), ('20.705 (F,i) II', np.arcsin(1/np.sqrt(8))), ('pi/8 22.5', np.pi/8),
                 ('arctan(1/2) 26.57', np.arctan(0.5)), ('36.70 arccos(3/sqrt14)', np.arccos(3/np.sqrt(14)))]:
    for ph in solve(th):
        s12, s13, s23, d = pdg(R12(the, ph).conj().T @ R23(np.pi/4) @ R12(th))
        print('%-24s phi=%7.2f  s12^2=%.5f s13^2=%.5f s23^2=%.4f delta=%7.2f  (target %.2f)' % (name, np.degrees(ph), s12, s13, s23, d, target))
# which th_nu gives exactly delta = target?
def dgap(thnu, branch):
    sols = solve(thnu)
    if len(sols) <= branch: return np.nan
    d = pdg(R12(the, sols[branch]).conj().T @ R23(np.pi/4) @ R12(thnu))[3]
    return ((d - target + 180) % 360) - 180
for br in (0, 1):
    grid = np.radians(np.linspace(20, 50, 301)); vals = [dgap(t, br) for t in grid]
    for a, b, va, vb in zip(grid[:-1], grid[1:], vals[:-1], vals[1:]):
        if np.isfinite(va) and np.isfinite(vb) and va*vb < 0 and abs(va-vb) < 90:
            t = brentq(lambda x: dgap(x, br), a, b); print('branch', br, ': theta12_nu for delta = gamma+pi :', '%.4f deg' % np.degrees(t), ' sin^2 = %.6f' % np.sin(t)**2)
