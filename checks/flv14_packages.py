# FLV.14 (v12, 2026-11-02): the three coherent 13-block packages (A-real, C-real by explicit frames; A-complex = the registered R3).
import numpy as np
g = np.arctan(np.sqrt(3.5)); al = np.pi - 2*g
# Cartesian frame at F: z = UV axis, x = crossing, y = focus. Spin-1 states: axis n <-> real vector n;
# coherent along +-z <-> (x +- i y)/sqrt2. Flavour: e = z, mu, tau = coherent at oo and 0 (m = -+1 along z).
z, x, y = np.eye(3)[2], np.eye(3)[0], np.eye(3)[1]
e, mu, tau = z.astype(complex), (x - 1j*y)/np.sqrt(2), (x + 1j*y)/np.sqrt(2)
nv = np.cos(al)*z + np.sin(al)*x          # vacuum (IR) axis in the equatorial plane, angle alpha from UV
def rot(axis, ang, v):
    a = axis/np.linalg.norm(axis); return v*np.cos(ang) + np.cross(a, v)*np.sin(ang) + a*np.dot(a, v)*(1-np.cos(ang))
def pdg(U):
    s13 = abs(U[0, 2]); c13 = np.sqrt(1-s13**2); s12 = abs(U[0, 1])/c13; s23 = abs(U[1, 2])/c13
    c12, c23 = np.sqrt(1-s12**2), np.sqrt(1-s23**2)
    J = np.imag(U[0, 0]*U[1, 1]*np.conj(U[0, 1])*np.conj(U[1, 0]))
    cd = (abs(U[1, 0])**2 - s12**2*c23**2 - c12**2*s23**2*s13**2)/(2*s12*c12*s23*c23*s13)
    sd = J/(s12*c12*s23*c23*s13*c13**2)
    return s12**2, s13**2, s23**2, np.degrees(np.arctan2(sd, cd)) % 360, J
psi = np.arcsin(5/28)
for sgn in (+1, -1):
    nf = rot(nv, sgn*psi, y)                 # focus axis rotated about the vacuum axis (type C)
    n1 = np.cross(nv, nf)
    U = np.array([[np.vdot(f, m) for m in (n1, nv, nf)] for f in (e, mu, tau)])
    print('type C, sign %+d: s12^2=%.6f (350/1109=%.6f) s13^2=%.6f (25/1134=%.6f) s23^2=%.4f delta=%.2f J=%+.5f'
          % (sgn, *pdg(U)[:3], 350/1109, pdg(U)[1], 25/1134, ) if False else '', end='')
    s12, s13, s23, d, J = pdg(U)
    print('type C sign %+d: s12^2 = %.6f [350/1109 = %.6f], s13^2 = %.6f [25/1134 = %.6f], s23^2 = %.4f, delta = %.2f, J = %+.5f'
          % (sgn, s12, 350/1109, s13, 25/1134, s23, d, J))
psiA = np.arcsin(5/(9*np.sqrt(14)))
for sgn in (+1, -1):
    R = lambda v: rot(x, sgn*psiA, v)        # type A real: rotation about the crossing axis
    nf, nv2 = R(y), R(nv); n1 = np.cross(nv2, nf)
    U = np.array([[np.vdot(f, m) for m in (n1, nv2, nf)] for f in (e, mu, tau)])
    s12, s13, s23, d, J = pdg(U)
    print('type A real sign %+d: s12^2 = %.6f [25/81 = %.6f], s13^2 = %.6f, s23^2 = %.4f, delta = %.2f, J = %+.5f' % (sgn, s12, 25/81, s13, s23, d, J))
# JUNO 6-yr separations and DUNE/HK delta separations
print('JUNO 6 yr (sigma 0.0016): A vs C separation = %.1f sigma' % ((350/1109 - 25/81)/0.0016))
