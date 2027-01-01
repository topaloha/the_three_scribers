# The CKM row of F7 (beta = pi/8, cos^2 gamma = 2/9) against the Standard-Model unitarity fit.
# The row fixes the apex (rho-bar, eta-bar) with no free parameter; the Standard-Model fit has (rho-bar, eta-bar, A) free.
# Exact CKM in the standard parametrization from (lambda, A, rho-bar, eta-bar). Inputs: UTfit Summer 2025 (PoS 485 (2025) 302, Table 1),
# HFLAV / PDG mixing frequencies, FLAG xi, the epsilon_K formula with c-t unitarity (Buras); theory errors stated per variant.
import numpy as np
from scipy.optimize import minimize

def ckm(lam, A, rb, eb):
    s12, s23 = lam, A*lam**2
    z = A*lam**3*(rb + 1j*eb)*np.sqrt(1 - A**2*lam**4)/(np.sqrt(1 - lam**2)*(1 - A**2*lam**4*(rb + 1j*eb)))
    s13, d = abs(z), np.angle(z)
    c12, c23, c13 = np.sqrt(1 - s12**2), np.sqrt(1 - s23**2), np.sqrt(1 - s13**2)
    e = np.exp(1j*d)
    return np.array([[c12*c13, s12*c13, s13/e],
                     [-s12*c23 - c12*s23*s13*e, c12*c23 - s12*s23*s13*e, s23*c13],
                     [s12*s23 - c12*c23*s13*e, -c12*s23 - s12*c23*s13*e, c23*c13]])

# epsilon_K, c-t unitarity: |eps| = kappa C B_K Im(l_t) { Re(l_c)[eta_cc x_c - eta_ct S(x_c,x_t)] - Re(l_t) eta_tt S(x_t) }
GF, FK, mK, mW, DMK = 1.1663788e-5, 0.1557, 0.497611, 80.369, 3.484e-15
Ceps = GF**2*FK**2*mK*mW**2/(6*np.sqrt(2)*np.pi**2*DMK)
kap, BK = 0.94, 0.763                       # kappa_eps (Buras-Guadagnoli-Isidori), B_K (UTfit Summer 2025 input)
xt, xc = (162.5/mW)**2, (1.27/mW)**2
S0 = lambda x: (4*x - 11*x**2 + x**3)/(4*(1 - x)**2) - 3*x**3*np.log(x)/(2*(1 - x)**3)
Sct = xc*(np.log(xt/xc) - 3*xt/(4*(1 - xt)) - 3*xt**2*np.log(xt)/(4*(1 - xt)**2))
ett, ect, ecc = 0.5765, 0.496, 1.87
def epsK(V):
    lt, lc = np.conj(V[2, 1])*V[2, 0], np.conj(V[1, 1])*V[1, 0]
    return kap*Ceps*BK*lt.imag*(lc.real*(ecc*xc - ect*Sct) - lt.real*ett*S0(xt))

mBs, mBd, Dmd, Dms = 5366.93, 5279.66, 0.5065, 17.765
def obs(lam, A, rb, eb):
    V = ckm(lam, A, rb, eb)
    beta = np.angle(-V[1, 0]*np.conj(V[1, 2])/(V[2, 0]*np.conj(V[2, 2])))
    gam = np.angle(-V[0, 0]*np.conj(V[0, 2])/(V[1, 0]*np.conj(V[1, 2])))
    alp = np.angle(-V[2, 0]*np.conj(V[2, 2])/(V[0, 0]*np.conj(V[0, 2])))
    return {"Vcb": abs(V[1, 2])*1e3, "Vub": abs(V[0, 2])*1e3, "Rtd": abs(V[2, 0])/abs(V[2, 1]), "epsK": epsK(V)*1e3,
            "s2b": np.sin(2*beta), "gam": np.degrees(gam), "alp": np.degrees(alp), "lam": abs(V[0, 1])}

def meas(var):
    xi, sxi = (1.216, 0.016) if var.get("xi", "2+1+1") == "2+1+1" else (1.206, 0.017)
    R = xi*np.sqrt(Dmd*mBs/(Dms*mBd))
    m = {"Vcb": (41.18, 0.76), "Vub": (3.82, 0.34), "Rtd": (R, R*np.hypot(sxi/xi, 0.5*0.0019/Dmd)),
         "epsK": (2.228, 2.228*var.get("epsK_err", 0.046)), "s2b": var.get("s2b", (0.700, 0.015)),
         "gam": var.get("gam", (65.7, 2.5)), "alp": var.get("alp", (95.0, 8.0)), "lam": (0.2250, 0.0006)}
    for k in var.get("drop", []): m.pop(k)
    return m

def chi2(p, m, fixed=None):
    lam, A, rb, eb = (p[0], p[1], p[2], p[3]) if fixed is None else (p[0], p[1], fixed[0], fixed[1])
    o = obs(lam, A, rb, eb)
    return sum(((o[k] - v)/s)**2 for k, (v, s) in m.items())

b_, g_ = np.pi/8, np.arccos(np.sqrt(2/9)); Ru = np.sin(b_)/np.sin(b_ + g_)
apex = (Ru*np.cos(g_), Ru*np.sin(g_))
print("the row's apex: rho-bar = %.5f, eta-bar = %.5f (alpha, beta, gamma = %.4f, 22.5, %.4f deg); C_eps = %.4e, S0(x_t) = %.4f" %
      (apex[0], apex[1], 180 - 22.5 - np.degrees(g_), np.degrees(g_), Ceps, S0(xt)))

def run(name, var):
    m = meas(var)
    sm = min((minimize(chi2, x0, args=(m,), method="Nelder-Mead", options={"xatol": 1e-9, "fatol": 1e-10, "maxiter": 40000})
              for x0 in ([0.225, 0.82, 0.15, 0.35], [0.225, 0.80, 0.20, 0.33])), key=lambda r: r.fun)
    th = minimize(chi2, [0.225, 0.82], args=(m, apex), method="Nelder-Mead", options={"xatol": 1e-10, "fatol": 1e-11, "maxiter": 20000})
    d = th.fun - sm.fun
    from scipy.stats import chi2 as C2, norm
    p = C2.sf(d, 2); z = norm.isf(p/2)
    ot = obs(th.x[0], th.x[1], *apex); osm = obs(*sm.x)
    pulls = "  ".join("%s %+.2f" % (k, (ot[k] - v)/s) for k, (v, s) in m.items())
    print("%-44s SM: chi2 %.2f (%d dof) at rho %.4f eta %.4f A %.4f | row: chi2 %.2f, A %.4f | dchi2 %.2f, p %.3g, %.2f sigma" %
          (name, sm.fun, len(m) - 4, sm.x[2], sm.x[3], sm.x[1], th.fun, th.x[1], d, p, z))
    print("   pulls of the row (value - data)/sigma: " + pulls)
    return d

print("\n(1) UTfit Summer 2025 inputs; eps_K theory error 4.6% (the non-parametric error of the u-t prediction); xi = 1.216(16)")
run("all constraints", {})
run("tree only (Vub, gamma, sin2beta, alpha, Vcb)", {"drop": ["Rtd", "epsK"]})
run("loop only (xi-ratio, eps_K, Vcb)", {"drop": ["Vub", "gam", "s2b", "alp"]})
print("\n(2) variants")
run("eps_K theory error 9% (c-t, eta_cc error)", {"epsK_err": 0.09})
run("xi = 1.206(17) (Nf = 2+1)", {"xi": "2+1"})
run("sin2beta 0.708(11), LHCb gamma 63.2(2.25)", {"s2b": (0.708, 0.011), "gam": (63.2, 2.25)})
run("sin2beta 0.708(11), HFLAV gamma 66.4(2.9), alpha 84.1(4.2)", {"s2b": (0.708, 0.011), "gam": (66.4, 2.9), "alp": (84.1, 4.2)})
run("without eps_K", {"drop": ["epsK"]})
run("without the xi-ratio", {"drop": ["Rtd"]})
