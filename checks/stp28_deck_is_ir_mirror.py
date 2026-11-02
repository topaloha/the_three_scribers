# STP.28 (v12, 2026-11-02): the deck z -> -z of the step is CP times the mirror in the IR axis; d o g = R_gamma.
import sympy as sp
p, q, s = sp.symbols('p q s', positive=True); r, t = sp.symbols('r t')
z = lambda x: (s*x + q)/(q - p*x)
d = sp.factor(sp.solve(sp.Eq(z(t), -z(r)), t)[0])
g = -q*(p*r - q)/(p*(s*r + q)); Rg = q*(p*r + q)/(p*(q - s*r))
z0 = sp.I*q/sp.sqrt(p*s)
print('d(r) =', d)
print('fixes r+, r-:', sp.simplify(d.subs(r, q/p) - q/p), sp.simplify(d.subs(r, -q/s) + q/s))
print('d(z0) + z0 =', sp.simplify(d.subs(r, z0) + z0))
d0, dinf = sp.factor(d.subs(r, 0)), sp.factor(sp.limit(d, r, sp.oo))
print('d(0) =', d0, ' d(oo) =', dinf, ' d(0)*d(oo) - z0^2 =', sp.simplify(d0*dinf - z0**2))
num, den = sp.fraction(sp.together(d)); A = sp.Poly(num, r).all_coeffs(); B = sp.Poly(den, r).all_coeffs()
print('det (num/den coefficient matrix):', sp.factor(A[0]*B[1] - A[1]*B[0]))
print('d o g == R_gamma:', sp.simplify(d.subs(r, g) - Rg) == 0, '  d o d == id:', sp.simplify(d.subs(r, d) - r) == 0)
vals = {p: 2, q: 3, s: 7}
print('(2,3,7): d(0) =', d0.subs(vals), ' d(oo) =', dinf.subs(vals), ' in tau = r/3:', (d0/3).subs(vals), (dinf/3).subs(vals))
