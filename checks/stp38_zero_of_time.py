"""STP.38 (11-17). The zero of time.  tau = r/q, T = e^t = -q^4 tau/((p tau - 1)(s tau + 1)), q^2 = p + s.
f (Fricke): T o f = T.  g: T o g = q^4/T.  |T(F)| = q^2, T(F) = q^2 e^{i alpha}.  T = +q^2 at the fixed points of g, (-p +- sqrt(pm))/(ps);
T = -q^2 at the fixed points of fg, (s +- sqrt(sm))/(ps).  The four values 1, -1, e^{+-i alpha} of T/q^2 are harmonic.  sympy."""
import sympy as sp
ok = []
def check(name, cond): ok.append(bool(cond)); print(('PASS ' if cond else 'FAIL ') + name)
p, s, t = sp.symbols('p s tau', positive=True); m = p + s; q2 = m
T = lambda x: -q2**2*x/((p*x - 1)*(s*x + 1))
f = lambda x: -1/(p*s*x); g = lambda x: (1 - p*x)/(p*(s*x + 1)); fg = lambda x: g(f(x))
check('T o f = T', sp.simplify(T(f(t)) - T(t)) == 0)
check('T o g = q^4/T', sp.simplify(T(g(t))*T(t) - q2**2) == 0)
check('g, fg are involutions; g: 0 <-> 1/p, oo <-> -1/s', sp.simplify(g(g(t)) - t) == 0 and sp.simplify(fg(fg(t)) - t) == 0 and g(0) == 1/p and sp.limit(g(t), t, sp.oo) == -1/s)
F = sp.I/sp.sqrt(p*s); TF = sp.simplify(T(F))
check('|T(F)|^2 = q^4 and Re T(F)/q^2 = (s - p)/(s + p)', sp.simplify(sp.re(TF)**2 + sp.im(TF)**2 - q2**2) == 0 and sp.simplify(sp.re(TF)/q2 - (s - p)/(s + p)) == 0)
for sg, name, quad in ((1, 'g', p*s*t**2 + 2*p*t - 1), (-1, 'fg', p*s*t**2 - 2*s*t - 1)):
    roots = sp.solve(quad, t)
    h = g if sg == 1 else fg
    check('fixed points of %s solve %s and T = %s q^2 there' % (name, quad, '+' if sg == 1 else '-'),
          all(sp.simplify(h(r_) - r_) == 0 and sp.simplify(T(r_) - sg*q2) == 0 for r_ in roots))
a = sp.symbols('alpha', real=True)
z1, z2, z3, z4 = 1, -1, sp.exp(sp.I*a), sp.exp(-sp.I*a)
check('cross-ratio (1, -1; e^{i alpha}, e^{-i alpha}) = -1 for every alpha', sp.simplify(((z1 - z3)*(z2 - z4))/((z1 - z4)*(z2 - z3)) + 1) == 0)
num = {p: 2, s: 7}
check('(2,3,7): T(F) = 5 + 2 sqrt(-14) = -conj(varpi)^2', sp.simplify(TF.subs(num) - (5 + 2*sp.sqrt(14)*sp.I)) == 0 and sp.expand(-(sp.sqrt(2) - sp.sqrt(7)*sp.I)**2 - (5 + 2*sp.sqrt(14)*sp.I)) == 0)
print('%d/%d checks pass' % (sum(ok), len(ok))); assert all(ok)
