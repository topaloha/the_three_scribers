"""LNS.15: the Weil representation of SL(2, F_s) restricted to the clocks T1 = {[[a, b], [-b, a]] : a^2 + b^2 = 1}, s = 3 mod 4, s >= 7.
omega is built in the Schroedinger model on C^s from the Bruhat form g = T(a/c) D(-1/c) S0 T(d/c) (c != 0), g = D(a) T(b/a) (c = 0).
The signs and the constant of the model are not assumed: the script keeps the conventions under which omega is a homomorphism.
Checks, for s = 7, 11, 19, 23, 31, 43, 47:
 (1) omega(g)omega(h) = omega(gh) on random pairs;
 (2) tr omega(t) = -theta_quad(t) for t in T1, t != I, so omega|T1 = every character of T1 once except theta_quad; omega(-I) = -P;
 (3) the even functions (dim 2k) carry exactly the characters with chi(-I) = -1, the odd functions (dim 2k - 1) the others except theta_quad;
 (4) Q8 = <S, n>, n = [[al, be], [be, -al]], al^2 + be^2 = -1: tr omega = (4k - 1, -1, -(2/s), -(2/s), -(2/s)) on (1, -1, S, n, Sn).
 (5) s = 7: Res_Q8 omega = Reg(Q8) - 1; Q8 in Sp(1) acting on the octonions by (a, b) -> (p a p^-1, b p^-1) (Cayley-Dickson (a,b)(c,d) = (ac - d*b, da + bc*))
     is an algebra automorphism with traces (7, -1, -1, -1, -1) on Im O; diag(z, z^2, z^5) in SU(3), z = e^{2 pi i/8}, has all z^j on 1 + 3 + 3bar except z^4.
Run: python3 checks/lns15_weil_clocks.py"""
import itertools, random
import numpy as np
ok = []
def check(name, cond): ok.append(bool(cond)); print(('PASS ' if cond else 'FAIL ') + name)
random.seed(1)

def leg(a, s): a %= s; return 0 if a == 0 else (1 if pow(a, (s - 1) // 2, s) == 1 else -1)

def model(s, conv):
    e1, var, e3, e2, kap = conv
    inv2 = (s + 1) // 2
    xs = np.arange(s)
    psi = lambda t: np.exp(2j * np.pi * (t % s) / s)
    F = kap * psi(e2 * np.outer(xs, xs)) / np.sqrt(s)
    def T(b): return np.diag(psi(e1 * b * xs * xs * inv2))
    def D(a):
        M = np.zeros((s, s), complex)
        for x in range(s):
            y = (a * x) % s if var == 0 else (pow(a, s - 2, s) * x) % s
            M[x, y] = leg(a, s) ** e3
        return M
    def om(g):
        (a, b), (c, d) = g
        if c % s == 0:
            ia = pow(a, s - 2, s); return D(a % s) @ T(b * ia % s)
        ic = pow(c, s - 2, s)
        return T(a * ic % s) @ D((-ic) % s) @ F @ T(d * ic % s)
    return om

def mul(g, h, s):
    (a, b), (c, d) = g; (e, f), (k, l) = h
    return ((a*e + b*k) % s, (a*f + b*l) % s), ((c*e + d*k) % s, (c*f + d*l) % s)

def rand_sl2(s):
    while True:
        a, b, c = (random.randrange(s) for _ in range(3))
        if a: return ((a, b), (c, (1 + b*c) * pow(a, s - 2, s) % s))
        if b and c == (-pow(b, s - 2, s)) % s: return ((a, b), (c, random.randrange(s)))

def is_hom(om, s, n=60):
    for _ in range(n):
        g, h = rand_sl2(s), rand_sl2(s)
        if not np.allclose(om(g) @ om(h), om(mul(g, h, s)), atol=1e-9): return False
    return True

res = {i: True for i in range(1, 5)}
kap_law = True
for s in (7, 11, 19, 23, 31, 43, 47):
    k = (s + 1) // 4
    convs = [c for c in itertools.product((1, -1), (0, 1), (0, 1), (1, -1), (1, -1, 1j, -1j)) if is_hom(model(s, c), s, 30)]
    res[1] &= len(convs) > 0
    # with T(b) = psi(b x^2/2) and F = psi(xy)/sqrt s the constant is omega(S) = i (2/s) F; F then misses the eigenvalue -i once
    kap_law &= [c[4] for c in convs if c[0] == 1 and c[3] == 1] == [1j * leg(2, s)]
    Fm = np.exp(2j*np.pi*np.outer(np.arange(s), np.arange(s))/s)/np.sqrt(s)
    evF = np.linalg.eigvals(Fm)
    kap_law &= [int(np.sum(np.abs(evF - z) < 1e-6)) for z in (1, 1j, -1, -1j)] == [k, k, k, k - 1]
    for conv in convs:
        om = model(s, conv)
        res[1] &= is_hom(om, s)
        T1 = [((a, b), ((-b) % s, a)) for a in range(s) for b in range(s) if (a*a + b*b) % s == 1]
        I, mI = ((1, 0), (0, 1)), ((s - 1, 0), (0, s - 1))
        def power(t, n):
            r = I
            for _ in range(n): r = mul(r, t, s)
            return r
        theta = {t: (1 if power(t, (s + 1) // 2) == I else -1) for t in T1}
        tr = {t: np.trace(om(t)) for t in T1}
        Pm = np.zeros((s, s)); Pm[np.arange(s), (-np.arange(s)) % s] = 1
        res[2] &= len(T1) == s + 1 and all(abs(tr[t] - (s if t == I else -theta[t])) < 1e-9 for t in T1) and np.allclose(om(mI), -Pm)
        # (3): a generator of the cyclic T1, characters chi_j(g0^n) = e^{2 pi i j n/(s+1)}
        g0 = next(t for t in T1 if all(power(t, (s + 1) // r) != I for r in (2, 3, 5, 7, 11, 13, 17, 19, 23) if (s + 1) % r == 0))
        pw = [I]
        for _ in range(s): pw.append(mul(pw[-1], g0, s))
        Pe, Po = (np.eye(s) + Pm) / 2, (np.eye(s) - Pm) / 2
        for Pr, want in ((Pe, lambda j: j % 2 == 1), (Po, lambda j: j % 2 == 0 and j != (s + 1) // 2)):
            tv = [np.trace(om(pw[n]) @ Pr) for n in range(s + 1)]
            mult = [sum(tv[n] * np.exp(-2j*np.pi*j*n/(s + 1)) for n in range(s + 1)) / (s + 1) for j in range(s + 1)]
            res[3] &= all(abs(mult[j] - (1 if want(j) else 0)) < 1e-9 for j in range(s + 1))
        # (4): Q8 = <S, n>
        S = ((0, 1), (s - 1, 0))
        al, be = next((a, b) for a in range(s) for b in range(s) if (a*a + b*b + 1) % s == 0)
        nn = ((al, be), (be, (-al) % s))
        want = -leg(2, s)
        res[4] &= all(abs(np.trace(om(g)) - want) < 1e-9 for g in (S, nn, mul(S, nn, s))) and abs(np.trace(om(mI)) + 1) < 1e-9
check('(1) omega is a homomorphism for every s = 7..47 (all sign conventions that work give the results below); omega(S) = i (2/s) F, and F misses -i once', res[1] and kap_law)
check('(2) tr omega(t) = -theta_quad(t) on T1 minus I, tr omega(I) = s, omega(-I) = -P: omega|T1 = Reg(T1) - theta_quad', res[2])
check('(3) even functions = the 2k characters odd at -I (Fun_odd(C)); odd functions = the even ones minus theta_quad (Fun(Q) - theta_quad)', res[3])
check('(4) Q8 = <S, n>: tr omega = (4k - 1, -1, -(2/s), -(2/s), -(2/s)) on (1, -1, S, n, Sn)', res[4])

# (5) octonions
def qm(p, q):
    a1, b1, c1, d1 = p; a2, b2, c2, d2 = q
    return np.array([a1*a2 - b1*b2 - c1*c2 - d1*d2, a1*b2 + b1*a2 + c1*d2 - d1*c2, a1*c2 - b1*d2 + c1*a2 + d1*b2, a1*d2 + b1*c2 - c1*b2 + d1*a2])
cj = lambda p: p * np.array([1, -1, -1, -1])
def om_(x, y):
    a, b, c, d = x[:4], x[4:], y[:4], y[4:]
    return np.concatenate([qm(a, c) - qm(cj(d), b), qm(d, a) + qm(b, cj(c))])
Q8 = [np.array(v) for v in ([1, 0, 0, 0], [-1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 1, 0, 0])]
Q8[4] = qm(Q8[2], Q8[3])                      # classes 1, -1, i (= S), j (= n), k (= Sn)
phi = lambda p, x: np.concatenate([qm(qm(p, x[:4]), cj(p)), qm(x[4:], cj(p))])
auto = all(np.allclose(phi(p, om_(x, y)), om_(phi(p, x), phi(p, y))) for p in Q8 for x, y in [(np.random.randn(8), np.random.randn(8)) for _ in range(20)])
trs = [round(sum(phi(p, e)[i] for i, e in enumerate(np.eye(8)) if i > 0)) for p in Q8]
z = np.exp(2j*np.pi/8); ev = [1, z, z**2, z**5, z**-1, z**-2, z**-5]
missing = [j for j in range(8) if not any(abs(e - z**j) < 1e-12 for e in ev)]
check('(5) s = 7: Q8 acts on O by algebra automorphisms (a, b) -> (pap^-1, bp^-1), traces on Im O = (7, -1, -1, -1, -1) = tr omega; Z/8 in SU(3) misses only z^4',
      auto and trs == [7, -1, -1, -1, -1] and missing == [4])
print('%d/%d passed' % (sum(ok), len(ok)))
assert all(ok)
