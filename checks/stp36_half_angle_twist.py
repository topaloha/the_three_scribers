"""STP.36 (v12, 2026-11-02): the time-reversal quotient of the flow's genus-2 curve
is a twist of E0 by the half CP angle.

C: y^2 = -r(pr - q)(sr + q)(ps r^2 + q^2),  m = p + s,  rho = sqrt(p m),  K = Q(rho),
E0: y^2 = x(x^2 - 4 m x + 4 s m).
Theorem: Jac C ~ E1 x E1^sigma over K with E1 = E0^(2 q s (m + rho)), E1^sigma = E0^(2 q s (m - rho)).
Since 2(m + rho) = m (2 cos(delta/2))^2 with cos(delta) = sqrt(p/m), E1 is E0^(q s m) twisted by K(cos(delta/2)),
and E1^sigma by K(sin(delta/2)).
Corollary (part3's sign law, class (1,1)): eps(l) = (q/l) * chi4(e^{2i delta}) = (2 q m (m + rho) / l).

Checks: (1) for every prime l split in K, charpoly(Frob_l | J) = (T^2 - e1 a T + l)(T^2 - e2 a T + l),
e1 = (2qs(m+rho)/l), e2 = (2qs(m-rho)/l), a = a_l(E0);
(2) on class (1,1) the quartic-character form equals the half-angle form.
Run: python3 checks/stp36_half_angle_twist.py   (cypari2; ~1 minute)
"""
import cypari2

pari = cypari2.Pari()
pari.allocatemem(4 * 10**8)
X = pari('x')


def leg(a, l):
    return int(pari.kronecker(a % l, l))


def sqrtmod(a, l):
    return int(pari.lift(pari.sqrt(pari.Mod(a, l))))


def chi4_torus(xr, xi, l):
    """x = xr + i*xi in the norm-1 torus of F_l[i]; return x^(|T|/4) as +1/-1 (0 otherwise)."""
    if l % 4 == 1:
        i = sqrtmod(-1, l)
        v = pow((xr + i * xi) % l, (l - 1) // 4, l)
    else:
        t = pari('Mod(Mod(%d,%d)+Mod(%d,%d)*t, t^2+1)' % (xr % l, l, xi % l, l)) ** ((l + 1) // 4)
        v = pari.lift(pari.lift(t))
        if int(pari.poldegree(v)) > 0:
            return 0
        v = int(pari.polcoef(v, 0))
    return 1 if v % l == 1 else (-1 if v % l == l - 1 else 0)


def check(p, q, s, L=700):
    m = p + s
    f = pari('-x*(%d*x-%d)*(%d*x+%d)*(%d*x^2+%d)' % (p, q, s, q, p * s, q * q))
    E0 = pari.ellinit([0, -4 * m, 0, 4 * s * m, 0])
    n_twist = n_law = 0
    for l in pari.primes([5, L]):
        l = int(l)
        if (2 * p * q * s * m) % l == 0 or leg(p * m, l) != 1:
            continue
        rho = sqrtmod(p * m, l)
        a = int(pari.ellap(E0, l))
        e1, e2 = leg(2 * q * s * (m + rho), l), leg(2 * q * s * (m - rho), l)
        cp = pari.hyperellcharpoly(pari.Mod(1, l) * f)
        assert cp == (X**2 - e1 * a * X + l) * (X**2 - e2 * a * X + l), (p, q, s, l)
        n_twist += 1
        if leg(s * m, l) == 1 and ((l - 1) if l % 4 == 1 else (l + 1)) % 4 == 0:   # class (1,1)
            inv = pow(m, l - 2, l)
            c4 = chi4_torus((p - s) * inv % l, 2 * sqrtmod(p * s, l) * inv % l, l)
            assert c4 in (1, -1) and leg(q, l) * c4 == leg(2 * q * m * (m + rho), l) == e1, (p, q, s, l)
            n_law += 1
    return n_twist, n_law


if __name__ == '__main__':
    # 23 triples: the ladder k = 2..8, (1, 1, 1), and 15 off-ladder triples (p m not a square)
    triples = [(k, 2 * k - 1, 4 * k - 1) for k in range(2, 9)] + [(1, 1, 1),
        (3, 2, 1), (5, 3, 4), (2, 5, 23), (3, 4, 13), (2, 7, 11), (10, 3, 7), (13, 9, 17),
        (2, 1, 5), (3, 1, 2), (5, 2, 3), (6, 5, 19), (7, 4, 9), (2, 3, 5), (3, 5, 7), (1, 4, 6)]
    tot = [0, 0]
    for t in triples:
        a, b = check(*t, L=1200)
        tot[0] += a
        tot[1] += b
        print(t, 'split primes:', a, ' class (1,1) sign-law rows:', b)
    print('OK: twist theorem on %d split primes, sign law = half-angle form on %d rows' % tuple(tot))
