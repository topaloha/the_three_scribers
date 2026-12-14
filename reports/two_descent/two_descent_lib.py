"""Complete 2-descent for E: y^2 = (x - e1)(x - e2)(x - e3), e_i in a number field K (full 2-torsion over K).

Method (all exact except the real signs, which PARI computes from exact embeddings with error control):
  * S = primes dividing 2 (e1-e2)(e1-e3)(e2-e3) (the e_i are integral), which contains every bad prime and every prime over 2.
  * K(S,2) = {x in K*/K*^2 : v_q(x) even for q not in S}: basis = torsion unit, fundamental units, the S-unit generators of
    bnfsunit, plus one element (x) = b^2 * (S-ideal) for every even cyclic factor of the S-class group (Cl_S[2]).
  * Local square classes K_v*/K_v*^2 = F_2^{n_v}: x -> (v(x) mod 2, class of the unit part in (O/p^k)*/squares) with k = 1
    (p odd) or k = 2e+1 (p | 2; a unit is a square iff it is a square mod 4p), read off ideallog on idealstar(p^k).
    Validated against PARI's nfislocalpower on random elements.
  * Local images W_v = image of E(K_v)/2E(K_v) under P -> (x - e1, x - e2) (usual modification at e1, e2):
    spanned by the 2-torsion images and the images of random points of E(K_v) (x in K with f(x) a local square).
    Every vector comes from an actual local point, so W_v is contained in the true image; the true image has dimension
    2 + [K_v:Q_2] (v | 2), 2 (v odd), 1 (v real; full 2-torsion), so stopping at that dimension gives the exact image.
    Each W_v is checked to be isotropic for the local Tate pairing <(a1,a2),(b1,b2)> = (a1,b2)_v (a2,b1)_v.
  * Sel_2 = {(d1, d2) in K(S,2)^2 : loc_v(d1, d2) in W_v for all v in S and all real v}: F_2 linear algebra.
    Computed twice: (A) with the discrete-log coordinates, (B) with Hilbert symbols only (W_v = W_v^perp), must agree.
"""
import random
import cypari2

pari = cypari2.Pari()
pari.allocatemem(2 * 10**9)
pari.set_real_precision(38)
RNG = random.Random(1)  # private generator: never touches the global random state

_mem = {}
_appr = pari('(nf, pr) -> idealappr(nf, Mat([pr, -1]))')
_solvemod = pari('(M, D, c) -> matsolvemod(M, D, c)')
_samepr = pari('(nf, p, q) -> idealhnf(nf, p) == idealhnf(nf, q)')


def same_prime(nf, p, q):
    return bool(_samepr(nf, p, q))


def member(z, name):
    f = _mem.get(name)
    if f is None:
        f = _mem[name] = pari('(z) -> z.%s' % name)
    return f(z)


# ---------------------------------------------------------------- F_2 linear algebra on Python ints (bit i = coordinate i)

def bits_to_int(bits):
    v = 0
    for i, b in enumerate(bits):
        if b:
            v |= 1 << i
    return v


def int_to_bits(v, n):
    return [(v >> i) & 1 for i in range(n)]


def f2_reduce(basis, v):
    while v:
        h = v.bit_length() - 1
        if h in basis:
            v ^= basis[h]
        else:
            return v
    return 0


def f2_add(basis, v):
    r = f2_reduce(basis, v)
    if r:
        basis[r.bit_length() - 1] = r
        return True
    return False


def f2_rank(vectors):
    basis = {}
    for v in vectors:
        f2_add(basis, v)
    return len(basis)


def f2_kernel(rows, ncols):
    """Basis (list of ints) of {z in F_2^ncols : <row, z> = 0 for every row}."""
    piv_rows = []  # list of (pivot column, row) in reduced row echelon form
    for r in rows:
        for c, pr in piv_rows:
            if (r >> c) & 1:
                r ^= pr
        if r:
            c = (r & -r).bit_length() - 1  # lowest set bit as pivot
            new = []
            for c2, pr2 in piv_rows:
                if (pr2 >> c) & 1:
                    pr2 ^= r
                new.append((c2, pr2))
            piv_rows = new + [(c, r)]
    pivots = {c: r for c, r in piv_rows}
    free = [c for c in range(ncols) if c not in pivots]
    ker = []
    for f in free:
        z = 1 << f
        for c, r in pivots.items():
            if (r >> f) & 1:
                z |= 1 << c
        ker.append(z)
    for r in rows:  # verify
        for z in ker:
            assert bin(r & z).count('1') % 2 == 0
    return ker


def f2_annihilator(vectors, n):
    """Basis of the annihilator (standard dot product) of span(vectors) in F_2^n."""
    return f2_kernel(list(vectors), n)


# ---------------------------------------------------------------- number field and places

class Field:
    def __init__(self, polstr):
        self.polstr = polstr
        self.pol = pari(polstr)
        self.deg = int(pari.poldegree(self.pol))
        self.bnf = pari.bnfinit(self.pol, 1)
        self.nf = self.bnf
        sg = member(self.bnf, 'sign')
        self.r1, self.r2 = int(sg[0]), int(sg[1])
        self.cyc = [int(c) for c in member(self.bnf, 'cyc')]

    def elt(self, s):
        """Field element from a GP expression in y."""
        if self.deg == 1:
            return pari('subst(%s, y, %s)' % (s, pari.polcoef(self.pol, 0) * -1 / pari.polcoef(self.pol, 1)))
        return pari('Mod(%s, %s)' % (s, self.polstr))

    def norm(self, x):
        return pari.nfeltnorm(self.nf, x)

    def is_square(self, x):
        if x == 0:
            return True
        if self.deg == 1:
            return bool(pari.issquare(x))
        return len(pari.nfroots(self.nf, pari('x^2') - pari.lift(x))) > 0

    def random_elt(self, B):
        if self.deg == 1:
            return pari(RNG.randint(-B, B))
        s = ' + '.join('(%d)*y^%d' % (RNG.randint(-B, B), i) for i in range(self.deg))
        return self.elt(s)

    def denom(self, x):
        return pari.denominator(pari.nfalgtobasis(self.nf, x))


class FinitePlace:
    def __init__(self, F, pr):
        self.F, self.pr = F, pr
        self.p = int(member(pr, 'p'))
        self.e = int(member(pr, 'e'))
        self.f = int(member(pr, 'f'))
        self.k = 1 if self.p != 2 else 2 * self.e + 1
        self.bid = pari.idealstar(F.nf, pari.idealpow(F.nf, pr, self.k), 2)
        self.cyc = [int(c) for c in member(self.bid, 'cyc')]
        self.even = [j for j, c in enumerate(self.cyc) if c % 2 == 0]
        self.n = 1 + len(self.even)  # dim K_v*/K_v*^2
        expected = 2 + (self.e * self.f if self.p == 2 else 0)
        assert self.n == expected, ('local dimension', self.n, expected)
        # anti-uniformizer t: v_p(t) = -1, v_q(t) >= 0 for q != p ; uniformizer varpi = 1/t
        t = _appr(F.nf, pr)
        if F.deg > 1:
            t = pari.nfbasistoalg(F.nf, t)
            if t.type() != 't_POLMOD':
                t = F.elt(str(t))
        self.t = t
        assert int(pari.nfeltval(F.nf, self.t, pr)) == -1
        self.varpi = 1 / self.t
        self.name = 'p%d' % self.p + ('' if self.e * self.f == F.deg else '(e%d,f%d,%s)' % (
            self.e, self.f, pari.nfbasistoalg(F.nf, member(pr, 'gen')[1]) if F.deg > 1 else ''))

    def dlog(self, x):
        """Coordinates of x in K_v*/K_v*^2 = F_2^n (list of bits)."""
        F = self.F
        assert x != 0
        D = F.denom(x)
        X = x * D * D  # integral, same square class
        v = int(pari.nfeltval(F.nf, X, self.pr))
        u = X * self.t ** v  # integral, v_p(u) = 0
        L = pari.ideallog(F.nf, u, self.bid)
        return [v % 2] + [int(L[j]) % 2 for j in self.even]

    def is_square(self, x):
        return not any(self.dlog(x))

    def hilbert(self, a, b):
        return int(pari.nfhilbert(self.F.nf, a, b, self.pr))

    def sample(self, roots):
        """Random x in K, distributed over the relevant v-adic scales: x = b + varpi^j r."""
        e = self.e
        b = RNG.choice([0] + list(roots))
        if b == 0:
            j = RNG.randint(-(4 * e + 6), 2 * e + 4) if self.p == 2 else RNG.randint(-6, 4)
        else:
            j = RNG.randint(0, 2 * e + 6) if self.p == 2 else RNG.randint(0, 4)
        B = 4 * self.p ** (2 * e + 2) if self.p == 2 else 4 * self.p ** 2
        r = self.F.random_elt(B)
        if r == 0:
            r = pari(1)
        return b + self.varpi ** j * r


class RealPlace:
    def __init__(self, F, i):
        self.F, self.i, self.n = F, i, 1
        self.name = 'real%d' % i

    def sign(self, x):
        if self.F.deg == 1:
            return 1 if x > 0 else -1
        return int(pari.nfeltsign(self.F.nf, x, self.i))

    def dlog(self, x):
        assert x != 0
        return [0 if self.sign(x) > 0 else 1]

    def is_square(self, x):
        return self.sign(x) > 0

    def hilbert(self, a, b):
        return -1 if (self.sign(a) < 0 and self.sign(b) < 0) else 1


# ---------------------------------------------------------------- the descent

def kummer(x, roots):
    """(x - e1, x - e2) with the usual modification at the 2-torsion points (e1, 0), (e2, 0)."""
    e1, e2, e3 = roots
    if x == e1:
        return ((e1 - e2) * (e1 - e3), e1 - e2)
    if x == e2:
        return (e2 - e1, (e2 - e1) * (e2 - e3))
    return (x - e1, x - e2)


class TwoDescent:
    def __init__(self, F, roots, seed=1, verbose=True, max_samples=20000, n_dlog_tests=40):
        RNG.seed(seed)
        self.F, self.verbose = F, verbose
        self.roots = [F.elt(str(r)) if isinstance(r, (str, int)) else r for r in roots]
        e1, e2, e3 = self.roots
        assert e1 != e2 and e1 != e3 and e2 != e3
        for r in self.roots:
            assert F.denom(r) == 1, 'roots must be integral'
        self.log = []
        # ---- S
        disc_elt = 2 * (e1 - e2) * (e1 - e3) * (e2 - e3)
        fa = pari.idealfactor(F.nf, disc_elt)
        self.S = [fa[0][i] for i in range(len(fa[0]))]
        self.places = [FinitePlace(F, pr) for pr in self.S] + [RealPlace(F, i + 1) for i in range(F.r1)]
        self.say('S: %d finite primes %s ; %d real places' % (
            len(self.S), [(pl.p, pl.e, pl.f) for pl in self.places if isinstance(pl, FinitePlace)], F.r1))
        # ---- K(S,2)
        self.basis = self.kS2_basis()
        self.n = len(self.basis)
        # ---- validate the local discrete logarithms against nfislocalpower
        for pl in self.places:
            if isinstance(pl, FinitePlace):
                self.validate_dlog(pl, n_dlog_tests)
        # ---- injectivity of localisation on K(S,2) (auxiliary primes if Cl_S has even order)
        self.aux = []
        self.make_injective()
        # ---- local images
        self.W = {}
        self.Wpts = {}
        for pl in self.places:
            self.local_image(pl, max_samples)
        # ---- Selmer group, two ways
        self.sel_A = self.selmer_dlog()
        self.sel_B = self.selmer_hilbert()
        same = (f2_rank(self.sel_A) == f2_rank(self.sel_B) == f2_rank(self.sel_A + self.sel_B))
        assert same, 'Selmer group via discrete logs and via Hilbert symbols differ'
        self.dim = len(self.sel_A)
        self.say('dim_F2 Sel_2 = %d (discrete-log and Hilbert-symbol computations agree)' % self.dim)

    def say(self, s):
        self.log.append(s)
        if self.verbose:
            print(s, flush=True)

    # -- K(S,2)
    def kS2_basis(self):
        F = self.F
        U = pari.bnfsunit(F.bnf, pari(self.S))
        tu = member(F.bnf, 'tu')
        assert int(tu[0]) % 2 == 0
        fu = list(member(F.bnf, 'fu')) if F.r1 + F.r2 > 1 else []
        gens = [self.to_elt(g) for g in [tu[1]] + fu + list(U[0])]
        clS = U[4]
        cyc = [int(c) for c in clS[1]]
        self.say('K(S,2): %d S-unit generators (incl. torsion and fundamental units); S-class group %s' % (len(gens), cyc))
        for i, d in enumerate(cyc):
            if d % 2 == 0:
                gens.append(self.cls_element(clS[2][i], d))
        # every generator has even valuation outside S
        for g in gens:
            fa = pari.idealfactor(F.nf, g)
            for i in range(len(fa[0])):
                if not any(self._same_prime(fa[0][i], q) for q in self.S):
                    assert int(fa[1][i]) % 2 == 0, 'generator with odd valuation outside S'
        exp_dim = F.r1 + F.r2 + len(self.S) + sum(1 for d in cyc if d % 2 == 0)
        assert len(gens) == exp_dim
        self.say('dim K(S,2) = r1 + r2 + |S| + dim Cl_S[2] = %d + %d + %d + %d = %d' % (
            F.r1, F.r2, len(self.S), sum(1 for d in cyc if d % 2 == 0), exp_dim))
        return gens

    def _same_prime(self, pr, q):
        return same_prime(self.F.nf, pr, q)

    def to_elt(self, g):
        """Any PARI representation of a field element -> t_POLMOD (deg > 1) or rational (deg 1)."""
        F = self.F
        if g.type() == 't_MAT':
            g = pari.nffactorback(F.nf, g)
        if g.type() == 't_COL':
            g = pari.nfbasistoalg(F.nf, g)
        if F.deg == 1:
            return pari.lift(g) if g.type() == 't_POLMOD' else g
        return g if g.type() == 't_POLMOD' else F.elt(str(g))

    def cls_element(self, g, d):
        """x with (x) = b^2 * (S-ideal), b = g^(d/2), g of order d in Cl_S."""
        F = self.F
        b2 = pari.idealpow(F.nf, g, d)
        c0 = pari.bnfisprincipal(F.bnf, b2, 0)
        cs = [pari.bnfisprincipal(F.bnf, q, 0) for q in self.S]
        cyc = member(F.bnf, 'cyc')
        M = pari.matconcat(pari(cs))
        sol = _solvemod(M, pari.Col(cyc), c0)
        assert sol.type() == 't_COL', 'b^2 is not S-principal'  # matsolvemod returns the t_INT 0 on failure
        I = b2
        for q, a in zip(self.S, sol):
            I = pari.idealmul(F.nf, I, pari.idealpow(F.nf, q, -int(a)))
        r = pari.bnfisprincipal(F.bnf, I, 1)
        assert all(int(c) == 0 for c in r[0])
        x = self.to_elt(r[1])
        self.say('  class-group element of K(S,2): %s' % x)
        return x

    # -- local discrete logs
    def validate_dlog(self, pl, ntests):
        F = self.F
        # surjectivity onto F_2^n and agreement with nfislocalpower
        basis = {}
        tests = same = diff = 0
        seen = {}  # dlog vector -> an element with that vector
        prev = None
        while tests < ntests or len(basis) < pl.n or same < ntests // 4:
            x = F.random_elt(50) * pl.varpi ** RNG.randint(-3, 3)
            if x == 0:
                continue
            d = tuple(pl.dlog(x))
            f2_add(basis, bits_to_int(d))
            # (i) x is a local square  <=>  dlog(x) = 0   (nfislocalpower is an independent PARI routine)
            assert int(pari.nfislocalpower(F.nf, pl.pr, x, 2)) == (0 if any(d) else 1), ('dlog vs nfislocalpower', pl.name, x)
            # (ii) two-sided class test: equal vectors <=> x * x' is a local square
            if d in seen:
                assert int(pari.nfislocalpower(F.nf, pl.pr, x * seen[d], 2)) == 1, ('equal dlog, different class', pl.name)
                same += 1
            else:
                for d2, x2 in list(seen.items())[:3]:
                    assert int(pari.nfislocalpower(F.nf, pl.pr, x * x2, 2)) == 0, ('different dlog, same class', pl.name)
                    diff += 1
                seen[d] = x
            # (iii) homomorphism: dlog(x * prev) = dlog(x) + dlog(prev)
            if prev is not None:
                assert tuple(pl.dlog(x * prev[0])) == tuple(a ^ b for a, b in zip(d, prev[1])), ('dlog not additive', pl.name)
            prev = (x, d)
            tests += 1
            if tests > 50 * ntests:
                raise RuntimeError('dlog not surjective at %s' % pl.name)
        self.say('  dlog at %s: dim K_v*/K_v*^2 = %d; %d random elements: square test, %d same-class and %d different-class '
                 'pairs and additivity all agree with nfislocalpower' % (pl.name, pl.n, tests, same, diff))

    def loc(self, x, places=None):
        """Concatenated localisation vector of x at the given places (default: S, real, aux)."""
        bits = []
        for pl in (places if places is not None else self.places + self.aux):
            bits += pl.dlog(x)
        return bits_to_int(bits)

    def make_injective(self):
        F = self.F
        cols = [self.loc(b) for b in self.basis]
        r = f2_rank(cols)
        q = 2
        while r < self.n:
            q = int(pari.nextprime(q + 1))
            for pr in pari.idealprimedec(F.nf, q):
                if any(self._same_prime(pr, s) for s in self.S):
                    continue
                if int(member(pr, 'p')) == 2:
                    continue
                self.aux.append(FinitePlace(F, pr))
            cols = [self.loc(b) for b in self.basis]
            r = f2_rank(cols)
            if q > 2000:
                raise RuntimeError('localisation not injective')
        self.say('localisation K(S,2) -> prod_v K_v*/K_v*^2 injective using S, real places and %d auxiliary primes' % len(self.aux))

    def global_dlog(self, x):
        """Exponent vector (int, n bits) of x in the K(S,2) basis; checks x * prod b^a is a square in K."""
        F = self.F
        # x in K(S,2)?
        fa = pari.idealfactor(F.nf, x)
        for i in range(len(fa[0])):
            if not any(self._same_prime(fa[0][i], s) for s in self.S):
                assert int(fa[1][i]) % 2 == 0, 'element not in K(S,2)'
        places = self.places + self.aux
        target = self.loc(x, places)
        # solve sum a_j loc(b_j) = target by brute linear algebra (n small): Gaussian elimination with tracking
        n = self.n
        rows = []  # (vector, combination)
        basis = {}
        for j, b in enumerate(self.basis):
            v = self.loc(b, places)
            comb = 1 << j
            while v:
                h = v.bit_length() - 1
                if h in basis:
                    v ^= basis[h][0]
                    comb ^= basis[h][1]
                else:
                    basis[h] = (v, comb)
                    break
        v, comb = target, 0
        while v:
            h = v.bit_length() - 1
            assert h in basis, 'element not in the span of the K(S,2) basis'
            v ^= basis[h][0]
            comb ^= basis[h][1]
        y = x
        for j in range(n):
            if (comb >> j) & 1:
                y = y * self.basis[j]
        assert F.is_square(y), 'global dlog: quotient is not a square'
        return comb

    def elt_from_vec(self, a):
        y = pari(1) if self.F.deg == 1 else self.F.elt('1')
        for j in range(self.n):
            if (a >> j) & 1:
                y = y * self.basis[j]
        return y

    # -- local images
    def local_image(self, pl, max_samples):
        F = self.F
        e1, e2, e3 = self.roots
        tors = [kummer(e1, self.roots), kummer(e2, self.roots), kummer(e3, self.roots)]
        n = pl.n
        basis = {}
        pts = []

        def add(pair, label):
            v = bits_to_int(pl.dlog(pair[0]) + pl.dlog(pair[1]))
            if f2_add(basis, v):
                pts.append((pair, label))

        for t, lab in zip(tors, ['T1', 'T2', 'T3']):
            add(t, lab)
        target = n
        samples = good = 0
        if isinstance(pl, FinitePlace):
            while len(basis) < target:
                samples += 1
                if samples > max_samples:
                    raise RuntimeError('local image at %s stuck at dim %d < %d' % (pl.name, len(basis), target))
                x = pl.sample(self.roots)
                if x == e1 or x == e2 or x == e3:
                    continue
                fx = (x - e1) * (x - e2) * (x - e3)
                if not pl.is_square(fx):
                    continue
                good += 1
                add(kummer(x, self.roots), 'x=%s' % x)
        assert len(basis) == target, (pl.name, len(basis), target)
        # isotropy for the local Tate pairing <(a1,a2),(b1,b2)> = (a1,b2)(a2,b1)
        vecs = [p for p, _ in pts]
        for (a1, a2) in vecs:
            for (b1, b2) in vecs:
                assert pl.hilbert(a1, b2) * pl.hilbert(a2, b1) == 1, ('W_v not isotropic', pl.name)
        self.W[pl.name] = list(basis.values())
        self.Wpts[pl.name] = pts
        self.say('  W_%s: dim %d = expected %d (%d samples, %d local points); isotropic' % (
            pl.name, len(basis), target, samples, good))

    # -- Selmer group
    def selmer_dlog(self):
        n = self.n
        rows = []
        for pl in self.places:
            nv = pl.n
            ann = f2_annihilator(self.W[pl.name], 2 * nv)
            cols = [pl.dlog(b) for b in self.basis]  # n columns of length nv
            for h in ann:
                h1 = [(h >> i) & 1 for i in range(nv)]
                h2 = [(h >> (nv + i)) & 1 for i in range(nv)]
                row = 0
                for j in range(n):
                    if sum(h1[i] * cols[j][i] for i in range(nv)) % 2:
                        row |= 1 << j
                    if sum(h2[i] * cols[j][i] for i in range(nv)) % 2:
                        row |= 1 << (n + j)
                rows.append(row)
        return f2_kernel(rows, 2 * n)

    def selmer_hilbert(self):
        n = self.n
        rows = []
        for pl in self.places:
            for (w1, w2), _ in self.Wpts[pl.name]:
                row = 0
                for j, b in enumerate(self.basis):
                    if pl.hilbert(b, w2) == -1:
                        row |= 1 << j
                    if pl.hilbert(b, w1) == -1:
                        row |= 1 << (n + j)
                rows.append(row)
        return f2_kernel(rows, 2 * n)

    def in_selmer(self, pair):
        a = self.global_dlog(pair[0])
        c = self.global_dlog(pair[1])
        z = a | (c << self.n)
        basis = {}
        for s in self.sel_A:
            f2_add(basis, s)
        return f2_reduce(basis, z) == 0, z

    def selmer_pairs(self):
        out = []
        for z in self.sel_A:
            a, c = z & ((1 << self.n) - 1), z >> self.n
            out.append((self.elt_from_vec(a), self.elt_from_vec(c)))
        return out

    def span_dim(self, zs):
        return f2_rank(zs)
