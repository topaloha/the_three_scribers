# Rational Flows of the Squaring Step: a Genus-Two Jacobian Twisted by the Half Angle

Diana Yatskova

Preprint, version 2, November 2026

## Abstract

For positive integers (p, q, s) let β(r) = −r(pr − q)(sr + q)/(psr² + q²). This is the unique rational vector field on the projective line with a repelling zero at 0, attracting zeros at r₊ = q/p and r₋ = −q/s, and Euler step r ↦ r + β(r) conjugate to z ↦ z². Its six special points 0, ∞, r₊, r₋, ±iq/√(ps) carry a (Z/2)³-cover of genus 5 whose Jacobian splits into three elliptic curves and the Jacobian J of the genus-two curve C: y² = −r(pr − q)(sr + q)(psr² + q²).

We prove that the quotient of C by the lift of the time reversal of the flow is the quadratic twist of E₀: y² = x(x² − 4mx + 4sm), m = p + s, by the element 2qs(m + √(pm)) of K = Q(√(pm)). With tan²δ = s/p one has 2(m + √(pm)) = m(2cos(δ/2))², so the two Galois-conjugate elliptic factors of J are twists of one curve by the half-angle fields K(cos δ/2) and K(sin δ/2). It follows that J is of GL₂-type with a quartic nebentypus when ps is a square, and that L(J, s) is the L-function of a twist of E₀ by a quartic Hecke character of Q(√ps) otherwise. The Frobenius polynomials of J take three shapes, indexed by the splitting of the prime in Q(√(pm), √(sm)), and a sign law for the Frobenius traces, first found experimentally as a quartic residue symbol of e^{2iδ}, becomes the half-angle formula.

The curve E₀ lies on X₀(2) at w = p/s; the exchange p ↔ s is the Fricke involution, and its fixed point is the member (1, 1, 1), whose genus-two curve is the Bolza curve. For the member (2, 3, 7) we show that J has Mordell–Weil rank 1 with an explicit generator candidate and trivial 2-part of Ш; for (3, 5, 11) the rank is 0 and Ш(E₁/K)[2] ≅ (Z/2)².

## 1. Introduction

The squaring map z ↦ z² is the simplest rational map with two superattracting fixed points and one repelling fixed point. Asking that it be the time-one Euler step of a flow on a line with a prescribed saddle and two attractors of opposite sign produces a three-parameter family of rational vector fields, written above; up to conjugation and rescaling of time the family depends on the single ratio s/p. Members of this family arise as renormalization-group flows of couplings [1], as the radial flow of circular orbits in the Schwarzschild metric (the member (1, 1, 1)), and as boundary traces of hyperbolic elements of Atkin–Lehner type on modular curves [2]. This paper studies the arithmetic that the six special points of such a flow carry.

The main results are the following.

Theorem A (Section 4). Let m = p + s, ρ = √(pm), K = Q(ρ), and assume pm is not a square. The quotient of C by the lift of the time reversal g is an elliptic curve E₁ over K with E₁ ≅ E₀^{(2qs(m + ρ))}, and J ~ E₁ × E₁^σ over K.

Theorem B (Section 5). If ps is a square, J is isogenous over Q to the abelian surface A_f of a newform f = f_{E₀} ⊗ ψ, with ψ a quartic Dirichlet character cutting out an explicit cyclic quartic field. If ps is not a square, L(J, s) = L(E₀/F ⊗ ψ_F, s) for a quartic Hecke character ψ_F of F = Q(√ps).

Corollary C (Section 5). For primes ℓ split completely in Q(√(pm), √(sm)), the Frobenius trace of J is 2ε(ℓ)a_ℓ(E₀) with ε(ℓ) = (2qm(m + ρ)/ℓ), which equals (q/ℓ) times the quartic character of e^{2iδ} on the norm-one torus of F_ℓ[i].

Section 6 places the family on X₀(2). Section 7 computes the arithmetic of the first members. Section 8 lists the numerical verifications; every statement labelled Computation is reproduced by a script named there.

## 2. The family

### 2.1 Definition

Fix positive integers p, q, s. The Möbius map z(r) = (sr + q)/(q − pr) sends r₋ ↦ 0, r₊ ↦ ∞ and 0 ↦ 1. Requiring that r ↦ r + β(r) be z ↦ z² in this coordinate gives

  β(r) = −r(pr − q)(sr + q)/(psr² + q²).

The numerator is fixed by the three zeros and the denominator by the step. The poles are ±z₀ with z₀ = iq/√(ps), and z₀² = r₊r₋ < 0. The multipliers are β′(0) = 1, β′(r±) = −1, and 1/β has residues +1, −1, −1, +1 at 0, r₊, r₋, ∞, so that

  t(r) = ln[r/((r − r₊)(r − r₋))] + const

is the time of the flow. The function w = r + z₀²/r satisfies dw/dt = −(w − w*), w* = r₊ + r₋: the flow is the lift of a linear flow through the double cover r ↦ w, branched at ±z₀.

### 2.2 Symmetry

The Möbius stabilizer of the six points S = {0, ∞, r₊, r₋, z₀, −z₀} is the Klein group V₄ = {1, f, g, fg}, where

  f(r) = z₀²/r,  g(r) = −q(pr − q)/(p(sr + q)).

The sheet exchange f preserves β. The involution g reverses it, β∘g = −g′·β, and swaps 0 ↔ r₊, ∞ ↔ r₋ and z₀ ↔ −z₀; we call it the time reversal. The fixed points of g are r = q(−p ± √(pm))/(ps). There is no element of order 4 unless p = s, when S is a regular octahedron on the Riemann sphere.

### 2.3 Homogeneity

β_{p,q,s}(qx) = q·β_{p,1,s}(x), and (p, s) ↦ (λp, λs) is a rescaling of time. Hence every scale-free invariant of the flow depends on s/p only. We write

  tan²δ = s/p,  cos δ = √(p/m),  e^{2iδ} = (p − s + 2i√(ps))/(p + s).

On the Riemann sphere normalized by |z₀| = 1 the three antipodal pairs {0, ∞}, {r₊, r₋}, {z₀, −z₀} are three axes; the third is perpendicular to the other two, and the first two meet at the angle π − 2δ.

### 2.4 The deck of the step

Proposition D. In the coordinate r the deck involution z ↦ −z of the step is

  d(r) = −q((p − s)r − 2q)/(2psr + q(p − s)).

It fixes r₊ and r₋, sends z₀ to z̄₀ and has negative determinant. Hence complex conjugation composed with d is the reflection of the upper half-plane in the geodesic with ends r₋, r₊, and d∘g is the elliptic rotation about z₀ by the angle 2δ.

Proof. Direct computation, symbolic in (p, q, s). ∎

So one step of squaring identifies the time reversal g with the rotation d∘g: the step cannot distinguish them.

## 3. The (Z/2)³-cover

Let a = −r, b = (pr − q)(sr + q), c = psr² + q². The curve X: y_a² = a, y_b² = b, y_c² = c is a (Z/2)³-cover of the r-line branched exactly over S, with four points over each branch point; by Riemann–Hurwitz it has genus 5. Its seven intermediate double covers have genera 0, 0, 0, 1, 1, 1, 2, and by the theorem of Kani and Rosen [3]

  Jac X ~ E_ab × E_bc × E_ac × J,  J = Jac C,  C: y² = abc.

Proposition 3.1. (i) E_ab is a twist of the Legendre curve with λ = −s/p, the cross-ratio of (0, ∞; r₊, r₋). (ii) E_bc and E_ac have j = 1728; up to quartic twist they are y² = x³ + ps(p + s)²x and y² = x³ + psq²x. (iii) The lifts of f, g and fg to C are defined over Q(√ps), Q(√(pm)) and Q(√(sm)) respectively. The lift of f has order 4, with square the hyperelliptic involution, so Z[i] ⊂ End(J) over Q(√ps).

Proof. (i) and (ii): the branch loci are {0, ∞, r₊, r₋}, {r₊, r₋, ±z₀} and {0, ∞, ±z₀}; the last two are harmonic quadruples because the axis of ±z₀ is perpendicular to the other two. (iii): f fixes the Weierstrass points ±z₀, so its lift squares to the hyperelliptic involution; the fields are read from the leading coefficients after moving the fixed points of each involution to 0 and ∞. ∎

When q² = p + s the curve E_bc is y² = x³ + ps·x and E_ac is its twist by q. For (2, 3, 7) these are y² = x³ + 14x, of conductor 12544 and rank 2, and y² = x³ + 126x, of rank 1; E_ab has conductor 2016 and rank 1.

## 4. The time-reversal quotient

Theorem A. Assume pm is not a square. Let ρ = √(pm), K = Q(ρ) with non-trivial automorphism σ, and E₀: y² = x(x² − 4mx + 4sm). The quotient of C by the lift of g is an elliptic curve E₁ over K with

  E₁ ≅ E₀^{(μ)},  μ = 2qs(m + ρ),

and J ~ E₁ × E₁^σ over K, with E₁^σ ≅ E₀^{(μ^σ)}, μ^σ = 2qs(m − ρ). Consequently J ~ Res_{K/Q} E₁ over Q.

Proof. Write F(r) = −r(pr − q)(sr + q)(psr² + q²). The substitution r = qu gives F(qu) = q⁵F₁(u) with F₁ the polynomial for q = 1, so C is the quadratic twist by q of the curve for (p, 1, s). Take q = 1.

Let u₁,₂ = (−p ± ρ)/(ps) be the fixed points of g and put x = (u − u₁)/(u − u₂). Then g becomes x ↦ −x, and the sextic F₁(u(x))(x − 1)⁶ is even in x, with leading coefficient F₁(u₂). Its roots are ±1 (the images of ∞ and r₋), ±t (the images of 0 and r₊) with t = u₁/u₂ = (p − ρ)/(p + ρ) < 0, and ±√t (the images of ±z₀). For the last pair: g exchanges z₀ and −z₀, so x(−z₀) = −x(z₀), and u₁u₂ = −1/(ps) = z₀² gives x(z₀)·x(−z₀) = (u₁² − z₀²)/(u₂² − z₀²) = −u₁/u₂ = −t, hence x(z₀)² = t. With X = x² the quotient by (x, y) ↦ (−x, y) is

  E₁: Y² = F₁(u₂)(X − 1)(X − t)(X − t²).

The other quotient, by (x, y) ↦ (−x, −y), is V² = F₁(u₂)·X(X − 1)(X − t)(X − t²); in X′ = 1/X it reads V′² = −t³F₁(u₂)(X′ − 1)(X′ − 1/t)(X′ − 1/t²). Since σ(t) = 1/t and F₁(u₁) = −t³F₁(u₂), this is E₁^σ, and J ~ E₁ × E₁^σ.

It remains to identify E₁. From ρ² = pm one has p ± ρ = ±(ρ/m)(m ± ρ). With α = (m + ρ)(p + ρ)/ρ, the affine map X ↦ αX − αt sends the roots {1, t, t²} to {2(m + ρ), 0, 2(m − ρ)}, the roots of x(x² − 4mx + 4sm). So the monic model of E₁ is E₀ twisted by α·F₁(u₂). A direct substitution gives

  F₁(u₂) = 2ρ(p + ρ)(m + ρ)²/(p²s³),

hence α·F₁(u₂) = 2(m + ρ)·[(p + ρ)(m + ρ)/(ps)]²·(1/s) ≡ 2s(m + ρ) modulo K^{×2}. Restoring q gives μ. ∎

Corollary A′ (half angles). Since cos δ = ρ/m,

  2(m + ρ) = m(2cos(δ/2))²,  2(m − ρ) = m(2sin(δ/2))².

So E₁ is E₀^{(qsm)} twisted by the quadratic extension K(cos(δ/2)) of K, and E₁^σ is the same curve twisted by K(sin(δ/2)) = K(cos((δ + π)/2)). The two factors differ by the twist N(μ) ≡ sm: E₁^σ ≅ E₁^{(sm)}.

Remark 4.1 (the locus q² = p + s). If m = q², then K = Q(√p), ρ = q√p and μ ≡ 2(q − √p), an element of norm 4s. The twist is by one factor of s = (q + √p)(q − √p). The same factorization gives the point G₁ = (p, pq) of infinite order on y² = x³ + ps·x, the Jacobian of the quartic y² = (pr − q)(sr + q)(psr² + q²): it lies over r* = −2q/(s − p), the second preimage of the saddle under the step. For (2, 3, 7): E₁ = E₀^{(3 − √2)} and E₁^σ = E₀^{(3 + √2)}, the twists by the two primes of Q(√2) above 7, and tan²(δ/2) = (3 − √2)/(3 + √2).

## 5. The Galois type of J

### 5.1 The Frobenius polynomials

Let χ_μ be the quadratic character of K(√μ)/K and W = Ind_K^Q χ_μ, a two-dimensional Artin representation with determinant the character of Q(√ps) (because N(μ) ≡ sm and the quadratic character of K is that of pm). Theorem A gives V_ℓ(J) ≅ V_ℓ(E₀) ⊗ W. Write a = a_ℓ(E₀) for a prime ℓ of good reduction.

Proposition 5.1. The characteristic polynomial of Frobenius at ℓ on J is

- (T² − e·aT + ℓ)², e = (μ/𝔩) = ±1, if ℓ splits in both Q(√(pm)) and Q(√(sm));
- (T² − ℓ)² + a²T², if ℓ is inert in both, that is, if ℓ splits in Q(√ps) only;
- (T² + ℓ)² − a²T², if ℓ splits in exactly one of Q(√(pm)), Q(√(sm)).

In particular the trace of Frobenius vanishes unless ℓ splits completely in Q(√(pm), √(sm)).

Proof. If ℓ splits in K as 𝔩𝔩′, the polynomial is (T² − e₁aT + ℓ)(T² − e₂aT + ℓ) with e₁ = χ_μ(𝔩), e₂ = χ_μ(𝔩′), and e₁e₂ = (N(μ)/ℓ) = (sm/ℓ). If ℓ is inert, the polynomial is P(T²) with P(X) = X² − χ_μ(ℓ)(a² − 2ℓ)X + ℓ², and χ_μ(ℓ) = N(μ)^{(ℓ−1)/2} = (sm/ℓ). ∎

The trace is zero on a set of primes of density 3/4 and equals ±2a on the remaining quarter. In the normalization by √ℓ its even moments are therefore M₂ₙ = 4ⁿ⁻¹Cₙ, with Cₙ the Catalan numbers: 1, 8, 80, 896 for n = 1, …, 4. When ps is not a square, the field of definition of the endomorphisms of J is the biquadratic field Q(√(pm), √(sm)), and the Sato–Tate group is J(E₂) in the classification of Fité, Kedlaya, Rotger and Sutherland [4].

### 5.2 Theorem B

Theorem B1 (ps a square). Let p = a², s = b², and assume m = a² + b² is not a square. Then μ^σ ≡ μ modulo K^{×2}, and L = K(√μ), defined by x⁴ − 4qm·x² + 4q²mb², is a cyclic quartic field. Consequently J ~ A_f over Q, where f = f_{E₀} ⊗ ψ and ψ is a quartic Dirichlet character cutting out L. The nebentypus of f is ψ² = χ_m, its coefficient field is Q(i), and a_ℓ(f) = ψ(ℓ)a_ℓ(E₀).

Proof. N(μ) ≡ sm ≡ m is a square in K, so μ^σ/μ ∈ K^{×2} and L/Q is Galois of degree 4. It is cyclic, because N(μ) is not a square in Q. Hence W = ψ ⊕ ψ̄ and L(J, s) = L(E₀ ⊗ ψ, s)·L(E₀ ⊗ ψ̄, s). ∎

Theorem B2 (ps not a square). The Galois closure of K(√μ) over Q has group D₄. Its quadratic subfields are K, Q(√(sm)) and F = Q(√ps), and F is the fixed field of the cyclic subgroup of order 4. Consequently W = Ind_F^Q ψ_F for a Hecke character ψ_F of F of order 4, and

  L(J, s) = L(E₀/F ⊗ ψ_F, s),

the L-function of a Hilbert modular form of parallel weight 2 over F with coefficients in Q(i).

Proof. Now μ^σ is not congruent to μ, so K(√μ, √μ^σ) has degree 8 over Q. Its quadratic subfields are generated by √(pm), √N(μ) ~ √(sm) and their product √(ps). The subgroups fixing K and Q(√(sm)) each contain two independent sign changes of √μ, √μ^σ and are Klein groups; the remaining subgroup of index 2 is cyclic and fixes F. The base change of f_{E₀} to F is automorphic, and so is its twist by ψ_F. ∎

Theorem B2 explains Proposition 3.1(iii) at the level of L-functions: Z[i] acts on J exactly over F = Q(e^χ), e^χ = √(s/p). The three shapes of Proposition 5.1 are the three types of conjugacy class of Frobenius in D₄ outside the centre of the cyclic subgroup.

Remark 5.2 (the Artin factor for (2, 3, 7)). Here K = Q(√2), μ ≡ 3 − √2, and K(√μ) is the totally real field x⁴ − 6x² + 7, of discriminant 2¹⁰·7 and Galois group D₄. So W is an even irreducible dihedral representation of conductor 896 = 2⁷·7 and determinant χ₅₆; it corresponds to a Maass form of eigenvalue 1/4, and L(J, s) is a Rankin–Selberg L-function L(f_{E₀} × W, s).

### 5.3 The sign law

Let T(F_ℓ) be the norm-one torus of F_ℓ[i], of order ℓ ∓ 1, and χ₄(x) = x^{|T|/4} its quartic character. For ℓ split completely in Q(√(pm), √(sm)) the element e^{2iδ} reduces to a point of T(F_ℓ) that is a square in T.

Corollary C. For such ℓ the Frobenius polynomial of J is (T² − tT + ℓ)² with t = ε(ℓ)a_ℓ(E₀) and

  ε(ℓ) = (q/ℓ)·χ₄(e^{2iδ}) = (2qm(m + ρ)/ℓ).

Proof. By Hilbert's Theorem 90, e^{iδ} = Y/Ȳ with Y = 1 + e^{iδ}, so the quadratic character of the torus at e^{iδ} is (N(Y)/ℓ) = (2(1 + cos δ)/ℓ), for the split and the non-split torus alike. Since χ₄(e^{2iδ}) is this quadratic character at e^{iδ} and cos δ = ρ/m, we get χ₄(e^{2iδ}) = (2m(m + ρ)/ℓ). By Theorem A the sign is (2qs(m + ρ)/ℓ), and (sm/ℓ) = 1 on this class. ∎

The law was found experimentally in the first form, on 1052 primes for 12 triples, before the twist of Theorem A was known. The proof shows that the "quartic character of the angle 2δ" is the identity 1 + cos δ = 2cos²(δ/2) composed with a quadratic twist.

## 6. The family on X₀(2)

Put w = p/s. Then

  j(E₀) = 64(4w + 1)³/w,

and the 2-isogenous curve E₀/⟨(0, 0)⟩ has j = 64(w + 4)³/w². With t = 64w these are (t + 16)³/t and (t + 256)³/t², the values j(2τ) and j(τ) for the Hauptmodul t = (η(τ)/η(2τ))²⁴ of X₀(2). So the elliptic factor of J, up to twist, is the point w = p/s of X₀(2).

Proposition 6.1. (i) The exchange p ↔ s, w ↦ 1/w, is the Fricke involution W₂ of X₀(2). On the flows it is r ↦ −r, and on the genus-two curves it is the twist by −1. (ii) The fixed points of W₂ are w = 1 (τ = i/√2, j = 8000, CM by Z[√−2]) and w = −1 (j = 1728, a degenerate member). (iii) Among rational w > 0 the curve E₀ has complex multiplication only for w = 1, 8 and 1/8, with discriminants −8, −16 and −4.

The fixed point w = 1 is the member (1, 1, 1). Its genus-two curve y² = r − r⁵ is the Bolza curve [5], whose six Weierstrass points form a regular octahedron. Here ps = 1, Theorem B1 applies with L = Q(ζ₁₆)⁺, and J ~ A_f for the CM newform f of level 64, nebentypus χ₈ and coefficient field Q(i): a_ℓ(f) = 2x for ℓ ≡ 1 (mod 8), a_ℓ(f) = 2ix for ℓ ≡ 3 (mod 8), and a_ℓ(f) = 0 for ℓ ≡ 5, 7 (mod 8), where ℓ = x² + 2y² and x ≡ 1 (mod 4). The space S₂^new(Γ₀(64), χ₈) has dimension 2 and consists of the Galois orbit of f (Computation: the Frobenius polynomials of J at the 429 odd primes below 3000).

Computation 6.2 (the locus ps = □). Write p = a², s = b² with a, b coprime, q = 1, u = a/b, and let N_u be the level of the newform f of Theorem B1, so that cond J = N_u². For the 133 values of u examined (all a, b ≤ 12 and a selection up to 64, with a² + b² not a square),

  N_u = 2^e·∏_{ℓ odd, ℓ | ab} ℓ·∏_{ℓ odd, v_ℓ(a² + b²) odd} ℓ,

where e = 6 if a and b are odd, e = 4 if b is even, and for a even e = 3, 0, 1 according as v₂(a) ≤ 2, v₂(a) = 3, v₂(a) ≥ 4. The case v₂(a) = 3 is where w = a²/b² has valuation 6 and j(E₀) = 64(4w + 1)³/w is a 2-adic unit. Examples: the levels 64, 80, 2968, 1640, 2040 and 7872 at u = 1, 1/2, 2/7, 4/5, 2/9 and 1/9. The map u ↦ j(E₀) = 64(4u² + 1)³/u² has degree 6 with ramification (2, 4), (1, 1, 2, 2), (3, 3) over ∞, 1728, 0; the u-line is a modular curve of level 4 and index 6, and the limit of the members (k, 2k − 1, 4k − 1), u = 1/2, is a rational point of it, with a form of level 80.

## 7. The first members

Throughout this section (p, q, s) = (k, 2k − 1, 4k − 1). For k = 2 this is (2, 3, 7), the unique member with q² = p + s; for k = 1 and k = 3 it is (1, 1, 3) and (3, 5, 11).

### 7.1 Conductors

Since J ~ Res_{K/Q} E₁, cond J = d_K²·N_{K/Q}(𝔣(E₁)), and Tate's algorithm over K computes it.

Computation 7.1. For k = 2, …, 40 the exponent of an odd prime ℓ in cond J is 2 if v_ℓ(m) is odd; otherwise 4 if v_ℓ(q) is odd; otherwise 3 if v_ℓ(ps) is odd; otherwise 2 if ℓ | ps; and 0 if ℓ divides none of them. For k = 2, …, 12 the exponent of 2 is 13, 12, 8, 11, 13, 12, 11, 10, 13, 12, 6, and the root number of L(J, s) is −1 exactly for k = 2, 4, 5, 7, 10.

The conductor is regular in k; nothing in the arithmetic of J distinguishes the first three members.

### 7.2 The member (1, 1, 3)

Here pm = 4 is a square and J splits over Q: J ~ E′ × E″ with E′ = [0, −1, 0, −2, 0] of conductor 96 and rank 0, and E″ = [0, 0, 0, −21, −20] of conductor 288 and rank 1, with common j-invariant 21952/9.

### 7.3 The member (2, 3, 7)

K = Q(√2) and E₁ = E₀^{(3 − √2)} with E₀: y² = x(x² − 36x + 252). The curve E₀ has minimal model y² = x³ − 180x − 432, conductor 8064 = 2⁷·3²·7, torsion Z/2 and rank 1, generated by (9, 9) on the model above; in general (m, m) lies on E₀ exactly when s − 3p = 1.

Proposition 7.2. (i) E₁ has minimal model y² = x³ + (270√2 − 495)x + (1566√2 − 2430) over K, with conductor of norm 2⁷·3⁴·7³, so cond J = 2¹³·3⁴·7³ = 227598336. (ii) The root number is −1, and L(J, 1) = 0 with L′(J, 1) = 13.0275047282 (Computation; the functional equation holds to 2⁻¹⁴⁸). (iii) The 2-Selmer group of E₁/K has dimension 3. Hence E₁(K) has rank exactly 1 and Ш(E₁/K)[2] = 0, and J(Q) has rank 1.

A point of infinite order on the model (3 − √2)y² = x(x² − 36x + 252) is

  P = (9(3 + √2)/14, −45(52 + 15√2)/196).

Its x-coordinate is 9/(2(3 − √2)). The point is not divisible by 2 in E₁(K), also after adding any 2-torsion point, and it is saturated at every odd prime up to 1000. Its canonical height is ĥ(P) = 6.5847810737, and

  L′(E₁/K, 1) = Ω·∏c_v·ĥ(P)/(|E₁(K)_tors|²·√d_K)

to 30 digits. So the Birch–Swinnerton-Dyer formula holds with |Ш| = [E₁(K) : ⟨P⟩ + torsion]², and with |Ш| = 1 if P generates.

Proof of (iii). The torsion is (Z/2)², which contributes 2 to the Selmer dimension; the image of P contributes 1; a full 2-descent over K shows that there is nothing else. ∎

### 7.4 The member (3, 5, 11)

K = Q(√42) and E₁ = E₀^{(110(14 + √42))}.

Proposition 7.3. (i) The root number is +1 and L(J, 1) = L(E₁/K, 1) = 2.6819197048 ≠ 0 (Computation). (ii) E₁ is modular [6] and has multiplicative reduction at a prime above 3; by Zhang's theorem [7] the rank of E₁(K) is 0 and Ш(E₁/K) is finite. (iii) The 2-Selmer group of E₁/K has dimension 4, while E₁(K)[2] = (Z/2)². Hence Ш(E₁/K)[2] ≅ (Z/2)², and the analytic order of Ш is 4.0000000000.

Because the Cassels–Tate pairing on an elliptic curve is alternating, a group Ш of order 4 is (Z/2)². The two non-trivial pairs of classes are represented by the 2-coverings with (d₁, d₂) = (1, 5) and (1, −ε), ε = 13 + 2√42 the fundamental unit. These statements concern E₁/K; Ш(J/Q) can differ by a power of 2, since J is only isogenous to Res_{K/Q} E₁, and the pairing on a Jacobian need not be alternating [8].

So the two members adjacent on the ladder differ in arithmetic: rank 1 with trivial Ш[2] for (2, 3, 7), rank 0 with Ш[2] = (Z/2)² for (3, 5, 11). Over Q(√42) a non-trivial Ш[2] is common for base changes of small curves from Q (13 of 20 examined), so the second fact is not exceptional.

## 8. Verification

The scripts below (Python with PARI/GP [9] through cypari2, and sympy) reproduce the computations.

| statement | test | result |
|---|---|---|
| Theorem A | Frobenius polynomial of J equals (T² − e₁aT + ℓ)(T² − e₂aT + ℓ) with e_i = (2qs(m ± ρ)/𝔩), all ℓ < 1200 split in K, 23 triples | 2117 of 2117 |
| Corollary C | quartic-character form = half-angle form = observed sign, same triples | 1178 of 1178 |
| Proposition 5.1 | the three shapes, 8 triples, ℓ < 400 | 593 of 593 |
| Theorem B1 | Gal(L) = C₄ and both Frobenius shapes, 8 cases (a, b, q), ℓ < 900 | all rows |
| Section 6, the Bolza member | Frobenius polynomials of y² = r − r⁵ against the level-64 newform, odd ℓ < 3000 | 429 of 429 |
| Proposition 3.1 | j(E_ab) = j(λ = −s/p); quartic classes of E_bc, E_ac; 9 triples | all |
| Proposition D | symbolic identities in (p, q, s) | exact |
| Computation 7.1 | Tate's algorithm over K, k = 2, …, 12 | all |
| Proposition 7.2 | point on the curve, non-divisibility, BSD quotient, 2-descent | all |
| Proposition 7.3 | L-value (12 GB of memory), 2-descent | all |

Scripts: `stp36_half_angle_twist.py`, `stp35_zi_locus_quartic.py`, `stp34_cover_factors.py`, `stp28_deck_is_ir_mirror.py`, `stp36_ladder_conductors.py`, `stp36_jacobian_point.py`, `stp36_quark_saturation.py`, `stp36_two_descent.py`, `stp36_lepton_L.py`, `stp36_half_angle_maass.py`, `stp36_quark_E0_bsd.py`, `paper_rational_flows_extra.py`. The 2-descent code was validated against PARI's `ellrank` on 218 descents over Q and on eight quadratic fields. Every L-value quoted comes with a passed check of its functional equation; an earlier evaluation by a routine that omits the conductor exponent at 2 returned a non-zero L(J, 1) for (2, 3, 7) and failed that check.

## 9. Questions

1. The exponent of 2 in cond J along the ladder follows a pattern in k modulo 16 for k ≤ 12. Is there a closed law?
2. Does P generate E₁(Q(√2)) modulo torsion? A rigorous lower bound for canonical heights over Q(√2) would settle it; the index has no prime factor up to 1000.
3. Is there a moduli interpretation of the whole (Z/2)³-cover, with the six special points as a level structure, that explains why the three quadratic subfields of Q(√(pm), √(sm)) carry the three lifts of V₄?
4. For (2, 3, 7) the pair K(cos δ/2), K(sin δ/2) has a modular shadow: the two Galois-conjugate CM newforms of weight 3 and level 56 over Q(√2), with a₃ = ±2√2, satisfy L(f⁻, 2)/L(f⁺, 2) = (5√2 − 1)/7 = (1 + √2)·tan²(δ/2). The analogous ratio for (2, 5, 23) is (505√2 − 41)/713 and does not have this form. What relates the ratio at level 56 to the twist element 3 − √2?

## References

[1] D. Yatskova, One rapidity, three observables: the CKM angle γ, the solar angle θ₁₂ and the leptonic Dirac phase from a single rational flow, preprint, version 3 (2026).

[2] D. Yatskova, The squaring step and one quadrilateral of level 14, preprint, version 2 (2026).

[3] E. Kani, M. Rosen, Idempotent relations and factors of Jacobians, Math. Ann. 284 (1989), 307–327.

[4] F. Fité, K. S. Kedlaya, V. Rotger, A. V. Sutherland, Sato–Tate distributions and Galois endomorphism modules in genus 2, Compos. Math. 148 (2012), 1390–1442.

[5] O. Bolza, On binary sextics with linear transformations into themselves, Amer. J. Math. 10 (1887), 47–70.

[6] N. Freitas, B. V. Le Hung, S. Siksek, Elliptic curves over real quadratic fields are modular, Invent. Math. 201 (2015), 159–206.

[7] S.-W. Zhang, Heights of Heegner points on Shimura curves, Ann. of Math. 153 (2001), 27–147.

[8] B. Poonen, M. Stoll, The Cassels–Tate pairing on polarized abelian varieties, Ann. of Math. 150 (1999), 1109–1149.

[9] The PARI Group, PARI/GP version 2.17, Univ. Bordeaux, 2024.

[10] J. W. S. Cassels, E. V. Flynn, Prolegomena to a Middlebrow Arithmetic of Curves of Genus 2, London Math. Soc. Lecture Note Ser. 230, Cambridge Univ. Press, 1996.

[11] K. A. Ribet, Abelian varieties over Q and modular forms, in: Modular Curves and Abelian Varieties, Progr. Math. 224, Birkhäuser, 2004, 241–261.
