# The Squaring Step and One Quadrilateral of Level 14

Diana Yatskova

Preprint, version 2, November 2026

## Abstract

The rational vector field β(r) = −r(pr − q)(sr + q)/(psr² + q²) is the unique one whose time-one Euler step is conjugate to z ↦ z² with a repelling zero at 0 and attracting zeros of opposite sign. To the Frobenius π of an ordinary elliptic curve over a prime field we attach the triple (p, q, s) = (N π, −Tr π², −disc Z[π]); over F₂ there is one ordinary class up to twist, and it gives (2, 3, 7); this is the only Frobenius triple over any finite field with q² = p + s, the relation that makes it the triple (determinant, half-trace, discriminant/4) of a hyperbolic matrix. For this member the four zeros of β, in the coordinate τ = r/3, are the four cusps of X₀(14), and β is the unique Fricke-invariant field with these zeros. The repelling pair {0, ∞} and the attracting pair {1/2, −1/7} interlace; their geodesics cross at the Fricke point F = i/√14 at the angle α with cos α = 5/9. The Klein four-group of symmetries of the flow acts on the cusps as the Atkin–Lehner group, and the involution that one squaring step forgets is the mirror in the attracting geodesic.

The configuration has one parameter, γ = arctan √(7/2), and we show that it is at once the argument of the generator √2 + √−7 of the square of a prime above 3 in the genus field of K = Q(√−14), the argument of the weight-3 Hecke character of K at that prime, half the supplement of the crossing angle, and the angle whose two successive halvings generate the Hilbert class field tower K ⊂ K(e^{iγ}) ⊂ K(u(F)), where u is an explicit eta quotient with u(F) + 1/u(F) = 1 + √2. The group Γ₀(14)⁺ extended by τ ↦ −τ̄ is the reflection group of a right-angled pentagon of area π whose finite sides have sinh² = 7, 1, 7/2; among the thirteen levels for which this group is a reflection group, 14 is the only one of area π and, apart from level 3, the only one containing a hyperbolic element with (determinant, half-trace, discriminant/4) = (p, q, s) and ps equal to the level.

## 1. Introduction

Two classical objects meet in this paper. The first is the squaring map z ↦ z², the simplest dynamical system with entropy ln 2; it is the decimation step of the one-dimensional Ising chain, tanh K′ = tanh²K, and the Frobenius endomorphism of the multiplicative group in characteristic 2. The second is the modular curve X₀(14), an elliptic curve of conductor 14 with four cusps.

The link is a flow. Requiring that squaring be the Euler step of a vector field with a saddle and two attractors of opposite sign determines the field up to three integers (p, q, s) (Section 2), and the arithmetic of the bit, p = 2, singles out (2, 3, 7) (Section 3). The four zeros of this field are then the cusps of X₀(14), and everything in the configuration is governed by the ideal quadrilateral they span (Section 4). Section 5 computes the arithmetic of the centre of the quadrilateral, the CM point F = i/√14 of discriminant −56; Section 6 describes the reflection group and the Hauptmodul; Section 7 the four quaternion algebras attached to the configuration.

The elliptic and genus-two curves carried by the six special points of the flow are studied in [1]; the periods of the newform of level 14 at the CM points and along the closed geodesics of the configuration in [2]. A reading of the angles of the quadrilateral as flavour mixing parameters was proposed in [3] and is registered, with its tests, in [4]; nothing in the present paper depends on it.

Statements labelled Computation are verified by the scripts listed in Section 8.

## 2. The flow

### 2.1 Uniqueness

Let p, q, s be positive integers, r₊ = q/p, r₋ = −q/s. The Möbius map z(r) = (sr + q)/(q − pr) is the unique one with z(r₋) = 0, z(r₊) = ∞, z(0) = 1.

Proposition 2.1. The unique rational vector field β(r)∂_r for which r ↦ r + β(r) is z ↦ z² in the coordinate z is

  β(r) = −r(pr − q)(sr + q)/(psr² + q²).

Its zeros are 0, r₊, r₋, ∞ with multipliers +1, −1, −1, +1; its poles are ±z₀, z₀ = iq/√(ps), and z₀² = r₊r₋. In the coordinate z, dz/dt = z(z − 1)(pz + s)/(pz² + s), with zeros 0, 1, ∞ and W = −s/p.

The time of the flow is t = ln[r/((r − r₊)(r − r₋))] + const, and w = r + z₀²/r satisfies dw/dt = −(w − w*): the field is the lift of a linear one through the double cover r ↦ w branched at ±z₀. The cross-ratio of the four zeros is W. Every invariant of the flow that does not change under r ↦ λr and under rescaling of time is a function of s/p alone; we write tan²γ = s/p.

### 2.2 Symmetry

Proposition 2.2. The group of Möbius maps preserving the set {0, ∞, r₊, r₋, z₀, −z₀} is V₄ = {1, f, g, fg}, with f(r) = z₀²/r and g(r) = −q(pr − q)/(p(sr + q)). The map f preserves β; g and fg reverse it. In z, the deck involution d: z ↦ −z of the step satisfies d∘g = R, where R(r) = q(pr + q)/(p(q − sr)) is the elliptic rotation about z₀ by 2γ, which carries {0, ∞} to {r₊, r₋}.

So f is the exchange of the two sheets of the cover, g is a time reversal, and the step, which factors through d, cannot tell g from the rotation R.

### 2.3 The distance form of q² = p + s

Proposition 2.3. In τ = r/q let ℓ₊ and ℓ₋ be the geodesics of the upper half-plane with ends (∞, 1/p) and (0, −1/s): the two trajectories from a repelling to an attracting zero that do not cross the imaginary axis. Then the point F = i/√(ps) is the midpoint of their common perpendicular, and its distance e to each satisfies sinh e = √(s/p). Equivalently γ = gd(e), the Gudermannian of e. If g₀ is a hyperbolic matrix with integer entries, determinant p and trace 2q, then s = q² − p is a quarter of its discriminant and its translation length is 2e.

So the relation q² = p + s says that the triple is (determinant, half-trace, discriminant/4) of a hyperbolic element whose translation length is the distance between ℓ₊ and ℓ₋.

## 3. The triple (2, 3, 7)

### 3.1 The triple of a Frobenius

Let π be the Frobenius of an ordinary elliptic curve over F_ℓ, with trace a and norm ℓ. Put

  (p, q, s) = (N π, −Tr π², 4N π − (Tr π)²) = (ℓ, 2ℓ − a², 4ℓ − a²).

Then W = −s/p = (π − π̄)²/(ππ̄): the fourth zero of the flow in the coordinate z is the square of the difference of the two Frobenius points π/√ℓ, π̄/√ℓ of the unit circle, which is the Julia set of the step.

Proposition 3.1. (i) Over F₂ the ordinary curves have a = ±1, π = (±1 + √−7)/2, and the triple is (2, 3, 7), W = −7/2. (ii) ℓ = 2 is the only prime for which the ordinary Weil numbers form a single class up to sign and conjugation. (iii) Conversely, W = −7/2 arises from the Frobenius of an ordinary curve only over F₂.

Proof. (i), (ii): |a| ≤ 2√ℓ with a prime to ℓ gives a = ±1 for ℓ = 2, two classes for ℓ = 3 (a = ±1, ±2) and more for larger ℓ. (iii): over a field of cardinality Q the condition is a² = Q/2, which forces Q = 2ⁿ and, for n ≥ 3, an even trace, which is not ordinary. ∎

### 3.2 The Frobenius triple and the relation q² = p + s

By Proposition 2.3 the relation q² = p + s says that a triple is that of a hyperbolic element. The triple of a Frobenius has no reason to satisfy it.

Proposition 3.2. Let π be the Frobenius of an ordinary elliptic curve over a finite field with Q elements, of trace a. The triple (Q, 2Q − a², 4Q − a²) satisfies q² = p + s if and only if Q = 2 and a = ±1.

Proof. The relation is 4Q² − (4a² + 5)Q + a²(a² + 1) = 0. Modulo 2 it reads Q ≡ 0, so Q = 2ⁿ and a is odd. If n ≥ 2 the left side is ≡ a²(a² + 1) ≡ 2 modulo 4. So Q = 2, and then a⁴ − 7a² + 6 = 0 gives a² = 1. ∎

So the two descriptions of a triple, by a Frobenius and by a hyperbolic element, are compatible exactly once: 3² = 2 + 7.

### 3.3 Other characterizations

Proposition 3.3. Each of the following also singles out (2, 3, 7).

1. On the family (k, 2k − 1, 4k − 1) attached to the integers (1 + √−(4k − 1))/2 of trace 1 and norm k, the relation q² = p + s holds if and only if (4k − 1)(k − 2) = 0, that is, k = 2 (the case a = 1 of Proposition 3.2).
2. With p = 2 and s = 2^q − 1, the relation q² = p + s is q² − 2^q = 1, whose only solution is q = 3 (Mihăilescu).
3. (2, 3, 7) = (|F₂|, |P¹(F₂)|, |P²(F₂)|), and 14 = |E(F₈)|, 9 = |P¹(F₈)| for the ordinary curve E over F₂ of trace 1.
4. Among the squarefree levels N for which Γ₀(N)⁺ extended by τ ↦ −τ̄ is a reflection group, only N = 3 and N = 14 admit a hyperbolic element of Γ₀(N)⁺ with (det, half-trace, disc/4) = (p, q, s) and ps = N; they give (1, 2, 3) and (2, 3, 7) (Proposition 6.3).

These are different descriptions of one member of a one-parameter family, not independent confirmations of anything.

From now on (p, q, s) = (2, 3, 7), P(r) = 14r² − 15r − 9, β = −rP(r)/(14r² + 9), γ = arctan √(7/2) = 61.8745°.

## 4. The quadrilateral

### 4.1 Cusps

Theorem 4.1. In τ = r/3 the field is

  dτ/dt = −τ(2τ − 1)(7τ + 1)/(14τ² + 1).

Its zeros 0, 1/2, −1/7, ∞ are representatives of the four cusps of Γ₀(14), of widths 14, 7, 2, 1. Its poles ±i/√14 are the fixed points of the Fricke involution w₁₄: τ ↦ −1/(14τ). It is the unique rational vector field, up to scale, with simple zeros at these four points and simple poles at ±i/√14, and it is w₁₄-invariant. The function e^t = −81τ/((2τ − 1)(7τ + 1)) is w₁₄-invariant, and at F = i/√14

  e^{t(F)} = 5 + 2√−14.

Since e^t is w₁₄-invariant, the two branches of τ as a function of t are exchanged by w₁₄, and F is their branch point: the loop around the pole z₀ = 3F of the flow is the half-turn about F.

### 4.2 Interlacing and the crossing

Theorem 4.2. (i) The pairs {0, ∞} and {1/2, −1/7} interlace on the boundary; this is equivalent to r₊r₋ < 0. Their geodesics cross at F at the angle α with

  cos α = (s − p)/(s + p) = 5/9,  α = π − 2γ = 56.251°.

(ii) Going around the boundary, the cusps 0, 1/2, ∞, −1/7 carry the divisors 1, 2, 14, 7 of 14, and neighbours differ by exactly one prime: a Hamiltonian cycle of the square of isogenies E, E/C₂, E/C₁₄, E/C₇. Without the sign condition the order would be 1, 7, 2, 14.

(iii) The three non-trivial elements of V₄ are the three perfect matchings of the four cusps. They induce on the cusps the permutations of the Atkin–Lehner involutions: f that of w₁₄ (the diagonals), g and fg those of w₂ and w₇ (the two pairs of opposite sides). Only f = w₁₄ is itself an element of the normalizer; in τ, g is the matrix [[−2, 1], [14, 2]] of determinant −18 = −2·3².

(iv) Composed with complex conjugation, g and fg are the reflections in the two bisectors of the diagonals at F. These are the geodesics of the forms [14, 4, −1], with ends (−2 ± 3√2)/14, and [14, −14, −1], with ends (7 ± 3√7)/14; they are defined over Q(√2) and Q(√7), and the first makes the angle γ with the imaginary axis.

(v) Composed with complex conjugation, the deck involution d of the step is the reflection in the attracting geodesic (−1/7, 1/2). Hence R = d∘g is the product of the reflections in the attracting geodesic and in the Q(√2)-bisector, and the step retains cos α but not the orientation of the crossing.

### 4.3 Arrows

For a cusp a/c put A(a/c) = c + a√−14 ∈ Z[√−14]. Then τ − F at the cusp is A/(ic√14), and the direction in which the cusp is seen from F is A²/|A|².

Proposition 4.3. The four cusps 0, ∞, 1/2, −1/7 have arrows 1, √−14, 2 + √−14, 7 − √−14, of norms 1, 14, 18, 63 and arguments 0, π/2, γ, γ − π/2. As ideals of K = Q(√−14),

  (2 + √−14) = 𝔭₂𝔭₃²,  (7 − √−14) = 𝔭₇𝔭₃²,

where 𝔭₂, 𝔭₇ are the ramified primes and 𝔭₃ = (3, √−14 − 1). Up to sign and conjugation, these four are all the elements of Z[√−14] that generate a product of at most three of the primes above 2, 3 and 7 and are not divisible by a rational integer other than ±1.

On the attracting geodesic there are exactly two points of discriminant −56, F and F′ = [39, 10, 1], and d(F, F′) = ln(7/2) = ln |r₊/r₋|.

## 5. The arithmetic of the crossing point

Let K = Q(√−14), G = Q(√2, √−7) its genus field, H its Hilbert class field, ϖ = √2 + √−7 = 3e^{iγ} and ε = 1 + √2.

### 5.1 The class group and the angle

Proposition 5.1. Cl(K) = Z/4, generated by the class of 𝔭₃ = (3, √−14 − 1), and [𝔭₂] = [𝔭₇] = [𝔭₃]². Moreover

  (−5 + 2√−14) = 𝔭₃⁴,  −5 + 2√−14 = ϖ² = 9e^{2iγ},  5 + 2√−14 = 9e^{iα}.

So e^{t(F)} generates the fourth power of a prime above 3, 3⁴ = 5² + 14·2², and its argument is the crossing angle. The point F has form [14, 0, 1] in the principal class, and the corner Q₃ = (F − 1)/3 of the pentagon of Section 6 has form [3, −2, 5], in the class of a prime above 3; the modular polynomial Φ₃ vanishes on (j(F), j(Q₃)).

Proposition 5.2 (the Hecke character). The space S₃^new(Γ₀(56), χ₋₅₆) has dimension 14 and four Galois orbits. Two of them have CM by K, with coefficient fields Q(√2) and Q(√7): they are the theta series of the unramified Hecke characters ψ of K of infinity type z², and

  {ψ(𝔭₃), ψ(𝔭₃′)} = {√2 ± √−7} for the first,  {√7 ± √−2} for the second.

For the first, a₃ = 2√2 = 6cos γ: its Sato–Tate angle at 3 is γ. The four characters ψ with ψ(𝔭₃) ∈ {±ϖ, ±iϖ} differ by the characters of Cl(K), and Gal(G/Q) permutes the phases γ, −γ, γ + π, π − γ of the first pair simply transitively.

### 5.2 A family of fields with a class of order 4

Theorem 5.3. Let p, s be positive integers with p + s = q², q an odd prime not dividing p, and K = Q(√−ps) different from Q(i) and Q(√−3). Then q splits in K, and the element γ_e = (p − s) + 2√−ps generates 𝔮⁴ for a prime 𝔮 above q. The class of 𝔮 has order 4 if and only if neither p nor s is a square; in that case 4 divides h(K).

Proof. N(γ_e) = (p + s)² = q⁴, −ps ≡ p² (mod q) is a non-zero square, and γ_e is not divisible by q since p − s ≡ 2p. So (γ_e) = 𝔮⁴. Now γ_e = (√p + √−s)². If 𝔮² = (δ) then γ_e = ±δ², so δ = ±(√p + √−s) or ±i(√p + √−s) lies in K; taking traces, the first forces √p ∈ Q and the second √s ∈ Q. ∎

Computation: for q ≤ 31 the order is 4 in all 1454 cases with neither p nor s a square. For q = 3 the only such triples are (2, 3, 7) and its mirror (7, 3, 2), and there Cl(K) is generated by 𝔮.

### 5.3 The tower is angle halving

Theorem 5.4. (i) G = K(ϖ). In G the prime 𝔭₃ is inert, (ϖ) is the square of the prime 𝔓 above it, Cl(G) = Z/2 is generated by [𝔓], and 𝔭₃ becomes principal in H.

(ii) H = G(√(εϖ)). The unit is necessary: G(√ϖ) is ramified above 2. Also H = K(√(2√2 − 1)), because (2√2 − 1)·εϖ = ρ₀² with ρ₀ = 1 + (3√2 + √−14)/2.

(iii) Let u(τ) = η(τ)η(14τ)/(η(2τ)η(7τ)). Then u(F) = 0.531010056459569…, u(F) + 1/u(F) = 1 + √2, 1/u(F) − u(F) = √(2√2 − 1), u(F) is a root of x⁴ − 2x³ + x² − 2x + 1, and H = K(u(F)).

(iv) The number θ = ρ₀/(1/u(F) − u(F)) satisfies θ² = εϖ, |θ|² = 3ε and arg θ = γ/2. Hence

  e^{iγ/2} = ρ₀/(√(3ε)·(1/u(F) − u(F))),

and the three floors of the tower contain K ∋ e^{2iγ}, G ∋ e^{iγ}, H ∋ √(3ε)·e^{iγ/2}.

(v) h(H) = 1.

Proof. (i) follows from Proposition 5.1 and genus theory. (ii), (iii), (v) are verified with PARI: the fields G(√(εϖ)) and K(u(F)) are isomorphic to the Hilbert class field computed by class field theory, of discriminant 56⁴ and Galois group D₄ over Q. (iv) is then an identity in H, verified to 45 digits. ∎

The direction γ/2 has a meaning in the flow: on the circle of angles θ = arctan(r/|z₀|), on which f is θ ↦ θ + π/2, the time reversal g is the reflection θ ↦ γ − θ about θ = γ/2.

Proposition 5.5 (the Galois group). Gal(H/Q) = D₄ = ⟨t, σ⟩, with t the Frobenius of a prime above 3 and σ complex conjugation. The actions on the phase and on the modular unit are

| element | e^{iγ} | u(F) |
|---|---|---|
| σ | e^{−iγ} | u(F) |
| t | −e^{iγ} | a number of absolute value 1 |
| t² = [t, σ] | e^{iγ} | 1/u(F) |

The element t² is the Frobenius class of 𝔭₂ and of 𝔭₇; it generates Gal(H/G) and acts on the four points of discriminant −56 of X₀(14) as the Atkin–Lehner involution w₂.

For other members of the family of Theorem 5.3 with Cl(K) cyclic of order 2^k generated by 𝔮, the same construction, k successive square roots of γ_e each multiplied by a unit, gave H in the examples with h = 4 and h = 8 that we examined; it needs the fundamental unit of the real quadratic subfield of the genus field to have norm −1.

## 6. The reflection group

### 6.1 The pentagon

Let Γ₀(14)⁺ be the group generated by Γ₀(14) and its Atkin–Lehner involutions, and Γ* its extension by τ ↦ −τ̄.

Theorem 6.1. Γ* is generated by the reflections in the sides of the pentagon 𝒦 with vertices

  ∞,  F = i/√14,  P₇ = −1/4 + i√7/28,  Q₃ = −1/3 + i√14/42,  R = −1/2 + i√7/14,

which has right angles at the four finite vertices and area π. The vertices F and Q₃ have discriminant −56 and are fixed by involutions of type w₁₄; P₇ and R have discriminant −7 (j = −3375) and are fixed by involutions of type w₇. The finite sides a = FP₇, b = P₇Q₃, c = Q₃R have

  sinh² = 7, 1, 7/2;  e^{2a}, e^{2b}, e^{2c} = 15 + 4√14, 3 + 2√2, 8 + 3√7,

the smallest units greater than 1 of norm 1 in Z[√14], Z[√2], Z[√7], and sinh a = cosh b·sinh c. The Gudermannians of the sides are arctan √7, π/4 and γ.

Proposition 6.2 (half-turns). Γ₀(14)⁺ is the free product of the four groups of order 2 generated by the half-turns H_F, H_{P₇}, H_{Q₃}, H_R, and H_F·H_{P₇}·H_{Q₃}·H_R is τ ↦ τ + 1. The six pairwise products are hyperbolic, with (det, half-trace, disc/4) after removing scalars equal to

  F·P₇: (2, 4, 14),  P₇·Q₃: (2, 2, 2),  Q₃·R: (2, 3, 7),  F·Q₃: (1, 4, 15),  P₇·R: (1, 3, 8),  F·R: (2, 5, 23).

The first three are the translations along the sides a, b, c by twice their lengths. Only Q₃·R = 7·[[4, 3], [−14, −10]] has ps = 14. Its axis, the side c, has ends (−7 ± √7)/14; by Proposition 2.3, sinh c = √(7/2) = tan γ.

The identity 4 + √2 = (2 + √2)(3 − √2) in Z[√2] expresses the relation between the three sides: its norm is sinh²a = cosh²b·sinh²c in the form 14 = 2·7.

### 6.2 The thirteen reflective levels

The group Γ₀(N)⁺ extended by τ ↦ −τ̄ is a reflection group for N ∈ {1, 2, 3, 5, 6, 7, 10, 13, 14, 21, 30, 34, 39} (Lakeland [5]); our enumeration finds no other squarefree N ≤ 100. Their chambers are half Ford domains bounded by isometric circles of Atkin–Lehner elements [[ea, b], [Nc, ed]]; such an arc is a mirror if and only if (N/e)c divides ed² − 1.

Proposition 6.3. Let N be squarefree and let g₀ ∈ Γ₀(N)⁺ be hyperbolic of Atkin–Lehner class w_p, with determinant p and trace 2q after removing scalars, and s = q² − p. If ps = N, then p ∈ {1, 2}, and N = q² − 1 with q even or N = 2(q² − 2) with q odd. The only such N among the thirteen are N = 3, with (1, 2, 3), and N = 14, with (2, 3, 7).

Proof. An element of class w_p has the form [[pa, b], [Nc, pd]], so p divides its trace 2q; and gcd(p, q) = 1 because gcd(p, s) = 1. Hence p divides 2. The two families give N = 3, 15, 35, … and N = 14, 46, 94, …, which meet the list in 3 and 14. Both occur: [[2, 1], [3, 2]] ∈ Γ₀(3), and H_{Q₃}·H_R of Proposition 6.2. ∎

Computation 6.4. (i) The area of the chamber is (π/6)ψ(N)/2^{ω(N)}, ψ(N) = N∏(1 + 1/ℓ); in units of π, for the thirteen levels: 1/6, 1/4, 1/3, 1/2, 1/2, 2/3, 3/4, 7/6, 1, 4/3, 3/2, 9/4, 7/3. It equals π only for N = 14. (ii) The chamber is a right-angled pentagon only for N = 14.

For N = 2s with s = q² − 2 prime and q = 3, 5, 7, 9, the chamber begins at Re τ = −1/2 with the same right-angled tail: an arc of length arccosh(q/√2), which is the axis of a hyperbolic element with invariants (2, q, q² − 2), followed by an arc of length ln(1 + √2). The chamber closes after these two arcs and the Fricke arc only at q = 3; for q = 5 (N = 46) the group is no longer a reflection group.

### 6.3 The Hauptmodul

Theorem 6.5. Let g = u⁴. (i) g is a Hauptmodul of X₀(14)/⟨w₁₄⟩, and w₂ acts by g ↦ 1/g. (ii) g maps 𝒦 conformally onto the half-disk {|g| ≤ 1, Im g ≤ 0}; the cusp goes to 0, F to u(F)⁴ = 0.0795…, P₇ to 1, R to −1 and Q₃ to the point of the unit circle with 2cos(arg g) = 7 − 4√2. On the sides ∞F, a and R∞ the function g is real; on b and c it has absolute value 1. (iii) X₀(14) is the double cover v² = g⁴ − 14g³ + 19g² − 14g + 1 of the g-line, branched at the four points of discriminant −56; with T = g + 1/g, the curve y² = (T² − 4)(T² − 14T + 17) is X₀(14)/⟨w₂⟩. (iv) For the quartic character χ₄ and the genus character χ₂ of Cl(K), the Kronecker limit formula gives

  L′(0, χ₄) = −ln u(F),  L′(0, χ₂) = ln(1 + √2),

so that the relation u(F) + 1/u(F) = 1 + √2 reads 2cosh L′(0, χ₄) = exp L′(0, χ₂).

Every modular function with rational q-expansion is real at F, since q(F) = e^{−2π/√14} > 0, whereas |u(Q₃)| = 1: of the two vertices of discriminant −56, one sees the unit u as a magnitude and the other as a phase. By Proposition 5.5 they are exchanged, up to w₂, by the Frobenius t.

## 7. Four quaternion algebras

Proposition 7.1. The quaternion algebras over Q that contain K are B_b = K + Kj with j² = b, b ∈ Q^×/N(K^×). Those ramified only inside {2, 7, ∞} are exactly four: M₂(Q) (b = 1), B_{7,∞} (b = −1), B_{2,∞} (b = −3) and B_{2,7} (b = 3). They are the inner forms to which the automorphic representation of the newform of level 14 transfers.

For b < 0 the algebra has a geometric meaning: the elements of M₂(Z[√−14]) that fix the point (0, 1/√|b|) of hyperbolic 3-space up to scale are [[A, B], [−|b|B̄, Ā]], an order in B_b. The points above F and above i have B_{7,∞}; the point at height 1/√3 has B_{2,∞}.

Theorem 7.2 (embeddings into B_{7,∞}). Let 𝒪 = Z⟨1, i, (1 + j)/2, (i + k)/2⟩ be the maximal order of B_{7,∞} = (−1, −7). (i) The elements u ∈ 𝒪 with u² = −14 are ±j ± k and (±7i ± k)/2: eight optimal embeddings of Z[√−14], in four classes under 𝒪^× = {±1, ±i}. (ii) The classes are of two types: for ±j ± k the angle with the axis i is π/2, for (±7i ± k)/2 it is arctan(1/√7). (iii) Cl(K) acts on the four classes simply transitively; 𝔭₃ acts by a 4-cycle that alternates the types, and 𝔭₂, 𝔭₇ preserve the type. (iv) A prime of K above a split rational prime ℓ switches the type if and only if (ℓ/7) = −1, which is also the condition for its Frobenius to send e^{iγ} to −e^{iγ}.

So the type is the genus character χ₋₇∘N of K. Which genus has which type depends on the choice of a prime above 7 in H: there are two, lying over the two embeddings of Q(√2) into Q₇, and t exchanges them. It is therefore not determined by the CM data.

In the Hurwitz order of B_{2,∞} the elements with v² = −14 form one orbit, that of i + 2j + 3k, of 48 elements. The division algebras contain no elements of square discriminant, so the two diagonals of the quadrilateral, of discriminants 1 and 81, exist only in M₂(Q); the other three algebras see the points of discriminant −56 but not the cusps.

## 8. Verification

| statement | script | checks |
|---|---|---|
| Sections 2–4: the flow, V₄, the deck, the crossing, the Gray order, e^{t(F)} | `v12_identities.py`, `stp28_deck_is_ir_mirror.py`, `pure_theory_checks.py` | 42; symbolic; 245 |
| Propositions 2.3, 3.2, 4.3, 6.3 | `paper_quadrilateral_extra.py` | 5 |
| Theorem 5.4, Proposition 5.5 | `owed_ports_v1.py`, `obs34_bit_group.py` | 10; 11 |
| Theorem 5.3, the scan | `obs_grv_lns_owed_v1.py` | 1454 cases |
| Theorem 6.1, Proposition 6.2 | `bod25_halfturns.py`, `n1_reflective_chambers.py` | 12; 4 |
| Computation 6.4 | `bod25_area_tail.py`, `n1_reflective_chambers.py` | 4; 4 |
| Theorem 6.5 | `bod31_room_heard.py` | 40 |
| Proposition 7.1, Theorem 7.2 | `obs31_table.py`, `obs31_p3_action.py` | table; 4 |

The scripts use PARI/GP [9], sympy and mpmath.

## 9. Remarks and questions

1. The number γ appears in this paper as a crossing angle, an argument of an algebraic integer, a Sato–Tate angle and a Gudermannian of a side. By the homogeneity of Section 2 these are one number; what is not automatic is that this number, fixed by the Frobenius over F₂, is the argument of an element of small norm in the class field of the level's own CM field.

2. The cusps of a modular curve as fixed points of a renormalization flow occur in the theory of the quantum Hall effect, for levels 2 and 4 (Lütken–Ross [6], Burgess–Dolan–Lütken [7]). We have not found level 14, the field β or the angle arccos(5/9) in the literature.

3. Is there a moduli-theoretic reason for Proposition 6.3 to meet the reflective list exactly at 3 and 14? The condition ps = N says that the pole of the flow attached to a hyperbolic element is a fixed point of the Fricke involution of the same group.

4. The Kronecker-limit form of u + 1/u = 1 + √2 relates the two non-trivial L-functions of Cl(K) at s = 0. Does the half-angle formula of Theorem 5.4(iv) have an analogue at the other points of discriminant −56, where u has absolute value 1?

## References

[1] D. Yatskova, Rational flows of the squaring step: a genus-two Jacobian twisted by the half angle, preprint, version 2 (2026).

[2] D. Yatskova, The newform of level 14 at its Fricke points and along its closed geodesics: explicit Gross and Waldspurger formulae, with Maass forms, preprint, version 1 (2026).

[3] D. Yatskova, One rapidity, three observables: the CKM angle γ, the solar angle θ₁₂ and the leptonic Dirac phase from a single rational flow, preprint, version 3 (2026).

[4] D. Yatskova, A registered dictionary between one quadrilateral of level 14 and the flavour mixing parameters, preprint, version 1 (2026).

[5] G. S. Lakeland, Arithmetic reflection groups and congruence subgroups, Ph.D. thesis, University of Texas at Austin, 2012; see also Dirichlet–Ford domains and arithmetic reflection groups, Pacific J. Math. 255 (2012), 417–437.

[6] C. A. Lütken, G. G. Ross, Duality in the quantum Hall system, Phys. Rev. B 45 (1992), 11837–11845.

[7] C. P. Burgess, B. P. Dolan, Particle–vortex duality and the modular group: applications to the quantum Hall effect and other two-dimensional systems, Phys. Rev. B 63 (2001), 155309.

[8] D. A. Cox, Primes of the Form x² + ny², 2nd ed., Wiley, 2013.

[9] The PARI Group, PARI/GP version 2.17, Univ. Bordeaux, 2024.

[10] M.-F. Vignéras, Arithmétique des algèbres de quaternions, Lecture Notes in Math. 800, Springer, 1980.

[11] P. Mihăilescu, Primary cyclotomic units and a proof of Catalan's conjecture, J. reine angew. Math. 572 (2004), 167–195.
