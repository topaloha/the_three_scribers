# The Newform of Level 14 at its Fricke Points and along its Closed Geodesics: Explicit Gross and Waldspurger Formulae, with Maass Forms

Diana Yatskova

Preprint, version 1, November 2026

## Abstract

Let E = X₀(14) and K = Q(√−14), whose class group is cyclic of order 4. Both primes of the level ramify in K, so the classical Heegner hypothesis fails, and the four points of discriminant −56 on X₀(14) are the fixed points of the Fricke involution. We work out this case completely and explicitly.

(1) The central values L(E/K ⊗ χ, 1) for the trivial, quadratic and quartic characters of the class group are in the ratio 1 : 9 : 9. We compute the Gross points: the first two values are carried by the definite quaternion algebra ramified at 7, where the four optimal embeddings split by genus between two Eichler classes of unit index 2 and 1; the quartic value is carried by the algebra ramified at 2, where they split into pairs exchanged by the class of order 2.

(2) For every rational newform of level 14 and weight at most 8, and every character of the class group, the local conditions of Tunnell and Saito, in the form of Cai, Shu and Tian, decide which of the four quaternion algebras ramified inside {2, 7, ∞} carries the period; we verify this on all 21 channels.

(3) For real quadratic fields Q(√D) the same rule decides, for all 76 discriminants D < 700 that are squares modulo 56 and all narrow class characters, whether the cycle integrals of the newform along the closed geodesics of discriminant D on X₀(14) vanish, and their squares equal 2^ν√D times the central value, with ν the number of primes dividing gcd(14, D).

(4) For the 50 Maass newforms of level 14 with spectral parameter below 10, computed by Hejhal's method and matched one-to-one with the LMFDB, we determine by symmetry which forms have non-zero periods at the Fricke points, and find numerically, on all 24 non-vanishing pairs (form, character), that |P_χ|² = (√|D|/8)·L(1/2, u_K ⊗ χ)/cosh(πr), D = −56. Along the closed geodesics of discriminants 8, 28, 56 the squared cycle integral is (√D·2^{−μ}/(4π))·|Γ(1/4 + ir/2)|⁴·L(1/2, u)L(1/2, u ⊗ χ_D), μ the number of primes dividing gcd(14, D). Both are the single formula |P|² = (√|D|/4)·2^{−μ}·Λ(1/2, u_K ⊗ χ). The factor 2^{−μ} is that of Cai, Shu and Tian for holomorphic forms of weight 2; for Maass forms with ramified level primes we have not found it stated, and the computation supports it for both signs of the local character.

## 1. Introduction

The formulae of Gross [1] and Waldspurger [2] express central values of Rankin L-functions as squares of toric periods on quaternion algebras, and the theorems of Tunnell [3] and Saito [4] say on which algebra the period can be non-zero. Explicit versions exist under various hypotheses on the level N and the discriminant D: Gross–Zagier and Gross for N prime to D, Popa [5] for real quadratic fields with N and D coprime, and the general explicit formulae of Cai, Shu and Tian [6], which allow common primes and carry a factor 2^{−μ(N,D)} for them.

This paper treats one level in full: N = 14, with the fields in which 2 and 7 ramify. The motivation is the configuration studied in [7]: the four cusps of X₀(14) are the zeros of a flow whose pole is the Fricke point F = i/√14, a CM point of discriminant −56, and the sides of the fundamental pentagon of Γ₀(14)⁺ are segments of the closed geodesics of discriminants 56, 8 and 28. So the special points and cycles of [7] are exactly Heegner objects with ramified level primes.

The statements are of three kinds. Those called Proposition are proved here, from the cited theorems or by elementary arguments. Those called Computation are numerical identities, with the precision stated, reproduced by the scripts of Section 7. Several predictions were fixed in writing before the corresponding computation; where a prediction failed, we say so.

Notation. f is the newform of E = 14a1, with a₂ = −1, a₇ = +1; so f is Steinberg at 2 and 7 with Atkin–Lehner signs w₂ = +1, w₇ = −1. Cl(K) = ⟨𝔭₃⟩ ≅ Z/4, [𝔭₂] = [𝔭₇] = [𝔭₃]². χ₀, χ₂, χ₄ denote the trivial character, the genus character, and a character of order 4. The four points of discriminant −56 are

  z₁ = F = i/√14,  z₂ = w₂F,  z₃ = (−1 + F)/3,  z₄ = (1 + F)/3 = −z̄₃,

in the classes 1, 𝔭₃², 𝔭₃, 𝔭₃⁻¹. The Fricke involution w₁₄ fixes all four; w₂ and w₇ act on them as translation by the class of order 2; τ ↦ −τ̄ acts as inversion of the class.

## 2. The four algebras

The quaternion algebras over Q ramified at an even subset of {2, 7, ∞} are M₂(Q), B_{2,7}, B_{7,∞} and B_{2,∞}. Since f is Steinberg at 2 and 7, its automorphic representation transfers to all four (Jacquet–Langlands): to X₀(14); to the Shimura curve X¹⁴ of genus 1, whose Jacobian is 14a2; and to functions on the classes of Eichler orders of level 2 in B_{7,∞} and of level 7 in B_{2,∞}. Each definite algebra has two such classes, so the space of functions of mean zero is one-dimensional and spanned by the transfer φ of f.

Proposition 2.1 (the rule). Let g be a newform of level 14 with trivial character, Steinberg at 2 and 7, and χ a character of Cl(K). Let S be the set consisting of ∞, if g is holomorphic, and of those p ∈ {2, 7} with χ(𝔭_p) = a_p(g)·p^{−(k−2)/2} (that is, χ(𝔭_p) = −w_p). The root number of L(g/K ⊗ χ, s) is +1 if and only if |S| is even, and then the toric period of g for χ can be non-zero only on the algebra ramified exactly at S.

This is the theorem of Tunnell and Saito at the ramified primes, in the form of condition (ii) of [6, Theorem 1.2]. For f itself, S = {7, ∞} for χ₀ and χ₂, and S = {2, ∞} for χ₄.

## 3. The central values of E over K

### 3.1 The values

Computation 3.1. The functions L(E/K ⊗ χ, s) have degree 4, conductor 2⁷·7³ and root number +1 for all χ, and

  L(E/K ⊗ χ₀, 1) = L(E, 1)·L(E ⊗ χ₋₅₆, 1) = 0.2339650707…,
  L(E/K ⊗ χ₂, 1) = L(E ⊗ χ₋₇, 1)·L(E ⊗ χ₈, 1) = 2.1056856367…,
  L(E/K ⊗ χ₄, 1) = 2.1056856367….

The three values are in the ratio 1 : 9 : 9. The second and third L-functions are different (their values at s = 1.3 are 1.788 and 1.770).

### 3.2 The Gross points

Let B be one of the two definite algebras and R an Eichler order of the level above. An optimal embedding of Z[√−14] into R determines a class of right R-ideals (its Gross point), and Cl(K) acts on the embeddings.

Proposition 3.2. (i) In B_{7,∞} the two classes of Eichler orders of level 2 have unit groups of orders 4 and 2, so that w = |R^×/±1| = (2, 1), and φ = (−2, 1). The Gross points of the four embeddings, along the cycle 1, 𝔭₃, 𝔭₃², 𝔭₃³, lie in the classes (1, 2, 1, 2): they are separated by the genus. The periods are P₀ = −2, P₂ = ±6, P₄ = 0.

(ii) In B_{2,∞} the two classes of Eichler orders of level 7 both have w = 3, and φ = (1, −1). The Gross points lie in the classes (1, 1, 2, 2): pairs exchanged by 𝔭₃². The periods are P₀ = P₂ = 0, P₄ = 2 ± 2i.

(iii) Hence |P_χ|²/⟨φ, φ⟩, with ⟨φ, φ⟩ = Σφ_i²/w_i the norm for the mass measure, equals 4/3, 12, 12 for χ₀, χ₂, χ₄. (In both cases φ is orthogonal to the constants for that measure.)

Proof. Direct computation with the orders; the class of an embedding x is read from the edge (R, xRx⁻¹) of the Bruhat–Tits tree that x inverts. ∎

By the explicit Waldspurger formula [6, Theorems 1.8 and 1.10], L(E/K ⊗ χ, 1) is proportional to |P_χ|²/⟨φ, φ⟩ on the algebra of Proposition 2.1. So Proposition 3.2 explains the ratio L(χ₂)/L(χ₀) = 9 of Computation 3.1: it is ((2 + 1)/(2 − 1))², the arithmetic of the unit indices 2 and 1 of the two classes in B_{7,∞}. The equality L(χ₄) = L(χ₂) then says that the constant of proportionality is the same on the two definite algebras.

The split in (i) can be described without computation. In the maximal order of B_{7,∞} = (−1, −7) the embeddings of Z[√−14] are ±j ± k and (±7i ± k)/2 [7, Theorem 7.2]; those of the first kind lie in the Eichler order fixed by conjugation by 1 + i, the others do not. The class with w = 2 is the one containing Z[i].

Remark 3.3 (not a law of the family). For K = Q(√−46), also with class group Z/4, and the newform of X₀(46), the three values are in the ratio 9 : 1 : 5. The prediction that the ratio would again be 1 : q² : q² for the triple (2, 5, 23) in the notation of [7] was made before this computation, and it failed.

### 3.3 Theta series

Proposition 3.4. (i) In B_{7,∞} the theta series of the two Eichler orders of level 2 differ by 2f: for (n, 14) = 1 their representation numbers are (4σ(n) + 8a_n)/3 and (4σ(n) + 2a_n)/3. (ii) In B_{2,∞} the eight Eichler orders of level 7 contained in the Hurwitz order have the same theta series, r(n) = 3(σ(n) + a_n) for (n, 14) = 1; the two classes are exchanged by conjugation by 1 + i. In particular these orders contain no element of norm 2.

So the two classes at 7 are two different lattices whose difference is the newform, while the two classes at 2 are one lattice in two positions.

### 3.4 Higher weight

Computation 3.5. For the rational newforms of level 14 and weights 2, 4, 6, 8, the root numbers of all 21 functions L(g/K ⊗ χ, s) agree with Proposition 2.1. Forms with w₂ = w₇, that is, with Fricke sign +1, have root number −1 for every χ. For the others:

| weight | (sign a₂, sign a₇) | algebra for χ₀, χ₂ | χ₀ : χ₂ : χ₄ |
|---|---|---|---|
| 2 | (−, +) | B_{7,∞} | 1 : 9 : 9 |
| 6 | (−, +) | B_{7,∞} | 81 : 1 : 43 |
| 6 | (+, −) | B_{2,∞} | 11 : 0 : 7 |
| 8 | (+, −) | B_{2,∞} | 0 : 62 : 1 |

The Atkin–Lehner signs of the form decide which definite algebra carries the genus character and which the quartic one.

### 3.5 The two indefinite models

On X₀(14)/⟨w₂, w₇⟩, with coordinate T (T = g + 1/g in [7, Theorem 6.5]), the points of discriminant −56 lie at T = 7 ± 4√2, in Q(√2). On X¹⁴: y² = −x⁴ + 13x² − 128, with full Atkin–Lehner quotient coordinate x², they lie at x² = (13 ∓ 7√−7)/2 = −π^{±7}, π = (1 + √−7)/2, in Q(√−7). In each case the field is the 2-division field of the quotient by the fixed-point-free involution (14a2 = X₀(14)/w₂, with Δ = 2³·7⁶; 14a1 = X¹⁴/ω₇, with Δ = −2⁶·7³), and the 2-isogeny between these curves exchanges the two configurations.

## 4. Real quadratic fields: periods along closed geodesics

### 4.1 Setting

For a form Q = [14a, b, c] of discriminant D > 0 let γ_Q ∈ Γ₀(14) be its automorph and r(Q) = ∫ 2πi f(z)dz from z to γ_Q z, a period of E; write r = r⁺Ω⁺ + r⁻Ω⁻ with Ω⁺ = ω₁ the real period and Ω⁻ = 2|Im ω₂|. The numbers r^± are rational with denominator at most 2 (the period lattice of 14a1 is not rectangular). For a narrow class character ψ of Q(√D) and a residue β of b modulo 28, put R_ψ(β) = Σ ψ(A)r(Q_A), the sum over the Γ₀(14)-classes of forms with b ≡ β.

Proposition 4.1. Complex conjugation gives conj R_ψ = ψ(𝔡)R_ψ, where 𝔡 = (√D). Hence R_ψ is real or purely imaginary for every ψ, also for complex ψ: even characters are seen only in r⁺ and odd ones only in r⁻.

### 4.2 The rule and the constant

For p ∈ {2, 7} and a character ψ, call p of matrix type if p splits in Q(√D), or p ramifies and ψ(𝔭_p) = −a_p; of division type if p is inert, or p ramifies and ψ(𝔭_p) = a_p. By Tunnell–Saito the period for ψ lives on X₀(14) if both primes are of matrix type, on X¹⁴ if both are of division type, and the root number is −1 otherwise.

The cycle integrals of f are governed by formulae of Gross–Kohnen–Zagier type [14, 5].

Computation 4.2. For the 69 discriminants D < 700 that are squares modulo 56 and whose narrow class group has exponent 2, and for all genus characters, and for the remaining 7 such discriminants (305, 316, 401, 473, 505, 568, 697, with narrow class groups of orders 4 to 8) and all their narrow class characters:

(i) if the channel does not belong to X₀(14) by the rule, or its L-value vanishes, then R_ψ(β) = 0 for every β;

(ii) if it belongs to X₀(14), then for every β

  |R_ψ(β)|² = 2^ν·√D·L(f/Q(√D) ⊗ ψ, 1),  ν = #{p ∈ {2, 7} : p | D},

to 10⁻⁸; for a genus character with D = D₀D₁ the L-value is L(f ⊗ χ_{D₀}, 1)L(f ⊗ χ_{D₁}, 1).

So the rule decides the vanishing of the periods in both directions. For D = 168 both channels with non-zero L-value belong to X¹⁴, and every period on X₀(14) vanishes. Real quadratic fields in which 2 and 7 are both inert, such as Q(√5), are seen only by X¹⁴.

The case ν = 0 is Popa's theorem [5]. The factor 2 for each prime dividing gcd(14, D) is the specialization of [6, Theorem 1.8], which holds for any quadratic extension, to unramified characters at level 14. An earlier run of this computation appeared to contradict (ii) for 14 discriminants; the cause was the truncation of the half-integral coordinates r^± to integers.

### 4.3 The three sides

The geodesics of discriminants 8, 28, 56 contain the sides b, c, a of the pentagon of Γ₀(14)⁺ [7, Theorem 6.1].

Computation 4.3. The period along the geodesic of discriminant 8 is ±Ω⁺. The periods along those of discriminants 28 and 56 are purely imaginary and equal, ±(ω₁ − 2ω₂) = ±2.651i. They are governed by the splittings 28 = (−4)(−7) and 56 = (−8)(−7), and

  √|d|·L(f ⊗ χ_d, 1) = 2|Im ω₂| for d = −4, −7, −8.

The geodesic of discriminant 28 is the axis of the hyperbolic element with invariants (2, 3, 7) of [7, Proposition 6.2]. The equality of the two imaginary periods was predicted before the computation; a second prediction, that the period for discriminant 8 vanishes, was wrong.

Remark 4.4 (Eisenstein series). Replacing f by E₂(z) − tE₂(tz), t | 14, replaces the periods by differences of Rademacher symbols. By Meyer's theorem (see [17]) their ψ-sums are (1 − ψ(𝔫_t)) times a fixed multiple of L(0, ψ), with 𝔫_t the ideal of norm t; they grow linearly in √D, whereas |R_ψ| grows like D^{1/4}.

## 5. Maass forms

### 5.1 The forms

For level 1 the periods of Maass forms at CM points and along closed geodesics were related to central values by Katok and Sarnak [15].

A Maass cusp form on Γ₀(14) that is an eigenfunction of τ ↦ −τ̄ and of the Atkin–Lehner involutions, with signs (ε₀, w₂, w₇), is a function on the pentagon with Neumann or Dirichlet conditions on its sides: ε₀ on the two vertical sides, ε₀w₂ on b, ε₀w₇ on c, ε₀w₂w₇ on the Fricke arc a. We write

  u(z) = Σ_{n ≥ 1} c_n √y K_{ir}(2πny)·cos(2πnx) or sin(2πnx),  c₁ = 1,

with eigenvalue 1/4 + r².

Computation 5.1. Hejhal's method [16] on the one-cusp group Γ₀(14)⁺ with character (w₂, w₇) finds 138 eigenfunctions with 1 ≤ r ≤ 10, counted in each of the eight symmetry classes in which they occur; 50 are newforms of level 14, the rest come from levels 7, 2 and 1. The newforms satisfy c₂ = −w₂/√2, c₇ = −w₇/√7 and the Hecke relations to 10⁻⁷. They coincide one-to-one, in r (to 5·10⁻⁸), parity and Fricke sign, with the 50 forms of level 14 in the LMFDB [8], as do the old forms with those of levels 1, 2, 7. The smallest spectral parameter of a newform is r = 1.794165 (odd, w₂ = −1, w₇ = +1).

One form of this list, r = 9.354068 (even, Fricke sign +1), is in the LMFDB and is reproduced by our computation with all Hecke relations to 10⁻¹⁰, but we did not find it in the archive accompanying [9].

### 5.2 Which forms are seen at the Fricke points

Proposition 5.2. Let u be a newform with signs (ε₀, w₂, w₇). Then u(z_j) = w₂w₇u(z_j) for all j, u(z₁) = ε₀u(z₁), u(z₂) = w₂u(z₁), and u(z₄) = w₂u(z₃) = ε₀u(z₃). Consequently, with P_χ = Σ χ(A)u(z_A):

| (ε₀, w₂, w₇) | newforms, r < 10 | values | periods |
|---|---|---|---|
| (+, +, +) | 6 | u(z₁) = u(z₂), u(z₃) = u(z₄) | P₀ = 2(u(z₁) + u(z₃)), P₂ = 2(u(z₁) − u(z₃)), P₄ = 0 |
| (+, −, −) | 8 | u(z₂) = −u(z₁), u(z₃) = u(z₄) = 0 | P₄ = 2u(z₁), P₀ = P₂ = 0 |
| (−, −, −) | 4 | u(z₁) = u(z₂) = 0, u(z₄) = −u(z₃) | P₄ = 2i·u(z₃), P₀ = P₂ = 0 |
| (−, +, +) | 6 | all zero | none |
| w₂ ≠ w₇ | 26 | all zero | none |

Proof. w₁₄ fixes each z_j; w₂ and w₇ translate by the class of order 2; τ ↦ −τ̄ fixes z₁, z₂ and exchanges z₃, z₄. ∎

Equivalently, a vertex of the pentagon sees a form only if both sides through it carry the Neumann condition: F lies between sides with signs ε₀ and ε₀w₂w₇, and z₃ between sides with signs ε₀w₂ and ε₀w₇. Numerically no value permitted by the table vanishes: the zeros are below 10⁻⁸ of the root mean square of u, the 18 others of order 1.

The root numbers are ε(u) = (−1)^δ w₂w₇, ε(u ⊗ χ₋₅₆) = (−1)^δ, ε(u ⊗ χ₋₇) = (−1)^δ w₂, ε(u ⊗ χ₈) = (−1)^δ w₇, with δ = 0, 1 for even, odd forms. Proposition 2.1 without the place ∞ gives: the channel χ belongs to X₀(14) if w_p = χ(𝔭_p) for p = 2 and 7, to X¹⁴ if w_p = −χ(𝔭_p) for both, and has root number −1 otherwise. The table agrees with this: for (+, −, −) forms the genus channels have root number +1 and vanishing period on X₀(14), so they belong to X¹⁴; for (−, +, +) forms each degree-2 factor has root number −1.

### 5.3 The ratio test

For the six (+, +, +) forms, r = 2.2901, 5.0307, 6.7163, 6.7750, 7.9870, 9.4756, the measured (P₂/P₀)² are 0.2210, 416.76, 15.957, 0.000039, 58.117, 5.8897.

Computation 5.3. With the coefficients c_n, n ≤ 2100, obtained by Fourier inversion of the computed forms, the four L-functions L(s, u ⊗ χ_d), d = 1, −56, −7, 8, of conductors 14, 3136, 98, 448, satisfy their functional equations numerically, and

  (P₂/P₀)² = L(1/2, u ⊗ χ₋₇)L(1/2, u ⊗ χ₈)/(L(1/2, u)L(1/2, u ⊗ χ₋₅₆))

for all six forms, to a relative precision of 2·10⁻⁵. The equality with local factor 1 was fixed before the L-values were computed. The near-vanishing of P₂ at r = 6.7750 is the small value L(1/2, u ⊗ χ₋₇) = 0.0039.

### 5.4 The constant

Let L(s, u_K ⊗ χ) be the Rankin L-function of degree 4, of conductor 56²·14 = 43904 and archimedean factor Γ_C(s + ir)Γ_C(s − ir), whose Euler factor at p = 2, 7 is (1 − c_pχ(𝔭_p)p^{−s})⁻¹.

Computation 5.4. For the 24 pairs (u, χ) with non-zero period — six forms with χ₀ and χ₂, eight (+, −, −) and four (−, −, −) forms with χ₄ —

  |P_χ|²·cosh(πr)/L(1/2, u_K ⊗ χ) = √14/4 = 0.9354143…

The genus pairs give this value to 2.4·10⁻⁷ for r < 7 and to 2·10⁻⁵ up to r = 9.5. The quartic pairs give it to 4·10⁻¹¹ for the four forms with r < 5.3, to 10⁻⁸ for r = 6.35 and 7.07, and within 5·10⁻³ for the six forms with r > 7.1, where the degree-4 values computed from double-precision eigenfunctions are accurate only to about 10⁻³. That the constant is the same for all forms and for both kinds of character was fixed before the computation; its value was read off afterwards.

Translated to the normalization c₁ = 1 used here, the formula of Zhang as stated by Liu, Masri and Young [10, (3.1)–(3.3)] for a Maass newform of prime level split in K gives |P_χ|²cosh(πr)/L = √|D|/2. With D = −56 the observed constant is √|D|/8 = (√|D|/2)·2^{−2}: the factor 2^{−μ(N,D)} of [6, Theorem 1.2], with μ = 2 primes dividing gcd(14, 56). Reference [6] states that factor for holomorphic newforms of weight 2. For Maass forms with level primes ramified in K we have not found a statement in the literature; Computation 5.4 is numerical evidence for it, and shows that the local factor is the same in the two cases χ(𝔭_p) = w_p = +1 (genus characters, (+, +, +) forms) and χ(𝔭_p) = w_p = −1 (the quartic character, (·, −, −) forms).

The phase of P₄ is 0 for even and π/2 for odd forms: the periods carry no angle beyond the values of the character.

### 5.5 Closed geodesics

Let I_D(u) be the integral of u with respect to arc length along the closed geodesic of the form [14, 8, 1], [14, 14, 3], [14, 0, −1] for D = 8, 28, 56; these geodesics run four times along the sides b, c, a.

Computation 5.5. (i) For each D, I_D(u) ≠ 0 exactly for the six (+, +, +) forms; for the other 44 newforms it vanishes to 10⁻⁹. (ii) For the (+, +, +) forms

  I_D(u)² = C_D·|Γ(1/4 + ir/2)|⁴·L(1/2, u)·L(1/2, u ⊗ χ_D),

with C₈ = 0.112539554, C₂₈ = 0.105271101, C₅₆ = 0.148875824, constant over the forms to 8·10⁻⁷. (iii) C_D = √D·2^{−μ}/(4π) to 1.3·10⁻⁷, with μ = 1 for D = 8 and μ = 2 for D = 28, 56.

Statements (i) and (ii) were fixed before the computation; (iii) was observed. Because arc length does not see orientation, the two narrow classes of discriminant 28 give the same integral, and the channels (−4)(−7) and (−8)(−7), which carry the periods of the holomorphic form in Computation 4.3, are invisible to Maass forms. For the (+, −, −) forms the values L(1/2, u)L(1/2, u ⊗ χ_D) are non-zero for D = 28 and 56 while I_D = 0: both level primes are of division type, and these channels belong to X¹⁴.

### 5.6 One formula

With Λ(s, u_K ⊗ χ) the completed L-function, Computations 5.4 and 5.5 are the same statement:

  |P_χ(u)|² = (√|D|/4)·2^{−μ(14, D)}·Λ(1/2, u_K ⊗ χ),

for the CM points of discriminant −56, where the archimedean factor is Γ_C(1/2 + ir)Γ_C(1/2 − ir) = 2/cosh(πr), and for the closed geodesics of discriminants 8, 28, 56, where it is |Γ_R(1/2 + ir)|⁴ = |Γ(1/4 + ir/2)|⁴/π. The real quadratic case is that of Martin and Whitehouse [11]; we have not compared constants with it term by term.

## 6. Questions

1. Prove the formula of Section 5.6 for Maass newforms of squarefree level N and fundamental discriminants D sharing μ primes with N, for both signs χ(𝔭_p) = ±w_p. It should follow from the local computations of [6] and [12].
2. The channels assigned to X¹⁴ have non-zero L-values (for instance L = 2.4986 for χ₀ and the (+, −, −) form with r = 2.8467). Compute Maass forms on the Shimura curve X¹⁴ and test the same formula there.
3. Is there a conceptual reason for the equal values √|d|·L(f ⊗ χ_d, 1) at d = −4, −7, −8?

## 7. Verification

| statement | script | result |
|---|---|---|
| Computation 3.1, Remark 3.3 | `bod31_tone_channels.py` | 7 of 7 |
| Proposition 3.2 | `bod31_gross_points.py` | 6 of 6 |
| Proposition 3.4 | `bod31_class_echoes.py` | 7 of 7 |
| Computation 3.5 | `bod31_overtones.py` | 6 of 6 |
| Section 3.5 | `bod31_twin_listeners.py` | 8 of 8 |
| Computation 4.2 | `bod32_real_tori_rule.py`, `bod32_gkz_constant.py`, `bod32_class_characters.py` | 4, 4, 6 |
| Computation 4.3, Remark 4.4 | `n13_geodesic_periods.py`, `bod32_eisenstein_twin.py` | 8, 4 |
| Computation 5.1 | `bod34_room_tones.py`, `bod34_lmfdb_validation.py` | 5, 2 |
| Proposition 5.2 | `bod31_maass_listeners.py` | 7 of 7 |
| Computation 5.3 | `bod31_waldspurger_L.py` | 6 of 6 |
| Computation 5.4 | `bod31_quartic_channel.py` | 4 of 4 |
| Computation 5.5 | `bod32_maass_geodesics.py` | 8 of 8 |

The scripts use PARI/GP [13], numpy and mpmath. PARI values are read as exact rationals. Every L-value is accepted only with a numerical check of its functional equation, and the precision claims above apply to the forms for which that check holds to at least 15 bits.

## References

[1] B. H. Gross, Heights and the special values of L-series, in: Number Theory (Montreal, 1985), CMS Conf. Proc. 7, Amer. Math. Soc., 1987, 115–187.

[2] J.-L. Waldspurger, Sur les valeurs de certaines fonctions L automorphes en leur centre de symétrie, Compos. Math. 54 (1985), 173–242.

[3] J. B. Tunnell, Local ε-factors and characters of GL(2), Amer. J. Math. 105 (1983), 1277–1307.

[4] H. Saito, On Tunnell's formula for characters of GL(2), Compos. Math. 85 (1993), 99–108.

[5] A. A. Popa, Central values of Rankin L-series over real quadratic fields, Compos. Math. 142 (2006), 811–866.

[6] L. Cai, J. Shu, Y. Tian, Explicit Gross–Zagier and Waldspurger formulae, Algebra Number Theory 8 (2014), 2523–2572.

[7] D. Yatskova, The squaring step and one quadrilateral of level 14, preprint, version 2 (2026).

[8] The LMFDB Collaboration, The L-functions and Modular Forms Database, https://www.lmfdb.org, 2026.

[9] A. Seymour-Howell, Rigorous computation of Maass cusp forms of squarefree level, arXiv:2201.08760.

[10] S.-C. Liu, R. Masri, M. P. Young, Subconvexity and equidistribution of Heegner points in the level aspect, Compos. Math. 149 (2013), 1150–1174.

[11] K. Martin, D. Whitehouse, Central L-values and toric periods for GL(2), Int. Math. Res. Not. IMRN 2009, no. 1, 141–191.

[12] D. File, K. Martin, A. Pitale, Test vectors and central L-values for GL(2), Algebra Number Theory 11 (2017), 253–318.

[13] The PARI Group, PARI/GP version 2.17, Univ. Bordeaux, 2024.

[14] B. H. Gross, W. Kohnen, D. Zagier, Heegner points and derivatives of L-series. II, Math. Ann. 278 (1987), 497–562.

[15] S. Katok, P. Sarnak, Heegner points, cycles and Maass forms, Israel J. Math. 84 (1993), 193–227.

[16] D. A. Hejhal, On eigenfunctions of the Laplacian for Hecke triangle groups, in: Emerging Applications of Number Theory, IMA Vol. Math. Appl. 109, Springer, 1999, 291–315.

[17] D. Zagier, A Kronecker limit formula for real quadratic fields, Math. Ann. 213 (1975), 153–184.
