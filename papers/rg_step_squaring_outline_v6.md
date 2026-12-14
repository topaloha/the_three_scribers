# The RG step is squaring: a flow family, the prime 2 and the Klein quartic
 
Outline v6 for a structural paper (sessions 2026-09-25 … 2026-10-03). Replaces v1–v5.
New in v3: Section 6a (the curve of generations X₀(14), Theorem 7) and Theorem 8 (tetrahedra from elliptic points).
New in v4: Section 6b — Theorem 9 (the quaternionic twin X¹⁴) and Theorem 10 (reciprocity at 3).
New in v6: Section 6c (the flow on the boundary of X₀(14): Theorem 11), Section 6d (readings: Theorems 12–13),
Section 6e (angles as holonomies and their Galois orbit: Theorems 14–16), Section 6f (three curves at three primes, the
second focus at 7, KMS phase transition: Theorems 17–19), predictions with kill thresholds.
New in v5: literature checks done (model and Jacobian of X¹⁴, KMS of the step, Bost–Connes); X¹⁴/w₇ ≅ X₀(14) and the
swap of Kodaira types in Theorem 9; discussion items on thermal time, the Ising dictionary, p-adic AdS/CFT and flux vacua.
Only statements marked T enter the body. S/H go to the discussion section. Every computation listed
under "Checks" must be re-run in Sage before submission (project rule).
 
## Abstract (draft)
 
We study the one-parameter family of flows β(r) = −r(pr − q)(sr + q)/(ps r² + q²). For every (p, q, s)
the Euler step f = r + β is conjugate to z ↦ z² by a Möbius map. The two attractors are superattracting
fixed points, the saddle is the repelling fixed point, the basin boundary is a circle, and the family is
parametrised by one marked point W = −s/p. Writing W = (π − π̄)²/(ππ̄) for an imaginary quadratic π, the
members with ππ̄ = 2 are indexed by the trace a of π, and the Hasse bound over F₂ leaves a ∈ {0, ±1, ±2}.
The ordinary case a = ±1 is unique up to sign and conjugation, gives π = (1 + √−7)/2, W = −7/2 and
(p, q, s) = (2, 3, 7), and is the only non-degenerate primitive member. The supersingular cases a = 0, ±2
give Q(√−2) and Q(i). The sphere of the flow is then identified with the modular curve X₁(7), the step with
the Frobenius of its reduction modulo 2, and the three F₂-points of the j-line with the three reduction types
of the fibres at the periodic points of the step. The Klein quartic X(7) is the μ₇-cover of the sphere
branched at the fixed points. Over the subfields of F₆₄ its points are exactly the 24 cusps and the 14
supersingular points; the Frobenius permutes the eight 7-Sylow subgroups of PSL(2, 7) with orbits
1 + 1 + 3 + 3, and the stabiliser of a supersingular point is AGL(1, F₄). The member (1, 1, 1) is the
epicyclic flow of circular Schwarzschild orbits; in the radius R the step reads R ↦ 2(R − 3M)²/(3M).
Over C the step becomes the Hecke correspondence T₂ on X₀(7); its graph X₀(14) is the elliptic curve 14a1, whose six
rational points are the four cusps and the two CM points of discriminant −7 and −28; the Fricke involution w₁₄ fixes the
CM points of Q(√−14), and the projection X₀(14) → X₀(7) is the projection of the plane cubic from (1, 7). Modulo 3 these four
points form one Frobenius orbit whose square is the Atkin–Lehner involution w₂, and the exceptional point of the flow,
e^{t} = 5 + 2√−14, is the Frobenius of the reduction at a prime above 3 of the elliptic curves with CM by Z[√−14].
In the variable τ = r/q the flow is the unique Fricke-invariant vector field on the boundary of the upper half-plane with
zeros at the four cusps of Γ₀(14) and poles at the Heegner points of discriminant −56; the total modular rotation of the
free chiral fermion on the two intervals between the cusps is a Cauchy matrix with sin²Θ = 7/9, and the angles of the
construction are angles at the Heegner point i/√14 and arguments of {2, 3, 7}-units of Q(√−14).
 
## 1. Introduction
 
- The family and its covering description (corpus FLW.01–FLW.03), one paragraph of motivation.
- Main results: Theorems 1–10.
- Literature: Julia sets of RG maps and Lee–Yang zeros; Kubert's normal form; the Klein quartic;
  Deuring lifting and Serre–Tate canonical lifts; isogeny volcanoes.
## 2. The Euler step is squaring (T)
 
Theorem 1. For all p, q, s with ps r² + q² not identically zero, z(f(r)) = z(r)², z = (sr + q)/(q − pr).
Corollaries: fixed points, multipliers, Julia circle, continuous flow e^t = p(z − 1)(z − W)/z, the deck group
V₄ = {1, −z, W/z, −W/z}, the flow curve y² = x³ − 4Wx (always j = 1728, quartic twist by −4W).
 
## 3. Members as Weil numbers (T)
 
- Gauss form: (p, q, s) = (ππ̄, 2p − a², 4p − a²), a = π + π̄; normalised point û = π/√p on the Julia circle,
  W = (û − û⁻¹)² = −4 sin² arg π, the exceptional points ±√W = ±(û − û⁻¹).
Theorem 2 (the prime 2). Let ππ̄ = 2. By Hasse a ∈ {0, ±1, ±2}. (i) a = ±1 (ordinary) gives π = (±1 ± √−7)/2,
  W = −7/2, (p, q, s) = (2, 3, 7), and this is the only non-degenerate primitive member. (ii) a = 0 gives Q(√−2),
  (2, 4, 8). (iii) a = ±2 gives Q(i), q = 0. The canonical lifts of the corresponding curves are the three roots
  of Φ₂(j, j) = −(j − 1728)(j − 8000)(j + 3375)².
- Remark: 7 = 4p − a² = 2^{p+1} − 1 at p = 2; the Gauss periods of μ₇ are −τ̄₇, −τ₇ (Stickelberger).
- Proposition (dynamics on members). The step û ↦ û² induces W ↦ W(W + 4). Fixed points W = 0, −3; the
  preimages of −3 are −1 and −3; (1, 1, 1) has û = e^{iπ/6}; (1, 1, 3) has û = e^{iπ/3}.
## 4. The modular curve X₁(7) and the three sectors (T)
 
Theorem 3.
(a) Kubert form E_t, Δ(t) = t⁷(t − 1)⁷(t³ − 8t² + 5t + 1); rational cusps 0, 1, ∞ = fixed points of the step.
(b) Modulo 2 the fibres over the periodic points of t ↦ t² are: period 1 — cusps; period 2 (t = ω, ω²) —
    supersingular, #E(F₄) = 7, Frob₄ = 2ω^{±1}; period 3 — the roots of t³ + t + 1 are cusps, the roots of
    t³ + t² + 1 carry the ordinary curve with #E(F₈) = 14, Frob₂ = τ₇.
(c) Equivalently: the fibres of X₁(7) → X(1) over the three F₂-points j = ∞, 0, 1.
Proof of (b): Hasse with 7 | #E; the supersingular traces over F₈ are 0, ±4.
- Riemann–Hurwitz in characteristic 2: each supersingular point of X₁(7) contributes different exponent 14.
## 5. The Klein quartic as the μ₇-cover (T)
 
Theorem 4.
(a) y⁷ = t(t − 1)² is the μ₇-cover of the sphere branched at 0, 1, ∞ with exponents (1, 2, 4); it is X(7).
(b) #X(F_{2ⁿ}), n = 1…6: 3, 5, 24, 17, 33, 38; L(T) = 1 + 5T³ + 8T⁶ = (1 − T + 2T²)(1 + T − T² + 2T³ + 4T⁴);
    Frobenius eigenvalues on H¹: ω^k τ₇, ω^k τ̄₇.
(c) For q | 64 the F_q-points are cusps and supersingular points only: X(F₆₄) = 24 cusps ⊔ 14 supersingular.
    In the model: cusps over the u-roots ⟺ y ∈ μ₇; supersingular ⟺ y ∈ μ₂₁ ∖ μ₇; ordinary CM points over the
    d-roots ⟺ y ∈ μ₄₉ ∖ μ₇ (defined over F_{2²¹}).
Theorem 5 (PSL(2, 7) modulo 2).
(a) The plane model x³y + y³z + z³x = 0 with Klein's generators reduces to an action of PSL(2, 7) over F₈.
(b) The 8 Sylow 7-subgroups have 3 fixed points each, exhausting X(F₈); the Frobenius permutes them with
    orbits 1 + 1 + 3 + 3; exactly two are Frobenius-stable (the deck group, whose fixed points are X(F₂), and one
    whose fixed triple is a single Frobenius orbit).
(c) The stabiliser of a supersingular point is AGL(1, F₄) ≅ A₄, its normaliser AΓL(1, F₄) ≅ S₄ (a line
    stabiliser in GL(3, 2)); the 14 points form 7 pairs, permuted by Frobenius with orbits 1 + 3 + 3.
 
## 6. The gravitational member (T)
 
- (1, 1, 1): x = κ/Ω = tanh u, step u ↦ 2u; dictionary saddle — ISCO, ±√W = ±i — photon sphere, W = −1 — R = 0.
Theorem 6. In the radius of circular orbits the step is 6M/R′ = (3M/(R − 3M))², i.e. R′ = 2(R − 3M)²/(3M);
  its fixed points are R = 6M and R = 3M/2; the Julia circle is R = 6M cos²(θ/2), the horizon sits at
  cos θ = −1/3; the orbit 3M → 0 → 6M.
- Denominator of β: x² + 1 = 2(Ω′/Ω)² (geodetic precession).
## 6a. The curve of generations (T)
 
Theorem 7.
(a) The Hecke correspondence T₂ on X₀(7) has graph X₀(14); the forgetful map X₀(14) → X₀(7) has degree 3, fibre P(E[2]),
    monodromy S₃ (3-cycles at the two elliptic points of order 3, transpositions at the two cusps); X₀(14) ≅ 14a1:
    y² + xy + y = x³ + 4x − 6.
(b) E(Q) = Z/6 = ⟨G⟩, G = (9, 23); cusp ∞ = O, 1/2 = 2G, 1/7 = 3G, 0 = 5G; the CM point τ = (7 + √−7)/14 (j = −3375) is G,
    its w₂-image (j = 255³) is 4G. There are no other rational points (Mazur, Kenku).
(c) w₂ is translation by 3G; w₇: P ↦ 2G − P with fixed points G + E[2] (three points over disc −7, one over disc −28);
    w₁₄: P ↦ 5G − P with fixed points the four CM points of discriminant −56; the point τ = i/√14 satisfies 2P = 5G.
    Q(E[2]) = Q(√−7); the ramification points over the elliptic points of X₀(7) are the 3-torsion points (−1 ± 2√−3, −5).
(d) The map X₀(14) → X₀(7) is the projection of the plane cubic from Q = (1, 7); in the slope m of lines through Q the
    special fibres are m = ∞, −5 (cusps), 2 (disc −7), −12 (disc −28), 3e^{±iπ/3} (flex tangents), and the Hauptmodul
    v of Section 4 (the cube of the axis coordinate) is v = g(m − 3ρ)/(m − 3ρ̄), ρ = e^{iπ/3}, g = ((−5 + 3ω)/7)².
(e) Modulo 2, X₀(14) is two copies of X₀(7) crossing at the two supersingular points (type I₆); the identity component
    carries {∞, 1/2, 4G}.
Proof: modular parametrisation (q-expansion to 1500 terms), Atkin–Lehner signs from a₂ = −1, a₇ = +1, Deligne–Rapoport.
 
Theorem 8 (tetrahedra). Modulo 2 the 56 elliptic points of order 3 and the 84 of order 2 of X(7) reduce onto the 14
supersingular points, four and six on each; the stabiliser A₄ acts on them as on the vertices and edges of a tetrahedron,
the normaliser S₄ of a pair as the rotation group of a cube. Fixed points of PSL(2, 7) on X(7) mod 2: 2, 2, 0, 3 for
elements of order 2, 3, 4, 7.
 
## 6b. The quaternionic twin and reciprocity at 3 (T)
 
Theorem 9 (the twin). Let X¹⁴ be the Shimura curve of the quaternion algebra over Q ramified at {2, 7}.
(a) X¹⁴ has genus 1 and no real points; its Jacobian is isomorphic over Q to 14a2 = 14a1/⟨(1, −1)⟩ = X₀(14)/w₂
    (minimal model [1, 0, 1, −36, −70]; Elkies 1998); models: 2y² + (x² − 13)² + 7³ = 0 (Clark 2009, §5),
    y² = −16s⁴ + 13s² − 8 (Elkies, eq. (68), birational to Kurihara 1979), y² = −x⁴ + 13x² − 128 (González–Rotger 2006).
    The quotient X¹⁴/w₇ is isomorphic over Q to X₀(14) = 14a1, so X¹⁴ → X₀(14) is an unramified double cover.
    Reduction types: 14a1 is I₆ at 2 and I₃ at 7, 14a2 is I₃ at 2 and I₆ at 7.
(b) On X¹⁴: w₂ fixes the CM points of Z[i] and Z[√−2], w₁₄ fixes those of Z[√−14], w₇ acts freely. On X₀(14): w₇ fixes the
    CM points of discriminant −7 and −28, w₁₄ those of −56, w₂ acts freely.
(c) Atkin–Lehner signs on the holomorphic differential: (ε₂, ε₇) = (+1, −1) on X₀(14) and (−1, +1) on X¹⁴; ε₁₄ = −1 on both.
Proof: Jacquet–Langlands, Cerednik–Drinfeld, explicit model (ellfromeqn), embeddings of quadratic orders into B_{2,7}.
 
Theorem 10 (reciprocity at 3). Let K = Q(√−14), Cl(K) = Z/4 generated by a prime 𝔭₃ above 3.
(a) The Hilbert class polynomial H₋₅₆ is irreducible modulo 3, 5, 13 and splits modulo 23. The curves with CM by Z[√−14]
    reduce at 𝔭₃ to curves over F₈₁ with Frobenius ±(5 ± 2√−14) (trace ±10, #E = 72 or 92).
(b) On X₀(14) = 14a1 modulo 3 the four fixed points of w₁₄ are defined over F₈₁ and form one orbit of the 3-power
    Frobenius; its square is translation by the rational 2-torsion point (1, −1), i.e. w₂.
(c) #X₀(14)(F₃) = 6 is forced by the rational torsion Z/6, hence a₃ = −2 and the Frobenius at 3 lies in Q(√−2).
(d) (2 + √−14) = 𝔭₂𝔭₃² and (−5 + 2√−14) = 𝔭₃⁴; for the flow member (2, 3, 7), e^{t(EP)} = 5 + 2√−14 = (√7 + i√2)².
Proof: Deuring's reduction theorem and Shimura reciprocity; explicit point counts (PARI, independent re-check).
 
## 6c. The flow on the boundary of X₀(14) (T)
 
Theorem 11. Put r = qτ = 3τ for the member (2, 3, 7).
(a) dτ/dt = −τ(2τ − 1)(7τ + 1)/(14τ² + 1). Its zeros τ = 0, 1/2, −1/7, ∞ are the four cusps of Γ₀(14) in representatives
    closed under the Fricke involution w₁₄: τ ↦ −1/(14τ) (∞ ↔ 0, 1/2 ↔ −1/7); its poles τ = ±i/√14 are the fixed points of w₁₄
    (Heegner points of discriminant −56). The field is w₁₄-invariant; multipliers +1 at τ = 0 and τ = ∞, −1 at 1/2 and −1/7.
(b) Uniqueness: a rational vector field with simple zeros at these four cusps and simple poles at ±i/√14 is
    c·τ(2τ − 1)(7τ + 1)/(14τ² + 1)∂_τ; the multipliers ±1 fix c = −1. Hence P(r) = 14r² − 15r − 9 = 9(2τ − 1)(7τ + 1) is the
    cusp polynomial of X₀(14) and ps r² + q² = 9(14τ² + 1) the Fricke polynomial; r₊r₋ < 0 because w₁₄ sends 1/2 to −1/7.
(c) z = (7τ + 1)/(1 − 2τ) (det 9 = q²) sends the cusps (−1/7, 0, 1/2, ∞) to (0, 1, ∞, W), W = −7/2; the pairing z ↦ W/z is w₁₄.
    e^t = −81τ/((2τ − 1)(7τ + 1)); its critical value at τ = i/√14 is 5 + 2√−14.
Proof: direct computation (sympy); uniqueness by counting zeros and poles of f(τ) on P¹.
 
## 6d. Readings (T)
 
Theorem 12 (total modular rotation). For the vacuum of the free chiral fermion on R and A = ∪_{ℓ=1}^{n}(a_ℓ, b_ℓ),
a₁ < b₁ < … < b_n, the transport of modes from left to right endpoints along the full modular flow is the orthogonal Cauchy
matrix U_{mℓ} = √|w_ℓ w̃_m|/(b_m − a_ℓ), w_ℓ = ∏_k(a_ℓ − b_k)/∏_{k≠ℓ}(a_ℓ − a_k), w̃_m = ∏_k(b_m − a_k)/∏_{k≠m}(b_m − b_k);
|U_{mℓ}|² = L_ℓ(b_m)·L̃_m(a_ℓ) (Lagrange weights of the two endpoint sets). For n = 2, sin²Θ = η (cross-ratio).
Finite time: with x_i(ζ) the roots of P − e^ζQ (P = ∏(x − a), Q = ∏(x − b)), the transport over modular time ζ is
U(ζ) = C(x(ζ), b)·C(a, b)ᵀ, where C(x, b) is the orthogonal Cauchy matrix of the moving left ends; U(+∞) = C(a, b)ᵀ.
Proof (analytic, 2026-10-04): x_i′ = e^ζQ(x_i)/F′(x_i); the Lagrange weights are W_i = (e^{−ζ} − 1)x_i′, w̃_m = r_m/(1 − e^ζ),
r_m = Res_{b_m}(P/Q), so C_{im}(ζ) = e^{−ζ/2}√|r_m x_i′|/(b_m − x_i). The partial-fraction identity
Σ_j x_j′/(x_j − y) = e^ζ/(1 − e^ζ) − e^ζQ(y)/F(y), evaluated at y = b_m and expanded at y → x_i, together with
x_i″/x_i′ = 1 + 2x_i′[Q′/Q(x_i) − Σ_{j≠i}(x_i − x_j)^{−1}], gives dC/dζ = K·C with the Casini–Huerta/EFRS kernel
K_ij = √(x_i′x_j′)/(x_i − x_j). Boundary values C(−∞) = C(a, b), C(+∞) = I. Numerical check to 4·10⁻¹³ at finite ζ.
Corollaries. (i) The Fricke reading of the cusps, A = (−1/7, 0) ∪ (1/2, ∞), has η = 2/9 (complement 7/9): Θ = π/2 − γ and γ,
    γ = arctan√(7/2). (ii) The w₇ reading on {∞, −1/4, 0, −2/7} (elliptic representative [[7, 2], [−28, −7]]) has η = 1/8:
    complement arctan√7 = arg((1 + √−7)/2). (iii) The V₄-orbit {0, ∞, ±1, ±X}: spin-1 Wigner matrix with cos β = 1/X
    (X = 7/2: |U|² = (1/196)[[81, 90, 25], [25, 90, 81], [90, 16, 90]]). (iv) The six cusps of X₁(7): circulant, angle φ,
    e^{3iφ} = (π̄′/π′)², π′ = (1 + 3√−3)/2. (v) No phase: a single reading is real orthogonal, and a flux through the circle
    only rephases endpoints.
Theorem 13 (angles at a Heegner point). The geodesics [0, ∞] and [−1/7, 1/2] cross at i/√14 at the angle α, cos α = 5/9;
the swept angle of the pencil of partner geodesics is 2γ = π − α.
 
## 6e. Angles as holonomies; their Galois orbit (T)
 
Theorem 14. The {2, 3, 7}-unit group of K = Q(√−14) is C₂ × Z⁴ = ⟨−1, 2, 3, √−14, −(2 + √−14)⟩, with arguments
π, 0, 0, π/2, π − γ; all arguments lie in Zγ + Z·π/2. (2 + √−14) = 𝔭₂𝔭₃², (−5 + 2√−14) = 𝔭₃⁴, (√−14) = 𝔭₂𝔭₇,
(28 + 5√−14) = 𝔭₂𝔭₇𝔭₃⁴, N(28 + 5√−14) = 1134 = 2·3⁴·7, arg(28 + 5√−14) = arcsin(5/9).
Theorem 15 (genus field). e^{iγ} = (√2 + √−7)/3 = √2·(2 + √−14)/6 lies in L = K(√2) = Q(√2, √−7), not in K.
Gal(L/Q) = V₄ sends γ to γ, −γ, π − γ, π + γ; the non-trivial element of Gal(L/K) (the Artin symbol of every prime of K
above p with (2/p) = (−7/p) = −1, e.g. p = 3) sends γ to γ + π. e^{iθ₁₂} = (2√14 + 5i)/9 lies in K(i) = Q(i, √14).
Theorem 16 (the square of foci). The four fixed points of w₁₄ on 14a1 are the points P with 2P = 5G (P = G + ½·3G);
Gal(H/Q) = D₄ permutes them as the vertices of a square (a 4-cycle for p with (2/p) = (p/7) = −1, the half-turn w₂ for
the class of 𝔭₂, reflections for inert p, complex conjugation fixing two of them). #X₀(14)(F_p) ≡ 6 (mod 12) iff
(2/p) = (p/7) = −1, and ≡ 0 otherwise (checked for p < 2·10⁵).
 
## 6f. Three curves at three primes; the second focus; the KMS transition (T)
 
Theorem 17. Reduction types (step curve τ₇ / focus curve, CM by Z[√−14] / curve of generations 14a1):
p = 2: ordinary (j ≡ 1) / supersingular (H₋₅₆ ≡ x⁴) / multiplicative — the three F₂-points of the j-line, one each;
p = 3: supersingular / ordinary / ordinary (a₃ = −2); p = 7: supersingular / supersingular / multiplicative.
Theorem 18 (the second focus). Modulo 7 every CM point of discriminant −4, −8, −7, −28, −56 reduces to j = 1728 (H_d ≡
(x + 1)^{h(d)}); the maximal order O ⊂ B_{7,∞} = (−1, −7) carries 2, 2, 1, 1, 4 optimal embeddings (Eichler). Elements of O
of reduced norm 3 have trace ±2 (field Q(√−2)) or ±1 (field Q(√−11)), the two kinds exchanged by the unit i; Q(√−3) does not
embed.
Corollary 17′ (the Hurwitz wall). At p = 2 the endomorphism rings of the three curves have ranks 1 (torus of the
multiplicative fibre), 2 (Q(√−7)), 4 (the Hurwitz order of (−1, −1), 24 units); rank 8 is excluded by Deuring.
Theorem 19 (Izumi–Kajiwara–Watatani). For the C*-algebra of a rational map of degree N the gauge action has a phase
transition at β = log N: no KMS states of infinite type below, a unique one (Lyubich measure) at β = log N, extreme states
indexed by branched points above. For the step N = 2 and log N = h_top = ln 2; the branched points are the two vacua.
 
## 6g. The time-like Atkin–Lehner involution (T)
 
Theorem 20. The coset w₂Γ₀(14) (matrices [[2a, b], [14c, 2d]], det 2) contains no elliptic element; its elements have
traces 2k with k ≡ 2, 3, 4, 5 (mod 7). For k = 2, 3, 4 the multiplier is (k² − 1) + k√(k² − 2) = (1 + √2)², 8 + 3√7,
15 + 4√14 — the totally positive fundamental units of the three real quadratic subfields of Q(√2, √7). Up to Γ₀(14)-conjugacy
(Sage, via [14a, b, c] ↦ [a, b, 14c]): k = 3 and k = 4 give one unoriented geodesic each (h⁺ = 2: the two classes are its two
orientations); k = 2 gives a mirror pair (b ≡ ±8 mod 28), each reversible (h⁺(8) = 1); k = 5 gives two mirror geodesics. The cosets of w₇ and w₁₄ contain
the half-turns about −1/4 + i√7/28 (discriminant −7) and i/√14 (discriminant −56).
Corollary 20′. With cos θ_k = sech(ℓ_k/2) = √2/k (Gudermannian of the half translation length; GM/AM of the eigenvalues):
θ₂ = 45° = arg(1 + i), θ₃ = arctan√(7/2) = arg(2 + √−14), θ₄ = arctan√7 = arg((1 + √−7)/2) — the three arguments of
the prime 2 used in Sections 6c–6e. The elliptic partners are the norm-2 elements of trace 4/k; fields pair as Q(√D) ↔ Q(√−2D).
Theorem 21. w₇∘w₁₄ = [[−4, 1], [14, −4]] (k = 4): the product of the half-turns about i/√14 and −1/4 + i√7/28 is the boost
along the circle |τ| = 1/√14 through both points; their hyperbolic distance is ln(√8 + √7) = ½·log(15 + 4√14), and this
pair is the closest. At i/√14 the axis is orthogonal to the geodesic [0, ∞] and meets [−1/7, 1/2] at arcsin(5/9).
 
## 6h. Heegner observers (T)
 
Theorem 22 (the observer angle). A Heegner point τ_Q of the form Q = [a, b, c] of discriminant D sees the boundary point u/v
at the half-angle θ with tan θ = (u/v − Re τ_Q)/Im τ_Q, and θ = π/2 − arg((2au + bv) + v√D); the element has norm 4a·Q(u, v).
Corollary 22′. The focus [14, 0, 1] sees the cusps 0, ∞, 1/2, −1/7 at 0, π/2, γ, γ − π/2 through 2√−14, 28, 4(7 + √−14),
14(−2 + √−14) (norms 2³·7, 2⁴·7², 2⁴·3²·7, 2³·3²·7²); the flavour point [14, 7, 1] sees the cusp 0 at arctan√7 through
2√−7·τ̄₇ (all norms {2, 7}-smooth); the point i sees the vacuum cusps through 2 + 4i, 2 + 14i (norms 2²·5, 2³·5²).
Corollary 22″ (R1, R2 as observation angles). On the V₄-orbit z ∈ {1, ∞, 0, W, −1, −W, ±√(−W)} of the marked points of the
step (τ = (z − 1)/(2z + 7)) the focus measures 0, γ, γ − π/2, π/2, θ₁₂ − π/2, θ₁₂, θ₁₂/2, θ₁₂/2 − π/2; the angle on −W
(τ = 5/28) is θ₁₂ = arcsin(5/9) through 28(5 + 2√−14) = 28·Frob₈₁, with Q(5, 28) = 1134 = N(28 + 5√−14).
Proposition 23 (time as a function of the focal angle). With x = tan(φ/2)/√14, e^t = q²·sin φ/sin(φ + α), cos α = 5/9.
Remark (two foci as a Wick pair). For CM elements u₁, u₂ (u_i² = D_i) the number x = ½|Tr(u₁u₂)| gives cosh d = x/√(D₁D₂)
in M₂(R) and cos θ = x/√(D₁D₂) in B_{7,∞}: flavour–focus x = 56 (d = log(√8 + √7), gd(d) = arctan√7) versus x = 14 (θ = π/4).
 
Corollary 22‴ (the flavour observer). The flavour point [14, 7, 1] sees the UV vacuum −1/7 through 7(3 + √−7) = −14τ̄₇² at the
co-angle arccos(3/4) from the cusp ∞; sin(π/2 − arccos 3/4) = 3/4 = |a₄(E₇)|/(2√4) (trace of Frob₂² of the CM curve of the step),
the exact counterpart of sin θ₁₂ = |a₈₁(E_F)|/(2√81) = 5/9. (Used in the text only as an alternative for θ₂₃; jointly with
δ = γ + π the data favour θ₂₃ = π/4, see Predictions.)
 
## 6i. The pentagon of Atkin–Lehner mirrors (T)
 
Theorem 24. For d | 14 let the anti-holomorphic involution τ ↦ M_d(−τ̄), det M_d = d, have mirror m_d: m₁ = {Re τ = 0},
m₁₄ = {|τ| = 1/√14}, m₂ = {|τ + 2/7| = √2/14} (axis of the boost k = 2), m₇ = {|τ + 1/2| = √7/14} (axis of the boost k = 3).
In the Lorentzian pairing of binary forms ⟨f, f′⟩ = BB′ − 2AC′ − 2A′C they form a chain of right angles
m₁ ⟂ m₁₄ ⟂ m₂ ⟂ m₇ at the Heegner points i/√14 (D = −56), −1/4 + i√7/28 (D = −7), [42, 28, 5] (D = −56, class of 𝔭₃),
and m₁, m₇ are ultraparallel with cosh = √7. Their common perpendicular |τ| = √(3/14) is the mirror of an element of
determinant 42 = 3·14 (outside the normaliser of Γ₀(14)). The five mirrors bound a right-angled pentagon with vertices
the Heegner points of discriminants −56, −7, −56, −24, −168 and sides sinh⁻¹ of √7, 1, 2/√3, √6, 1/√3, i.e.
½ log ε₁₄, ½ log ε₂, log((2 + √7)/√3), ½ log ε₄₂, ½ log 3 (ε_D the totally positive fundamental unit of Q(√D):
15 + 4√14, 3 + 2√2, 13 + 2√42). The group generated by the five reflections is not arithmetic (it contains τ ↦ 3τ).
Corollary 24′ (Koide geometry). For an observer at distance η from a geodesic u and three null directions at mutual angles
2π/3, ⟨k_n, u⟩ ∝ sinh η − cosh η·cos φ_n, i.e. Koide's A = coth η and Q = 1/3 + A²/6. The flavour point lies at distance
sinh⁻¹ 1 = log(1 + √2) from the axis of the boost k = 3, so A = √2, Q = 2/3; the same axis gives sech²(½ log ε₇) = 2/9 (ε₇ = 8 + 3√7).
The vertex direction at the fixed point of that boost gives δ = π/12, the point m_e = 0.
 
## 6j. The kaleidoscope of Γ₀(14)⁺* (T)
 
Theorem 25. The extended normaliser Γ₀(14)⁺* = ⟨Γ₀(14), w₂, w₇, w₁₄, τ ↦ −τ̄⟩ is the reflection group of the pentagon K with vertices
∞, i/√14, −1/4 + i√7/28, −1/3 + i√14/42, −1/2 + i√7/14 and sides on Re τ = 0, |τ| = 1/√14, |τ + 2/7| = √2/14, |τ + 1/2| = √7/14,
Re τ = −1/2; the four finite angles are right angles. (Proof: the five reflections lie in the group; Poincaré's theorem; area of K
equals π = covolume.) The finite vertices are the four elliptic points of X₀⁺(14) — Heegner points of discriminants −56, −7, −56, −7
(alternately fixed by w₁₄ and w₇).
Corollary 25′. The finite sides have lengths ½ log ε for ε = 15 + 4√14, 3 + 2√2, 8 + 3√7; the product of the reflections in the two
sides orthogonal to a finite side is the corresponding primitive boost k = 4, 2, 3 of Theorem 20; the Gudermannians of the sides are
arctan√7, π/4, arctan√(7/2) (Corollary 20′). The pentagon relation sinh a = cosh b·sinh c is log 7 = log 2 + log(7/2).
Corollary 25″. With b, c the sides adjacent to Q₃: Koide's A = coth b = √2, δ_K = sech²c = 2/9, sin θ₁₂ = 1 − 2 sech²c = 5/9.
Corollary 25‴ (units). e^b = 1 + √2, e^c = √(8 + 3√7) = (3 + √7)/√2, e^a = 2√2 + √7 form a system of fundamental units of the
biquadratic field Q(√2, √7) (class number 1, unit index 4), and Reg Q(√2, √7) = 4abc = R(√2)R(√7)R(√14). The Gudermannian
phases of the sides are φ with tan(π/4 + φ/2) = the unit. (Sage.)
Proposition 26 (uniqueness; computation for squarefree N ≤ 200, mirrors checked). Γ₀(N)⁺* is a reflection group exactly for
N ∈ {1, 2, 3, 5, 6, 7, 10, 13, 14, 21, 30, 34, 39}; right-angled chambers occur for N ∈ {5, 6, 14, 30}; covolume π occurs for
N ∈ {11, 14, 15}, where 11 and 15 fail the angle test (angles arccos(∓1/6), arccos(±1/(2√3))). Hence 14 is the only level whose
maximal arithmetic group is a reflection group of covolume π, and the only one with a right-angled pentagonal chamber. (Method:
the half Ford domain is a fundamental domain of Γ₀(N)⁺*, and for a reflection group the Ford domain at an ideal vertex of a
chamber is that chamber.) On level 2s the coset w₂Γ₀(2s) has no elliptic elements iff s ≡ 7 (mod 8).
Proposition 27 (the branch curve). The double cover of the Hauptmodul line branched at the four vertices of K,
y² = (T² − 4)(T² − 14T + 17), is the curve 14a2 = X₀(14)/w₂; w₂ acts on X₀(14) = 14a1 as translation by the rational 2-torsion
point (the cusp 1/7), so 14a1 → 14a2 is the isogeny of the step. Its real oval lies over the side b (the w₂-mirror). (Sage.)
 
## 7. Discussion (S/H; clearly separated)
 
- Physics as the view of bulk observers: the upper half-plane is the velocity space of 2+1 dimensions, the RG line the
  celestial circle, the cusps light rays; mixing angles are aberration angles of Heegner observers (Theorem 22), their
  selection of the primes 2, 3, 7 follows from the cusp values of the level-14 Heegner forms.
- Time and angle through the Gudermannian: the observed phases of the prime 2 are the Wick-rotated rapidities of the
  generation shift w₂ (Theorem 20); γ = gd(½·log ε₇), θ₁₂ = gd(½·log|W|).
- Three sectors at 2 (multiplicative, supersingular, ordinary) and their roles.
- One generation as Λ^even(H¹(E) ⊕ H^{1,0}(X)); colour U(3)_K; chirality from holomorphy of the colour factor;
  Q = p_E − (p_X + 2q_X)/3; the Higgs in H^{0,1}(E).
- Fermion labels from X(F₈), X(F₂), supersingular points; three realisations of generations.
- Mixing angles as angles of the exceptional points (R1–R3); CP in the ordinary sector only.
- The corpus tetrahedron as AG(2, F₂) and the stabiliser AΓL(1, F₄).
- Koide amplitude √2 as a weight-1 Weil number over F₂; obstruction at 3 for Q(ζ₇)⁺.
- The curve of generations: all special points of the construction are torsion points of 14a1; residual Z₃ (axis) and
  Z₂ (cusps) of its S₃-monodromy give the tribimaximal skeleton; the solar angle as the axis ratio of the Julia ellipse.
- Reciprocity at 3: sin θ₁₂ = |a₈₁|/18 for the CM curve of discriminant −56 (fibre at the exceptional point), and the
  tribimaximal value 1/3 = a₃²/12 for the curve of generations itself (base); tan γ = √(7/2) as the argument of 2 + √−14.
- The step on roots of unity is the endomorphism σ₂ of the Bost–Connes system; the class-group data at the exceptional
  points are those of the Connes–Marcolli–Ramachandran system of Q(√−14). Mixing angles as Frobenius angles, the Koide
  phase as a time (the two sides of the exponential).
- Three faces of z ↦ z²: the decimation of the Ising chain (tanh K′ = tanh² K), the Frobenius lift, and the dynamics of the
  unique KMS state at β = log 2 (Kajiwara–Watatani); the thermal-time reading (Connes–Rovelli) and Bisognano–Wichmann.
- Ising dictionary of the member (2, 3, 7): W ↔ e^{2K} = −5/9, exceptional points ↔ K = ±iγ.
- p-adic AdS/CFT: T₂ as the Laplacian of the Bruhat–Tits tree; X¹⁴ at 2 as a quotient of the tree (Cerednik–Drinfeld).
- The exceptional points as supersymmetric flux vacua W(u) = 3su − pu³ of the overall modulus of T⁶/(Z₂ × Z₂′).
- The flow lives on the boundary of the upper half-plane of X₀(14); the observables are angles at the Heegner point i/√14
  (Theorems 11, 13): "physics lives at the focus".
- Mixing as reading: the total modular rotation is a Cauchy matrix of endpoints (Theorem 12); arithmetic endpoints give
  arithmetic mixing probabilities. CP phases require two readers (Theorem 12(v)).
- Quarks and leptons as Galois conjugates: R3 = Frob₃(R2) on the genus field (Theorem 15).
- PMNS from two foci (hypothesis): θ₂₃ = 45° from the second focus at 7 (the CP-even foci are the diagonals of the flavour
  plane in O ⊂ B_{7,∞}), θ₁₂ = arg(28 + 5√−14), sin θ₁₃ = sin θ₁₂/√14 (same element), δ = γ + π.
- Masses on the time side (log-moduli of {2, 3, 7}-units, KMS states above the transition): open.
- Data (September 2026): sin²θ₁₂ JUNO 0.3036 ± 0.0064 (prelim.) against 25/81; γ LHCb 62.8 ± 2.6 against 61.87°;
  NuFIT 6.1 (NO): 25/81 at 0.08σ, 25/1134 at 0.8σ, ½ at 1.45σ, 241.87° at 1.1–1.4σ.
## Predictions and kill thresholds
 
- sin²θ₁₂ = 25/81 = 0.30864: JUNO 6 yr (±0.0016) — a central value outside 0.3006–0.3166 excludes at 5σ.
- γ_CKM = arctan√(7/2) = 61.874°: LHCb Run 3 (±1.3°), Run 4 (±0.8°); also the lattice ratio ξ = 1.191.
- α = 180° − β − γ = 95.6° ± 0.5° (β measured; no extra hypothesis): direct α from ππ, ρρ, ρπ — CKMfitter 2023
  86.2 +3.9/−3.5° (+2.4σ), Belle II 2025 92.6 +4.5/−4.8° (+0.7σ). A direct α below 93° at σ ≈ 1° (full Belle II sample)
  excludes R2 at 3σ.
- δ_PMNS ∈ Zγ + Zπ, first candidates γ + π = 241.87°, −2γ = 236.25°, 3γ = 185.62°: DUNE/Hyper-K.
- sin²θ₂₃ = 1/2 (if the two-focus hypothesis holds): DUNE/Hyper-K octant.
- sin²θ₁₃ = 25/1134 = 0.022046 (hypothesis): reactor and JUNO precision.
- sin 2β = 1/√2 (hypothesis: 2β = arg(1 + i)): Belle II / LHCb; with γ it fixes α = 95.63° and (ρ̄, η̄) = (0.181, 0.339).
## Checks to redo in Sage before writing
 
1. Theorem 1 symbolic. 2. Theorem 2 enumeration and Φ₂(j, j). 3. Kubert Δ, fibres mod 2 over F_{2ⁿ}.
4. Point counts and L-polynomial of X(7); y-coordinates of special points. 5. PSL(2, 7) mod 2: group order,
Sylow fixed points, Frobenius permutation, stabilisers. 6. Riemann–Hurwitz exponent 14. 7. Gravitational
radius map. 8. W ↦ W(W + 4). 9. SL(2, 7) character of H¹_par(Γ(7), V) (for the discussion). 10. Koide conic. 11. X₀(14): rational points via the
modular parametrisation, Atkin–Lehner fixed points, projection from (1, 7), v(m). 12. Reduction of the elliptic points of
X(7) mod 2 (fixed points by element order). 13. H₋₅₆ modulo 3, 5, 13, 23 and point counts over F_{p⁴}. 14. Frobenius
on the w₁₄-fixed points of 14a1 over F₈₁. 15. Jacobian of the Kurihara model and Atkin–Lehner signs on X¹⁴. 16. Theorem 11 symbolic (sympy, done 2026-09-30).
17. Theorem 12 against the ODE (done); analytic proof (done 2026-10-04, finite-time formula). 18. S-units of Q(√−14) (Sage, done).
19. Genus-field action (Sage, done). 20. Point counts mod 12 up to 2·10⁵ and the D₄ cycle types. 21. Reduction types table.
22. B_{7,∞}: embedding numbers and norm-3 traces (Sage, done).
## References (to verify)
 
Milnor; Silverman (AEC, ADS); Kubert 1976; Mazur 1977; Deligne–Rapoport 1973; Elkies 1999 (Klein quartic);
Katz 1973 (p-adic modular forms, canonical subgroup); Messing / Serre–Tate; Kohel 1996 (isogeny volcanoes);
Waterhouse 1969 (abelian varieties over finite fields); Lee–Yang 1952; Derrida–De Seze–Itzykson 1983;
Bleher–Lyubich 1991; Harrison–Scott 2002; Koide 1981; Brannen 2006; Kenku 1981 (rational 14-isogenies);
Mazur 1978 (rational isogenies of prime degree); Cremona (tables, 14a); Mason 1985 (M24 eta products);
Deuring 1941 (reduction of CM curves); Shimura 1971 (reciprocity); Kurihara 1979 (Shimura curves of genus 1);
Cerednik 1976, Drinfeld 1976; Ribet 1990; Bost–Connes 1995; Connes–Marcolli–Ramachandran 2005; Connes–Marcolli 2004, 2008;
Elkies 1998 (Shimura curve computations); Clark 2009; González–Rotger 2006; Kajiwara–Watatani 2005; Kumjian–Renault 2006;
Olesen–Pedersen 1978; Connes–Rovelli 1994; Bisognano–Wichmann 1975–76; Gubser–Knaute–Parikh–Samberg–Witaszczyk 2017;
Heydeman–Marcolli–Saberi–Stoica 2018; Connes–Consani–Marcolli 2009 (Fun with F₁); Borger–de Smit 2008; Leichtnam 2007;
de Adelhart Toorop–Feruglio–Hagedorn 2012; Ding–King–Li–Zhou 2020; DeWolfe–Giryavets–Kachru–Taylor 2005;
Casini–Huerta 2009 (modular Hamiltonian of free fermions); Erdmenger–Fries–Reyes–Simon 2020 (resolving modular flow);
Izumi–Kajiwara–Watatani 2007 (KMS states and branched points); Eichler (optimal embeddings); Hecke 1920 (angular characters).
