# The RG step is squaring: one quadrilateral of level 14

*Draft v1, 2026-11-02. Theory of Distinction, paper 1. It replaces `rg_step_squaring_outline_v6.md` as the working draft; the outline stays as an archive of sections. Sections 1–6 are mathematics, with every claim proved here or verified by a named script in `checks/`. Section 7 is the physical reading, labelled as hypothesis.*

## Abstract

We ask which renormalization-group flows on the projective line have the squaring map z ↦ z² as their Euler step, a saddle at 0 and two attractors of opposite sign. They form one family

  β(r) = −r(pr − q)(sr + q)/(psr² + q²),  (p, q, s) ∈ Z³₊.

Two further requirements select a single member:
- the step is the canonical (Serre–Tate) lift of Frobenius over F₂, which fixes the cross-ratio W = −s/p = −7/2;
- the step, read as a decimation of the Ising chain, is critical, which forces q² = p + s.

Together they give (p, q, s) = (2, 3, 7).

In the coordinate τ = r/3, the four zeros of this flow are the four cusps of X₀(14). The two pairs of zeros — the ultraviolet pair {0, ∞} and the infrared pair {1/2, −1/7} — interlace. Their geodesics cross at the CM point F = i/√14 at the angle α, with cos α = 5/9.

The single parameter of the configuration, γ = arctan√(7/2), is at the same time:
- the argument of the Hecke character of Q(√−14) at the generator of its class group;
- the phase of Frobenius at 3;
- the angle whose successive halvings generate the class field tower.

The flow's symmetries are the Atkin–Lehner group of X₀(14). The involution forgotten by one squaring step is, on the upper half-plane, the mirror in the infrared axis composed with complex conjugation.

The four quaternion algebras ramified in subsets of {2, 7, ∞} carry the four Jacquet–Langlands avatars of X₀(14) itself. The Heegner points of discriminant −56 split across the two definite avatars, by genus in one and by UV/IR orientation in the other. As a result, the central values of X₀(14) over Q(√−14), twisted by the class-group characters, are in the ratio 1 : 9 : 9.

## 1. The family and its selection

**1.1 The Euler step (STP.02).** Put z(r) = (sr + q)/(q − pr), so that r₋ = −q/s ↦ 0, r₊ = q/p ↦ ∞, 0 ↦ 1. The unique flow with zeros 0, r₊, r₋ whose Euler step r ↦ r + β(r) is z ↦ z² is the β above. Its poles are ±z₀ with z₀ = iq/√(ps), z₀² = r₊r₋. In z, dz/dt = z(z − 1)(pz + s)/(pz² + s), with zeros {0, 1, ∞, W}, W = −s/p.

**1.2 Selection by the canonical lift (STP.08).** A canonical Frobenius lift exists only on an ordinary curve. Over F₂ the ordinary curves have trace ±1 and Frobenius τ₇ = (1 + √−7)/2. The flow's cross-ratio is then fixed:

  CR(0, ∞; r₊, r₋) = W = (π − π̄)²/(ππ̄) = −7/2.

The prime 2 is the only prime with a single ordinary isogeny class, which makes it the natural home of a binary step.

**1.3 Selection by criticality (STP.09–10).** The step is the decimation tanh K′ = tanh²K of the Ising chain. Matching the step's Ising face to the flow forces q² = p + s; with s/p = 7/2 this gives (2, 3, 7).

Three independent readings meet at the same triple:
- Hasse: s = 7 = #P²(F₂);
- the period-three orbit of the step: q = 3;
- Catalan's identity 3² − 2³ = 1.

**1.4 Homogeneity (STP.29).** The exact solution is u(r − r₊)(r − r₋) = r. Every scale-free invariant of the flow depends on s/p alone. We write tan²γ = s/p.

## 2. Symmetry

**2.1 (STP.28)** The Möbius stabilizer of the six special points {0, ∞, r₊, r₋, ±z₀} is V₄ = {1, f, g, fg}:
- f(r) = z₀²/r preserves β (sheet exchange);
- g(r) = −q(pr − q)/(p(sr + q)) reverses it (time reversal), swapping 0 ↔ r₊ and ∞ ↔ r₋.

With complex conjugation σ the group is (Z/2)³.

**2.2 The forgotten bit (Proposition, STP.28; `checks/stp28_deck_is_ir_mirror.py`).** In r the deck involution z ↦ −z of the step is

  d(r) = −q(pr − 2q − sr)/(pq + 2psr − qs).

It fixes r₊ and r₋, sends z₀ to z̄₀, and reverses orientation. Hence σ∘d is the reflection of the upper half-plane in the infrared geodesic.

The rotation R_γ = d∘g about z₀, by the angle 2γ, is the composite of two mirrors: the infrared axis and the Q(√2)-bisector of the two axes at F. In τ, R_γ is the action of the element 2 − √−14 of norm 18 = 2·3².

## 3. The quadrilateral

**3.1 (BOD.01)** In τ = r/q the zeros of β at (2, 3, 7) are 0, ∞, 1/2, −1/7: the four cusps of X₀(14). β is the unique Fricke-invariant field on the boundary with these zeros, and its poles ±i/√14 are the fixed points of the Fricke involution w₁₄.

**3.2 Interlacing (BOD.27–28).** The pairs {0, ∞} and {1/2, −1/7} interlace if and only if r₊r₋ < 0. Their geodesics then cross at F = i/√14, with

  cos α = (s − p)/(s + p) = 5/9,  α = π − 2γ.

Around the boundary, the four cusps carry the divisors 1, 2, 14, 7 of 14 in a Gray-code order. The three non-trivial elements of V₄ are the three matchings of the four cusps, i.e. the Atkin–Lehner group {w₂, w₇, w₁₄} acting on the cusps; only f = w₁₄ is itself Atkin–Lehner.

**3.3 The covering curve (STP.34, STP.36; paper 2).** The (Z/2)³-cover of P¹ branched at the six special points has genus 5. Its Jacobian splits into:
- the Legendre curve of λ = W, which records α;
- two curves with j = 1728 — the second focus τ = i — coming from the two harmonic quadruples UV ∪ {±z₀} and IR ∪ {±z₀};
- a genus-two Jacobian J ~ E₁ × E₁^σ, whose two factors are twisted by the half-angle fields Q(√2)(cos γ/2) and Q(√2)(sin γ/2).

## 4. The arithmetic at the crossing

Let K = Q(√−14). Its class group is Z/4, generated by a prime 𝔭₃ above 3. Write G = Q(√2, √−7) for the genus field, H for the Hilbert class field, and ϖ = √2 + √−7.

**4.1 One angle (OBS.26, BOD.05, STP.24).**
- The Hecke character of weight 3 of K satisfies ψ(𝔭₃) = ϖ = 3e^{iγ}.
- The generator of 𝔭̄₃⁴ is 5 + 2√−14 = 9e^{iα}, which is e^{t(F)} for the flow time t.
- The residue of β at z₀ has argument θ₁₂ := 2γ − π/2.

**4.2 The tower is angle halving (OBS.30; `checks/owed_ports_v1.py`).**
- (ϖ²) = (−5 + 2√−14) = 𝔭₃⁴ in K, and G = K(ϖ).
- Let ε = 1 + √2. Then H = G(√(εϖ)) = K(u(F)), with u = η(τ)η(14τ)/(η(2τ)η(7τ)) and u(F) + 1/u(F) = 1 + √2.
- Cl(G) = Z/2 and h(H) = 1.
- At the three floors, K ∋ e^{2iγ}, G ∋ e^{iγ} and H ∋ √(3ε)·e^{iγ/2}, where e^{iγ/2} = ρ₀/(√(3ε)(1/u − u)) with ρ₀ = 1 + (3√2 + √−14)/2.

**4.3 The family theorem (OBS.30).** For p + s = q² with q an odd prime not dividing p, and K = Q(√−ps), the element (p − s) + 2√−ps generates 𝔮⁴. The class [𝔮] has order 4 exactly when neither p nor s is a square, and then 4 | h(K). At q = 3 the only square-free member is (2, 3, 7), and Cl(K) = ⟨𝔮⟩.

## 5. Observers

**5.1 (OBS.01)** The quaternion algebras over Q split by K are B_b = K + Kj, j² = b, and they are exactly the algebras ramified in even subsets of {2, 7, ∞}:
- M₂(Q);
- B_{7,∞} (flavour);
- B_{2,∞} (gravity, the Hamilton quaternions);
- B_{2,7} (the Shimura curve X¹⁴).

**5.2 Sky algebras (OBS.01).** For b < 0, B_b is the algebra of arithmetic rotations of the sky of the point (0, 1/√|b|) of hyperbolic 3-space under M₂(Z[√−14]). By Hilbert symbols:
- the crossing point F and the point i both have sky algebra B_{7,∞};
- the point at height 1/√3 has sky algebra B_{2,∞}.

**5.3 The gauge bit (OBS.31).** In the maximal order of B_{7,∞}, Z[√−14] embeds in four classes of two types. The tick 𝔭₃ permutes the classes cyclically. Which type the principal genus takes depends on the sign of √2 in Z₇, so it cannot be computed from CM data.

**5.4 The observers are the avatars of the room's tone (BOD.31; `checks/bod31_gross_points.py`, `checks/bod31_tone_channels.py`, `checks/bod31_overtones.py`).** Let E = 14a1 = X₀(14).

*Theorem (Jacquet–Langlands).* E is Steinberg at 2 and at 7. So its automorphic representation transfers to each of the four quaternion algebras of §5.1:
- X₀(14) itself (M₂(Q));
- the genus-one Shimura curve X¹⁴ (B_{2,7});
- two-class sets of B_{7,∞} at level 2 and of B_{2,∞} at level 7.

The two definite class sets have unit indices (2, 1) and (3, 3). The class of index 2 contains Z[i].

*Proposition (Gross points).* The four optimal embeddings of Z[√−14] form a torsor under Cl(K) = Z/4. Each embedding x inverts a unique edge (O, xOx⁻¹), and that edge determines its Eichler class.
- In B_{7,∞} the class alternates along the 𝔭₃-cycle, which is a split by genus.
- In B_{2,∞} the class is constant on consecutive pairs, which are exchanged by [𝔭₂] = [𝔭₇].

*Corollary.* By Gross's formula, the central values L(E/K ⊗ χ, 1) for the trivial, genus and quartic characters are in the ratio 1 : 9 : 9 (computed: 0.2339650707…, 2.1056856367…, 2.1056856367…).

*The sky rule (verified for all rational newforms of level 14, weights 2–8; 21 of 21 channels).* The χ-channel of a level-14 newform f is carried by the definite algebra ramified at ∞ and at those p ∈ {2, 7} with sign(a_p(f))·χ(𝔭_p) = +1. The root number is +1 exactly when there is one such p.

For E, the genus channel is carried by B_{7,∞} and the quartic (UV/IR) channel by B_{2,∞}. The family analogue at level 46, (p, q, s) = (2, 5, 23), gives 9 : 1 : 5, so the ratio 1 : 9 : 9 is a property of level 14.

*Proposition (the tone in the echoes of the classes; `checks/bod31_class_echoes.py`).* Call the theta series of an Eichler order (the number of its elements of each reduced norm) its echo.
- In B_{7,∞} the two level-2 Eichler orders have unit groups of orders 4 and 2, and their echoes differ by exactly 2f_E (checked to n = 40). This is Eichler's basis problem made explicit.
- In B_{2,∞} the eight level-7 Eichler orders of the Hurwitz order share one theta series. The two classes are exchanged by conjugation by 1 + i, so the two gravity rooms are isometric. The tone sits inside each echo: r(n) = 3(σ(n) + a_n(E)) for (n, 14) = 1.

*Proposition (the listeners on the indefinite avatars; `checks/bod31_twin_listeners.py`).* On X₀(14)/W the listeners lie at T = 7 ± 4√2, in Q(√2). On X¹⁴/W they lie at x² = −τ₇^{±7}, in Q(√−7). In each case the listener field is the 2-torsion field of the free quotient (14a2, resp. 14a1), and the 2-isogeny exchanges the two configurations.

## 6. The kaleidoscope

**(BOD.03–04, BOD.25, BOD.33; `checks/n1_reflective_chambers.py`, `checks/bod25_area_tail.py`.)** Γ₀(14)⁺* is the reflection group of the right-angled pentagon K with vertices ∞, F, P₇, Q₃, R. Its side lengths have sinh = √7, 1 and √(7/2), and the Gudermannians of these lengths are the angles of the configuration.

Among the 13 reflective levels, N = 14 is the only one whose group contains a native flow: a hyperbolic element with (det, half-trace, disc/4) = (p, q, s) that is a product of two vertex half-turns. Here it is H_{Q₃}H_R, whose axis is the side c = Q₃R of K (sinh c = tan γ). Its area is exactly π.

*Computed (BOD.33).* The chamber of Γ₀(N)⁺ ⋊ ⟨z ↦ −z̄⟩ is a half Ford domain, bounded by the isometric circles of the Atkin–Lehner elements. An arc of such a circle is a mirror iff (N/e)c divides ed² − 1.
- Among squarefree N ≤ 349, exactly 13 levels are reflective: 1, 2, 3, 5, 6, 7, 10, 13, 14, 21, 30, 34 and 39.
- Their areas, computed by Gauss–Bonnet, are (π/6)ψ(N)/2^{ω(N)}, and only N = 14 has area π.
- For N = 2s with s = q² − 2 prime, the chamber begins with the right-angled tail of BOD.25: sinh|B| = 1 and cosh|L_c| = q/√2 (checked for q = 3, 5, 7, 9). It closes only at q = 3.

**6.3 The tone along closed geodesics (BOD.32; `checks/n13_geodesic_periods.py`, preregistered).**
- The period of E along the closed geodesics of Q(√2), Q(√7) and Q(√14) is real, imaginary and imaginary respectively.
- The Q(√7) geodesic is the axis of the native flow: its fixed points solve 14z² + 14z + 3 = 0. Its imaginary period hears the twists of E by Q(i) and Q(√−7), and the Gross–Kohnen–Zagier ratio against the Q(√14) geodesic (twists by Q(√−2) and Q(√−7)) is exactly 1.
- The real-tori analogue of the sky rule holds in both directions (preregistered). Tunnell–Saito with the Steinberg signs a₂ = −1, a₇ = +1 assigns each genus channel of Q(√D) to X₀(14), to X¹⁴, or to silence. The X₀(14) periods of discriminant D are nonzero exactly when some channel assigned to X₀(14) has L ≠ 0 (69 of 69 genus-only D ≤ 700). For Q(√42) the nonzero channels belong to X¹⁴, and every X₀(14) period vanishes. The periods take half-integer values in (Ω⁺, Ω⁻) because the lattice of 14a is not rectangular. They must be read as exact rationals: truncating them produced a false 'failure' of the converse in our first run.
- Quantitatively, for every genus channel and every residue β of b mod 28: r_χ(β)²·Ω² = 2^ν·√D·L(E ⊗ χ_{D₀}, 1)·L(E ⊗ χ_{D₁}, 1) if the channel belongs to X₀(14), where ν = #{p ∈ {2, 7} : p | D}; otherwise r_χ(β) = 0 (69 of 69 genus-only D ≤ 700, `checks/bod32_gkz_constant.py`). This is the level-14 Gross–Kohnen–Zagier/Popa formula with its local constants made explicit. Popa's theorem (Compositio 2006) assumes D prime to the level; the cases ν ≥ 1 go beyond it, and their factor 2 per ramified prime is observed here, not quoted. It is the specialisation of the explicit Waldspurger formula of Cai–Shu–Tian (ANT 2014, Theorem 1.8), which allows any quadratic extension K/F, real quadratic K included. Their factor is 2^{−#Σ_D}, with Σ_D the primes dividing (N, D) at which the character is unramified, and this count is our ν. What is new here is only the explicit level-14 confirmation, channel by channel.
- The rule and the constant extend to every narrow class character, not only the genus ones: in the seven non-genus D < 700 (characters of orders up to 8) one has |R_ψ(β)|² = 2^ν·√D·L(E/K ⊗ ψ, 1) whenever the local rule with ψ(𝔭_p) gives the channel to X₀(14), and R_ψ = 0 otherwise. Even characters appear only in the plus symbol and odd ones only in the minus symbol (`checks/bod32_class_characters.py`).
- The Eisenstein twin. The winding of the closed geodesics around the cusps, ψ_t = Φ(γ) − Φ(γ_t), is the period of E₂(z) − tE₂(tz), t ∈ {2, 7, 14}. Its genus-twisted sums vanish for positive splittings and equal ±12(1 − χ(𝔫_t))h(D₀)h(D₁)/(w₀w₁) for negative ones. So they grow linearly in √D, against D^{1/4} for the cusp form: the bulk is coherent and the tone is not (`checks/bod32_eisenstein_twin.py`). The identity itself is classical. It follows from Meyer's theorem ζ(0, B) = Ψ(B)/12 (Hecke, Meyer, Zagier): the level-1 sum is ±12·L(0, χ), and passing to γ_t multiplies it by χ(𝔫_t).

**6.2 The room in the UV/IR coordinate (BOD.31; `checks/bod31_room_heard.py`).** Let u = η(τ)η(14τ)/(η(2τ)η(7τ)). Its numerator carries the UV cusps and its denominator the IR cusps.
- g = u⁴ is a Hauptmodul of X₀(14)⁺, and W₂ acts by g ↦ 1/g.
- g maps K conformally onto the half unit disk. The cusp goes to the centre, F to g = u(F)⁴ = 0.0795080…, P₇ to 1, R to −1, and Q₃ to e^{−i·47.811°}.
- On the sides ∞F, a = FP₇ and R∞, g is real. On the sides b = P₇Q₃ and c = Q₃R, |g| = 1.
- The four Heegner points of discriminant −56 (F, its W₂-partner and the two points over Q₃) are the branch points of X₀(14) → X₀(14)⁺: X₀(14) is w² = g⁴ − 14g³ + 19g² − 14g + 1.
- By the Kronecker limit formula, L′(0, χ₄) = −ln u(F) and L′(0, χ₂) = ln(1 + √2). Hence 2 cosh L′(0, χ₄) = exp L′(0, χ₂), and u(F) + 1/u(F) = 1 + √2.
- Every modular function with rational q-expansion is real at F, while |u(Q₃)| = 1.

## 7. The physical reading (hypothesis; not used above)

The theory of distinction reads the configuration of sections 3–5 as the source of the flavour parameters of the Standard Model. The dictionary was frozen before the latest data:

| quantity | dictionary | data, 2026-11 |
|---|---|---|
| sin²θ₁₂ | cos²α = 25/81 | JUNO 207 d: 0.3036 ± 0.0064 (+0.8σ) |
| CKM γ | arctan√(7/2) = 61.87° | LHCb 62.8 ± 2.6° |
| sin²θ₁₃ | 25/1134 | 0.02175 ± 0.00063 (+0.5σ) |
| θ₂₃ | 45° | the octant is open |

The 13-block admits three coherent packages:
- A-real: 25/81, δ = 270°;
- A-complex (registered): 25/81, δ = 241.87°;
- C-real: 350/1109, δ = 270°.

The geometry of section 5 supplies real rotations only, which favour δ = 270°. JUNO's six-year θ₁₂ and the δ measured at DUNE and Hyper-K decide among them. None of this enters the theorems above.

Among the 13 reflective chambers, the side form of the dictionary (2β = gd ℓ_X, γ = gd ℓ_Y, sin θ₁₂ = 1 − 2 sech²ℓ_Y, sin θ₁₃ = sin θ₁₂/(2 sinh ℓ_Y)) reproduces θ₁₂, θ₁₃, γ and β only at N = 14: χ² = 3.54, against at least 228 elsewhere (preregistered). The formulas were read off at 14, so this establishes uniqueness, not a derivation.

## Checks

The following scripts reproduce sections 1–5:
- `checks/pure_theory_checks.py` (245 checks);
- `checks/v12_identities.py` (42);
- `checks/stp28_deck_is_ir_mirror.py`, `checks/stp34_cover_factors.py`, `checks/stp36_half_angle_twist.py`;
- `checks/owed_ports_v1.py` (OBS.30 and STP.30);
- `checks/obs31_table.py` and `checks/obs31_x14.py`;
- for §5.4 and §6.2: `checks/bod31_room_heard.py` (40), `checks/bod31_tone_channels.py` (7), `checks/bod31_gross_points.py` (6), `checks/bod31_overtones.py` (6), `checks/bod31_cp_tone.py` (9), `checks/grv17_step_channels.py` (7), `checks/bod31_class_echoes.py` (7) and `checks/bod31_twin_listeners.py` (8);
- for §6 and §6.3: `checks/n1_reflective_chambers.py` (4), `checks/bod25_area_tail.py` (4), `checks/n13_geodesic_periods.py` (8) and `checks/bod32_real_tori_rule.py` (3).

The covering laws of BOD.23–26 are still owed (`theory/MAP.md` §5).

## References (to verify before submission)

Serre–Tate canonical lifts; Shimura reciprocity and the Weber-type function u; Cox, *Primes of the form x² + ny²* (the Hilbert class field of Q(√−14)); Atkin–Lehner; Vignéras (quaternion algebras, Eichler orders); Kubert (X₁(7)); Elkies (the Klein quartic); Izumi–Kajiwara–Watatani (the KMS state of the squaring map).
