# Rational flows of the squaring step: a genus-two Jacobian twisted by the half CP angle

*Draft v1, 2026-11-02. Theory of Distinction, paper 2 (pure mathematics). Status labels: **Theorem** = proved here; **Computation** = verified numerically, with the script named; nothing in this paper depends on the physical dictionary.*

## Abstract

For positive integers (p, q, s) consider the flow dr/dt = β(r) = −r(pr − q)(sr + q)/(psr² + q²) on the projective line, the unique flow with saddle 0, attractors r₊ = q/p, r₋ = −q/s and whose Euler step is conjugate to z ↦ z². Its six special points {0, ∞, r₊, r₋, ±iq/√(ps)} carry a (Z/2)³-cover of genus 5 whose Jacobian splits into three elliptic curves and the Jacobian J of the genus-two curve y² = −r(pr − q)(sr + q)(psr² + q²).

We prove that the quotient of this genus-two curve by the lift of the flow's time reversal is the quadratic twist of the elliptic curve E₀: y² = x(x² − 4mx + 4sm), m = p + s, by the element 2qs(m + √(pm)) of K = Q(√(pm)) (Theorem A). Since 2(m + √(pm)) = m·(2cos(δ/2))² with tan²δ = s/p, the two Galois-conjugate elliptic factors of J are twisted by the half-angle fields K(cos δ/2) and K(sin δ/2).

Consequences:
- If ps is a square, the twisting field is an explicit cyclic quartic field, and J is of GL₂-type with a quartic nebentypus (Theorem B1).
- Otherwise L(J, s) is the L-function of a twist of E₀ by a quartic Hecke character of Q(√ps), a Hilbert modular form with coefficients in Q(i) (Theorem B2).
- An empirical "quartic character" sign law for the Frobenius traces follows via Hilbert 90 (Corollary C).

E₀ lies on the modular curve X₀(2) at w = p/s, and the exchange p ↔ s is its Fricke involution, with fixed point the member (1, 1, 1), whose genus-two curve is the Bolza curve.

## Notation

| symbol | meaning |
|---|---|
| p, q, s | positive integers; the flow β(r) = −r(pr − q)(sr + q)/(psr² + q²) |
| r₊ = q/p, r₋ = −q/s, z₀ = iq/√(ps) | attractors and poles; z₀² = r₊r₋ |
| m = p + s, ρ = √(pm), K = Q(ρ) | the field of definition of the time-reversal lift |
| w = p/s | the coordinate on X₀(2); j(E₀) = 64(4w + 1)³/w |
| tan²δ = s/p, cos δ = √(p/m) ∈ K | the angle of the member; δ = γ = arctan√(7/2) for (2, 3, 7) |
| f, g, d, σ | sheet exchange z₀²/r, time reversal, the deck of the step, complex conjugation |
| E₀ | y² = x(x² − 4mx + 4sm) |
| C, J | the genus-two curve y² = −r(pr − q)(sr + q)(psr² + q²) and its Jacobian |
| μ | 2qs(m + ρ), the twist class of Theorem A |
| F = Q(√ps) | the field fixed by the cyclic subgroup in Theorem B2 (not the point F = i/√14 of paper 1) |

## 1. The family

**1.1 Definition.** Fix positive integers p, q, s. The Möbius map z(r) = (sr + q)/(q − pr) sends r₋ ↦ 0, r₊ ↦ ∞, 0 ↦ 1. Requiring that the Euler step r ↦ r + β(r) be z ↦ z² in this coordinate determines

  β(r) = −r(pr − q)(sr + q)/(psr² + q²),

with poles at ±z₀, z₀ = iq/√(ps), z₀² = r₊r₋ (uniqueness: the numerator is fixed by the three zeros, the denominator by the step; STP.02 of the theory files).

**1.2 Symmetry.** The Möbius stabilizer of the six points {0, ∞, r₊, r₋, ±z₀} is V₄ = {1, f, g, fg}:
- the sheet exchange f(r) = z₀²/r preserves β;
- the time reversal g(r) = −q(pr − q)/(p(sr + q)) satisfies β∘g = −g′β; it swaps 0 ↔ r₊ and ∞ ↔ r₋.

With complex conjugation σ the group is (Z/2)³. The fixed points of g are r = q(−p ± √(pm))/(ps), m = p + s, defined over K = Q(√(pm)).

**1.3 Homogeneity.** Every scale-free invariant of the flow depends on s/p only. Write tan²δ = s/p, so cos δ = √(p/m) ∈ K.

**1.4 The deck of the step (Proposition D).** In r, the deck involution z ↦ −z of the step is
  d(r) = −q(pr − 2q − sr)/(pq + 2psr − qs).
It fixes r₊ and r₋, sends z₀ to z̄₀, and reverses orientation. Hence σ∘d is the reflection of the upper half-plane in the geodesic (r₋, r₊), and d∘g is the rotation about z₀ by 2δ. *Proof:* direct computation (sympy, `checks/stp28_deck_is_ir_mirror.py`).

## 2. The (Z/2)³-cover

Let a = −r, b = (pr − q)(sr + q), c = psr² + q². The curve X defined by y_a² = a, y_b² = b, y_c² = c over P¹ is a (Z/2)³-cover branched exactly at the six special points, of genus 5. Its Jacobian is isogenous to

  E_ab × E_bc × E_ac × J,  J = Jac(C),  C: y² = abc = −r(pr − q)(sr + q)(psr² + q²).

For (p, q, s) = (2, 3, 7), E_bc ≅ y² = x³ + 14x (rank 2) and E_ab has conductor 2016 and rank 1. The lifts of f, g, fg are defined over Q(√ps), Q(√(p(p + s))) and Q(√(s(p + s))) respectively.

**2.1 The elliptic factors (Computation, 9 triples; `checks/stp34_cover_factors.py`).**
- E_ab is the Legendre curve with λ = −s/p, branched at the four cusps {0, ∞, r₊, r₋}.
- E_bc ≅ y² = x³ + ps(p + s)²x and E_ac ≅ y² = x³ + psq²x, as quartic-twist classes. Both have j = 1728, because {r₊, r₋, ±z₀} and {0, ∞, ±z₀} are harmonic quadruples: the UV and IR axes are each perpendicular to the axis of the poles.

## 3. Theorem A: the time-reversal quotient

**Theorem A.** Assume pm is not a square, and let ρ = √(pm), K = Q(ρ), and E₀: y² = x(x² − 4mx + 4sm). The quotient of C by the lift of g is an elliptic curve E₁ over K with

  E₁ ≅ E₀^{(2qs(m + ρ))},

and Jac(C) ~ E₁ × E₁^σ over K, where σ is the non-trivial automorphism of K, E₁^σ ≅ E₀^{(2qs(m − ρ))}.

*Proof.*
1. The substitution r = qu gives f_q(qu) = q⁵f₁(u), so C_q is the quadratic twist by q of C₁. Take q = 1.
2. Put x = (u − u₁)/(u − u₂), with u₁,₂ = (−p ± ρ)/(ps) the fixed points of g. Then g becomes x ↦ −x, and the sextic f(u(x))(1 − x)⁶ is even.
3. Its roots are ±1 (images of ∞, r₋), ±t (images of 0, r₊) with t = (p − ρ)/(p + ρ) < 0, and ±√t (images of ±z₀). The last pair follows from u₁u₂ = −1/(ps), which gives |x(z₀)|² = −u₁/u₂ = −t.
4. The leading coefficient is f(u₂). So the two quotients by x ↦ ±x are
   E₁: Y² = f(u₂)(X − 1)(X − t)(X − t²),  E₂: V² = f(u₁)(X′ − 1)(X′ − 1/t)(X′ − 1/t²).
   E₂ = E₁^σ because σ exchanges u₁ and u₂, i.e. x ↦ 1/x.
5. The identities p ± ρ = ±(ρ/m)(m ± ρ), which follow from ρ² = pm, show that X ↦ αX + β with α = (m + ρ)(p + ρ)/ρ maps {1, t, t²} onto the roots {2(m + ρ), 0, 2(m − ρ)} of E₀. So the monic model of E₁ is E₀^{(α)}.
6. A direct substitution gives f(u₂) = 2ρ(p + ρ)(m + ρ)²/(p²s³). Hence E₁ ≅ E₀^{(α f(u₂))}, and α f(u₂) ≡ 2s(m + ρ) modulo K^{×2}. Restoring q gives the claim. ∎

**Computation.** For every prime ℓ < 1200 split in K, the characteristic polynomial of Frobenius on J is (T² − e₁aT + ℓ)(T² − e₂aT + ℓ), with e₁,₂ = (2qs(m ± ρ)/ℓ) and a = a_ℓ(E₀): 2101 of 2101 primes over 23 triples (`checks/stp36_half_angle_twist.py`).

**Corollary A′ (half angles).** Since 2(m + ρ) = m·(2cos(δ/2))² and 2(m − ρ) = m·(2sin(δ/2))², E₁ is E₀^{(qsm)} twisted by K(cos δ/2), and E₁^σ is E₀^{(qsm)} twisted by K(sin δ/2). The two factors differ by the twist s(p + s), and E₁^σ ≅ E₁^{(s(p+s))}.

## 4. Theorem B: the Galois type of J

Let μ = 2qs(m + ρ). Then N_{K/Q}(μ) ≡ sm modulo squares.

**Theorem B1 (ps a square).** Let p = a², s = b², and assume m = a² + b² is not a square. Then μ^σ ≡ μ mod K^{×2}, and L = K(√μ), given by x⁴ − 4qm x² + 4q²mb², is a cyclic quartic field. Hence J ~ A_f with f = f_{E₀} ⊗ ψ, where ψ is a quartic Dirichlet character cutting out L. The nebentypus is ψ² = χ_m and the coefficient field is Q(i). In particular a_ℓ(f) = ψ(ℓ)a_ℓ(E₀).

*Proof.* N(μ) ≡ m is a square in K, so μ^σ/μ ∈ K^{×2} and L/Q is Galois of degree 4. It is not biquadratic, because μ ∉ Q·K^{×2}. Hence Ind_K^Q χ_μ = ψ ⊕ ψ̄, and L(J, s) = L(E₀ ⊗ ψ, s)·L(E₀ ⊗ ψ̄, s). ∎

**Computation.** Gal(L) = C₄. Both Frobenius forms — split primes (T² − ψ(ℓ)aT + ℓ)² and inert primes (T² − ℓ)² + a²T² — hold for (a, b, q) ∈ {(1,2,1), (1,2,3), (2,1,3), (1,3,5), (2,3,1), (2,5,7), (3,2,5), (1,4,3)} at all primes < 900 (`checks/stp35_zi_locus_quartic.py`).

**Theorem B2 (ps not a square).** The Galois closure of K(√μ) has group D₄. Its quadratic subfields are K, Q(√(sm)) and F = Q(√ps), and F is fixed by the cyclic subgroup C₄. Hence Ind_K^Q χ_μ = Ind_F^Q ψ_F for a Hecke character ψ_F of F of order 4, and

  L(J, s) = L(E₀/F ⊗ ψ_F, s),

the L-function of a weight-2 Hilbert modular form over F with coefficients in Q(i). Over F, Z[i] acts on J.

*Proof.* Now μ^σ ≢ μ, so K(√μ, √μ^σ) has degree 8. Its quadratic subfields are generated by √(pm), √N(μ) ~ √(sm) and their product √(ps). The subgroup fixing K, and the one fixing Q(√(sm)), each contain the two independent sign changes of √μ and √μ^σ, so both are Klein. The remaining index-2 subgroup is cyclic and fixes F. ∎

For (2, 3, 7): K = Q(√2), F = Q(√14), and E₀ has j = 108000/49, minimal-twist conductor 896, rank 1. The Jacobian of the member has analytic rank 1, with L′(J, 1) = 13.0275047282 (computed; the transcript source is listed in `theory/MAP.md`).

## 5. Corollary C: the sign law

Call a prime ℓ of class (1, 1) if (p(p + s)/ℓ) = (s(p + s)/ℓ) = 1. Let T(F_ℓ) be the norm-one torus of F_ℓ[i], and χ₄(x) = x^{|T|/4}. Put e^{2iδ} = (p − s + 2i√(ps))/(p + s).

**Corollary C.** For ℓ of class (1, 1), the Frobenius polynomial of J is (T² − tT + ℓ)² with t = ε(ℓ)a_ℓ(E₀) and

  ε(ℓ) = (q/ℓ)·χ₄(e^{2iδ}) = (2qm(m + ρ)/ℓ).

*Proof.* By Hilbert 90, e^{iδ} = Y/Ȳ with Y = 1 + e^{iδ}, so the quadratic character of the torus satisfies χ₂^T(e^{iδ}) = (N(Y)/ℓ) = (2(1 + cos δ)/ℓ). This holds for the split torus (ℓ ≡ 1 mod 4) and the inert one (ℓ ≡ 3 mod 4) alike. Combine with Theorem A and (sm/ℓ) = 1. ∎

**Computation.** 1593 of 1593 class-(1, 1) rows over 23 triples agree with both forms. This law was first found empirically (1052/1052 rows on 12 triples) with the quartic-character form, before the twist structure was known.

## 6. The X₀(2) family

**6.1** j(E₀) = 64(4w + 1)³/w with w = p/s. This is j(2τ) for 64w = (η(τ)/η(2τ))²⁴. The 2-isogenous curve has j = 64(w + 4)³/w², which is j(τ).

**6.2** The exchange p ↔ s, i.e. w ↦ 1/w, is the Fricke involution W₂ of X₀(2). Its fixed points are:
- w = 1 (τ = i/√2, CM by Z[√−2]): the member (1, 1, 1), whose genus-two curve y² = r − r⁵ is the Bolza curve. Its Jacobian corresponds to a CM newform of level 64 with Hecke field Q(i).
- w = −1, a degenerate curve.

**6.3** Among positive w, the only CM members are w = 1, 8 and 1/8.

**6.4** (Computation) The ps = □ locus has an explicit level formula N_u = 2^e ∏_{odd ℓ | ab} ℓ ∏_{odd ℓ: v_ℓ(a²+b²) odd} ℓ with cond J_u = N_u². It was written down before computation and confirmed on four new cases. Theorem B1 explains its form: cond(J) = cond(E₀ ⊗ ψ)².

## 7. Questions

1. The 2-part of the conductor of J has no law yet (exponents 13, 12, 8, 11, 13, 12, 11, 10, 13, 12, 6 along the ladder (k, 2k − 1, 4k − 1), k = 2…12).
2. BSD for J at the rung (3, 5, 11): the L-function was out of reach.
3. Is there a modular parametrization of the whole (Z/2)³-cover — the six special points as a level structure — that explains why the three quadratic subfields of the biquadratic field Q(√p, √s) carry the three lifts of V₄?
4. *(Remark, 2026-11-02; `checks/bod31_cp_tone.py`.)* The half-angle pair of Corollary A′ has a modular shadow. The two Galois-conjugate weight-3 CM newforms of level 56 over Q(√2) carry the quark phase γ (a₃ = 2√2) and the lepton phase γ + π (a₃ = −2√2). At (2, 3, 7) their critical values satisfy L(lepton, 2)/L(quark, 2) = (5√2 − 1)/7 = ε·tan²(γ/2) exactly, with ε = 1 + √2. The analogue at (2, 5, 23) (level 184) is (505√2 − 41)/713 = −ε(13 − 21√2)/(13 + 21√2), not ε·tan²(γ/2) of that member. So the identity is level-specific, and how it relates to the twist 2qs(m + √(pm)) of Theorem A is open. The weight-5 analogue does not continue the pattern: there the two gauges ±ϖ² are rational forms with L(lepton)/L(quark) = 5√2/6 at s = 1, 4 and 21√2/22 at s = 2, 3, so the tanh form tanh(3 ln ε/2) of the weight-3 ratio is a level-14 coincidence (`checks/bod31_cp_weight_law.py`).

## Sources in the repository

- Theorem A and Corollary C: `theory/STP_step.md` STP.36; check `checks/stp36_half_angle_twist.py`.
- Theorem B: STP.35; check `checks/stp35_zi_locus_quartic.py`.
- Proposition D: STP.28; check `checks/stp28_deck_is_ir_mirror.py`.
- The family, the cover and the X₀(2) facts: STP.02–03, STP.28–29, STP.34–35; the CM and level data come from the part 3 transcript and are listed as owed checks in `theory/MAP.md` §5.

## Appendix: verification counts (2026-11-02)

| statement | test | result |
|---|---|---|
| Theorem A | charpoly(Frob_ℓ \| J) = (T² − e₁aT + ℓ)(T² − e₂aT + ℓ), all ℓ < 1200 split in K, 23 triples | 2101/2101 |
| Corollary C | quartic-character form = half-angle form = observed sign, class (1, 1), 23 triples | 1593/1593 |
| Theorem B1 | Gal(L) = C₄ and both Frobenius forms, 8 cases (a, b, q), ℓ < 900 | all rows |
| §2.1 factors | j(E_ab) = j(−s/p); quartic classes of E_bc, E_ac | 9/9 triples |
| Proposition D | d fixes r±, d(z₀) = z̄₀, det < 0, d∘g = R_γ (sympy, symbolic in p, q, s) | identities |
| (2, 3, 7) | E₀ has j = 108000/49; the corpus model of E over Q(√2) is E₀^{(5+3√2)} ≡ E₀^{(3−√2)} = E₀^{(μ)} | by hand and PARI |

## References (to verify before submission)

- J.-P. Serre, J. Tate: canonical lifts of ordinary elliptic curves (Lubin–Serre–Tate).
- J. W. S. Cassels, E. V. Flynn, *Prolegomena to a Middlebrow Arithmetic of Curves of Genus 2* (quotients of genus-two curves by involutions, Richelot).
- K. S. Williams, R. H. Hardy and others: explicit cyclic quartic fields Q(√(A(D + B√D))).
- B. H. Gross, D. Zagier; D. A. Cox, *Primes of the Form x² + ny²* (class fields of Q(√−14)).
- J. Quer; E. González: Q-curves and abelian varieties of GL₂-type (for Theorem B).
- The PARI/GP Development Group, PARI/GP 2.15+ (hyperellcharpoly, bnrclassfield, alginit).
