# PROMPTS and handoff (2026-11-17)

Written when the session limit ran out. Part A says what is done, part B what is owed, part C holds the prompts P1–P20 that the ▷ lines of the theory files refer to, part D is the triage of the user's list of 11-17. Constants and rules: THEORY.md header and §7; add rule A.1 and principle P14.

## A. Done and committed on branch v12 (pushed)

- New blocks: STP.37 (sign law, three forms), STP.38 (zero of time), OBS.35 (one tick; weight-2 forms), BOD.35 (period formula with ramified level primes), FLV.18, GRV.18 (attractor of AESZ34), GRV.19; additions to STP.10, STP.14, STP.30; ▷ lines at the ends of blocks.
- THEORY.md: §1.14, §2a (nine trails), stale "Ising face forces q² = p + s" fixed in §0 and §2, catalogue lines, holes 12–14, principle P14, rule A.1, assessment.
- Checks (all pass): `bod35_period_constant_D7.py` (22: D = −7 gives √7/16, D = −31 gives √31/32, D = −56 gives √14/4), `stp37_sign_law_forms.py` (8; 555 primes), `stp38_zero_of_time.py` (8), `obs35_weight2_halfangle.py` (10; PARI: level 392 x⁴ + 12x² + 28, level 448 x⁴ + 12x² + 8).
- Literature read by the web agent (raw text in `literature/raw/`, not versioned): arXiv:1912.06146 (facts in GRV.18; L-values recomputed in PARI to 30 digits); Cardona–Quer math/0203165 (facts in STP.37).

## B. Owed (P0, mechanical, in this order)

1. (done 11-18) DEAD.md §1, add (11-17): helium-4 film creep, two-fluid model and T_λ as g vs T_R (velocity flips all components; T_λ depends on pressure; 9.795 K is nothing). ln(2/ln 2) = π/3 + f(ε₂, s₀, |z₀|) (weights differ, A.1). "Four CM points on the axis = Z/4 = four observers" (they are F, 2F, 7F, 14F with group V₄; FLV.18). Targets 14.29°, 35.77° and (A + B)/γ = φ/2 (no source script; √5 not in H). "2^{−μ} with generic constant √|D|/2" (BOD.35). "x₀ = m/μ is a family law for the rank-1 point" ((6, 5, 19): norm 22 992 001 is not a square). Kerr stays as recorded 11-09. From the user's list: part D below.
2. Preprint C (`papers/periods_level14_preprint_v1.md`): abstract, §5.4 last paragraph, §5.5 (iii), §5.6, §6 Q1 → the statement and proof of BOD.35 (full proof text: project document `claude/proof_C56_maass_periods_v1.md`). Rebuild its PDF.
3. Preprint A: remark and references: Cardona–Quer (Trans. AMS 359 (2007) 2831–2849), Cardona–González–Lario–Rio (Manuscripta Math. 98 (1999) 37–54). Theorem A is the explicit form of their Prop. 5.1 / Thm 5.5 on the locus √t ∈ Q, t = 1/(4cos²α).
4. MAP.md: §5 the four new checks; §7: 1912.06146 read and recomputed; Cardona–Quer read; Liu–Masri–Young not compared; Barrucand–Cohn confirmed numerically.
5. NEXT.md: N15 attractor bridge (P7–P9), N16 period theorem (P2, P3, P14), N17 sign law (P4, P5), N18 clock (P10–P12), N19 BSD quotient (P6).
6. Notes `literature/attractors_aesz34.md`, `literature/d4_locus.md` from the raw text.
7. Pull-request description; project documents: the root THEORY.md, STP, OBS, BOD, FLV, GRV on claude.ai are older than the repository.
8. Duplicates: a script listing paragraphs of `theory/*.md` with 8-word-shingle Jaccard ≥ 0.8; remove only after the user sees the list; removed text goes to `archive/`.

## C. Prompts (each: read the named blocks first; freeze the expected result with a hash before computing; report PASS/FAIL per check; dead things in a separate list)

- P1. Table for the projective family (p, p + 1, p² + p + 1), p ≤ 12: genus of X₀(ps), h(Q(√−ps)), is ps reflective (BOD.33). Expected: only p = 2 has genus 1.
- P2. Maass forms on the Shimura curve X¹⁴ (B_{2,7}): compute a few, test |P_χ|² against BOD.35 for the channels with w_p = −χ(𝔭_p). Expected: the same constant with the same 2^μ.
- P3. BOD.35 on the real side without common primes: D = 113 (I² = √113|Γ|⁴LL/(16π)), D = 57 (√57/(64π), two narrow classes); cubic characters of Q(√−31) against L(½, u × θ_χ): √31/32.
- P4. Quadratic reciprocity in G = Q(√2, √−7) for (ϖ/𝔏): express ε(ℓ) as (λ_ℓ/𝔓₃) times a 2-adic Hilbert symbol; test on the primes of `stp37`. Expected clean form: 60%.
- P5. Family version of STP.37 / OBS.35 for (3, 5, 11), (6, 5, 19), (2, 5, 23): field of the sign law, its conductor, the weight-2 CM character of Q(√−ps).
- P6. BSD quotient for E₁ over Q(√2) (STP.36): periods at both real places, Tamagawa numbers, torsion, regulator from ĥ(P) = 6.5847810737, L′ = 13.0275047282. Expected |Ш| = 1 (85%); it must be an odd square.
- P7. Periods of 4a = 14.4.a.a from our side: weight-4 Brandt/Gross data in B_{2,∞} and B_{7,∞}; find two loudnesses whose ratio is L₄(2)/L₄(1) = 1.3620101756 (v* = 3.0347891277 = 7L₄(2)/(πL₄(1))).
- P8. S-unit rule: for known rank-two attractor points of other one-parameter Calabi–Yau families, factor the values of the discriminant factors; are they S-units with S = primes of the level? Expected: yes in most cases (60%).
- P9. Banana integral at p² = −7: point counts of the fibre of the Hulek–Verrill family over F_{2^k}; is the Frobenius at 2 related to τ₇? (open; H 20%).
- P10. Draw the τ half-plane: pentagon K, the roads (0, ∞), (1/2, −1/7), F, the curve |T̂| = 1, mirror points (−2 ± 3√2)/14, (7 ± 3√7)/14. SVG, no interpretation.
- P11. Three-gap structure of the points kγ/2 mod 2π, k ≤ 64, against γ/π = [0; 2, 1, 10, 357, …]; state it as a property of the clock; no comparison with data before freezing.
- P12. Heights: table of T(τ) at τ = small rationals as products of powers of 2, 3, 7 and other primes; verify Σ_v ln|T|_v = 0; which τ have t in Z·ln 2 + Z·ln 3 + Z·ln 7 (S-unit points of T).
- P13. Get Cardona–González–Lario–Rio (1999); compare their Weierstrass model of the quotient with E₀^{(2qs(m + ρ))}.
- P14. Write the Tamagawa-measure bookkeeping for BOD.35 (Yuan–Zhang–Zhang normalisation) so that the constant κ is derived without Eisenstein series.
- P15. The tick as a channel: rates from the two moduli 3ε_u, 3/ε_u against the embeddability threshold of tod_pack S08.
- P16. m₂/m₃ = ε_u⁻²: with m₁ = 0, Σm = 58.7 meV; list what would distinguish it from FLV.13 and at which precision.
- P17. Freeze two registries (lepton: D1, D3, D4, D5; quark: D2, D6, α) with hashes and kill thresholds (FLV.18).
- P18. Null model for sin θ₃ = 5/126 against |V_cb|, |V_ts|, |V_td|, |V_ub| over the 13 reflective levels (A.0).
- P19. Josephson/Adler model with locked phase θ₁₂ and symmetry T·C₂ (GRV.19, NEXT N2): one observable that a T-symmetric junction lacks.
- P20. For every block without a ▷ line write one (a computation with an expected result); list near-duplicate paragraphs (B.8).

- P21. Fetch the current θ₂₃ (both octant solutions: NuFIT 6.x or newer, the T2K + NOvA joint fit), Δm²₂₁ (JUNO; KamLAND + solar) and Δm²₃₁. Compute the pulls of D5 (45°), D5b (48.590°, sin² = 9/16) and M (Δm²₃₁/Δm²₂₁ = 33.971 with m₁ = 0). Record them in FLV.14 and FLV.19 without touching the frozen text.
- P22. Null models: for D5b, one-index families of the same complexity (1 − k/m², (m² − k)/(m² + k), …) against both octant solutions; for M, the units of the seven fields Q(√d), d ∈ {±1, ±2, ±7, ±14}, and their squares against √(Δm²₃₁/Δm²₂₁). How often does a member fall within 1σ by chance?
- P23. The Brannen phase as an angle: arguments of small elements of G and H (norm ≤ 10⁴) within 10⁻⁶ rad of 0.2222220471; freeze the null rate on random targets first.
- P24. The Selberg trace formula of the room: list the primitive closed geodesics of Γ₀(14)⁺ up to length 12 (the step row m = 2, 3, 4, 5, 9, … and the other cosets) next to the Maass spectrum of BOD.34; is there a rule that pairs the walls with the low tones?
- P25. For each of the 13 reflective levels of BOD.33, list the wall traces in the Atkin–Lehner cosets. Is any other room the full first period of one coset's trace law? Expected: only 14 (60%).

- P26. Rooms whose fifth vertex is a corner of angle π/k (k = 2…8): classify the integer solutions of cosh b·sinh a·sinh c = cos(π/k) + cosh a·cosh c with √p·cosh ∈ Z (p = 2, 3, 5, 7) for all three walls. Expected: none (70%).
- P27. The clock root {0, 1}: which observer sees Q(ζ₈)? B_{2,∞} = (−1, −1) contains Q(i), Q(√−2) and K; B_{7,∞} contains Q(i) and Q(√−2) too. Is there a CM object at level 8 or 64 (the Bolza member, S₂^new(64, χ₈)) that plays the clock's role, and is the rotation by π/2 the quartic character of the sign law (STP.37)?

- P28. Colour the tiles of `papers/figures/grid_from_F.py` by the class in Cl(K) = Z/4 of the K-corner they contain (F class 1, Q₃ class 𝔭₃, and their images). Is the class constant along type-1 lines, periodic along type-14 and type-2 lines? Expected: the class changes by 𝔭₃ across a type-2 line (50%).
- P29. Ternary memory for long chats: records in levels L0, L1, …; a new message is an L0 record; three records of one level merge into one of the next (keep the invariants and the addresses, drop mirror images). Implement it as a script over the saved session logs and measure how many rare ideas survive (cf. tod_pack F01–F04).

- P30. Check BOD.39 numerically on P. Take h(r) = e^{−r²/(2σ²)} (σ ≈ 3). Left side: the Neumann and Dirichlet tones of P below r ≈ 12 (extend BOD.12) and the continuous part from Λ_G. Right side: enumerate the loxodromic classes of B̂i(14)⁺ by normalized trace up to |trace| ≈ 40 (complex lengths L = 2 arccosh(t/2), centralizer data), the elliptic classes at the vertices of BOD.22, the two cusp terms. Expected: agreement to the truncation error. Record where the sum is dominated (the walls' loops 2b, 2c, 2a or the screws).
- P31. List the 30 shortest loops of P with their rotation angles θ (from L = ℓ + iθ). Freeze before looking: does any θ equal γ, 2γ, θ₁₂ or arcsin(3/4) to 10⁻⁶? Null model: the same list for the reflective D = 17 and 39 (BOD.06).

## D. Triage of the user's list of 11-17 ("in order of appearance")

Right and already in the corpus: items 1–14 of the first part (β, zeros, z₀, P(r), disc P = q⁶), cos α = 5/9, 25 + 56 = 81 = N(5 + 2√−14), sin²θ₁₃ = sin²θ₁₂/14, d(z₀, F) = ln 3, the nome polynomial 36x² − 36x + 7.
New and kept (STP.10 addition): (2, 3, 7) = (|A¹|, |P¹|, |P²|)(F₂); the correct identity is |P²| + |A¹| = |P¹|² (for every p), not |P²| + 1 = |P¹|².
Wrong (to DEAD): γ > π/2 and cos γ < 0 (γ = 61.87°, cos γ = +√2/3); cos²(γ/2) = (3 − √2)/6 (it is (3 + √2)/6; the other root is sin²); the tower halves to γ/4 and gives "angles of the next generations" (it stops at γ/2 in H); "the sign bit follows from Catalan" (r₊r₋ < 0 for all positive p, q, s); h(K) = q + 1 as a law; "explicit generators of H are an open case of Hilbert's twelfth problem" (H = K(√(2√2 − 1)) is classical); "computing L′(J, 1) closes BSD and gives masses" (L′ is computed; the rank part is a theorem; masses do not follow); "sin²θ_n = 25/(81·14^{n−1}) are the three mixing angles" (θ₂₃ = 45°; the n = 3 value is the low-prior candidate of FLV.18); "no Pythagorean triple ⟹ non-Cartesian geometry"; condition B (s = 2^q − 1) has no origin: use STP.10.
Open and cheap: rank of y² = x³ + 1 over K (twist by −14) for "Catalan over O_K" (one PARI line).
Large open problems: nothing in the corpus touches P vs NP or 3-SAT (H < 1%). BSD: only the numerical quotient P6.
