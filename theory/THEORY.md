# The Theory of Distinction — master file

⟡ Living readings (added 11-08 at the user's request): lines between ⟡ marks are images and analogies that make the mathematics easier to hold in mind. They are not claims, carry no T/S/H label and are not evidence. To read a file without them: grep -v "⟡" FILE. ⟡

▷ Forward lines (added 11-17 at the user's request): lines between ▷ and ◁ say what to do next from that exact place: a computation with its expected result, or the ID of a ready prompt in `PROMPTS.md`. They are directions, not claims and not evidence. To read a file without them: grep -v "▷" FILE. ◁

**v12 · 2026-11-02 · last update 2026-11-18 (§1.15; `TABLE.md`)** · replaces `pure_theory` v11 (2026-10-25) · English.
This file is rewritten in place; superseded versions go to `archive/`. Read it first.
The set: this file + six domain files (`STP_step.md`, `LNS_lens.md`, `BOD_body.md`, `OBS_observers.md`, `FLV_flavour.md`, `GRV_gravity.md`) + `DEAD.md` + `MAP.md` + `NEXT.md` + `../checks/`; `TABLE.md` is the theory on one page (added 11-18), `PROMPTS.md` holds ready prompts.
Labels: **T** proved, or computed with a check · **S** structural reading · **H** hypothesis (estimate in %). Dead material lives only in `DEAD.md`; directions (not results) live in `NEXT.md`; since 11-17 short forward lines ▷ … ◁ also stand at the ends of blocks, and ready prompts for cheaper models are in `PROMPTS.md`.
IDs are stable: STP (step, selection, tower), LNS (lenses, ladder, codes), BOD (body), OBS (observers and reading), FLV (flavour, masses, data), GRV (gravity). Here one line per claim; full text in the domain file; ★ marks blocks new in v12.
Conventions: √−14 = √2·√−7; (p, q, s) = (2, 3, 7); K = Q(√−14), Cl(K) = Z/4 = ⟨𝔭₃⟩; F = i/√14; z₀ = qF = 3i/√14; W = −s/p = −7/2; γ = arctan√(7/2) = 61.8745°; α = arccos(5/9) = 180° − 2γ; θ₁₂ = 2γ − 90° = 33.749°; ϖ = √2 + √−7 = 3e^{iγ}; G = Q(√2, √−7) (genus field of K); H = Hilbert class field of K; M = Q(i, √2, √7).

---

## 0. In one sentence, and in one paragraph

**One sentence (T up to the last clause).** A binary distinction — the step z ↦ z², Frobenius at 2 — lifts canonically only on an ordinary curve, and over F₂ there is one ordinary class up to twist (a = ±1; LMFDB 1.2.ab, 1.2.b); its Frobenius fixes one cross-ratio W = −7/2; the four zeros of the resulting RG flow are the four cusps of X₀(14); their two pairs interlace, and the two diagonals cross at the CM point F = i/√14 under the angle α = arccos(5/9); *physics is what an observer at F sees* — angles (mixing, CP) on the algebraic layer, times (masses) on the transcendental layer (H: the dictionary).

**One paragraph.** The binary step z ↦ z², required to be the Euler step of an RG flow on a line with a saddle and two attractors of opposite sign, gives a unique β(r) = −r(pr − q)(sr + q)/(psr² + q²) (STP.02). Requiring the step to be the canonical lift of Frobenius fixes s/p = 7/2 (STP.08); the Frobenius triple (Q, 2Q − a², 4Q − a²) satisfies q² = p + s only for Q = 2, a = ±1 (STP.10; the Ising variable of STP.09 is a rewriting and forces nothing): (2, 3, 7) and level 14. In τ = r/3 the four zeros of β are the cusps 0, 1/2, ∞, −1/7 of X₀(14) (BOD.01): the UV pair {0, ∞} and the IR pair {1/2, −1/7} interlace exactly because r₊r₋ < 0 — the one sign bit of the theory — and their geodesics cross at the Fricke point F under α (BOD.27–28). The flow is the boundary trace of a hyperbolic element (det p, half-trace q, discriminant 4s; BOD.23); its full symmetry is V₄ = {1, f, g, fg} — sheet exchange, time reversal and their product — which acts on the cusps as the Atkin–Lehner group; time reversal and the CP tick 2 − √−14 differ only by the deck involution of the step (STP.28). Every scale-free invariant depends on s/p = tan²γ alone (STP.29): there is one angle γ, and it appears (as γ, 2γ, α = π − 2γ or θ₁₂ = 2γ − π/2) at once as the crossing angle at F, the argument arg ψ(𝔭₃) of the Hecke character at the generator of Cl(K), the phase of Frobenius at 3 (e^{t(F)} = 5 + 2√−14 = 9e^{iα}), the locked phase of the flow written on the circle (an Adler equation with locked phase θ₁₂), and the angle whose successive halvings generate the class field tower K ⊂ G ⊂ H = K(u(F)) (OBS.30). Over this sits one automorphic structure — level 14 with 14a1 at its centre — and exactly four observers, the quaternion algebras B_b (body M₂(Q), flavour B_{7,∞}, gravity B_{2,∞}, X¹⁴ B_{2,7}), blind where they ramify, with a common time tree T₄ (OBS.01–03); Jacquet–Langlands rigidity between flavour and gravity forces cos²γ = 2/9 and q = 3 again (OBS.14); which sector takes the root e^{iγ} and which −e^{iγ} is a gauge bit — only their difference π is physical (OBS.31). Read through the dictionary (H): sin²θ₁₂ = 25/81, γ_CKM = 61.87°, δ_PMNS from room 33, tan²δ = 11/3 (branch open), sin²θ₁₃ = 25/1134, θ₂₃ = arctan(tanh a) = 43.0887° (sin²θ₂₃ = 7/15) [restored to the object 12-11, FLV.22], Koide (A, δ) = (√2, 2/9). The gravity branch (scribes su(2) = Hamilton quaternions over Q) gives λ_DeWitt = 1, curvature from a three-point order defect, and the conformal mode = 14a1 with a gap of one bit per tick (GRV). Open seams: the physical system in which the dictionary becomes a derivation, and the masses (the time side).

⟡ The whole T core in one image: four harbours on the shore of the hyperbolic sea (the cusps of X₀(14)), two straight roads between opposite harbours (the UV and IR diagonals), and the crossroads F where the roads meet at the angle α. Everything else in the theory is what you see standing at that crossroads. ⟡

⟡ Seen whole, the theory is one crystal and six windows. The crystal is the arithmetic of K = Q(√−14) at level 14: a class group Z/4 generated by the prime over 3, one CM point F, one ideal quadrilateral. The windows are the sectors: the step looks in through Frobenius at 2, the lenses through finite fields, the body through mirrors and tones, the observers through quaternion algebras, gravity through the scribes' algebra, flavour through a dictionary. Every window shows the same crystal; whether the crystal is also the world is the dictionary's question, and it will be answered by data, not by the windows. ⟡

---

## 1. What stands behind it: one quadrilateral seen from its centre

This section is the v12 synthesis. Each item is a pointer to T blocks; S marks a reading, H a hypothesis.

### 1.1 The master statement (T)

Let the binary step z ↦ z² (a) be the Euler step of an RG flow with three zeros of mixed sign (saddle 0, attractors r₊ > 0 > r₋), (b) be a canonical lift of Frobenius at 2, and (c) be critical as an Ising decimation. Then:

1. the flow is unique: β = −r(2r − 3)(7r + 3)/(14r² + 9), P(r) = 14r² − 15r − 9 (STP.02, STP.08–10);
2. in τ = r/q its four zeros are the four cusps of X₀(14), and β is the unique Fricke-invariant field on the boundary (BOD.01);
3. the UV pair {0, ∞} and the IR pair {1/2, −1/7} interlace; the diagonals cross at F = i/√14, the fixed point of w₁₄, at cos α = 5/9; the IR axis makes the angle θ₁₂ with the Fricke mirror (BOD.27–28, OBS.31);
4. the flow's full holomorphic symmetry is V₄ = {1, f, g, fg}, the three matchings of the four cusps, inducing the Atkin–Lehner permutations; f is Fricke (sheet exchange), g is time reversal (STP.28);
5. every scale-free invariant of the flow and of the step is a function of s/p = tan²γ alone (STP.29);
6. the same γ is the argument of the CM Hecke character at the generator of Cl(K): ψ(𝔭₃) = √p + √−s = ϖ (OBS.26), and the class field tower of K is the halving of this angle (OBS.30).

### 1.2 One angle, many faces (T; read with STP.29)

| face | exact form | ID |
|---|---|---|
| flow | CR(0, ∞; r₊, r₋) = W = −tan²γ; cos 2γ = −w*/u* = −5/9 | STP.03, BOD.28 |
| geometry | the diagonals cross at F under α = π − 2γ | BOD.27 |
| residue | arg Res_{z₀}β = θ₁₂ = 2γ − π/2; Res_F τ̇ = (9/(28√14))e^{iθ₁₂} | STP.04 |
| Frobenius at 3 | e^{t(F)} = 5 + 2√−14 = 9e^{iα}, the generator of 𝔭̄₃⁴ | BOD.05, STP.24 |
| Hecke character | ψ(𝔭₃) = √2 + √−7 = 3e^{iγ}; Taylor numerators are Lehmer numbers of ϖ | OBS.26, STP.04 |
| class field | K ∋ e^{2iγ}, G ∋ e^{iγ}, H ∋ √(3ε)·e^{iγ/2}, H = K(u(F)) | OBS.30 |
| dynamics on the circle | dθ/dt ∝ −sin 2θ·sin(2θ − 2γ); Adler form dφ/dt = (sin θ₁₂ − sin φ)/cos θ₁₂, locked phase θ₁₂ | STP.28 |
| Bloch sphere | P(0 → r₊) = cos²γ = 2/9; the rates split cos²γ : sin²γ; Pancharatnam phases γ, γ − 90° | STP.03–04 |
| observers | JL on spin 1: (9c − 2)(c − 1) = 0 ⟹ cos²γ = 2/9; all 576 cross ticks give 𝔭̄₃⁴ | OBS.07, OBS.14 |
| Ising | the fixed points of the sheet exchange in x = e^{2K} are e^{±2iγ}, K = ±iγ | STP.09, STP.31 |
| elliptic time | the elliptic logarithm of the generator G₁ = (2, 6) of y² = x³ + 14x is a(G₁) = Φ(γ)/(2ϖ_lem), with Φ(ψ) = ∫₀^ψ dt/√(sin 2t) (a lemniscatic integral of the CP angle) | STP.32 |
| Galois of the genus-2 Jacobian | the time-reversal quotient is E₀ twisted by the half-angle field K(cos γ/2), its Galois conjugate by K(sin γ/2): the quark phase γ and γ + π (called the lepton phase until 12-11; the object's lepton phase is room 33's, FLV.22), swapped by √2 ↦ −√2 (T, proved) | STP.36 |

Homogeneity (STP.29) says these are one number, not ten confirmations. What is not automatic is that this number is fixed by arithmetic (the canonical lift, I3) and that it is at the same time the argument of a small-norm CM element of the level's own field — so the angle lives in the class field of the level.

⟡ One angle, ten faces: the same γ is a crossing angle, the argument of a Hecke character, a phase of Frobenius and a locked phase, as if one key fitted ten doors in ten buildings. The surprise is not that it fits ten doors, since homogeneity makes the doors identical; it is that the key itself was cut by arithmetic (the canonical lift). ⟡

### 1.3 The bit (T)

One sign, r₊r₋ < 0, is equivalent to each of:
- the UV and IR pairs interlace; their axes cross; an observer point F exists (BOD.27, OBS.31);
- the circle of cusps 0 – 1/2 – ∞ – −1/7 carries the divisors 1, 2, 14, 7 as a Gray code — a Hamiltonian cycle of the isogeny square E, E/C₂, E/C₁₄, E/C₇ (BOD.28);
- the branch points ±z₀ are imaginary: the cover has monodromy, the EP sits at imaginary trace, fσ is antipodal (Kramers Θ² = −1) (STP.03);
- the Minkowski signature (1, 3) of the body P = B̂i(14) (BOD.06);
- the Gauss sum g_s is imaginary (s ≡ 3 mod 4; STP.11).
(S) Without the bit there is no crossing, hence no observer and no angle: *an observer is the crossing of two distinctions.*

⟡ The one sign bit r₊r₋ < 0 says the two lakes lie on opposite sides of the pass. Flip it and the diagonals of the quadrilateral stop crossing, the crossroads F disappears, and with it the observer. ⟡

### 1.4 Three primes, three roles (S on T)

- **2 — distinction**: the bit, the degree of the step, the isogeny P₇–R between the w₇ vertices, the denominator of r₊, the ramified prime of gravity B_{2,∞}.
- **3 — time**: the tick 𝔭₃ (generator of Cl(K) = Z/4), Frobenius at 3, the isogeny F–Q₃ between the w₁₄ vertices, the shortest Hecke loop with a phase (length 3), the common tree T₄ at 3, the scale q.
- **7 — space**: the Hasse/Klein skeleton (PSL(2, 7), Fano, Im𝕆), the lenses, the denominator of r₋, the ramified prime of flavour B_{7,∞}.
- **Closure 3² = 2 + 7** (Catalan): the Ising face, the principal 𝔭₃⁴ = (γ_e), γ_e = −5 + 2√−14 = ϖ², with 3⁴ = 5² + 14·2² (OBS.30), the clock closure |T₁| = 8 (LNS.15).
(BOD.26: the vertices are linked by isogenies of degree 3 = q (F–Q₃) and 2 = p (P₇–R).)

### 1.5 Time reversal, CP and the forgotten bit (T; S; H)

- (T) g(r) = R_γ(−r); in the step coordinate z, R_γ = d∘g with d: z ↦ −z, the deck involution of z ↦ z². Hence F∘R_γ = F∘g: **one step cannot tell time reversal from the CP tick**; g is not in Γ₀(14)⁺* (det −18 = −2·3²: one bit and two ticks, like 2 − √−14) (STP.28).
- (T) In the quarter-angle θ, g is the reflection about θ = γ/2 — the direction whose phase e^{iγ/2} (times √(3ε)) generates the Hilbert class field (OBS.30). The axis of time reversal is the top of the class field tower.
- (S) The tick ln 2 = h_top is the one bit the step forgets per iteration; that bit is the d-orbit, and d = R_γ∘g = "CP after T".
- (H ~5–10%, new in v12) This is the arithmetic face of CPT: observables of the step are functions on the quotient by CP∘T. A falsifiable form is still missing — see `NEXT.md`.

### 1.6 Two layers (T; S)

Lindemann: a non-zero angle is never both "angular" (e^{iθ} ∈ Q̄) and "temporal" (θ ∈ Q̄). All mixing angles and CP phases of the dictionary are angular (e^{iγ}, e^{iθ₁₂}, e^{iθ₁₃}, e^{iπ/4} algebraic); the Koide phase δ_K = 2/9 rad is temporal. The bridge is δ_K = cos²γ — a probability (STP.03) that becomes a time. (S) Masses are the only sector on the transcendental layer, generated by c·ln(r − z₀) (STP.04, FLV.08; principle P6).

### 1.7 Observers and the gauge bit (T)

- Four observers B_b, b ∈ {1, −1, −3, 3}: body M₂(Q), flavour B_{7,∞}, gravity B_{2,∞}, X¹⁴ = B_{2,7} (OBS.01).
- Distinctions live only in the body: axes with rational ends need square-discriminant forms, impossible in a division algebra; definite sectors see points only (OBS.31).
- In flavour Z[√−14] embeds in two types, switched by the tick 𝔭₃: type I (∠(F, φ) = 45°), type II (∠(F, i) = 20.70°); the type is the genus character χ(𝔭₃) = (3/7) = −1 (OBS.31).
- Which genus is type I depends on the choice of 7-adic place (the sign of √2 in Z₇): **a gauge bit**. The assignment "leptons take γ + π, quarks take γ" (R3; retired 12-11, the object's lepton phase is room 33's, FLV.22) is therefore not derivable from CM data; only the difference π is (OBS.31; this closes GNS.04 as a non-derivability theorem).

### 1.8 The roads to (2, 3, 7), collected (T)

Canonical Frobenius lift over F₂ (STP.08) · Ising criticality q² = p + s (STP.09) · Catalan/Mihailescu: with s = 2^q − 1, q² − 2^q = 1 (STP.10) · binary isospin N = 2q + 1 (STP.10) · (2, 3, 7) = (|F₂|, |P¹(F₂)|, |P²(F₂)|) (STP.10) · the ladder k = 2 and its 16 equivalent conditions (STP.11, LNS.03) · isotropic scribes → Hamilton → Hurwitz → quartets at 7 (OBS.02) · JL rigidity (OBS.14) · the clocks |T₁| = 8 (LNS.15) · the only native flow in a reflective chamber, N = 14 (BOD.25) · area exactly π among the 13 reflective levels (BOD.25) · Golay code, Weyl vector, Mazur–Kenku (STP.11).
(S) By homogeneity these are independent arithmetic characterizations of one point of a one-parameter family. Their number says the point is canonical, not that the dictionary is right.

### 1.9 The elliptic layer (T; S) — part3 it.81–85

The six special points {0, ∞, r₊, r₋, ±z₀} carry more than a sphere.
- **Clock.** The elliptic time of the generator G₁ of each rung curve is the lemniscatic integral of the flow angle (STP.32).
- **Basins.** Rational points split between the two basins with the real Haar density Φ(δ)/ϖ_lem: 0.61578 to r₊ for the quark rung, confirmed by a Weyl test on 2740 points (STP.32).
- **Néron components.** The four special real points r₊, r₋, r*, ∞ are the four component classes of the Néron model of E₁₄ (STP.33).
- **The genus-5 cover.** The (Z/2)³-cover branched at the six points has genus 5. It splits into the flow curves and a genus-2 factor. The V₄ lifts are defined over Q(√14) (sheet exchange), Q(√2) (time reversal) and Q(√7) (their product) — the fields of the bisectors at F (STP.34).
- **The X₀(2) family.** The genus-2 factor's elliptic curve lives on X₀(2), with w = p/s and 64w = (η(τ)/η(2τ))²⁴. **The ladder's mirror p ↔ s is the Fricke involution W₂**, and its fixed point w = 1 is the gravity member (1, 1, 1): the Bolza curve, a CM form of level 64, solved completely (STP.34–35).
- **The same mirror in the quadrilateral (T, elementary; S reading; v12).** Normalize ps fixed, so that the crossing stays at i/√(ps). Then p ↔ s is the reflection τ ↦ −τ̄ in the UV axis: the IR pair (−1/s, 1/p) goes to (−1/p, 1/s) and α goes to π − α. At its fixed point p = s the IR distinction lies on the Fricke mirror |τ| = 1/√(ps), and θ₁₂ = 0. (S) So sin θ₁₂ = (s − p)/(s + p) measures how far the two primes of the level are from the p ↔ s symmetry, and the gravity member is the symmetric point. One involution acts on both cores.
- **The Z[i]-locus.** ps = □, i.e. a rational Doppler factor e^χ ∈ Q. It is classified, with a level formula written down before computing and then confirmed. The u-line is a modular curve of level 4, and the ladder's limit u = 1/2 is a rational point of it, of level 80 (STP.35).
- **Conductors and Frobenius.** One conductor law holds for all rungs; there is no stop at k = 3 (DEAD).
- **Both CP phases in one Jacobian (T, proved 2026-11-02).** The quotient of the genus-2 curve by time reversal is E₀^{(2qs(p+s+√(p(p+s))))}. Since 2(m + ρ) = m(2cos(δ/2))², this factor is twisted by the half-angle field K(cos δ/2) and its Galois conjugate by K(sin δ/2). For (2, 3, 7) these carry the quark phase γ and γ + π (called the lepton phase until 12-11; the object's lepton phase is room 33's, FLV.22), and the conjugation that swaps them is √2 ↦ −√2 — the gauge bit of OBS.31 (STP.36). Part3's "quartic character of the CP phase" is this twist read through Hilbert 90.
- (S) This is a second provable core, independent of the dictionary: "the arithmetic of rational flows". The half-angle γ/2 appears three times — in the class field (OBS.30), in the axis of time reversal (STP.28) and in the twist of the Jacobian (STP.36).

### 1.15 Added on 11-18 (the table)

- **(T) BOD.36, the room in pencil.** The three walls are the axes of the step-coset elements of traces 4, 6, 8, i.e. the flows (2, 2, 2), (2, 3, 7), (2, 4, 14): cosh b : cosh c : cosh a = 2 : 3 : 4 over √2, multipliers 3 + 2√2, 8 + 3√7, 15 + 4√14 (the row d = m² − 2), cos²(gd) = 2/m², and sin(2gd − 90°) = 1 − 4/m², a Balmer law with θ₁₂ at m = 3. Period 7: trace 2m occurs in w₂Γ₀(14) iff m ≡ ±2, ±3 (mod 7); the elliptic slots m ≡ 0, ±1 (Q(√−2), Q(i)) are empty because 7 is inert there; the first period m = 2, 3, 4, 5 is the room (three walls and the diagonal FR). p + 2, s + 2, ps + 2 are consecutive squares only for (2, 3, 7). One page: `TABLE.md`.
- **(T) BOD.37, the Bohr condition.** Why 2, 3, 4: the absence of fixed points of w₂ puts the step's wall in the middle and every wall translation in the step coset (√2 cosh = m ∈ Z); the closure at the cusp, cosh b·sinh a·sinh c = 1 + cosh a·cosh c, then reads (m_a − 2)(m_c − 2) = 2. Its roots are the room {3, 4}, which produces its own level 14 and the triple (2, 3, 7), and the clock {0, 1} (Q(ζ₈)). Only a cusp quantizes. Figure: `papers/figures/room_pencil.png`.

- **(H) FLV.19.** Frozen forks: θ₂₃ = arcsin(3/4) = 48.59° (the lepton angles as the solar angles of the room's three flows) against D5; m₃/m₂ = (1 + √2)², the multiplier along wall b, with Δm²₃₁/Δm²₂₁ = 17 + 12√2 for m₁ = 0.

### 1.14 Added on 11-17 (theorems from the 11-16 notes; the trails)

- **(T) BOD.35.** The period formula when level primes ramify in K: selection 1 + w_pχ(𝔭_p), and |P_χ|²cosh(πr)/L = 2^μ√|D|/32. Frozen tests at D = −7 (μ = 1) and D = −31 (μ = 0) pass on all six (+, +, +) forms. The exponent is +μ; the 2^{−μ} of BOD.31–32 and of preprint C (v1) was a fit to three cases.
- **(T) STP.37.** The sign law of the genus-two Jacobian in three forms: a ray class character of Q(√14) of conductor 4 (ε(ℓ) = (−1)^{y/2} for ±ℓ = x² − 14y²), the square class of the tick (ε(ℓ) = (ϖ/𝔏)), and the third coefficient of the weight-2 CM form of level 392. In the classification of Cardona–Quer the flow curve has t = 1/(4cos²α).
- **(T) OBS.35.** One tick in H is a rotation by γ/2 with a rapidity ±b/2; the weight-2 CM forms of levels 392 and 448 read γ/2 and π/4 − γ/2 (the frozen H02, H03 of tod_pack, now derived and confirmed in PARI).
- **(T; S) STP.38.** The zero of time: the clock T̂ = T/q², the mirrors of g and fg at T̂ = ±1, the hand at T̂(F) = e^{iα}.
- **(T: literature and arithmetic; S) GRV.18.** The forms 14a1 and 4a = 14.4.a.a are the forms of the rank-two attractor of the Calabi–Yau family AESZ34 at φ = −1/7 (Candelas, de la Ossa, Elmi, van Straten), which is the point p² = −7 of the four-loop banana integral; the point is selected by x² + 7 = 2³, 2⁴, 2⁵ (STP.14).
- **(S) FLV.18, GRV.19, P14, A.1.** What the dictionary reads (odd and even part of the triple); g = T_R·C₂; places and the ruler; weight homogeneity.
- **Trails (§2a), forward lines ▷, `PROMPTS.md`.** The reading order of the theory, the next move at the end of each block, and ready prompts for cheaper models.

### 1.13 Added on 11-15 (the preprints)

- **Four preprints** in `papers/` replace the two drafts of 11-02 (moved to `archive/papers_drafts/`): `rational_flows_preprint_v2.md` (A: the genus-two Jacobian and the half-angle twist), `quadrilateral_level14_preprint_v2.md` (B: the step, the quadrilateral, the class field tower, the kaleidoscope), `periods_level14_preprint_v1.md` (C: Gross and Waldspurger at level 14, with Maass forms), `flavour_dictionary_registry_preprint_v1.md` (D: the dictionary as a registration). PDFs: `papers/pdf/`, built by `papers/build_pdf.sh`.
- **(T) The Frobenius triple is a hyperbolic triple only over F₂** (STP.10): q² = p + s holds for (Q, 2Q − a², 4Q − a²) iff Q = 2, a = ±1. In §1.1 and §2 read condition (c) and the arrow "W + Ising face → q² = p + s" in this form: the Ising variable is a rewriting and forces nothing (DEAD 11-15).
- **(T) Three shapes of Frobenius on J** indexed by the splitting of ℓ in Q(√(pm)), Q(√(sm)) (proved from STP.36's theorem; 593 primes), and the level formula on the Z[i]-locus corrected at 8 | a (STP.35).
- **(T) The Bolza member**: S₂^new(64, χ₈) is one orbit over Q(i) with CM by −8, and the Frobenius of y² = r − r⁵ follows a_ℓ = 2x, 2ix, 0, 0 on 429 primes, now from a committed script.

### 1.12 Added on 11-02 (the room heard from inside)

- **The room (BOD.31, T).** In the UV/IR coordinate g = u⁴, with u = η(τ)η(14τ)/(η(2τ)η(7τ)), the kaleidoscope K is a half unit disk.
  - The exit is at the centre.
  - Three walls return the UV–IR distinction as a real magnitude: ∞F, a, R∞.
  - Two walls return it as a pure phase: b and c, both at Q₃.
  - X₀(14) = 14a1 is the double cover branched at the four Heegner listeners of D = −56 (F, its W₂ partner, and the two points over Q₃).
  - At F, Kronecker gives L′(0, χ₄) = −ln u(F) and L′(0, χ₂) = ln(1 + √2), so 2 cosh L′(0, χ₄) = exp L′(0, χ₂).
  - Every rational modular value at F is real, while |u(Q₃)| = 1.
  - The cusp scattering factor of each prime is a Fresnel step (p − 1)/(p + 1) at its quarter-wave frequency.
- **Who reads the dictionary (FLV.17, S/H ~20%).**
  - All registered entries are functions of b and c, the walls at Q₃. The corpus's a-readings (γ = 69.30°, θ₂₃ = 48.59°) are the disfavoured ones.
  - The two Frobenius roots ±e^{iγ} reach the listeners through their Artin symbols. The principal-genus listeners (F) get e^{iγ}, the measured CKM γ. The 𝔭₃-genus listeners (Q₃) get −e^{iγ}, the registered δ = γ + π (retired 12-11 as δ_PMNS; the object's lepton phase is room 33's, FLV.22). So the quark phase is heard at the amplitude corner and γ + π at the phase corner.
  - F's modular values are real (arithmetic, BOD.31) and its constructions are real rotations (geometry, N3b). That is why every lepton construction at F gave δ = 270°.
  - The lepton δ fork is three-valued: cos δ = −√2/3 (Q₃, registered), +√2/3 (F's root, the Galois conjugate), 0 (geometry).
  - The visual angles of the room give θ₂₃ and θ₁₂ from Q₃. They give θ₁₃'s factor 1/√14 as the aperture of the exit seen from F.
- **The room's tone in the listener channels (BOD.31; T, the Gross points computed).** L(14a/K ⊗ χ, 1) for χ₀, χ₂, χ₄ are exactly 1 : 9 : 9. By Gross's formula the trivial and genus channels are read in the flavour sky B_{7,∞}: two Eichler classes, of unit index 2 (containing the second focus i) and 1. The quartic UV/IR channel is read in the gravity sky B_{2,∞}: two classes with Z/3 units. The same ratio law fails at level 46 (9 : 1 : 5), so this is level-14 arithmetic, not a family law. The four observers of OBS.01 are the four Jacquet–Langlands avatars of this one tone: X₀(14), X¹⁴, and the two-class sets of B_{7,∞} and B_{2,∞}. The flavour split of the listeners is OBS.31's type split. The gravity split is into W₂-pairs, so flavour's two classes are the genera and gravity's are the two UV/IR orientations.
- **The listeners on the two indefinite avatars (BOD.31, T).** On X₀(14) the listeners sit at T = 7 ± 4√2, in Q(√2). On X¹⁴ they sit at x² = −τ₇^{±7}, in Q(√−7), where τ₇ is the step's Frobenius over F₂; none of these is real. In both cases the listener field is the 2-torsion field of the free quotient (X₀(14)/w₂ = 14a2, X¹⁴/ω₇ = 14a1). The two configurations are exchanged by the 2-isogeny, and the identity behind this is 13² + 7³ = 2⁹. This is structure only; it produces no new number.
- **The tone in the echoes of the two rooms (BOD.31, T, 11-03).** In flavour the two Eichler classes are different rooms (units of order 4 and 2), and their theta series differ by exactly 2f₁₄ₐ. In gravity the eight level-7 Eichler orders share one theta series, and the two classes are exchanged by conjugation by 1 + i (the ramified prime 2), so they are one room in two orientations; the tone sits inside each room's echo, r(n) = 3(σ(n) + aₙ). The genus is two rooms; UV/IR is one room turned by the step.
- **The tone along closed geodesics (BOD.32, T; preregistered).** On X₀(14) the 45° geodesic (Q(√2)) has a real period. The γ geodesic, which is the axis of the native flow, and the bit geodesic (Q(√14)) have purely imaginary periods. As Gross–Kohnen–Zagier requires, the imaginary parts hear the products of the twists by Q(i) or Q(√−2) with the twist by Q(√−7): the preregistered ratio is exactly 1. The native flow's closed orbit is σ-odd and uses both skies; at the listeners the skies are orthogonal. The prediction that the 45° geodesic is silent was wrong (DEAD).
- **The thirteen reflective chambers and the N1 null (BOD.33, T; preregistered).** Squarefree N ≤ 349 has exactly 13 reflective chambers (the owed BOD.23–26 check). The side form of the dictionary reproduces θ₁₂, θ₁₃, γ and β only at N = 14 (χ² 3.54; the next level, 39, gives 228). The derivation of the dictionary remains open.
- **The sky rule for real tori (BOD.32, T in both directions; preregistered).** By Tunnell–Saito with a₂ = −1 and a₇ = +1, a real channel is heard by X₀(14), by the twin X¹⁴, or by nobody. Every silent channel has L = 0. X₀(14)'s periods of discriminant D are nonzero exactly when the rule gives it a channel with L ≠ 0 (69 of 69 genus-only D ≤ 700); for Q(√42) the nonzero channels belong to the twin. An earlier report that the converse fails was a reading error: half-integer modular symbols had been truncated to integers (the DEAD entry is retracted).
- **The sky rule (BOD.31, T).** For every level-14 tone, the channel χ is heard on the algebra ramified at ∞ and at the p ∈ {2, 7} with sign(a_p)·χ(𝔭_p) = +1, with root number +1 iff there is exactly one such p; this holds for 21 of 21 channels in weights 2–8. Tones with w₁₄ = +1 are silent at the listeners. The Atkin–Lehner signs of a tone decide which sky hears the genus and which hears UV/IR. For 14a, flavour hears the genus and gravity hears UV/IR.
- **The step in the gravity sky (GRV.17, T/S).** In the Hurwitz order the step's channel is 0. In the gravity Eichler orders the step is the exchange of the two UV/IR classes, a pure bit flip. GRV.11's damping −1/6 is a flavour-sky quantity, so O5 should be sought in the gravity tick (H, low).
- **The CP tone (BOD.31, T).** The weight-3 CM forms of level 56 in their four gauges all have root number +1 and nonzero values; there is no selection by vanishing. At s = 2, L(lepton)/L(quark) = (5√2 − 1)/7 = ε·tan²(γ/2) exactly. The dictionary orbit is the louder one. The family version fails at (2, 5, 23), so the exact identities belong to level 14.
- **Registered (NEXT N11 move 5, H ~5%, post hoc).** m₂/m₃ = ε⁻² = (√2 − 1)² at m₁ = 0: +0.1σ now. The earlier 14/81 drifted to +1.2σ, so this carries no weight; the frozen value is Δm²₂₁/Δm²₃₁ = 17 − 12√2, to be tested by JUNO at six years.
- **Dead (DEAD 11-02, preregistered).** The periods of X₀(14) do not see α: both diagonals are real periods.

### 1.11 Added on 11-02 (the night run)

- **Theorems (T).**
  - STP.36: the time-reversal quotient of the six-point genus-2 curve is E₀ twisted by 2qs(p + s + √(p(p + s))). Its two conjugate factors carry the half-angle fields of γ and of γ + π (until 12-11 called the quark and the lepton CP phase; the object's lepton phase is room 33's, FLV.22), and they are swapped by the gauge bit.
  - STP.35: on the Z[i]-locus η is the character of an explicit cyclic quartic field; otherwise L(J) is a Hilbert form over Q(√ps).
  - STP.34: all five factors of the cover are explicit. One carries the angle α (λ = W), two sit at the second focus τ = i (harmonic quadruples), and the genus-2 pair carries the half CP angles.
  - STP.28: the bit a step forgets is CP composed with the mirror in the IR axis.
  - OBS.01: the definite observers are the sky algebras of points of the body; F and i see through B_{7,∞}.
  - OBS.31: the four-observer table is filled.
- **The 13-block (FLV.14).** Three coherent packages: A-real (25/81, 270°), A-complex (25/81, 241.87°, registered; retired 12-11, the phase is room 33's, FLV.22), C-real (350/1109, 270°). Every construction the geometry supplies is a real rotation, so it gives δ = 270°. The complex phase of the registered package has no generator yet (`NEXT.md` N3b). JUNO's θ₁₂ and DUNE/HK's δ read the packages jointly.
- **Dead (DEAD.md, 11-02).** The charged-lepton correction; the two-foci tilt; the canonical gravity frame; real arithmetic tilts; Bianchi-cusp tilts; λ from the filled table (1.18 expected hits, 0 observed).
- Paper 2 draft: `papers/rational_flows_paper2_draft_v1.md`.

### 1.10 What v12 changed

New blocks: STP.28–36, LNS.15–16, BOD.23–30, OBS.30–33, FLV.14–16. Additions to STP.04 (closed Lucas form, R_γ²(0) = r*) and STP.10 (Catalan robustness). New by-hand identities: g = R_γ(−r) = d∘R_γ; R_γ²(0) = r*; the Adler form. 14 of 54 corpus arithmetic claims failed a frozen audit (DEAD §0, §2). Rediscoveries were labelled as such. GRV: nothing new. Source map: `MAP.md` §1–2.

---

## 2. The derivation chain

Inputs (everything else is derived or computed):
- **I1.** Distinction is binary: the step is z ↦ z² (Frobenius at 2), tick = ln 2. [STP.01]
- **I2.** The step is the Euler step of an RG flow on a line with three zeros: saddle 0, attractors of opposite sign (r₊r₋ < 0). [STP.02]
- **I3.** The step is the canonical lift of Frobenius (Serre–Tate): the curve is ordinary. [STP.08]
- **I4.** (gravity branch) the scribes are su(2), three equivalent axes, κ ∈ iR. [GRV.01, OBS.02]
- **D.** The dictionary "angle ↔ observable" (D1–D6, Koide) — H, not derived. [FLV.01]

Arrows (T unless marked):
- I1 + I2 → unique β; cover branched at ±z₀; V₄ = {1, f, g, fg}; Taylor = harmonics of γ — STP.02–04, STP.28
- I1 + I2 → exact solution; homogeneity (one parameter s/p); Julia circle; Adler form — STP.29, STP.28 ★
- I3 → over F₂ a = ±1, π = τ₇, W = −7/2 (and only over F₂) — STP.08
- W = the Frobenius triple (Q, 2Q − a², 4Q − a²) → q² = p + s only at Q = 2, a = ±1 → (2, 3, 7) = (|A¹|, |P¹|, |P²|)(F₂); Catalan and Ramanujan–Nagell read on the powers of τ₇ — STP.10, STP.14 (the Ising variable of STP.09 is a rewriting)
- (2, 3, 7) → N = 14 = #E(F₈), 9 = #P¹(F₈); three ticks: Φ₃(τ₇) = √−7 — STP.11, STP.12
- ladder (k, 2k − 1, 4k − 1): s ∈ {3, 7, 11} by Galois/orientation/genus; k = 2 is the only rung with q² = p + s, a colour torus and a full generation; ln 2 = sup of rapidities — LNS.02–05
- clocks T₁ → the ladder as Weil-representation dimensions; closure ⟺ s = 7; Im𝕆 ⊗ C = Res_{Q₈}ω — LNS.15 ★
- flows = hyperbolic elements (det, half-trace, disc/4) → q² = p + s automatically; native ∧ reflective → N = 14 — BOD.23, BOD.25 ★
- I4 → Hamilton (−1, −1) → Hurwitz, A₄ → first failure of transitivity at q = 7 → quartets → 14a1 — OBS.02, OBS.06 (second independent road to (2, 7); gluing on X₀(14) — S)
- N = 14 → field on ∂X₀(14), kaleidoscope K (the unique right-angled pentagon), body P, Golay, Weyl vector — BOD.01–11
- K, the four cusps → one quadrilateral: Gray code, V₄ = matchings, crossing at F, the view from F — BOD.27–28 ★
- 14a1 + K → four observers B_b (complete list), common time T₄ — OBS.01, OBS.03
- gravity observer at the tick ℓ = 3 → rigid tick, the whole spectrum from cos²γ — OBS.08
- Jacquet–Langlands (flavour spectrum = gravity spectrum) → (9c − 2)(c − 1) = 0 → cos²γ = 2/9; spin 0 → q = 3; the rotation element → 2 ± √−14 = 𝔭₂𝔭₃² — OBS.14
- K → class field tower = angle halving; embedding types; gauge bit — OBS.30, OBS.31 ★
- genus 1: generators over dynamical points; the step = 2-descent; the flow curve mod s = the clock curve; BSD with Ш = 1 — STP.30 ★
- six special points → lemniscate clock and basins; Néron components; (Z/2)³ genus-5 cover → the X₀(2) family with p ↔ s = Fricke W₂ and gravity as its fixed point; the Z[i]-locus and the level-4 curve; one conductor law — STP.32–36 ★
- readers (Heegner points, cusps, faces) → angles γ, θ₁₂, 45°, TBM axes, phase γ on the angle side — OBS.18–26
- flow Bloch sphere, spin 1 → leading PMNS (two frames of one octahedron), μτ reflection = Θ, Koide = Z₃ about the saddle axis (S on T) — FLV.12, FLV.13
- D → flavour physics — FLV.01–07, FLV.14–16 (H)

Result: (2, 3, 7) is derived twice independently (arithmetic of the bit; isotropy of the scribes) and closed by a third condition (JL between sectors); v12 adds the clocks (LNS.15) and the native reflective flow (BOD.25). Input I2 (the sign r₊r₋ < 0) is the single "signature bit"; it also gives (1, 3) in BOD.06 and the Gray code in BOD.28.
Closed: input → (2, 3, 7) → body → one quadrilateral → observers → angles. Open: the dictionary (why these angles are these observables), the masses, the CKM moduli, θ₁₃ and the Θ-breaking shift of the 13-block by mechanism (the place is known, FLV.12), the value of the gravity channel.

---

## 2a. Trails: the theory in order of appearance (added 11-17)

Nine trails. In each, every line follows from the one before; block IDs are in brackets; labels (T, S, H) are those of the blocks. A trail is a reading order, not a new claim. ⟡ lines are images, ▷ lines say where the trail goes next.

**Trail 1. From the bit to the triple.**
1. The step is z ↦ z² [STP.01].
2. A flow on a line with a saddle and two attractors, whose Euler step is the step: β(r) = −r(pr − q)(sr + q)/(psr² + q²) [STP.02]. Zeros 0, q/p, −q/s; r₊r₋ = −q²/(ps) < 0 for all positive p, q, s: the sign bit is the form of β, it is not selected.
3. z₀² = r₊r₋, z₀ = iq/√(ps): the denominator is the norm form of Q(√−ps). P(r) = psr² − q(s − p)r − q² has discriminant q²(s + p)².
4. The step as the canonical lift of Frobenius needs an ordinary curve; over F₂ there is one, π = τ₇ = (1 + √−7)/2, and (p, q, s) = (N π, −Tr π², −disc π) = (2, 3, 7) [STP.08].
5. q² = p + s holds for a Frobenius triple (Q, 2Q − a², 4Q − a²) only at Q = 2, a = ±1; the same three numbers are (|A¹|, |P¹|, |P²|) over F₂ [STP.10]. Then disc P = q⁶, cos²γ = p/q², sin²γ = s/q²: the Pythagorean unit is q² = p + s.
6. On the powers of π: x² + 7 = 2ⁿ for n = 3, 4, 5, then only 7 and 15; 3² − 2³ = 1; seven is the sum of three ticks [STP.12, STP.14].

⟡ One coin, flipped by squaring. The coin has one honest way to be lifted from the field of two elements to the complex numbers, and the three numbers of that lift, its size, the trace of its square and its discriminant, are 2, 3, 7. ⟡

▷ Open end: why the step must be a canonical lift (input I3). A physical reason would be a derivation of the triple; today it is a requirement. Nearby computation: PROMPTS P1. ◁

**Trail 2. From the triple to the room.**
1. In τ = r/3 the zeros are 0, 1/2, ∞, −1/7: the cusps of X₀(14) [BOD.01].
2. The UV pair {0, ∞} and the IR pair {1/2, −1/7} interlace (the sign bit); their geodesics cross at F = i/√14 under α, cos α = 5/9 [BOD.27–28].
3. V₄ = {1, f, g, fg} acts on the cusps as the Atkin–Lehner group; f is the Fricke involution and fixes F [STP.03, STP.28].
4. With the mirror τ ↦ −τ̄ the room is the right-angled pentagon K of area π with sides sinh² = 7, 1, 7/2 and corners ∞, F, P₇, Q₃, R [BOD.03].
5. Among the 13 reflective levels only 14 carries the dictionary; native flows exist only at levels 3 and 14 [BOD.25, BOD.33].

▷ Open end: one drawing with the pentagon, the two roads and the zero-time curve of STP.38 over it (PROMPTS P10). ◁

**Trail 3. One angle and the tower.**
1. tan²γ = s/p; every scale-free quantity is a function of it [STP.29].
2. e^{2iγ} = (−5 + 2√−14)/9 lies in K and generates 𝔭₃⁴; Cl(K) = Z/4 = ⟨𝔭₃⟩ [OBS.30].
3. K ⊂ G ⊂ H carries e^{2iγ}, then ϖ = 3e^{iγ}, then θ = √(3ε_u)·e^{iγ/2}. Two halvings and the tower ends: H is unramified with odd class number, there is no γ/4 [OBS.30].
4. One tick is a rotation by γ/2, a rapidity ±b/2 and a scale √3; a pure half-rotation costs ramification at 2 [OBS.35].
5. Modular forms read the angle by weight: weight 3 at level 56 reads γ, weight 2 at levels 392 and 448 reads γ/2 and π/4 − γ/2 [OBS.26, OBS.35].
6. The genus-two curve of the flow feels the same quarter: the sign of its Frobenius trace is "γ/2 exists mod ℓ" [STP.36, STP.37].

⟡ The angle is a folded letter. K holds it folded in four, G in two, H unfolds it, and each unfolding is paid for: the first with a class, the second with a unit. ⟡

▷ Open end: reciprocity for the tick, "how 𝔭₃ hears ℓ" (PROMPTS P4); the same tower for other triples (P5). ◁

**Trail 4. Time.**
1. dτ/dt = T/T′ with T = e^t = −q⁴τ/((pτ − 1)(sτ + 1)); T is the quotient by f [STP.38].
2. g and fg invert the clock T̂ = T/q², and |T̂(F)| = 1. The zero of time is the curve |T̂| = 1.
3. On it stand the two mirrors, T̂ = ±1, with fields Q(√(pm)) and Q(√(sm)), and the hand T̂(F) = e^{iα}: F divides the half-turn as α : 2γ.
4. Written on the angle circle the flow is an Adler equation with locked phase θ₁₂ [STP.28].
5. A moment is a pair (number of ticks, angle); modulo a prime the clock is finite, and the sign law asks whether one tick exists on it [STP.37].
6. The ruler of the step is the height: it doubles under z ↦ z² and is a sum over places [P14].

▷ Open end: the gap structure of the ticks on the circle, frozen before any comparison (PROMPTS P11); the height as a working tool (P12). ◁

**Trail 5. The curve of the flow.**
1. C: y² = −r(pr − q)(sr + q)(psr² + q²) has genus 2 and automorphism group D₈; its Cardona–Quer invariant is t = 1/(4cos²α) [STP.36, STP.37].
2. C/g̃ is E₀ twisted by 2qs(m + ρ) = qsm·(2cos(γ/2))² over Q(√(pm)): the half-angle twist [STP.36; preprint A].
3. Frobenius has three shapes, by the splitting of ℓ in Q(√(pm)) and Q(√(sm)); on the split class the sign law holds [STP.36, STP.37].
4. The family lives on X₀(2) with w = p/s; p ↔ s is its Fricke involution; (1, 1, 1) is the Bolza curve [STP.32–34].
5. For (2, 3, 7): conductor 2¹³3⁴7³, rank 1 over Q(√2), a point of height 6.5848, L′ = 13.0275 [STP.36].

▷ Open end: the Birch–Swinnerton-Dyer quotient (PROMPTS P6); the explicit models of Cardona–González–Lario–Rio against ours (P13). ◁

**Trail 6. Hearing.**
1. The four quaternion algebras ramified inside {2, 7, ∞} are four observers of one form, 14a1 [OBS.01–03].
2. A listener is a CM point of discriminant −56. The four listeners F, w₂F, Q₃, Q̄₃ are moved by the class group [BOD.31].
3. A wall p ∈ {2, 7} lets a form through only if w_p = χ(𝔭_p), and then doubles its amplitude [BOD.35].
4. Loudness: |P_χ|²cosh(πr)/L = 2^μ√|D|/32 at CM points and 2^μ√D|Γ|⁴L/(16π) along closed geodesics [BOD.31, BOD.32, BOD.35]; in weight 2, L(E/K ⊗ χ, 1) = 1 : 9 : 9 [preprint C].
5. The phases a listener returns are 0 and π/2. The angle γ is not heard in periods; it is read in Hecke values (trail 3).

▷ Open end: the channels that belong to the Shimura curve X¹⁴ (PROMPTS P2); the real side without common primes (P3). ◁

**Trail 7. The dictionary (the bet).**
1. D1–D6 [FLV.01]: sin²θ₁₂ = 25/81, γ_CKM = γ, δ_PMNS from room 33, tan²δ = 11/3 (the dictionary's γ + π and 270° retired 12-11), sin²θ₁₃ = 25/1134, θ₂₃ = arctan(tanh a) = 43.0887° (the dictionary's 45° retired 12-11; FLV.22), β = 22.5°.
2. What is read: the odd part s/p of the triple (θ₁₂, γ, δ) and the even part ps (the factor of θ₁₃) [FLV.18]. One relation is free of γ: sin θ₁₃ = ½ tan θ₁₂·(1 − sin θ₁₂).
3. Data: θ₁₂ at +0.79σ, θ₁₃ at −0.30σ, γ at −0.36σ (LHCb) or −1.6σ (direct average), α at +3.1σ [FLV.14].
4. Nulls: among the 638 members of the family only (2, 3, 7) passes; among the 13 reflective levels only 14 [BOD.33; preprint D].
5. Kill tests F1–F7 [FLV.05]; the decisive measurement is γ_CKM.

▷ Open end: no system derives the dictionary (hole 1 of §5). Two packages, lepton and quark (PROMPTS P17). ◁

**Trail 8. Gravity.**
1. The scribes are su(2), [Sⁱ, Sʲ] = iκεⁱʲᵏSᵏ. Two points see only E1; three points see E2: curvature is an order defect [GRV.02, GRV.08].
2. √h·R = −¼I1 + ¼I2 + ½I3 − ½I4 and λ_DeWitt = 1 [GRV.03–04].
3. The gravity observer is B_{2,∞}; its spin 1 is weight 4, with the forms 4a (signs + +, G = 2/3) and 4b (− −, G = −1/6) [OBS.08, GRV.11].
4. Outside the corpus the pair (14a1, 4a) is the pair of forms of a black-hole attractor and of a Feynman integral, at a Ramanujan–Nagell point [GRV.18].
5. The flow's time reversal is Wigner's times a half-turn [GRV.19].

▷ Open end: the two periods of 4a from our side (PROMPTS P7); the contour O2 and the operator order T1 (NEXT N7). ◁

**Trail 9. Method.**
1. Computation is the arbiter; predictions are frozen with a hash before the run (§7).
2. A.0: a hit is empty where the grammar is dense. A.1: an identity must be homogeneous in weight. Homogeneity: a function of s/p is one fact, however many windows show it.
3. Places: ∞ (the observer's continuum), 2 and 7 (the walls), 3 (the tick). A statement should say at which place it lives [P14].
4. Dead material stands only in `DEAD.md`; ⟡ are images; ▷ are directions.

**The frontier (where the trails stop today).** (a) Input I3 has no physical reason. (b) No system derives the dictionary; the attractor of GRV.18 is a system for the forms, not for the angles. (c) The masses: only candidates (ε_u⁻², Koide). (d) Gravity: the value of the channel, the contour O2. (e) BOD.35: the measure bookkeeping. (f) The Birch–Swinnerton-Dyer quotient of E₁.

---

## 3. Catalogue (one line per claim; full text in the domain file)

### STP_step.md — the step, selection, tower
- **STP.01** T z ↦ z²: periods {0, 1, ∞}, μ₃, μ₇; F₈ = {0} ∪ μ₇; Ising, Bost–Connes, KMS at β = ln 2 = h_top; tick = ln 2.
- **STP.02** T Uniqueness of β from three zeros and the step; z₀ = iq/√(ps), z₀² = r₊r₋; P(r) = 14r² − 15r − 9.
- **STP.03** T The flow dz/dt, e^t, residues ±1; the quotient w = r + z₀²/r is linear; V₄ = {1, −z, W/z, −W/z}, lift Q₈; sphere: fσ antipodal (z₀² < 0), r± antipodes at latitude gd χ, six points = octahedron tilted by arg c; the torus K^× rotates about the f-axis, 2 − √−14 carries {0, ∞} to {r₊, r₋}; Bloch sphere: fσ = Kramers Θ, P(0 → r₊) = cos²γ = 2/9, P(±z₀, R) = ½; H = [[0, |z₀|], [|z₀|, w]] — avoided crossing, Dykhne phase π|r₋|; inverse sheet = Gegenbauer; denominator of β = Lie bracket [r∂, P∂]; e^{−T} = P/r = ratio of axis amplitudes; 2γ = Killing angle (r, P).
- **STP.28** ★ T/S Full symmetry V₄ = {1, f, g, fg} (with σ: (Z/2)³); g = R_γ(−r), R_γ = d∘g — one step cannot tell T from the CP tick; on H, g and fg are reflections in the Q(√2)- and Q(√7)-bisectors at F; V₄ = Atkin–Lehner on cusps; angular form; Adler form with locked phase θ₁₂.
- **STP.29** ★ T Exact solution u(r − r₊)(r − r₋) = r; homogeneity: all scale-free invariants depend on s/p (choosing the triple = predicting γ); Julia circle through 0 and r* = −6/5 = R_γ²(0); two tori (clocks T₁ ∋ R_θ, f; attractor torus G_m ∋ step).
- **STP.04** T β⁽ⁿ⁾(r±) = harmonics of γ; Res_{z₀}β with arg θ₁₂; β = −(r − w*) + c/(r − z₀) + c̄/(r + z₀); Thales triangle and ∫β; e^{−T(z₀)} = qα² (Im T(z₀) = −2γ); numerators = Lehmer numbers of ϖ; ★ closed Lucas form (roots 2 ± √−14, 7 ± √−14) and shift law; orbits R_γⁿ(0), ★ R_γ²(0) = r*; dual step D; tower = D-orbit of r₊; parity clock.
- **STP.05** T The step on the family: W ↦ W(W + 4), Chebyshev on the Hasse boundary; two angles γ, φ; closed phase ⟺ supersingular; both ⟺ W ∈ {−1, −3}; CP on the ordinary side, gravity on the supersingular side.
- **STP.06** T (1, 1, 1) = Schwarzschild circular orbits: ISCO = saddle, photon sphere = EP, R ↦ 6 − R = sheet exchange; F doubles the rapidity of stable orbits, D of unstable ones; S: Ω and λ sides of eikonal QNMs.
- **STP.07** T Radius ρ = r/β: the same five special points for all members; branching ρ = ±cos θ₁₂.
- **STP.23** T Log coordinate (phase of W = 0.1₂, EP = 0.01₂), heights ĥ(W) = ln 7, the τ map (z = q), two regimes of time; negative W only at tick n = 0.
- **STP.24** T EP = w_g(û), the gravity coordinate of the Frobenius point; e^{t(EP)} = (√s + i√p)² = 5 + 2√−14 (𝔭₃⁴); table of t(EP).
- **STP.08** T Canonical Frobenius lift only for an ordinary curve: over F₂ a = ±1, π = τ₇, W = −7/2; p = 2 is the only prime with one ordinary class; φ₂ = gd(R/2).
- **STP.09** T Frobenius = Ising transfer matrix; p = 2 ⟺ K = K_c; 2K_c = b; a = 0 the Lee–Yang point; Z_N = a_N; W ↔ e^{2K} = −5/9, EP ↔ K = ±iγ.
- **STP.31** ★ T/S Two self-dualities of the Ising chain: the sheet exchange f (fixed points e^{±2iγ}) and Kramers–Wannier (sinh 2K = 1, the bit); KW∘f has infinite order; F is fixed by duality, not by the flow.
- **STP.10** T Hasse (s = 7), step orbits (q = 3), Ising (q² = p + s): pairwise Catalan 3² − 2³ = 1; the bit ⟹ p = 2; three places ∞, 2, 7 (W is a {2, 7}-unit); ★ robustness of the Catalan route (neighbours miss by one).
- **STP.11** T Roads to 14 (Mazur–Kenku, K, P, Golay, Weyl, ladder, native flow); the old alphabet = cells of the ladder table; the vertex road.
- **STP.12** T #E(F_{2ⁿ}) = N(1 − τ₇ⁿ); Φ₃(τ₇) = √−7; 14 = #E(F₈), 9 = #P¹(F₈); sin θ₁₂ = (#E − #P¹)/#P¹; sin²θ₁₃ = (25/81)/#E(F₈) (data n = 3).
- **STP.13** T Klein quartic: L = L(E)L(E⊗χ)L(E⊗χ̄); Frob on H¹ = Ising ⊗ colour shift; Tr Fᴺ = 3a_N[3 | N].
- **STP.14** T Ramanujan–Nagell: Z[τ₇ᵐ] = O_K ⟺ m ∈ {1, 2, 3, 5, 13}; three layers in a row ⟺ k = 2; S ~10%: Hurwitz wall = loss of the ring at m = 4.
- **STP.15** S/T Wave and digit (Pontryagin; three samples fix an angle; Bloch wall = Gudermannian); Stern–Brocot √2, √7, √14 = boosts k = 2, 3, 4.
- **STP.16** H ~10–15% A physical system for the step: Levi-Civita/KS (only R, C, H, O); windings 4π/3 and −14π/3 add to q = 3.
- **STP.21** T Curves of the flow: all curves are cubics on subsets of {0, r±, ±z₀}; E_β rank 1 (generator at r = −1/2); the gravity curve is the only CM one; genus 2 with Z[i] on the Jacobian; E₁₄: y² = x³ + 14x, rank 2, G₁ = (2, 6), G₂ = (18, 78), 4-torsion field M.
- **STP.30** ★ T G₁ lies over r* (T(r*) = 0), [i]G₁ over the repeller; the step reaches the curve as a 2-descent n² = pm⁴ + s (m = 1 → G₁, m = q → G₂), not as an endomorphism; the flow curve at its own prime is the clock curve y² = u³ + u; E₁₄(F_s) ≅ T₁ ⟺ s inert in K; BSD with |Ш| = 1.
- **STP.32** ★ T/S/H The lemniscate clock: a(G₁) = Φ(δ)/(2ϖ_lem) on every rung; rational points flow to r₊ with density Φ(δ)/ϖ_lem (Weyl test: they see the real Haar measure); area fraction α_C(w) via ₃F₂; the image of the Julia circle Λ_w and its length; the clock on E′ reads π/2 − δ (χ → −χ); which measure is physical is open.
- **STP.33** ★ T The four special real points r₊, r₋, r*, ∞ = the four Néron component classes of E₁₄; local heights; Selmer = image, Ш[φ] = Ш[φ̂] = 0; the rungs ν, quark, lepton: ranks 1, 2, 1, |Ш| = 1.
- **STP.34** ★ T/S/H The (Z/2)³ genus-5 cover of the six points: Jac ~ E_β × E₁₄ × E₁₄^{(3)} × J(abc); the lifts of f, g, fg are defined over Q(√14), Q(√2), Q(√7); J(abc) ~ Res E over Q(√(p(p + s))) on all rungs; its elliptic factor lives on X₀(2) (j = 64(w + 4)³/w², w = p/s) with p ↔ s = Fricke W₂, fixed point = gravity (1, 1, 1).
- **STP.35** ★ T/S CM members w = 1/8, 1, 8; Schwarzschild = the Bolza curve, a CM form of level 64 (Q(i), Q(√−2)); the Z[i]-locus ps = □ classified, with a level law confirmed out of sample; the u-line is a level-4 modular curve, and the ladder limit u = 1/2 has level 80; Z[i] ⊂ End_F(J) ⟺ e^χ ∈ F; one conductor law for all k; quark L′(J, 1) = 13.0275, rank 1; η = the quartic character of the cyclic quartic field Q(√(2q(m + a√m))), and for ps ≠ □ L(J) is a Hilbert form over Q(√ps) (T, 11-02).
- **STP.36** ★ T Frobenius of J_{pqs} takes three forms by V₄ class (Sato–Tate J(E₂)); theorem: J ~ E₁ × E₁^σ, E₁ = E₀^{(2qs(m+√(pm)))} = E₀^{(qsm)} twisted by K(cos δ/2), E₁^σ by K(sin δ/2) — γ and γ + π (until 12-11 called the quark and lepton phases; the object's lepton phase is room 33's, FLV.22), swapped by the gauge bit; part3's sign law (q/ℓ)χ₄(e^{2iδ}) is its corollary via Hilbert 90 (2117/2117 split primes, 23 triples). (11-08) On q² = p + s the twist element is 2(q − √p), the factor of s that also gives G₁ (STP.30). For the quark, E₁ and E₁^σ are the twists by the primes 3 ∓ √2 above 7, with ratio tan²(γ/2). W = Ind ψ is an even D₄ representation of conductor 896, i.e. a Maass form of eigenvalue ¼. cond J = 2¹³3⁴7³, and L(J, 1) = 0 with analytic rank 1. E₀ has rank 1, generated by (9, 9), with |Ш| = 1. J(Q) contains Q = ((−63 + 24√2)/4, (135 − 180√2)/8) on E₁, of index prime to 210, with |Ш| = index². The 2-adic conductor rule and the root numbers hold on k = 2…12. The lepton member has L(J₃, 1) = 2.6819 ≠ 0 (rank 0) and |Ш|_an = 4. (11-09) A full 2-descent gives, for the quark, rank E₁(Q(√2)) = 1 and Ш[2] = 0 unconditionally. For the lepton it gives Ш(E₁/Q(√42))[2] ≅ (Z/2)², with rank 0 by Zhang's theorem; that is common on this field, so it carries no weight as a signal.
- **STP.22** T Flow sphere = X₁(7) (Kubert); fibres mod 2 over the periodic points — three types; X(7) = μ₇-cover; X(F₆₄) = 24 cusps + 14 supersingular points.
- **STP.25** T/S Generation axis: theta of the lenses = Hasse lift, zeros e^{±iπ/3}; triples v ∈ {1, g₇, g₇², −g₇}; x² − x + k at k = 1, 2, 7.
- **STP.26** T/S Types of 2 on μ₃, μ₇, μ₄, μ₈; the quaternionic layer (Aut = 2T); colour = monodromy ζ, ζ², ζ⁴.
- **STP.27** T/H Buium's δ-ring at 2: δ(η_u) = −η_d (isospin = action of δ); H ~10%: RG as an arithmetic differential equation.
- **STP.17** T Cayley–Dickson = periods of the step; three layer types at 2 (End ranks 1, 2, 4); 8 forbidden (Deuring).
- **STP.18** T σ² ∈ {1} ∪ [2, ∞); magic square σ²(K ⊗ L) = min; 168 upper events; manifold of maxima of dimension 14.
- **STP.19** S Space stopped (directions frozen), time goes on (bits).
- **STP.20** T Octonions: 1344, PSL(2, 7); F₂₁ = ⟨shift, doubling⟩ = image of Γ₀(14); Fix(step) = associative 3-plane; Δ(96) transitive.

- **STP.37** T ✦11-17 The sign law in three forms: ±ℓ = x² − 14y² ⟹ ε(ℓ) = (−1)^{y/2} (M is the ray class field of Q(√14) of conductor 4); ε(ℓ) = (ϖ/𝔏) = [x² + 14y²]·[x² + 32y²] for ℓ ≡ 1 (mod 8); ε(ℓ) = (−1/ℓ)(a₃²/λ) with the CM form of level 392; 3 + √2 = ε_u(2√2 − 1); Cardona–Quer invariant t = 1/(4cos²α).
- **STP.38** T/S ✦11-17 The zero of time: T∘f = T, T∘g = q⁴/T, clock T̂ = T/q², |T̂(F)| = 1; mirrors T̂ = ±1 at (−p ± √(pm))/(ps), (s ± √(sm))/(ps); the hand at α; the four marked values are harmonic (norm-one torus of Q(i)); a moment = (ticks, angle).

### LNS_lens.md — lenses, the sector ladder, codes, charges
- **LNS.01** T σ on lenses is odd ⟺ p ≡ 3 (mod 4) (outer automorphism); twisted on all 28 bitangents of the Klein quartic.
- **LNS.02** T s ∈ {3, 7, 11}: Galois + orientation, sign of the Gauss sum, genus ≤ 3, Cayley–Dickson wall; stabilizers V₄, S₄, A₅; lenses = tetrahedron, cube, icosahedron.
- **LNS.03** T (p, q, s) = (k, 2k − 1, 4k − 1) = spectrum of the quarter turn; q² = p + s ⟺ k = 2; Hurwitz ⟺ k = 2.
- **LNS.04** T A rung is one angle φ = arg τ_s: e^χ = 2 sin φ; ln 2 = sup χ_k; gravity is the rung k = 1/3 (φ = 30°).
- **LNS.05** T Rungs = splitting types in Q(√−3); a colour torus with one u- and one d-triplet only at s = 7: a generation lives on k = 2.
- **LNS.15** ★ T/S The ladder from the clocks: T₁ (|T₁| = 4k) stabilizes ±z₀; the flow cover is a T₁-torsor; ω ⊕ θ_quad ≅ Reg(T₁); vacuum = 1_{Q⁺} − 1_{Q⁻}; (p, q, s) = (|T₁|/4, |T₁|/2 − 1, |T₁| − 1); closure ⟺ s = 7; at s = 7 Res_{Q₈}ω = Im𝕆 ⊗ C (Q₈ ⊂ G₂); time reversal mod s = Wigner K.
- **LNS.16** ★ T Three rung phases on three arithmetic levels: e^{iπ/3} ∈ Q(√−3) (root of unity), e^{iγ} ∈ G ⊂ H (Hilbert class field), the lepton phase in the ring class field R_f exactly when 28 | f (proved 11-08: L/Q is abelian; the Chebotarev count 141/141 is a consequence).
- **LNS.06** T Lens space = Weil representation (SU(4) + SU(3) at s = 7); tr F = i; Klein quartic/cubic in the odd halves; CM triad = Jacobians.
- **LNS.07** T Cube of charges Q(m) = 1/6 + ½(m/7); colour = torus Z₃; isospin = Legendre symbol; shadow S(U(3) × U(2)); the lepton doublet is spinorial under S.
- **LNS.08** H ~15% Z₆ = PSL(2, Z)^ab as the global form of the SM; colour = linear half; lifts Q₈, 2O, 2I; McKay D₄, E₇, E₈.
- **LNS.09** T Invariant Berry phase γ̂/2π = (s − p)/s, e^{iγ̂} = ζ_s^{−p}; discrete Fresnel; two classes of angles (fractions of a turn / arctangents of algebraic numbers).
- **LNS.10** T Perfect QR codes: Hamming [7,4,3]₂ (k = 2), ternary Golay [11,6,5]₃ (k = 3); T² = −I only for the lepton; Golay [24,12,8] on P¹(Z/14).
- **LNS.11** T/H P¹(Z/14) = P¹(F₂) × P¹(F₇): three copies of a generation; H ~25%: generations = P¹(F₂), the residual Z₂ = μτ reflection.
- **LNS.12** T σ = conjugation on the CM lattice; the vertex of the parabola = branch point of the discrete cover; roots of β mod s.
- **LNS.13** T/S A generation = chiral half of H*(E_t) ⊗ H*(X): 16 = Λ^even C⁵ of SO(10); colour U(3) on H^{1,0}(X), SU(2)_L = SL(H¹(E_t)), SU(2)_R Lefschetz; N_gen = 1 + p; H ~20%: θ̄ = 0.
- **LNS.14** T/S Fermion labels on X(7) mod 2 (μ₇, μ₂₁, μ₄₉; Sylow 1 + 1 + 3 + 3); the corpus tetrahedron = AG(2, F₂) = imaginary subfields of M; generations = P(E[2]), 1 (F) + 2 (V).

- **STP.39** T/S ✦11-19 The response of the flow: 1/β = field of charges +1, −1, −1; T = their potential; neutral point z₀ with e^{T(z₀)} = (14/27)e^{−2iγ}; separatrix at π − 2γ; cross-ratio cos²γ; Res_{z₀}β = c with arg c = arcsin(5/9), Re c = |z₀|².
- **STP.40** T/S ✦11-19 The neutral point holds one angle: 16 of 18 frozen phases at F in Zγ + Zπ/2, P1–P3 dead; the field of an angle (Q(e^{2iθ}) must lie in Q(√−ps)); normal form e^{t−t(F)} = (1 − ζ²)/(1 − e^{−4iγ}ζ²); 45° is a chord angle at F (the two time mirrors), arcsin(3/4) is not (it lives at the a-wall focus in Q(√−7)); θ₁₃ is a phase at no focus.
- **STP.41** T/S ✦11-19 Where the wall clocks close: over R γ/π = [0; 2, 1, 10, 347, …] is irrational (Niven); over finite fields the 11/32 near-miss is exact at exactly one prime, 6079 = −9⁸cos 16γ (inert in K; the tick has order 64 there), the a-clock's near-misses 2, 3, 5, 13 are the Ramanujan–Nagell exponents and close nowhere, the b-clock (i) closes everywhere.

### BOD_body.md — curves, kaleidoscopes, sound, light
- **BOD.01** T β at r = 3τ is the unique Fricke-invariant field on ∂X₀(14): zeros = cusps, poles = ±i/√14; the loop around z₀ = half-turn w₁₄.
- **BOD.02** T 14a1 = X₀(14), E(Q) = Z/6; w₂, w₇, w₁₄; 14a2 = X₀(14)/w₂ = Jac X¹⁴; I₆/I₃ at 2 and 7 crosswise.
- **BOD.20** T/S The curve of generations as a pencil through (1, 7); generation sizes {8, τ₇³, τ̄₇³}; rigidity of level ps; 233 = N(x(EP)).
- **BOD.21** T/S/H The quaternionic twin X¹⁴: unramified cover of X₀(14); Cherednik–Drinfeld; JL flip (ε₂, ε₇, ε₁₄); H ~15%: R3 = the JL sign.
- **BOD.03** T The kaleidoscope K: vertices ∞, F, P₇, Q₃, R; sides sinh = √7, 1, √(7/2); gd = bit, 45°, γ; ln 7 = ln 2 + ln(7/2); Reg = 4abc.
- **BOD.04** T Area π only at 11, 14, 15; reflections only at 14; the list of kaleidoscopes; the step enters as a mirror ⟺ s ≡ 7 (8).
- **BOD.23** ★ T Flows are hyperbolic elements: (p, q, s) = (det, half-trace, disc/4), so q² = p + s automatically; cosh e = q/√p, sinh e = tan γ; the vacuum geodesic crosses the imaginary axis at F_N under α.
- **BOD.24** ★ T/S The resonance of the three sides: 4 + √2 = (2 + √2)(3 − √2) in Z[√2]; sinh²a = cosh²b·sinh²c; tan(γ_a/2)tan(γ_c/2) = tan(π/8); an S-unit factorization.
- **BOD.25** ★ T/H The native flow: z₀ is a half-turn of the group ⟺ ps = N; among the 13 reflective levels only N = 14 (2, 3, 7); Γ₀(14)⁺ = (Z/2)^{∗4} of vertex half-turns with Q₃·R = (2, 3, 7) the only native product; area (π/6)ψ(N)/2^{ω(N)} = π only at 14; the tail theorem.
- **BOD.26** ★ T/S CM structure of the vertices: F, Q₃ (D = −56, principal and generator), P₇, R (D = −7); vertices linked by isogenies of degree 3 = q and 2 = p; Ω = Q(i, √14)·G.
- **BOD.27** ★ T/S The view from F: cusps as arrows c + a√−14 (norms 1, 14, 18, 63); the four cusps are exactly the arrows with ≤ 3 ticks; the sky of the focus = squares of arrows (Hilbert 90); aberration; the IR billiard.
- **BOD.28** ★ T The cusp circle is a Gray code (⟺ r₊r₋ < 0); V₄ = three matchings; diagonal pairs (m_UV, m_IR) = (3^{d(k,0)}, 3^{d(k,2)}) at the four D = −56 points; reality = CP; the tick family cos α_t = (7 − t)/(7 + t), t | 14, as Frobenius traces.
- **BOD.05** T Hauptmodul; 14a2 over the vertices; Cl = ⟨𝔭₃⟩; 2 + √−14 = 𝔭₂𝔭₃², 5 + 2√−14 = 𝔭̄₃⁴, 28 + 5√−14 = 𝔭₂𝔭₇𝔭₃⁴; e^{t(F)} = 5 + 2√−14.
- **BOD.06** T P = B̂i(14): 9 walls, volume 2.543918, signature (1, 3) from r₊r₋ < 0; two cusps, tori twisted by γ; faces R = PGL₂(Z), r₉ = Γ₀(2)⁺.
- **BOD.22** T/S/H The plane X¹⁴ in P; the twin Y of the focus (d(F, Y) = ½ ln 3); Frobenius ladder Δ = 1, 2, 3 (60°, bit, arctan√11); vertex groups Z₂², D₃, D₄.
- **BOD.07** T Fano plane of the fields of M; Wick = twist χ₋₈; M = 4-torsion field of y² = x³ + 14x; H_M = M(e^{a/2}).
- **BOD.08** T Level 14 in M₂₄: the Golay code from the lens module; normalizer = image of SL(2, Z); frames 1·2·7·14 = 14a1, 1³7³ — (p, q, s).
- **BOD.09** T Weyl vector exactly for N ∈ {1, 2, 3, 5, 6, 10, 14}; K has the unique ρ = (2, 3, ½), CM Q(√−35); P has none.
- **BOD.10** T Reflective forms of K: conditions = Weyl conditions; cone of vacua; Φ₂₂ = Φ₁₂Φ₅²; Φ₅ = Gritsenko lift ↔ 14.8.a.b.
- **BOD.11** T Forms of the body are exactly lifts of forms of the face; Weyl vectors of the body on |z + 1|² + t² = 3; S: the focus is not a vacuum.
- **BOD.12** T Tones a, b, c = CM Maass forms of K(i), K(√2), K(√7); b singlet (λ = 13.7051), a, c triplets.
- **BOD.13** T O_h = B̂i(14) mod 4; generations = frequency classes ((1,1) empty by genus); Koide × Klein = TBM.
- **BOD.14** T Triple couplings = central L-values (Ichino): ε_bac = −0.0497; light does not enter the couplings.
- **BOD.15** T Silence: b on 3-lines (λ_b(𝔭₃) = 0), a, c on Gaussian axes; λ_b(𝔞) = 0 ⟺ η(𝔞) = −1: silence = echo.
- **BOD.19** T/S Three curves × three primes (ordinary / supersingular / multiplicative); S: the ordinary gives the angle, the supersingular the geometry; the second focus at 7.
- **BOD.29** ★ T/S The CFT of the Klein quartic is M(2, 7): its characters lie on the quartic; modular S = the PSL(2, 7) matrix of the corpus; values at τ = F.
- **BOD.16** T Scattering between two cusps: channels ζ_K and L(χ₋₇)L(χ₈); threshold Φ(0) = −σ_x; delay = Lorentzians at zeros.
- **BOD.17** T Light and matter: the exchange channel sees Z/4 (Cox's criterion for x² + 14y²); dark lines at r = 2γ.
- **BOD.18** T On X₀(14): S = φ·M₂ ⊗ M₇, ⟨P_p⟩ = 2/(p + 1); zeros of ζ — common delay; S: two qubits (step ⊗ lenses).
- **BOD.30** ★ T/S Rhythm, notes, echo: Θ_L self-dual at τ = F ("synchronization" made exact); TBM = rhythm without a note, the note with the phase appears at the third tick; echo of the room.
- **BOD.31** ★ T/S What the corners hear: in g = u⁴ the room is a half-disk with amplitude walls (∞F, a, R∞) and phase walls (b, c); X₀(14) = 14a1 branched at the four D = −56 listeners; Kronecker L′(0, χ₄) = −ln u(F), L′(0, χ₂) = ln ε; F hears only real values, Q₃ a pure phase; primes as Fresnel steps; visual angles (θ₂₃, θ₁₂ from Q₃; sin θ₁₃ = sin θ₁₂·aperture of the exit from F); tone channels χ₀ : χ₂ : χ₄ = 1 : 9 : 9 (genus heard by flavour, UV/IR by gravity; not a family law); the periods do not see α (dead). The bound Maass tones at the listeners: a parity and Atkin–Lehner selection rule, and Waldspurger in absolute form, |P_χ|² = (√|D|/8)·L(½, u_K ⊗ χ)/cosh(πr), in the genus and the quartic channels (24 pairs; preregistered, 11-09).
- **BOD.32** T/S The tone along closed geodesics: periods of 14a along the Q(√2), Q(√7) and Q(√14) geodesics are real, imaginary and imaginary; the Q(√7) geodesic is the native flow's axis; its imaginary echo is the product of the Q(i) and Q(√−7) twists (Gross–Kohnen–Zagier, ratio 1 exactly); σ-odd, both skies. The real-tori sky rule (Tunnell–Saito, a₂ = −1, a₇ = +1) decides the X₀(14) periods in both directions, 69/69 genus-only D ≤ 700. Periods are half-integers in (Ω⁺, Ω⁻) because the lattice is not rectangular. Channel by channel: r_χ(β)²Ω² = 2^ν √D L(f ⊗ χ_{D₀}, 1)L(f ⊗ χ_{D₁}, 1), with ν the number of ramified primes among 2 and 7, and r_χ = 0 exactly in every other channel (69/69). The same holds for every narrow class character (orders up to 8, the seven non-genus D < 700); complex characters still give only real or imaginary echoes. (11-07: two rediscoveries, both now read. The factor 2^ν is the specialisation of Cai–Shu–Tian's explicit Waldspurger formula, Theorem 1.8, which holds for any quadratic K. The Eisenstein twin's ±12(1 − χ(𝔫_t))h₀h₁/(w₀w₁) is Meyer's theorem ζ(0, B) = Ψ(B)/12, shifted by 𝔫_t.) The bound Maass tones along the same geodesics (11-09, preregistered): only (+, +, +) is heard, I_D² = (√D·2^{−μ}/(4π))·|Γ(¼ + ir/2)|⁴·L(½, u)L(½, u ⊗ χ_D) [for D = 8, 28, 56; the general law is BOD.35], and the odd (two-sky) channels vanish for every bound tone.
- **BOD.34** T The bound tones of the room: Maass spectrum of K under its 8 boundary conditions (parity, w₂, w₇ ↔ Neumann/Dirichlet on R, Re, b, c, Fr), 137 tones in [1, 10], 49 level-14 newforms; lowest 1.794165 (odd, w₂ = −1, w₇ = +1, heard only at P₇); each corner listener hears exactly one mixed class (F: (even,−,−), Q₃: (odd,−,−)); validated by the SL₂(Z) form, the old-form partner structure, two heights and Hecke relations. (11-07: externally checked against LMFDB. Levels 1, 2 and 7 are complete for R < 10, and level 14 is checked up to R = 9.171. The one discrepancy was a newform our scan had dropped, r = 9.1709917, now reinstated: 138 tones, 50 newforms.)
- **BOD.33** T/S The thirteen reflective chambers (table of arcs, sides, angles); the N1 null: the dictionary reproduces the data only at N = 14 (the K(46) defect angles are generic, no weight).

- **BOD.35** T ✦11-17 Periods when level primes ramify in K: selection 1 + w_pχ(𝔭_p); |P_χ|²cosh(πr)/L = 2^μ√|D|/32 (CM points, w_K = 2), 2^μ√D|Γ(¼ + ir/2)|⁴L/(16π) (closed geodesics); frozen tests D = −7 and D = −31 pass; corrects the 2^{−μ} of BOD.31–32.

- **BOD.36** T/S ✦11-18 The room in pencil: walls = axes of step-coset elements of traces 4, 6, 8 (flows (2, m, m² − 2), m = 2, 3, 4), cosh = m/√2, Balmer sin φ_m = 1 − 4/m²; period 7 (m ≡ ±2, ±3), first period = the room (m = 5 is the diagonal FR); consecutive squares ⟹ (2, 3, 7); corners alternate K, Q(√−7).

- **BOD.37** T/S ✦11-18 The Bohr condition: no fixed points of w₂ ⟹ wall order (14, 2, 7), alternating corners, wall translations in the step coset (√2 cosh = m ∈ Z); closure at the cusp cosh b sinh a sinh c = 1 + cosh a cosh c ⟹ (m_a − 2)(m_c − 2) = 2, roots {3, 4} (the room; the level 14 comes out) and {0, 1} (the clock, Q(ζ₈)); only a cusp quantizes; levels 2/m²; the cusp's scattering is unitary.

- **BOD.38** T/S ✦11-18 The grid of space: right-angled Coxeter group on the path of five mirrors, growth (1 + t)²/(1 − 3t) (16·3^{n−2} tiles), the rate of the tick's tree; lines = mirrors of types 1, 14, 2, 7, nodes K and Q(√−7), ends = cusps reached only by type-1 mirrors; the cartographer's normal form.

- **BOD.39** T/S ✦11-18 The formula of the body from inside its sphere: the trace formula of B̂i(14)⁺ with elementary H³ kernels (sharp echoes), loops with time and angle L = ℓ + iθ; times t_m = arccosh(m² − 1) beginning at iπ, iπ/2; each wall loop has a step root and a screw root (wall c ↦ T_{√−14}S); the tick's weight-1 form θ (a_p = 2cos(πk_p/2), projective image = the project's V₄); ears: room ζ(γ/2), body ζ_G, four-cusp cover ζ_G·L(θ)².

- **BOD.40** T ✦11-18 The periodic table of reflective rooms (k = 3 … 7); among all arithmetic right-angled pentagons with one cusp there are six, five are doubles of the rooms 2, 5, 5, 6, 6 (the room 2 twice over), and the only element of the row is 14, the only one with its walls in one coset.

- **BOD.41** T/S ✦11-18 The ring: b → closure {3, 4} → 14 → K → Cl(K) = Z/4 → L′(0, χ^k) → b; the tick's spectrum at s = 0 is {b, arccosh(e^b/2)}.
- **BOD.42** T/S ✦11-18 Room 30, the next right-angled element: hexagon, flows s/p = 3/2, 9, 2, 5, observer Q(√−30) with Cl = (Z/2)²: no tick; genus returns 2b, 2 log φ, (2/3) log(3 + √10).

- **BOD.43** T ✦11-18 Clocks of the 13 rooms: cyclic Z/4 only at 14, 34, 39; the genus harmonic returns a wall in all three, the order-4 harmonic returns a unit (1 + √2 = e^b) only at 14: the ring closes completely at 14 alone.

- **BOD.44** T/S ✦11-19 Return triangles: legs (b/2, b/2) only at 14; half-angle law N(4cosh²(L′/2)) = 7, 8, 3 (the corner prime), N(4sinh²(L′/2)) = −□ for 14, 34, 39; the step wall occurs in rooms 2, 14, 34 (N = 2p, 2 a square mod p).

- **BOD.45** T ✦11-19 Half-angle law on all 30 fields with Cl ≅ Z/4 (complete): α ∈ Q(√d₂), N(α + 2) = q·□ (30/30), (α − 2)ε = ±□ (26/30, the rest d₁ = −4); the ring closes (α = ε) only at 14; N = 2q fields 14, 34, 46, 82, 142 close only at 14; uniqueness from the law: α = 1 + √2 forces q = 7, N = 14.

- **BOD.46** T/S ✦11-19 The plasma dictionary: room and body as cold plasmas (ω_p = ½, 1), sharp light at the plasma shift, no modes below the cutoff, the cusp as an ionosphere, leaky modes damped at ω_p/2 (ζ families) and ω_p (wall primes 2, 7), the denominator of β = N_K(3 + r√−14) (screening width |z₀|).
- **BOD.47** T/S ✦11-29 The observer is a torsion point: φ(F) has order 12 on 14a1, 2φ(F) = φ(0) = 5P; the quartic of x(F) is the halving polynomial of x = 9; torsion Z/6, Z/6, Z/6 × Z/2, Z/12 × Z/2 along Q ⊂ K ⊂ G ⊂ H; the general law fails at N = 46 (φ(F) of order 4, x(F) = 4 + 4√2).
- **BOD.48** T/S ✦11-29 The observer census on the 12 genus-one X₀(N): ord φ(F_N) = 2·ord φ(0), field degree h(−4N), order 12 exactly at 14, 20, 36 (E(Q)_tors = Z/6); 14a1 has Ш_an = 1 over Q, K, G, H, and L(E/G) = 9L(E/K)², L(E/H) = 3⁶L(E/K)⁴ (torsion and Tamagawa growth); over the observer field r_ρ = torsion · Tamagawa · period, pure torsion only at 14 (9 = (36/12)²); 17 is the open twin (χ₀ : χ₂ : χ₄ = 1 : 0 : 2, rank-1 twists); at 46 the 9 is Ш = 9 and the 5 the jump v₂(Δ)/2 at 2.
- **BOD.49** T/S ✦12-01 The family N ≤ 200 (Z[√−N] maximal, Cl ≅ Z/4) from its own newforms: 8 rank-0 optimal curves; only 14 has an order-12 observer and a closed world over H with Ш_an = 1. Full 2-descent over H: rank E(H) = 0 and Ш(E/H)[2^∞] = 0 without BSD. The egg X₀(14)/w₂ carries Ш(E′/H)[φ̂] ≅ (Z/2)² (Ш_an 1, 1, 1, 4 along the tower); its ghost class is [1 + √2] = [2 ∓ √−14], and [2 − √−14] = [1 + √2][u(F)].
- **BOD.50** T/S ✦12-01 Ш(14a1/H)[3^∞] = 0 by two 3-isogeny descents (along ψ the ghosts (Z/3)² sit on E/⟨2P⟩; along the μ₃ side χ the Selmer pair is minimal), so the world over H has no 2- or 3-ghosts without BSD; the orders with Pic ≅ Z/4 are 20 levels ≤ 193, order-12 clocks without ghosts at 14, 20, 36, maximal only at 14; the 3-ghosts of E/⟨2P⟩ are born in Q(√2) and spanned by the coin 1 + √2 and the 7-prime 3 + √2 (the coin is a ghost at both Eisenstein primes, the room hears it at 7); e^{a/3} is a CM unit of levels 6, 14, 21 at discriminant −168 (quantum exactly a/3, never at −56); d(F, P₇) = a; Λ(γ) = ½D((2 + √−14)/(2 − √−14)) has no linear relation (PSLQ, 10⁸, 120 digits) because the {2,3,7}-part of the Bloch group of K is torsion; ζ_K(2) needs the split prime 5 or 13 (6V·Z), while Q(√−7) reaches its volume in pqs.
- **BOD.51** T/S ✦12-01 The walls are the regulators of Q(√2), Q(√7), Q(√14) (b = log ε₈, 2c = log ε₂₈, 2a = log ε₅₆). By Kronecker's limit formula (all 303 fundamental D ≥ −1000) each imaginary quadratic field hears at most one wall, picked by its 2-adic prime discriminant (8 → b, −4 → c, −8 → a), with quantum h(d₁)h(d₂)/w(d₂). The finest quanta are b/6 at √−6, c/3 at √−21 and a/3 at √−42, and the room √−14 hears b/2. Single-point identities: f₁(√−6)⁶ = 2√2 e^b, f(√−21)f(√(−7/3)) = √2 e^{c/3}. The coin is a ghost on every quotient of X₀(14) by its cuspidal group (E/⟨P⟩: Ш = (Z/2)² × (Z/3)², the 3-part born in Q(√2), the 2-part at H). Key data in `KEY.md`.
- **BOD.52** T/S ✦12-01 Gross points of 14a1/K. The definite algebra switches with χ(σ²) = χ(𝔭₂) = χ(𝔭₇): B_{7,∞} (level 2) for the trivial and genus characters, B_{2,∞} (level 7) for the quartic ones; each sum vanishes on the wrong algebra. The Gross sums are −2, 6, 6(1 ± i), with norms in 2^a3^b. One constant Ω⁺Ω⁻/(4√56) serves both algebras, so L(E/H,1) = 3⁶L(E/K,1)⁴. Rogers–Selberg mod 7 resolves only in the symmetric product: at F it is the Weber unit f₁(√−14), not b. The 2-ghosts of the egg are the coin and √((−1 + √−7)/2). The observer unit u(F) = √2/f₁(√−14)² equals the coin exactly in H*/H*², and the observer's half-mark points are visible: neither is the second ghost.
- **BOD.53** T/S ✦12-02 The ghosts survive the wall field H(√7) = H(i) ∋ e^b, e^c, e^a. There E has analytic rank 2 from the wall points P_c ∈ E(Q(√7)), P_a ∈ E(Q(√14)); both are Kummer-trivial (ψ-images: the walls land on the egg side), and after 2-saturation the Kummer image has rank 3 without π or the coin. Torsion over the field of a half of the flavour 2-torsion (x-field H((−7)^{1/4}), degree 32) does not see them either; the π-torsor gets its point over H(√π) = H(z^{1/4}), z = (−1 + √−7)/2. The flavour corner is δ(φ(P₇)) = [−π̄²], not [π²] even modulo visible classes. Cl_{𝔭₇}(K) = Z/12 with ray class field H(2cos 2π/7) (Galois group D₄ × Z/3); Rogers–Selberg at F is its trivial-class row; one constant L′(0, χ) = −2S(χ); blocks: b silent (Euler factor 0), quartic = log u(F), cubic = heptagon units, genus ⊗ cubic = sextic units (conductor 56), quartic ⊗ cubic = new ρ⊗λ Stark block; in Q(√−21) the c-block is silent at 𝔭₇ too. L(E⊗χ₂₈⊗ρ, 1) = L(E⊗ρ, 1) for different L-functions (a local type: ratio 1, 2 or 0 over six curves).
- **BOD.54** T/S ✦12-02 Ш(egg/H)[2^∞] = ker(φ̂_*: Ш(egg/H) → Ш(X₀(14)/H)) = ⟨[1 + √2], [π]⟩ unconditionally (BOD.49 inputs), and the Cassels–Tate pairing is the unique nondegenerate alternating form on it: the coin and π are dual partners (the shape of one qubit's Pauli group). E(H) = ⟨φ(F), φ(P₇)⟩: observer and flavour corner generate the visible world, their unit and Kummer root the hidden one. 9 = ((w₁ + w₂)/(w₁ − w₂))² from the Gross weights (1, 2), with w₁ + w₂ = 3 the numerator of the Eichler mass 3/2 = |E(Q)[3]|. Brandt cusp vector: cos² = 1/3 and 1/2 (tri-bimaximal), not arccos(5/9). Only at 14 is the 2-part Atkin–Lehner involution free (w₄ = −1 at 20, 36); the egg is one of three Harnack curves of 14a, and H has no real place. H(√π)/K is not Galois; its conductor over H lies over 2. The ρ⊗λ block is independent of u(F) and the heptagon units (Baker). The ratio R of BOD.53 is not local (11a: 1/2, 155a: 1/18 with equal local data). (Correction to BOD.53: "a local type at 2 and 7" is dead.)
- **BOD.55** T/S ✦12-02 On Ш(egg/H), U₂ − 1 = −2 = −φφ̂ has the Cassels–Tate plane as kernel (on E′(H) twice as much; U₂ itself is −1). G = a₂L(E,1)/Ω⁺ = −1/6 and G₂ = −2(s−1)(s−2)/s³ = −60/343 are functions of the special value; (M_P/m_p)² = 1.69315·10³⁸ misses 2^127 by 0.488% (217σ). The density of states of the hexagon family equals Ω_re(C_k)/(4π²) on the whole band 0 < k < 8 (coarea theorem; checked at non-integer k to 10⁻¹⁷). The two splittings that silence b (2 = zz̄ in Q(√−7), 7 = (3+√2)(3−√2) in Q(√2)) give the coin's Cassels–Tate partners: π in the 2-part, 3 + √2 in the 3-part of E/⟨2P⟩ (pairing ±1/3); only the odd part can carry an orientation. The Lehmer numbers of √2 + √−7 have primitive divisors ±1 mod m, never ramified.
- **BOD.56** T/S ✦12-02 The hexagon family P_k is Beauville's Γ₁(6) pencil: Δ = k³(k + 1)²(k − 8), fibres I₃, I₂, I₁, I₆ at k = 0, −1, 8, ∞; the monodromy (continued period lattice) is a conjugate of Γ₁(6), torsion-free, projectively Γ₀(6); k(τ) = 8η(2τ)⁹η(3τ)³/(η(τ)⁹η(6τ)³) with j(E_k) = j(τ), cusps ∞, 1/2, 1/3, 0 ↦ 8, 0, −1, ∞; the band period is (π/√3)·η(τ)⁶η(6τ)/(η(2τ)³η(3τ)²) on Re τ = 1/2, so the density of states is a weight-1 form of level 6. The loop around k = 0 has infinite order: the monodromy carries no Q₈; Q₈ against D₄ for Ш(egg/H)[2] needs a refinement (Pauli group of order 16 holds all four).
- **BOD.57** T/S ✦12-02 On X₀(6) the room sits at its own period ratio τ_room = 1/2 + i·Ω_im/Ω_re (k = 7) and the egg at τ_egg = W₂τ_room (k = −8/7, on |τ − 1/6| = 1/6); W₂ carries one to the other (k(W₂τ)k(τ) = −8, det W₂ = 2): the bit w₂ of level 14 is the Atkin–Lehner W₂ of level 6. The weight-3 Eisenstein series of character ψ (χ₋₃ on odd d) is f·Dk/72, and the free energy is its Eichler integral: m(P₇) = 6L′(14a1, 0) = (21/π²)L(14a1, 2) = zero hour 5L′(χ₋₃, −1) + echoes (10⁻³⁵), confirming L(14a1, 2) = (π/7)[D_E(P) + D_E(2P)]. Along the pencil m(P₁) = L′, m(P₋₈) = 10L′; the egg's own (non-tempered) polynomial gives no relation.
- **BOD.58** T/S/H ✦12-02 The complex free energy F = m − iπN (N = Fermi-sea fraction) is the moment Eichler integral of E₃: F = 5Cl₂(π/3)/π − iπ + (6√3/π)[Ẽ − 2πiτDẼ], holomorphic in τ, not modular (F(τ + 1) − F(τ) = 2πi(1 − N)). F′(k) = −(i/2π)τΩ_re, so Im τ = m′/(2πρ): the modulus is the phase of the Green function. F has no zeros on the physical sheet (L(E_k, 1) = 0 at k = 2/3, 7/3, 13/2 inside the band); F − 6L′ vanishes only at k* = −2.5130… below the band. The factors 1, 6, 10 are not Π c_p (2, 6, 2): r = 6σ, σ = Beauville dilogarithm weight (1/6, 1, 5/3; the egg's σ is irrational). On the 3-isogeny τ₁ = (τ₇ + 1)/3: m(P₇) = 6m(P₁) and N(7) = 2N(1) (10⁻⁶⁰), only at the tempered pair; the charge reads as the Chern–Simons partner of the Mahler measure (H 70%), Ψ(14a) = N(1) = 0.476003504885….
- **BOD.59** T/S ✦12-02 The complex regulator is two numbers on two eigenlines: modulus L′(14a, 0) on H₁⁻, phase Ψ(14a) on H₁⁺; F(1) = L′ − iπΨ, F(7) = 6L′ − 2πiΨ, phase 0 below the band. The observer is φ(F) = ω₁/12 (order 12, quartic field ⊂ H, 2φ(F) = 5P); its orbit sum of D_E is (1/4 + ε/2)·2πL′, and its circle values are unrelated to Ψ. The irrational direction ε = 0.1189856707… of single-point dilogarithms sits exactly on the curves with 3 | c₇ (room ½ ± ε, egg −½ + 5ε, 4ε; 14a4, 14a6 rational). Cassels–Tate = Weil is the unique alternating form on F₂² (labels X, Z are a choice; Sp(2, F₂) = S₃); the modulus/phase split carries X/Z only on the egg (Δ > 0), where the phase is 0; the room (Δ < 0) has the phase but its H₁± collapse mod 2. The coin comes from the egg's 2-division field Q(√2), π from the room's Q(√−7).
- **BOD.60** T/S ✦12-02 The boundary at 7 of a torsion-divisor symbol is ±(1/3N)Σβ_x B₃(a₇(x)) (Schappacher–Scholl, rediscovered numerically): on the room the single-point symbol has nonzero boundary, the cuspidal sum zero; ε is the regulator of that direction (D(x) = I(x) + 3N²B₃(a₇(x))·ε on room and egg; none on 14a4, 14a6 where B₃(0) = B₃(½) = 0). The law predicts all 52 single-point and 24 Boyd cases across the pencil. ε has no closed form among cubic- or quadratic-twist L-values. The theta-characteristic refinement of Cassels–Tate on Ш(egg/H)[2] (pull-back of the odd-theta form, unique Sp-fixed) is choice-free with Arf 1 (Q₈), but universal; the classes are born in degrees 2 (coin, Q(√2)), 4 (π, quartic over Q(√−7)), 8 (coin·π, only H), which makes the D₄ refinement with Y = coin·π equally natural.

### OBS_observers.md — observers and reading
- **OBS.01** T Four algebras B_b (body, flavour B_{7,∞}, gravity B_{2,∞}, X¹⁴ B_{2,7}); 2, 7 = norms of bridge elements; classes = orientation and tick.
- **OBS.02** T Scribes over Q = Hamilton (−1, −1), uniquely; Hurwitz; q = 7 is the first level with two Eichler classes (quartets); null model 13, 19.
- **OBS.03** T Γ_S on trees; T₄ common; an element of norm ℓ = edge + rotation of stars: time is angles; gravity irreducible in PGL₂(Q₃) × PGL₂(Q₇).
- **OBS.04** T W² = −1 everywhere; bridge elements = e^{θW} (θ = α, −γ, π/2 − γ, θ₁₂); phases Zγ + Zπ/2.
- **OBS.05** T/S/H Why 2, 3, 7 for the beast; angles are S-units; H ~30%: no primes outside {2, 3, 7} in angles and Dirac phases (the Majorana α₂₁, α₃₁ carry 5 and 11).
- **OBS.06** T Lens = colour × isospin; quartets = 2 supersingular points of X₀(7)/F̄₂; Brandt → 14a1; Hamming code; N_c = 3.
- **OBS.07** T All 576 cross ticks give y = 5 + 2w′ ↔ 𝔭̄₃⁴: angle 2γ, cos 2γ = −5/9; P(keep the axis) = cos²γ = 2/9.
- **OBS.08** T The rigid tick G on all spins and characters (PARI to weight 14); Legendre at all ℓ; towers of spins.
- **OBS.09** T Helicity along the colour axis mod 3 = nebentypus; fermions only where 7 splits; Dirac spin ½ = 7.3.b.a in the body.
- **OBS.10** T Reduction graphs I₆/I₃ of the two curves = gravity and flavour sectors (Ribet's permutation); S: horizons.
- **OBS.11** T CP of flavour = μτ reflection (the only order symmetry); the modes of the tick are the TBM columns; H ~10%: degrees of the Majorana phases.
- **OBS.12** S CP in each sector: body — reflection; flavour — free (norm 1); gravity — one tick (norm 3); X¹⁴ — antiholomorphic 3-tick.
- **OBS.13** T In flavour the tick carries the e-pole to v± = cos γ·b̂ ± sin γ·ĵ; the rotation v₋ → v₊ is 2 − √−14, the same as in gravity.
- **OBS.14** T JL on spin 1: (9c − 2)(c − 1) = 0 ⟹ cos²γ = 2/9; on spin 0 ⟹ q = 3; the rotation element ⟹ 2 ± √−14.
- **OBS.15** T/H Prasad: which triple of modes lives in which sector; Tunnell–Saito: which CM field each observer sees; ladder 3, 7, 11 → gravity, flavour, X¹⁴.
- **OBS.16** S ~10% JL as a Wick rotation without choice; L = 0 without a partner — an analogue of the conformal mode (candidate for O2).
- **OBS.17** T sin θ₁₂, cos²γ, θ₁₃/θ₁₂ as combinations of a_p of newforms of level 14.
- **OBS.30** ★ T The class field tower of K is angle halving: (γ_e) = 𝔮⁴ for the whole family (4 | h ⟺ neither p nor s a square); G = K(ϖ), H = G(√(εϖ)) = K(u(F)), e^{iγ/2} = ρ₀/(√(3ε)(1/u − u)); Galois V₄ on ϖ; the tower law (12/12).
- **OBS.31** ★ T/S Embedding types: distinctions only in the body; in flavour two types switched by 𝔭₃ (type = genus character); the gauge bit (choice of 7-adic place) makes R3 non-derivable; gravity sees F as the vector (1, 2, 3)/√14.
- **OBS.32** ★ S Sector addresses of the fixed points: r = 0 ↔ M₂(Q), ∞ ↔ B_{2,7}, r₊ ↔ B_{2,∞}, r₋ ↔ B_{7,∞}; the denominator of an attractor is the ramified prime of its sector (a label).
- **OBS.33** ★ S Packaging identity at F: the IR velocity is δ_K + i·sin θ₁₃, so δ_K² + sin²θ₁₃ = 1/14; not a group invariant.
- **OBS.34** T/S The bit group: Gal(H/Q) = D₄ = ⟨t, σ⟩ (tick, orientation); the sectors' binary choices are the three characters of Gal(G/Q), two independent (STP, GRV: χ₋₅₆; OBS, FLV: χ₈; LNS, BOD: χ₋₇); the UV/IR exchange is the commutator [t, σ] = t² (`checks/obs34_bit_group.py`).
- **OBS.18** T Theorem 22: the viewing angle of a cusp from a Heegner point; F sees γ, θ₁₂, α; P₇ reads the cusps by ticks of Frob₂ (1, 2, 4).
- **OBS.19** T Theorem 12: the modular rotation = orthogonal Cauchy matrix of the ends; n = 2: cos²Θ = 2/9; octet atlas; θ₁₃ is not read; CP only for Dirac.
- **OBS.20** T w₂ is the only timelike involution; boosts k = 2, 3, 4 → 45°, γ, bit; phases are holonomies.
- **OBS.21** T e^{iγ} = (√2 + √−7)/3 ∈ G; inertia at 2 and 7; capitulation of 𝔭₃/𝔭̄₃; isospin = genus character.
- **OBS.22** S The focus: the loop around z₀ = half-turn w₁₄; log-modulus = saddle geodesic; observables are angles at F and Q₃.
- **OBS.28** T/S/H Geometry of reading: the focus √W turns the geodesic by 2γ; the V₄ triple = spin 1 with cos β = p/s; Z_n = spin (n − 1)/2; w₇ reads the bit; time from a state (Connes–Rovelli, Bisognano–Wichmann); H ~15%: +π in R3 = J.
- **OBS.29** T/S At p = 2 the CP tick R_γ is the rotational part of the null rotation of the cusp ∞ in the rest frame of F; spin ½ — the CKM γ; spin 1 — the leading PMNS.
- **OBS.23** T Triplets read only the faces R (Z₃ axis) and r₉ (Z₄ axis); periods = L-values; axis overlap 1/3 = TBM.
- **OBS.24** T Hecke loops: the first phase off the axes at L = 3 (𝔭₂𝔭₃², γ), exactly when Cl = Z/4; the shortest loop with a phase visits the second reader.
- **OBS.25** T/S Generations: the silent wave √−14 (s ≡ 7 mod 8 ⟹ triplets deaf to 7); the first audible α = 2 + √−14 (three ticks, γ); θ₁₃ = the modulus of the silent one.
- **OBS.26** T/S CM forms of weight 3, level 56: f₁ (Q(√2)), f₂ (Q(√7)); θ₃(f₁) = γ, (a₃/6)² = 2/9; ψ(𝔭₃) = √p + √−s.
- **OBS.27** T/S/H Brane dictionary: cusps = branes on the torus F; sin θ₁₂ = I_ab/I_a*b; e^{iγ} = phase of the charge (1, 7); vacuum E_F³ (not the SM).

- **OBS.35** T/S/H ✦11-17 One tick in H: rotation γ/2, rapidity ±b/2, scale √3; √ϖ needs ramification at 2; weight-2 CM forms: level 392 (χ₈), a₃² = −2(3 ∓ √2); level 448 (χ₅₆), a₃² = −2(3 ∓ √7); weight k reads (k − 1)γ/2; ε_u² against m₃/m₂ (H ~8%).
- **OBS.36** T/S ✦11-19 What the observers on the rail resonate on: the cusp seen from each focus is (boost ℓ_m, rotation gd ℓ_m), so F₄ hears (b, 45°), F (c, γ), F₂₈ (a, bit); inside, F rings on b and the quartic echo, L₃ on 2a/3, F₄, F₇ and i are silent (class number 1); in the body's cusp torus only F₇ hears wall a.

### FLV_flavour.md — flavour, masses, data
- **FLV.01** H The dictionary D1–D6 + Koide (table); carriers OBS.17, OBS.23–26.
- **FLV.02** T One number δ_K = 2/9: θ₁₂, γ, θ₁₃, A through it; the unitarity triangle is a function of θ₁₂.
- **FLV.03** S/H PMNS = R₂₃(45°)R₁₂(θ₁₂); sin²θ₁₂ − ⅓ = ⅔P₂(cos α) = −2/81; H ~10–15%: ε = (2 − √−14)/(6√7), |ε| = 1/√14, arg = −γ.
- **FLV.04** T Three readings of R1 (A/B/C); the data prefer (A) sin²θ₁₂ = 25/81.
- **FLV.04a** T/S The θ₂₃ fork: the same arithmetic gives sin θ₂₃ = 3/4 and, at the w₇ centre, 9/16; with δ = 241.87° the data prefer π/4. (12-11: resolved by the object, θ₂₃ = arctan(tanh a), sin²θ₂₃ = 7/15; FLV.22.)
- **FLV.12** T/S Spin 1 of the flow sphere: leading PMNS = two frames of one octahedron; V₄ = {1, μτ permutation f, CP σ, μτ reflection Θ}; its breaking is one κ (|κ| = tan θ₁₃); the 13-block = e^{−iΔS_y²}R_x(θ₁₃)e^{iΔS_y²}.
- **FLV.13** S/H/T Spin 1: Koide = Z₃ about the saddle axis; quarks = spinor halves of the rotations; period polynomials of level 14 = states on the Kramers equator; H ~10%: M_ν = dyads of special axes ⟹ m₁ = 0, Σ = 58.8 meV.
- **FLV.05** — Data and kill thresholds (refreshed 2026-11-01).
- **FLV.06** T Significance ~3σ for the fixed dictionary; A.0: with a free formula θ₁₂, θ₁₃, γ are empty (except Koide); with the fixed one only (2, 3, 7) of 638 members.
- **FLV.14** ★ T The registry of forks with A.0 steps and future precision: JUNO 6 yr separates 25/81 from TM1 at 6.2σ; θ₂₃ octant at DUNE ~11σ; γ at 5–7σ; coincidences with phase-lattice points carry no weight.
- **FLV.07** T m_ββ as a curve in Σm_ν at the dictionary's angles and phases.
- **FLV.08** T/S Koide: A = √2 ⟺ √m lightlike; A and δ cannot both be exact; δ_K a probability/time (Lindemann); obstruction at 3 on Q(ζ₇)⁺; ε open; the −7.88·10⁻⁷ target deferred.
- **FLV.09** T/S Q = m_c²m_s²/(m_u m_d m_b m_t) = 2.058 ± 2.4%; S: = 2 = det Frob₂.
- **FLV.10** — Open in masses and CKM.
- **FLV.15** T/H The level-7 modular model W1 is rebuilt and validated against the paper's own benchmark (k_L = 3, identity rows; 11-08). In it τ = i and τ = F are both far from the data, and the good region is τ ≈ ±0.5 + 0.94i. The corpus's "τ = i, χ² ≈ 1.2–1.4" and the preregistered row-swap guess are dead. The two-foci hypothesis H now rests on H28 alone.
- **FLV.16** ★ H (low) Quarks as embedding type II; the Cabibbo cell 20.70° — no weight: the completed OBS.31 table gives 1.18 expected 1σ hits per random target, λ none (11-02).
- **FLV.17** ★ S/H (~20%) The registered dictionary is a function of the phase walls b, c only (the corner Q₃); the a-readings are the disfavoured ones; the roots ±e^{iγ} are heard at the two genera of listeners (quark γ at F, measured; γ + π at Q₃, registered, retired 12-11 as the lepton phase); lepton δ fork cos δ ∈ {−√2/3, +√2/3, 0} [12-11: the object's lepton phase is room 33's, tan²δ = 11/3, FLV.22].
- **FLV.11** — Status: hadron widths removed as evidence; cosmology = ΛCDM with constant Λ; the SM from F₂³.

- **FLV.18** S/H ✦11-17 The odd part s/p (θ₁₂, γ, δ) and the even part ps (θ₁₃); the axis points F, 2F, 7F, 14F have group V₄, not Z/4; two packages (lepton, quark); 5/126 against |V_cb| (H ~5%).

- **FLV.19** H ✦11-18 Frozen forks: D5b θ₂₃ = arcsin(3/4) = 48.59° (hash 71b2f0f9…); M m₃/m₂ = 3 + 2√2, Δm²₃₁/Δm²₂₁ = 17 + 12√2 with m₁ = 0 (hash 27263717…).
- **FLV.20** T/S ✦11-19 Three foci in one room: F₄, F₁₄, F₂₈ on the UV axis; the D5b angles are aberrations from the rest focus F₄ (sin φ = velocity = 0, 5/9, 3/4; 5/9 ⊕ 1/3 = 3/4); viewpoints on one line commute, so θ₁₃ = 0 and no phase at this order; θ₁₃ and δ need a triangle of viewpoints (Wigner rotation) or the cusp.
- **FLV.21** T ✦11-19 Wigner rotations of theory-given triangles (frozen 65b471f0…): W1 (F, F′, Q₃) = 48.61°, W2 (F₄, F, Q₃) = 27.17°, W0 (F₄, F, H) = 9.22°: none is θ₁₃ or γ; in the body F₄ is unmarked (edge K ∩ R, foot of no wall), while F (vertex) and F₇ (foot of r9) are marked.

### GRV_gravity.md — the gravity branch
- **GRV.01** T su(2), E1/E2, Gram det 108; scribes over Q = B_{2,∞}.
- **GRV.02** T Two-point = pure E1, three-point = E2 (order defect of the last two steps); any channel is seen on {E1, E2} only by its trace.
- **GRV.03** T λ_DeWitt = 1 exactly; E2 on symmetric = 0; the conformal mode is one negative direction.
- **GRV.04** T √h R = −¼I1 + ¼I2 + ½I3 − ½I4 (three ways); Regge reproduces it, the edge action only I1.
- **GRV.05** T Simplicity: 4-simplex = 16 = 10 lengths + 6 rotations; curvature = obstruction to a common frame.
- **GRV.06** T/S z = axis/plane ratio of the second spin moment; M ↦ M² is z ↦ z²; E2 ⟺ j = ½ ⟺ fixed point of the step.
- **GRV.07** T/S/H Three scribes: simplicity = decorrelation; one — unsatisfiable, two — exhausted, three — closed; [C_ab, C_bc] = −iV: T1 reduces to the sign of the volume.
- **GRV.08** T/S O4: yes — E2 × wedge of two frames (curvature to second order) = √g R with (−¼, ¼, ½, −½) in d = 3, 4; 4D: with E2 Holst ≡ 0, with ⋆ Palatini; embedding 3 into 4 = O2.
- **GRV.09** T O3 closed: the connection must be Palatini.
- **GRV.15** T Tensor layer: R_Schw = A·E2 + B·W, B/A = −3/2 ⟺ vacuum (Birkhoff); Petrov O/D/N; Rindler z = cosh(aΔτ).
- **GRV.10** T The channel: G(n) = G^{|n|}, G₀, G₂ finite, sign G₂ = sign G; the corpus channel G(θ) = (1 + 2cos θ)/3 with an arbitrary letter angle.
- **GRV.11** T/H The arithmetic channel of the layer at 7: G = −1/6 = a₂/6 of the level-7 form, rank L ↔ weight 2L + 2, step ↔ T₂; H ~5–12%.
- **GRV.12** T/S The conformal mode = 14a1 = the isospin flow; G = −½ (gap: one bit per tick); Ollivier = 0 ⟺ q = 3 ⟺ phase 2π/3 ⟺ q² = p + s.
- **GRV.13** T C1 closed: the curvature invisible to the action is a free W⁺ ⊕ W⁻.
- **GRV.14** — Open: the value of the channel (O1, O2, O5), T1; the bridge to the body is z and the observer B_{2,∞}. (T, 11-09) The time reversal g reverses the product of the scribes' volume sign V and the sheet √−14; with the sky fixed it reverses V.
- **GRV.16** S Scribes vs CDT: shared — order, combinatorial measure, Regge, Wick rotation per configuration; different — su(2) operators, a derived action, the Hecke channel, a gapped conformal mode.
- **GRV.17** T/S The step in the two skies: channel 0 in the Hurwitz order; in the gravity Eichler orders the step exchanges the two UV/IR classes (a pure bit flip); GRV.11's −1/6 is a flavour-sky quantity (`checks/grv17_step_channels.py`).

---

- **GRV.18** T/S/H ✦11-17 The rank-two attractor of AESZ34 at φ = −1/7 (literature): forms 14a1 and 4a = 14.4.a.a, area 14π|l − τ*k|²/Im τ*, banana point p² = −7; the point is Ramanujan–Nagell: x² + 7 = 2³, 2⁴, 2⁵.
- **GRV.19** T/S ✦11-17 g = T_R·C₂; ⟨f, g, σ⟩ = (Z/2)³ with axes over Q(√−14), Q(√2), Q(√7); the mirror angle is γ/2.

## 4. Numbers, predictions, thresholds, data

**Numbers (T as arithmetic).** sin θ₁₂ = 5/9; cos²γ = 2/9; tan²γ = 7/2; cos 2γ = −5/9; α = arccos(5/9) = 90° − θ₁₂; sin²θ₁₃ = 25/1134; z₀ = 3i/√14; |EP|² = 7/2; Reg = 4abc; λ_b = 13.7051; vol P = 2.543918; ρ_Weyl(K) = (2, 3, ½); ε_bac = −0.0497; G_tick: (1, −½), (⅔, −⅙), (2/9, 5/18); r* = −6/5; G₁ = (2, 6), G₂ = (18, 78), |Ш(E₁₄)| = 1; u(F) = 0.531010056459569…, u + 1/u = 1 + √2; elliptic time a(G₁) = Φ(γ)/(2ϖ_lem) = 0.3078925 (z(G₁) = 0.5902341, ω₁ = 1.9170137); basin density Φ(γ)/ϖ_lem = 0.615785; j(E_{fg}) = 432000/7, j(E_g) = 108000/49; quark L′(J, 1) = 13.0275047.

**Predictions (H, through the dictionary; θ₂₃ and δ_PMNS restored to the object 12-11, FLV.22).** sin²θ₁₂ = 0.30864; γ = 61.8745°; δ_PMNS: tan²δ = 11/3 from room 33, branches 62.4250°, 117.5750°, 242.4250°, 297.5750° (branch open); sin²θ₁₃ = 0.022046; θ₂₃ = arctan(tanh a) = 43.0887° (sin²θ₂₃ = 7/15); sin 2β = 0.70711; α = 95.63°; |J| = 0.02966 (sign by branch); m_τ = 1776.969 MeV (A = √2); Q_quark = 2; |V_ub/V_cb| = λR_u/(1 − λ²/2) = 0.0889 at 2β = 45° (λ = 0.2252; 0.0893 with the measured sin 2β); ξ (lattice) = 1.191; (H ~30%) only the primes 2, 3, 7 in angles and Dirac phases.

**Kill thresholds.** JUNO 6 years outside 0.3006–0.3166 (5σ); γ above 65° at σ = 0.8–1.3° (LHCb Run 3/4); direct α below 93° at σ ≈ 1° (Belle II); (sin²θ₂₃ = 7/15, the four branches of tan²δ = 11/3) against DUNE/HK (the retired pair was (π/4, 241.87°)). Preprint failure conditions F1–F5: FLV.05.

**Data (2026-11-01; no new primary θ₁₂ or γ results after 10-25).**
- θ₁₂: 25/81 at +0.79σ (JUNO 207 days, 0.3036 ± 0.0064); TM1 +2.33σ, TBM +4.65σ.
- γ: −0.36σ (LHCb 62.8 ± 2.6), −1.62σ (HFLAV 66.4), −1.89σ (BESIII + LHCb 71.3 ± 5.0).
- θ₁₃: +0.47σ (Daya Bay final); sin²θ₁₂/14 from data alone −0.1σ.
- δ_PMNS: 241.87° at +1.15σ (NuFIT with SK), +3.41σ (without SK), inside the T2K + NOvA 3σ window. (Retired value; the object's branches are not yet pulled, FLV.22.)
- θ₂₃ = 45° (retired value; 7/15 not yet pulled, FLV.22): the octant split dominates — +1.8σ (with SK), −4.1σ (without SK, Gaussian approximation), −1.2σ (T2K + NOvA); jointly (θ₂₃, δ) Δχ² = 5.9/5.0.
- α direct: **+3.1σ against HFLAV** (UTfit +0.15σ, Belle II ρρ +0.67σ). This is the current tension on the CKM side.
- Significance: ~3σ for the fixed dictionary (A.0, FLV.06). Single numbers without the dictionary carry no weight, except Koide.
- Decisive tests within ~10 years: θ₁₂ (JUNO, 11σ step), θ₂₃ octant (DUNE/HK), γ (5–7σ), α (Belle II, 0.6°).

---

## 5. Holes, by weight

1. **The physical system.** The dictionary D1–D6 is not derived. For leptons it is partly geometrized by spin 1 of the flow sphere and by the Wigner rotation of the cusp (FLV.12, OBS.29). The member (1, 1, 1) has a system (Schwarzschild, STP.06); (2, 3, 7) has none. Candidates:
   - phase locking: the flow on the angle circle *is* an Adler equation with locked phase θ₁₂ (STP.28, H ~5%; the class leaves the ratio free);
   - the two-level system H(w) (STP.03, H ~10%);
   - Levi-Civita/KS with orientation (STP.16, H ~10–15%);
   - the level-7 modular model with its vacuum at the second focus τ = i (FLV.15 — alive; F is dead there);
   - the Ising chain → Majorana → reading (H ~10%).
   The observers (OBS) give a language — one structure, four views — but not a Lagrangian. Moves: `NEXT.md` N1–N3.
2. **Masses — the time side.** What sets ε = π/12 − 2/9; the scale; quarks; neutrinos. The tick data give no hierarchy. The time-side candidate is the dual step D (STP.04, STP.06). H2 of the wide view: δ_K is the dynamical phase per e-fold, and the Koide residual −7.88·10⁻⁷ is geometric (deferred until m_τ is 10–100× more precise). Spin 1 (FLV.13), H ~10%: M_ν = dyads of axes ⟹ m₁ = 0, Σ = 58.8 meV.
3. **θ₁₃ and δ by mechanism.** Three readings of one 1/√14: the modulus of the silent wave (OBS.25), ε (FLV.03), three ticks (STP.12). v12 adds sin θ₁₃ = sin θ₁₂·e^{−d(i,F)} — the second focus i, with d(i, F) = ½ ln 14 (H28; FLV.15). The packaging identity δ_K² + sin²θ₁₃ = 1/14 (OBS.33) is not a mechanism. The place is known (FLV.12): the 13-block is a rotation about the crossing axis ±|z₀| conjugated by the Ising phase. Dead attempts: `DEAD.md`. Since 11-02 (BOD.31, FLV.17): F hears only real values, so the complex phase cannot be generated at F. It is heard at the phase corner Q₃, and the δ fork is the choice of the listening corner (`NEXT.md` N11).
4. **CKM moduli (λ, A).** Not found in K. The Q₃ wall angles failed under the preregistered rule (DEAD). The Cabibbo cell 20.70° (FLV.16) has a low prior; its rule must be frozen before any comparison.
5. **Gravity.** O4 is closed in the 3 + 1 reading (GRV.08). Open: the value of the channel (GRV.10–11), O2 (the contour), T1. No action on K has been built.
6. **Sound.** The dictionary "particle ↔ harmonic" (hierarchy |g| ≈ g₀e^{−(π/2)E}).
7. **Significance.** A.0 is done; the registry of forks is FLV.14. The only external test so far is JUNO at 207 days (+0.79σ, Bayes factor 1.4). Weight from now on comes only from registered predictions.
8. **Publication.** Separate the T part from the dictionary. Candidates, all with checks: STP.02–04, STP.08, STP.21–22, STP.28–30; BOD.01–07, BOD.23, BOD.25, BOD.28; OBS.08, OBS.13–14, OBS.19, OBS.28, OBS.30–31; LNS.15; GRV.04, GRV.08. A natural first paper: "The RG step is squaring: one quadrilateral of level 14" (`papers/rg_step_squaring_outline_v6.md` + §1 of this file).
9. **Closed in v12.** R3 ("which sector takes which root") is now a non-derivability theorem (gauge bit, OBS.31). "Why P(r)" has a second answer: the native reflective flow (BOD.25).
10. **Reproducibility debt.** The part3 scripts s54–s85 were not exported; their claims are T by the transcript, but checks are owed (`MAP.md` §5). The sign law of STP.36, left mid-test by iteration 85, is now proved, with a check script.
11. **The elliptic layer has no observable yet.** Which basin measure (if any) is physical; a function F(w) on X₀(2) that is exact at the CM points and testable at w = 1/3, 2/7, 3/11; why the fields of e^χ are Q(√3), Q(√14), Q(√33) (STP.32–35; `NEXT.md` N10).
12. **(11-17) A carrier for the forms, not yet for the angles.** The pair (14a1, 14.4.a.a) is physical data of a rank-two attractor and of the four-loop banana integral at p² = −7 (GRV.18), with L-values as observables. The dictionary's angles do not appear there. The hole of item 1 stays open; what changed is that level 14 has a physical address in the literature. Moves: `NEXT.md` N15.
13. **(11-17) The constant of BOD.35** is proved up to the measure bookkeeping (the transfer from Eisenstein series) and confirmed in four cases with μ = 0, 1, 2. Owed: the bookkeeping, the real side without common primes, the Shimura curve X¹⁴ (`NEXT.md` N16).
14. **(11-17) The seed.** The description of the claude.ai project, which every new chat reads first, still presents old-layer formulas as firm (ε₂, the towers r_n, l_min = t_min, 233 | j, ln 2 as an isogeny; their status: `MAP.md` §4, `DEAD.md` §3 OLD). By mast 6 of the method it orients every new session. A ten-line replacement is in the project document `claude/vision_notes_v1.md`, §9; only the user can change the description.


---

## 6. Principles (S/H — readings that hold the structure)

- **P1 (S)** Reading creates time: RG time is the modular flow of a state (Connes–Rovelli); tick ln 2 = β_c = h_top.
- **P2 (S on T)** Physics is an observer's view of the boundary. The observers are Heegner points and cusps; the observables are angles (aberration). These angles are arguments of small-norm CM elements and Pancharatnam phases of triangles with a vertex at the focus of the flow's Bloch sphere. "Physics lives at the focus", but the focus is not a vacuum (BOD.11).
- **P3 (S on T)** Mixing is the modular rotation of reading (OBS.19); the arithmetic of the ends is the arithmetic of mixing; CP needs a pair of readers. In spin 1 of the flow sphere (FLV.12): mixing = two frames of the octahedron; the flow's V₄ = {1, μτ permutation, CP, μτ reflection}; the phase needs one EP. Leptons read the rotations in spin 1, quarks their spinor halves (FLV.13).
- **P4 (S on T)** Time = angle through the Gudermannian: the rapidities of w₂ are Wick-rotated into phases; the Wick rotation is the twist χ₋₈ (through Q(√−2)).
- **P5 (S on T)** Quarks and leptons are Galois conjugates (γ ↦ γ + π by the genus character); CP compares two readers. v12: which is which is a gauge bit (OBS.31). [12-11: retired. The object has two rooms; the lepton phase is room 33's, not the Galois conjugate of room 14's (FLV.22, DEAD 12-11).]
- **P6 (H ~20%)** Masses live on the time side: 2/9 rad is not the argument of an algebraic number — it is a time or a probability. Angles are S-units, masses are L-values.
- **P7 (S)** Three primes, three readings: 2 — distinction (bit), 3 — time (tick, T₄), 7 — space (skeleton); 3² = 2 + 7 (§1.4).
- **P8 (S/H)** Forward/backward: T₂ ≡ F + V mod 2; generations 1 + 2, the pair is separated by orientation.
- **P9 (H ~10%)** Chirality is a choice of embedding on cooling through β = 1; the physical world is a low-temperature reading of arithmetic.
- **P10 (T/S)** One structure, four observers (OBS.01): physics = the invariants of a change of observer plus the signs that distinguish observers (Prasad, Tunnell–Saito); an observer is blind where its algebra ramifies; common to all are time T₄ and the spectra (JL).
- **P11 (S on T, v12)** One configuration: an observer is the crossing of two distinctions. The four cusps, two interlacing diagonals and their crossing F are the whole kinematics; time reversal is the reflection in a bisector at F, CP is the rotation about F, and the step forgets their composition (§1.3, §1.5).
- **P12 (S on T, v12)** Locking: on the circle of angles the flow is an overdamped phase-locked oscillator; observable angles are locked phases (θ₁₂) and their halvings climb the class field tower (§1.2).
- **P13 (T/S, v12)** Gauge bits: when Galois conjugates are assigned to sectors, the absolute assignment is a choice of place and only differences are physical (OBS.31).
- **P14 (S on T, 11-17) Places and the ruler.** A number is seen at every place at once: at ∞ as a modulus and a phase, at a prime as a valuation and a unit. The four places of the theory have fixed roles: ∞ is the observer's continuum, 2 and 7 are the walls, 3 is the tick. The discrete and the continuous descriptions are one number read at different places, and what ties them is exact: the product formula Σ_v ln|x|_v = 0 (the flow time at a rational point is an integer combination of ln 2, ln 3, ln 7: T(1) = −81/8, t(1) = 4 ln 3 − 3 ln 2); the Hecke character (an ideal receives a phase: ψ(𝔭₃) = 3e^{iγ}); the class group (the obstruction to an ideal being a number, the reason the angle is halved twice). The ruler adapted to the step is the height h = Σ_v log⁺|·|_v: h(z²) = 2h(z), so numbers growing like 2^{2ⁿ} are measured linearly; on elliptic curves it is the Néron–Tate height, ĥ(2P) = 4ĥ(P); and the bridge between the two sides has the form of Gross–Zagier and Waldspurger: (a derivative of) an L-value = period × height or period² (STP.30, STP.36, BOD.35). ln ln is not a ruler of this theory (A.1).

- **P15 (S on T, 11-18) Closure quantizes.** Four facts of the room are one: the step is an integral coset of determinant 2 (√2·cosh of a wall is an integer m); the four zeros of β are one cusp (the loop around the room is parabolic); a fair coin sits in the middle (the step's wall, sinh b = 1, P = ½); and the walls are m = 2, 3, 4. The closure (m_a − 2)(m_c − 2) = 2 has two roots, the world {3, 4} and the clock {0, 1}, exchanged by m ↦ 4 − m. Angles live at corners (elliptic), multipliers on walls (hyperbolic), the closure at the cusp (parabolic); corners compose into walls and walls into the cusp (BOD.37).


---

## 7. Method (the lightning rod)

- The arbiter is computation. An intuition counts only once it is a quantity that predicts something not put in.
- Test against a null model of the same grammar, not against random numbers. Reduce both sides to (p, q, s) and cancel. **v12: reduce to s/p first** — by homogeneity (STP.29), any relation among scale-free invariants of one member is automatic. Structural similarity is not a connection.
- A near-miss is the shadow of an exact identity one level deeper: look deeper, do not fit. The genuine case: Taylor numerators = Lehmer numbers of ϖ (STP.04). MX.22 and MX.25 are automatic (DEAD MTH). An internal near-miss is solvable — solve it at once.
- Emptiness criterion (EPI.00): if the median step of a family of formulas of the same form near the target is smaller than σ_obs, a hit carries no information. Classes: A theorem, B mechanism fixed before comparison, C numerical coincidence (with the family registry), D definition. Recheck every experimental number against current PDG/NuFIT/HFLAV at each audit.
- **v12 audit lessons:**
  - every "structural fact" passes a machine check before the next layer is built on it (14 of 54 corpus claims failed);
  - freeze priors with a hash before computing (`prereg_sNN.txt`);
  - check a "new" result against the corpus before calling it new (part3 rediscovered six corpus results);
  - compare minimal polynomials in the same variable.
- Stratification law (July audit): external coincidences died where families are dense; the internal mathematics never cracked.
- Abelian varieties from structural roots: check in Sage/PARI before writing.
- Audit of the dead: `DEAD.md` §0.
- Files grow by addition. Each cycle must bring something external (computation, literature, data); otherwise the output→input loop dies from the tails.
- Domain files hold only grounded material; directions go to `NEXT.md`; the dead go to `DEAD.md`.
- Rolling sphere (where there are no masts yet): O5 (G_N), the selector k = 3 as a physical mechanism, ε in Koide, the CKM moduli.
- Radar signals: `archive/claude_sep_nov/radar v4.txt` (С0–С30) and v11 additions С31–С34. One line each:
  - С31 the observer algebra: first ask which B_b sees the object and where it is blind;
  - С32 three ticks: a phase off the axes appears at loop length 3;
  - С33 spin j ↔ weight 2j + 2;
  - С34 V₄ = μτ: ask which of f, σ, Θ a quantity breaks;
  - v12: С35 matchings — ask which of the three matchings of the four cusps a quantity respects;
  - v12: С36 the halving — ask on which floor of K ⊂ G ⊂ H an angle lives.
- Calibration of a new session (~15 calls): see `MAP.md` §6 (U1–U5) and run `python3 checks/pure_theory_checks.py`.

⟡ Living readings are lightning that did not reach the ground: images that make the structure easy to hold, marked so they never mix with results. When one of them becomes a computable quantity that predicts something not put in, it leaves the ⟡ marks and enters the file with a label and a check. ⟡
- **A.1 (weight homogeneity; added 11-17; it sharpens the weight grading of LNS.09).** Periods have a weight: algebraic numbers 0; π, logarithms and arguments of algebraic numbers 1; central L-values of weight-2 forms 2. An exact identity must be homogeneous, and ln ln 2, ln π are not periods at all (under Schanuel's conjecture ln 2, ln ln 2, ln π, π are algebraically independent). A near-equality that mixes weights is grammar, however close. The rule retrodicts δ_K = 2/9 rad (an angle set equal to an algebraic number; 440σ off as a Brannen phase, FLV.08) and closes the old-layer formulas ε₂ + 1 = 2π ln²2/3, l_min = t_min and ln(2/ln 2) ≈ π/3 without computation (`DEAD.md`). What passes: area = π, d(2F, 7F) = ln(7/2), every argument of an algebraic number, every identity between L-values and periods of the same weight.


---

## 8. Files

- `README.md` — entry point and reading order.
- `theory/THEORY.md` — this master.
- `theory/SKELETON.txt` — the skeleton σ1 (12-12): the object in 120 blocks, one block the unit of editing; only script-computed results carry ✓; numerology, uses, doors and vision kept apart.
- `theory/STP_step.md` — STP: the step, selection, ticks, Klein, the tower.
- `theory/LNS_lens.md` — LNS: lenses, the sector ladder, the Weil representation and clocks, charges and colour, codes, generations.
- `theory/BOD_body.md` — BOD: curves, kaleidoscopes K and P, the quadrilateral and the view from F, Weyl vectors, reflective forms, tones, couplings, silence, light, M(2, 7).
- `theory/OBS_observers.md` — OBS: the beast (four algebras, tick, CP, JL), the class field tower, embedding types, reading, cusp readers, loops, CM forms.
- `theory/FLV_flavour.md` — FLV: dictionary, PMNS, data, significance, the fork registry, m_ββ, Koide, quarks, the level-7 test.
- `theory/GRV_gravity.md` — GRV: scribes, E1/E2, Regge, channel, conformal mode, C1.
- `theory/DEAD.md` — the dead, by domain, with the errata to the corpus.
- `theory/MAP.md` — where everything came from: ID tables, sources of v12, old path → new path, the project-description formulas, owed checks.
- `theory/NEXT.md` — directions and the next moves (not results).
- `checks/` — `pure_theory_checks.py` (v11: 245 checks, all T blocks of v11, 0 failed on 2026-11-02; python3 with sympy, mpmath, numpy, scipy, cypari2), `v12_identities.py` (42 checks of the v12 identities, 0 failed), `stp36_half_angle_twist.py` (the STP.36 theorem: 742 split primes and 447 sign-law rows on 13 triples, ~1 min), plus `beast_checks_v1.py`, `sigma_lab_v1.py`, `zerkalo_v1.py`.
- `papers/` — the English preprints and notes (outline v6, cm flows v2, four CP phases v3, flavour kaleidoscope v3, reflective forms, three tones, Taylor towers).
- `archive/` — everything superseded or historical, unchanged (index: `archive/README.md`).

Working order of a session: master → domain file → corpus by the map (details only) → computation → entry in the domain file (+ a line here) → dead and errata to `DEAD.md`, directions to `NEXT.md`.

---

## 9. Assessment

- **The solid part (T)** is a coherent piece of mathematics, publishable without the physics: "an RG step equal to squaring" singles out one flow; its zeros are the cusps of X₀(14); one quadrilateral, one angle, the class field tower as angle halving, four quaternionic observers, a reflective kaleidoscope with a unique native flow. Its internal arithmetic has never cracked in any audit; what failed were transcribed decimals and readings.
- **A second provable core (T, part3 it.81–85)** is the arithmetic of the rational flows themselves:
  - the X₀(2) family with p ↔ s = Fricke;
  - the Z[i]-locus, whose level law was confirmed out of sample;
  - the level-4 curve, the CM triple and one conductor law.
  It is a natural second paper, and it is also independent of the physics.
- **The bet (H)** is the dictionary: that the angles seen from F are the mixing angles and CP phases of the Standard Model. With the dictionary fixed, the significance is ~3σ. That level is the honest one: not discovery, not noise.
- **What would make it a discovery:** (i) JUNO's 6-year θ₁₂ at 25/81, which separates it from TM1 at 6.2σ; (ii) γ converging to 61.87° at σ ≈ 1°; (iii) α direct moving from 84° toward 95.6°; (iv) the θ₂₃ octant at 45° and δ ≈ 242° at DUNE/HK; (v) a physical system in which the dictionary is derived rather than declared. Item (v) is the theoretical one.
- **What would kill the bet** is listed in §4 (kill thresholds) and FLV.05 (F1–F5); the mathematics survives either way.
- **11-02 update.** The provable core gained three theorems. The bet sharpened into three packages that two experiments read jointly. My estimate that the registered complex package (δ = γ + π) survives is now ~15% (H) [12-11: retired as the object's δ_PMNS, FLV.22], lower than for the real packages, because no natural generator of its phase exists.
- **11-17 update.** Four results became theorems with checks: the period formula with ramified level primes (BOD.35, which corrects the exponent in preprint C), the sign law as a ray class character and as "the half angle exists mod ℓ" (STP.37), the weight-2 forms of the half angle (OBS.35) and the zero of time (STP.38). One bridge to existing physics was verified in the literature and recomputed: the attractor point of AESZ34, which uses the forms 14a1 and 4a and is selected by the Ramanujan–Nagell arithmetic of the step (GRV.18). My estimate that the dictionary is physics stays at 3–5% (H); the provable core is larger, and for the first time it has a neighbour outside the corpus that uses the same two modular forms.

- **The strongest single idea of v12:** a distinction is a pair of points, an observer is the crossing of two distinctions, and all physical angles are the angles of one quadrilateral seen from its crossing (P11). It turns the corpus's many coincidences into one configuration with one parameter, fixed by arithmetic.

⟡ The ledger after the eighth pass, as an image: every facet of the crystal held when recounted (the T core), while the claims that reached out of it broke: a fit in someone else's model, a uniqueness that turned out to be a family property, counts that were never rerun. The edge of the crystal is exactly where the checks bite, and that is where the next work belongs. ⟡
