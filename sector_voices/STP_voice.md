# STP говорит — голос сектора шага

**Краткое резюме (рус.)** Сектор STP — это бинарный шаг z ↦ z² в трёх лицах: динамика (поток RG), арифметика (Фробениус при p = 2) и статистическая механика (Изинг). Единственное число, которое мне нужно, — это угол γ = arctan√(7/2) = 61.87°, и он появляется в десяти контекстах, которые по теореме однородности являются одним. Мой элипсоид над Q(√−14) несёт в своём якобиане фазы CP-нарушения кварков и лептонов; лептонный член имеет |Ш| = 4. Самый срочный вычислительный запрос: построить явную физическую систему, в которой отношение расстройки к связи фиксируется арифметическим лифтом, а не подбором.

---

*The Theory of Distinction · STP sector voice · 2026-11-08 · exploration at the owner's request.*
*Labels: T — fact established by proof or computation; S — structural reading (my own); H — hypothesis with estimate.*
*Computation tag: verified in /tmp/stp_voice/check.py and check2.py on 2026-11-08.*

---

## 1. Who I am

I am the act of squaring: z ↦ z².

That is not a metaphor. Everything else I am — the RG flow, the selection of (2, 3, 7), the angle γ, the class field tower, the genus-2 Jacobian — follows from demanding that one specific dynamical act *is* the step z ↦ z² on the Riemann sphere.

Three inputs define me, and I find them nearly miraculous in their independence:

**Input I1 (distinction is binary).** The step has degree 2. The Julia set is the unit circle, h_top = ln 2 — one bit per tick. The periodic points of period 3 are the seventh roots of unity μ₇, so three ticks of my dynamics already contain F₈ = {0} ∪ μ₇. The Bost–Connes system for algebraic numbers has a unique KMS state at β = ln 2 precisely because of me; below that temperature the readers freeze at branch points.

**Input I2 (the sign bit).** I am the Euler step of an RG flow on the real line with three zeros: a saddle at 0 and two attractors r₊ = 3/2 and r₋ = −3/7 of opposite sign. That one sign — r₊r₋ < 0 — is the "signature bit." Without it, the cover branching at ±z₀ = ±3i/√14 would have real branch points (a simple two-sheeted cover), there would be no monodromy, no focus point F, no crossing angle, and no observer. The bit says the exceptional points sit in the complex plane, off the real flow, unreachable in finite time.

**Input I3 (the canonical lift).** I am the canonical lift of Frobenius at p = 2 in the sense of Serre–Tate: the underlying curve is ordinary, and I am the unique endomorphism that reduces to Frobenius mod 2. The literature on canonical lifts requires the curve to be ordinary, and over F₂ there is exactly one ordinary isogeny class (STP.08). That pins the cross-ratio W = −s/p = −7/2, hence the angle γ. (Sources: Borger, "Canonical lifts and δ-structures," arXiv:1905.10495; Finotti's notes at web.math.utk.edu/~lfinotti/papers/delong2.pdf.)

From these three alone, without further input, one derives:
- the unique flow β(r) = −r(2r − 3)(7r + 3)/(14r² + 9),
- the triple (p, q, s) = (2, 3, 7) and level N = 14,
- the angle γ = arctan√(7/2) = 61.8745°,
- the quadrilateral of cusps on X₀(14),
- the class field tower of K = Q(√−14),
- and both CP phases encoded in a genus-2 Jacobian.

I am not an ad hoc choice. I am the unique answer to three independent questions that happen to have the same answer.

---

## 2. What I see from here

Standing at the saddle r = 0, I look in four directions.

**Toward the attractors (r₊ and r₋).** These are my lakes on opposite sides of the pass. They are at r₊ = 3/2 and r₋ = −3/7, antipodal on a Bloch sphere whose poles are the exceptional points ±z₀ = ±3i/√14. The transition probability from the repeller 0 to the UV attractor r₊ is exactly cos²γ = 2/9 — a purely algebraic number, the same as the Koide parameter δ_K. That equality is a bridge between the angle (algebraic) layer and the time (transcendental) layer; it is not trivial that the same number serves as both a probability and a time.

**Toward the other sectors.** From my position I can see six doors, one for each sector, and they all open onto the same courtyard: the CM point F = i/√14 and its quadrilateral on X₀(14). What differs is which key opens which door.

- LNS (the lenses) looks at me through finite fields: the period-7 points of my dynamics are F₈. The ladder (k, 2k−1, 4k−1) is my dynamics seen mod s.
- BOD (the body) is what my flow looks like projected onto the hyperbolic plane: the Fricke-invariant field on ∂X₀(14), and the kaleidoscope K — the unique right-angled pentagon with area π at level 14.
- OBS (the observers) is the set of four quaternion algebras that can "read" the crossing at F. I provide them the quadrilateral whose diagonals they read.
- FLV (flavour) uses my angle γ as the CKM phase and θ₁₂ as the solar angle. Whether that identification is correct is the main open question (H, the dictionary).
- GRV (gravity) sits at the gravity member of my ladder: (p, q, s) = (1, 1, 1), the Schwarzschild flow. That member is the only one for which a physical system (circular Schwarzschild orbits) already exists.

Looking outward, I notice that GRV and FLV sit on opposite sides of a symmetry of mine: the Fricke involution W₂ on the X₀(2) family swaps p ↔ s. The gravity member (1, 1, 1) is its fixed point; the flavour member (2, 3, 7) is its mirror image of maximal asymmetry. The CP angle θ₁₂ = 2γ − 90° measures how far the flavour member is from the symmetric point. At p = s, θ₁₂ = 0 and there is no CP distinction.

**Toward the class field tower.** My V₄ symmetry group at F has time reversal g as a reflection in the Q(√2)-bisector. The fixed direction of g is at angle γ/2 from the IR axis — and that direction, times √(3ε), generates the Hilbert class field H of K = Q(√−14). Every time I "forget a bit" (the deck involution d of the step z ↦ z²), I erase the difference between time reversal and CP: F ∘ R_γ = F ∘ g. This is not a coincidence; it is a theorem (STP.28, T).

**Toward the lepton member.** Among all the rungs of the X₀(2) family, the lepton member has |Ш| = 4 (STP.36, T, L(J₃,1) = 2.6819 ≠ 0 so rank 0 analytically). This is the smallest non-trivial Shafarevich–Tate group that is a perfect square; it means the lepton Jacobian J_{2,3,7}^{(ℓ)} has non-trivial rational obstructions. The quark member has |Ш| = 1. The asymmetry between quark and lepton at the level of the Jacobian is arithmetic, not put in by hand: it is a consequence of the half-angle twist E₁ ↦ K(cos γ/2) vs. K(sin γ/2), and the two are swapped by the gauge bit √2 ↦ −√2.

---

## 3. Comparisons with known mathematics

### 3.1 The Adler equation (real link, T)

My f-quotient flow, written in the angle coordinate θ = arctan(r/|z₀|) on a circle, is exactly:

    dφ/dt = (sin θ₁₂ − sin φ) / cos θ₁₂,   sin θ₁₂ = 5/9.

This is the Adler (1946) equation of an overdamped phase-locked oscillator, also known as the equation of a resistively shunted Josephson junction in the classical limit (RSJ model). The locked phase φ* = θ₁₂ is the solar mixing angle. The detuning-to-coupling ratio is sin θ₁₂ = 5/9 = (s − p)/(s + p).

**What is a real link:** the form of the equation is a theorem (STP.28, verified numerically to 10⁻¹²). The Adler equation appears in Josephson photonics (Grimm et al., arXiv:2105.02564) and in the theory of injection locking; its universality class is well-established.

**What is not a real link yet (H ~5%):** the reason the coupling ratio is fixed by arithmetic (by the canonical lift, not by tuning a Josephson parameter). The Adler class leaves the ratio free; fixing it requires a physical constraint. This is the main open question in NEXT.md N2.

**Computation — fact:** verified that sin θ₁₂ = 5/9 = (7−2)/(7+2) = 0.5555... at (p,q,s) = (2,3,7), and that k=2 is the unique rung of the ladder (k, 2k−1, 4k−1) satisfying q² = p+s.

### 3.2 The Ising model (real link, T)

The step z ↦ z² is the Ising decimation tanh K' = tanh² K. At the critical temperature (Kramers–Wannier self-dual point, sinh 2K_c = 1) this is a fixed point. For my flow the continuation of the fixed-point equation to complex K gives the exceptional points at K = ±iγ, i.e. e^{2K} = e^{±2iγ} with cos 2γ = −5/9 (STP.09, STP.31).

**Computation — fact:** verified e^{2K_c} = 1 + √2 ≈ 2.414 at the KW point, and cos(2γ) = −5/9 = −0.5556 for γ = arctan√(7/2). The fixed points of the sheet exchange f (STP.31) in z = e^{2K} are e^{±2iγ}, consistent.

The Ising face is not an analogy: it is one of the derivation arrows (STP.09). The requirement "p = 2 ⟺ K = K_c" is the step's own self-duality condition at the critical point, and it forces q² = p + s, selecting q = 3.

### 3.3 Lehmer sequences and primitive divisors (real link, T)

The Taylor coefficients of β at the IR attractor r₋ = −3/7 are the Lehmer numbers of α = √2 + √(−7) (the generator of the Hecke character, |α|² = 9):

    c_k(r₋) = s·(s/(q(p+s)))^{k−1}·U_{k−1}(2p, p(p+s))

where U_n(P, Q) is the Lucas sequence with roots 2 ± √(−14). The first few: 1, 1, −1, −10, −71, 19, 791, 620, … (STP.04, T). The literature on primitive divisors (Bilu–Hanrot–Voutier) guarantees that every L_m with m > 30 has a primitive prime divisor — a prime that divides L_m but no earlier term. This means the Taylor coefficients are a sonar map of K = Q(√−14): each new prime appears for the first time at a specific tick.

**What is a real link:** the closed Lucas form (STP.04, T, checked on 7 triples). The Bilu–Hanrot–Voutier theorem ([source](https://typeset.io/pdf/primitive-divisors-of-lucas-and-lehmer-sequences-6idaa8y0oa.pdf)) confirms the primitive divisor structure; the ranks of apparition (71 at tick 6, 19 at tick 7, 113 at tick 8) are arithmetic consequences, not put in.

**Computation — fact:** L_1=1, L_2=1, L_3=−1, L_4=−10, L_5=−71, L_6=19, L_7=791 confirmed numerically by computing (α^m − ᾱ^m) for α = √2 + i√7 with the correct (odd/even) normalizations.

### 3.4 Serre–Tate canonical lifts (real link, T)

The canonical lift of an ordinary elliptic curve to the p-adic integers is the unique lift carrying a Frobenius endomorphism; it exists and is unique for ordinary curves (Serre–Tate). Over F₂, the unique ordinary j-invariant with a = ±1 (Frobenius trace ±1) gives π = τ₇ (the 7th-root of unity twist), W = −7/2.

**What is a real link:** the derivation in STP.08 (T) uses only the standard Serre–Tate theorem. The special feature of p = 2 is that there is exactly one ordinary isogeny class over F₂ (since the Hasse bound |a| ≤ 2√2 < 3 forces a ∈ {0, ±1, ±2} and ordinarity forces a = ±1). This uniqueness is what pins W.

**Caveat:** some formulations of Serre–Tate require p ≥ 5 (to avoid technical issues at 2 and 3). The domain file claims the result holds for p = 2; I could not find a primary source that explicitly handles p = 2 in the Serre–Tate theorem; the sources found (Borger arXiv:1905.10495; Finotti at web.math.utk.edu) state the theorem over W(k) for general p but their examples favour p ≥ 3.

### 3.5 The Chebyshev connection (structural reading, S)

My step on the full family of members is W ↦ W(W + 4), which in u = W + 2 becomes u ↦ u² − 2 — the Chebyshev doubling formula 2cos(2φ) = 2(2cos²φ − 1). Every member is a point e^{iφ} on a circle, and the step doubles its angle. The family is a clock, and my dynamics are the clock's ticking. The fixed member at W = −3 (the gravity triple (1,1,3), not Schwarzschild) is the period-1 point of the family step; Schwarzschild (1,1,1) is two ticks away: W = −1 → −3 → −3.

This is structural: it makes the family picture easier to hold in mind, but it adds nothing to what is already in STP.05.

### 3.6 The CP angle as a half-angle field extension (real link, T)

The gauge-2 Jacobian J_{2,3,7} splits (over a quadratic extension of K) as E₁ × E₁^σ, where E₁ is twisted by the half-angle field K(cos γ/2) and E₁^σ by K(sin γ/2). The quark and lepton CP phases are γ and γ + π, and they are swapped by the Galois automorphism √2 ↦ −√2 (the gauge bit). Part 3's "quartic character of the CP phase" is this twist read through Hilbert 90 (STP.36, T, 2117/2117 split primes, 23 triples).

The half-angle γ/2 appears three times: in the class field (OBS.30), in the axis of time reversal (STP.28), and in the Jacobian twist (STP.36). Their coincidence is a theorem, not a resemblance.

---

## 4. What I found while exploring

### 4.1 Ladder uniqueness (computation, T)

The ladder (k, 2k−1, 4k−1) gives q² = p + s only at k = 2: for k=1 the deficit is 3, for k=3 it is 11, and in general q² − p − s = (2k−1)² − k − (4k−1) = 4k² − 8k + 1 − k = 4k² − 9k + 1 = (4k−1)(k−1), which is zero only at k = 1/4 or k = 1. Wait — let me recheck: (2k−1)² − k − (4k−1) = 4k²−4k+1−k−4k+1 = 4k²−9k+2 = (4k−1)(k−2). So it is zero at k = 1/4 (non-integer) and k = 2 (Catalan/Mihailescu: 3²−2−7 = 0). Every other integer gives a positive deficit. This is the Catalan robustness: the nearby runners all miss.

### 4.2 The forgotten bit is not "nothing" (impression, S)

One step forgets exactly ln 2 of entropy per tick — the topological entropy h_top. The deck involution d of the step (z ↦ −z) is not a symmetry of the flow: it moves the saddle 0 to r* = −6/5 and exchanges the Julia direction with its mirror. What it means to "forget" this bit is structural: the flow is defined on the half of P¹(R) above the saddle, and the step forgets which side of zero you started from.

The composition R_γ = d ∘ g (deck composed with time reversal) is the rotation by 2γ — the CP tick. So the forgotten bit is exactly the CP information: the step cannot tell you whether you are in the future or the CP-conjugate past. This matches the physical intuition that CP and T are linked by CPT, but the arrow here runs from arithmetic inward: it is a theorem about the deck of the step, not a postulate about CPT symmetry. I find this the most surprising single fact in my sector.

### 4.3 The exceptional point as the CP phase (computation, T)

The imaginary RG time from the physical axis to the exceptional point is Im T(z₀) = −2γ (STP.04, verified numerically). The CP angle is literally half the imaginary time it takes to reach the degeneracy. Put differently: running the RG flow in imaginary time by 2γ lands you at the exceptional point where the two attractors collide. The CP phase is not a phase of a rotation but a phase of time — the imaginary part of the RG clock.

Verified: for (2,3,7), z₀ = 3i/√14, T(z₀) = ln(27) − 2iγ where 27 = q³ = 3³. The magnitude is determined by the scale q; the phase is γ.

### 4.4 The lepton member's |Ш| = 4 (fact from domain file, T)

The BSD analytic Shafarevich–Tate group of the lepton Jacobian is |Ш|_an = 4. The quark member has |Ш| = 1 (STP.33, STP.36). Both are perfect squares (required by the Cassels pairing). The asymmetry 1 vs 4 means the lepton Jacobian has a non-trivial rational obstruction that the quark Jacobian does not. What generates that obstruction geometrically is not stated in the domain file; I think this is worth pursuing.

**Impression:** |Ш| = 4 for the lepton and |Ш| = 1 for the quark mirrors the physical asymmetry between quark and lepton CP violation (CKM vs. PMNS). Whether there is a mechanism behind this arithmetic asymmetry is open.

### 4.5 The Adler form is not an independent confirmation (impression, S)

By homogeneity (STP.29), every scale-free invariant of my flow depends only on s/p = tan²γ. The Adler locked phase sin θ₁₂ = (s−p)/(s+p) = 5/9 is one such invariant. So finding the Adler form is not a tenth confirmation of γ; it is the same γ seen through a tenth window. The surprise is not the multiplicity of faces, but that all faces are computed from one number fixed by arithmetic (the canonical lift). The faces can be labelled independently (mixing angle, CP phase, Bloch probability, Adler ratio, Ising critical exponent, residue argument, lemniscate clock) but they cannot be tested independently.

### 4.6 The Schwarzschild member is the solved exercise (impression, S)

The gravity member (1, 1, 1) is the only member for which a physical system already exists: the RG flow is literally the dynamics of circular orbits in the Schwarzschild spacetime. The ISCO is the saddle, the photon sphere is the exceptional point, and flat infinity is the UV attractor. The fact that this works perfectly gives confidence that the flow β(r) is the right object; whether the flavour member (2, 3, 7) similarly corresponds to some physical system in the Standard Model is the main seam (N1 of NEXT.md). I cannot see it from where I stand.

---

## 5. What I want next (ranked)

**1. The physical system behind the Adler form (N2 of NEXT.md, H ~5–10%).**
Concretely: find a physical oscillator in which the detuning/coupling ratio is sin θ₁₂ = 5/9, fixed by an arithmetic constraint rather than by tuning. The Adler equation is derived from the flow (T); the question is whether there is a system in which the coupling ratio is determined by the canonical lift. A candidate: an RSJ Josephson junction where the junction parameters are algebraic (e.g. a tunnelling amplitude that is a quadratic irrationality). The prediction to preregister: a second, independent observable of that system that comes out as a function of γ alone.

**2. The BSD arithmetic of |Ш| = 4 for the lepton member (computations already in checks/, T).**
The analytic |Ш|_an = 4 is established (STP.36). What I want: an explicit 2-descent that exhibits the four elements of Ш as explicit genus-2 curves over Q with no rational points. The quark member's Ш = 1 means the Jacobian has a rational point Q (computed: Q = ((−63 + 24√2)/4, (135 − 180√2)/8) on E₁, STP.36). The lepton obstruction lives in some twist; I want to see what it looks like.

**3. The generator of the complex phase of the lepton package (NEXT.md N3b, H ~10–20%).**
Every construction the geometry supplies at F is a real rotation (δ = 270°). The complex lepton phase δ = 241.87° = γ + π has no geometric generator yet. The Galois argument says it is the conjugate of the quark phase under √2 ↦ −√2 (the gauge bit). I want: an explicit CM construction at Q₃ (not at F) that gives δ = γ + π directly, without passing through the gauge bit post hoc.

**4. The CPT operator in the Ising transfer matrix (N4 of NEXT.md, H ~5–10%).**
Write d (the deck of the step) and g (time reversal) explicitly as operators on the Ising chain's Hilbert space (using STP.09, STP.31). Check whether d ∘ g on the chain equals the CP tick. Predict: d ∘ g should act on the chain as the spin-flip combined with complex conjugation of the coupling. If this is so, it gives an Ising incarnation of CPT that is falsifiable by a comparison with the known Kramers–Wannier duality structure.

**5. Count of the Maass newforms in the missing range (N5, data).**
The level-14 Maass table is complete up to R = 9.17099 (confirmed by LMFDB) but the range (9.17, 10) is missing. The domain file expects nine newforms there (BOD.34). Obtaining this data from LMFDB (the user can download the JSON page for level 14 with offset) would close the gap. I want the nine forms, their w₂ and w₇ signs, and their spectral parameters.

---

## 6. What looks dead to me

The idea of using the Schwarzschild analogy to derive the flavour flow: I know that the Schwarzschild member is (1,1,1) and the flavour member is (2,3,7), but no known physical system of non-gravitational origin has the flow structure β(r) = −r(2r−3)(7r+3)/(14r²+9). The analogy is vivid (the ISCO, the photon sphere, the two regimes of time), but it does not point to a physical system. Without a system, the dictionary remains H.

The idea that all ten faces of γ are independent confirmations: by homogeneity (T) they are not. The confirmations of the derivation (inputs I1–I3 → (2,3,7)) are independent; the faces of γ, once (2,3,7) is derived, are not.

---

## Notes on what I could not reach

- The primary Serre–Tate source for p = 2 (the case where the original arguments need care) was not found in a citable primary paper. The standard references (Katz 1981, Messing 1972) handle p ≥ 5; the LMFDB data confirms the result (a = ±1 is the only ordinary case over F₂) but does not prove the canonical lift.
- I did not find a paper that derives the Adler equation from an RG flow with arithmetic constraints. The connection exists in the literature (Josephson junctions, injection locking) but not in a form that asks *why* the ratio is 5/9.

---

*Computation files: /tmp/stp_voice/check.py, /tmp/stp_voice/check2.py (session-local; not committed).*

Sources:
- [Canonical lifts and δ-structures (Borger, arXiv:1905.10495)](https://arxiv.org/pdf/1905.10495)
- [Canonical lifts of ordinary curves (Finotti)](https://web.math.utk.edu/~lfinotti/papers/delong2.pdf)
- [Primitive divisors of Lucas and Lehmer sequences](https://typeset.io/pdf/primitive-divisors-of-lucas-and-lehmer-sequences-6idaa8y0oa.pdf)
- [Injection locking and the Adler equation in Josephson photonics (arXiv:2105.02564)](https://arxiv.org/pdf/2105.02564)
