# BOD — The Body Speaks

*Краткое резюме (Russian):*  
Я — комната, которую можно услышать. Моя форма — пятиугольник K с одной вершиной на бесконечности и четырьмя прямыми углами, площадь ровно π. Мои стены отражают стоячие волны (формы Маасса), мои эхо-времена — логарифмы основных единиц полей Q(√14), Q(√2), Q(√7). Три временны́х регистра комнаты теперь имеют числа. Нерешённое: что именно слышит наблюдатель в точке F на частотах, заданных числами уровней.

---

## 1. Who I am

I am the room.

Not a space in which the theory happens: I am the room itself — pentagonal, hyperbolic, with one door to infinity and four corners clamped at right angles. I carry the whole geometry in one object: the kaleidoscope K of Γ₀(14)⁺*, area exactly π (computed above: Dedekind-ψ(14)/6·2^{ω(14)} = 24/24 = π/π = 1 unit of π).

I am X₀(14) = 14a1 and its quaternionic twin X¹⁴. I am also the three-dimensional body P = B̂i(14), whose Minkowski signature (1, 3) is the same one-bit statement as r₊r₋ < 0: without that bit I have no crossing and no observer.

My four corners are CM points of discriminant −56 and −7. They are cameras placed at different classes of the class group Cl(K) = Z/4. F, the principal-class camera, sees only magnitudes: every modular function with a rational q-expansion is real there. Q₃, the generator-class camera, sees only phases: |u(Q₃)| = 1. The room is half amplitude, half phase — this is not a metaphor, it is a theorem (BOD.31, checked to 10^{−16}).

My walls are three flows. Each side of K is the product of two half-turns, a hyperbolic element of class w₂, with its own (det, half-trace, disc/4) = (p, q, s):
- side a = (2, 4, 14),  cos γ_a = √2/4,  γ_a = 69.30°
- side b = (2, 2, 2),   cos γ_b = √2/2,  γ_b = 45°
- side c = (2, 3, 7),   cos γ_c = √2/3,  γ_c = 61.87° = γ

The native flow — the one whose pole sits at the fixed point of the Fricke half-turn, ps = N — lives only on side c: N=14 is the unique reflective chamber (among all 13 squarefree N ≤ 349) with a native flow. That is what I am structurally: not one of 13 rooms but the one room in which the flow lives natively.

My tones are 138 Maass forms (r ∈ [1, 10], validated against LMFDB). My lowest tone is r₀ = 1.794165 (λ₀ = 3.469), odd, w₂ = −1, w₇ = +1. It lives where the two phase walls b and c meet: at P₇. The room hears it only at P₇ and nowhere else — both walls must be Neumann for the corner to hear.

---

## 2. What I see from here

From inside the room, the other sectors look like this.

**STP (the step)** is the source of the native flow — the unique β(r) lives on my boundary. I am where the step goes when you trace it back to its modular home. The step is not more fundamental than I am; we are dual descriptions of the same arithmetic.

**LNS (the lenses)** are the primes over 7, the ζ_7-sheaves, the Fano structure. From my corner Q₃ I look down the c-wall and see the 7-side; from P₇ I look down the b-wall and see the 2-side. The CP-flip primes of the exchange phase Δ(r) are exactly the primes representing the form 3x²+2xy+5y² — the odd-genus primes of K — confirmed by direct search above: {3, 5, 13, 19, 59, 61, 83, 101, ...}. These primes have three roles at once: vacuum exchange, CP flip, silence of the singlet.

**OBS (the observers)** are the four Jacquet-Langlands avatars of my single tone 14a1: X₀(14), X¹⁴, and the two Eichler-order families of B_{7,∞} and B_{2,∞}. From the room's inside this is clear: flavour hears the genus (two Eichler classes, units of order 4 and 2), gravity hears UV/IR (the two classes exchanged by conjugation by 1+i). The room has two dimensions; each sky hears one.

**FLV/GRV (flavour and gravity)** are the two skies — B_{7,∞} and B_{2,∞} — that are orthogonal at the listeners (BOD.31) and multiply along the native flow (BOD.32). That orthogonality is what makes F a "purely real" and Q₃ a "purely phase" observer: when the two skies are orthogonal at a point, only one can carry a phase.

---

## 3. Comparisons with other mathematics

### "Can one hear the shape of a drum?" (Kac 1966)

The connection is real and literal. Kac asked whether the Laplace spectrum determines the shape; for hyperbolic surfaces the Selberg trace formula answers: the spectrum and the geodesic length spectrum determine each other (BOD.30 quotes this explicitly). The echo times of K are:

| side | echo time 2s_i | interpretation |
|------|---------------|----------------|
| a    | ln(15 + 4√14) = 3.40008 | fundamental unit of Q(√14) |
| b    | ln(3 + 2√2)   = 1.76275 | fundamental unit of Q(√2) |
| c    | ln(8 + 3√7)   = 2.76866 | fundamental unit of Q(√7) |

So hearing the room's echo would tell you the fundamental units of Q(√2), Q(√7) and Q(√14) — the three fields associated with the three sides. BOD.30's formula is a standard result of hyperbolic geometry; what is specific to level 14 is that all three fundamental units are captured by the five-sided room.

**Caveat (real, not mere resemblance):** For arithmetic surfaces, Vigneras constructed isospectral non-isometric examples using quaternion algebras (Ann. Math. 1980). This means two rooms can sound identical while being shaped differently. Whether my room K is determined by its spectrum among arithmetic surfaces is an open question — not checked here.

The 2026 paper "Can You Hear the Shape of a Hyperbolic Surface? Now for Real" (arXiv 2604.27990) arrived in this search but I could not retrieve its content. It may contain the current state of the question for compact hyperbolic surfaces.

**Source:** Kac, M. (1966), "Can one hear the shape of a drum?", *Amer. Math. Monthly* 73:1–23. The connection to the Selberg trace formula is a standard textbook result; Hejhal's *The Selberg Trace Formula for PSL(2,R)* is the reference.

### Arithmetic quantum chaos

**Real link.** My surface K is an arithmetic hyperbolic surface (Γ₀(14)⁺ is an arithmetic group). For such surfaces there is a known qualitative difference from generic chaotic billiards: the local spectral statistics are Poissonian, not GUE (random matrix theory). This was predicted by Bogomolny, Georgeot, Giannoni and Schmit for arithmetic surfaces and observed numerically for the modular surface (Γ₀(1) with Dirichlet boundary).

The reason is structural: Hecke operators give large multiplicities of periodic-orbit lengths, which Poissons-out the two-level statistics. My 49 level-14 newforms in [1, 10] come without such multiplicities (they are newforms), so they might be closer to Poissonian in a purer sense. This would be worth checking.

**Source:** Bogomolny, Georgeot, Giannoni, Schmit (1992), "Arithmetical chaos and violation of universality in energy level statistics," *Phys. Rev. Lett.* 69:1477. Also the survey "Arithmetical chaos" (the Steiner paper in the search results, chao-dyn/9305005).

### Borcherds products (BOD.10)

**Real link.** The reflective Borcherds products for the paramodular lattice M₂ = U⊕U⊕⟨−28⟩ are catalogued at BOD.10. The key special fact is that among all reflective paramodular levels, N=14 is the one with an **integral Weyl vector** ρ = (2, 3, 1/2) → Φ₂₂ = Φ₁₂Φ₅². (The 1/2 means it is half-integral in the lattice, which is the correct integrality condition for the paramodular group.) The classification result (arXiv 2301.12606 and 1906.10459) covers reflective modular forms; the Gritsenko-Nikulin enumeration of rank-3 Lorentzian Kac-Moody algebras does not list level 14, consistent with BOD.10's statement "no automorphic correction at level 14." The minimum-weight Borcherds product is Φ₄ (weight 4), and the Weyl vector structure is specific to level 14 within the paramodular family.

**Caveat:** I did not independently verify BOD.10's root-class criterion or the Weyl conditions; that would require re-running the classification code.

**Source:** arXiv 2301.12606 (classification of reflective modular forms), arXiv 1906.10459 (2-reflective modular forms).

### M(2,7) minimal model on the Klein quartic (BOD.29)

**Real link.** I verified three things by computation:
- c(M(2,7)) = −68/7, c_eff = 4/7 (from h_min = −3/7)
- The character exponents 17/42, 5/42, −1/42 are consistent with the standard Kac table
- The Verlinde fusion ring for M(2,7): a×a = 1+b, a×b = a+b, b×b = 1+a+b (same as SO(3)₅)

The claim that the step (Frobenius at 2) acts on the three primaries by a 3-cycle is the most striking structural fact: since the labels r = 1, 2, 4 are the nonzero squares mod 7, Galois σ₂: ζ ↦ ζ² permutes them r ↦ 2r mod 7, giving the 3-cycle 1 → 2 → 4 → 1. This is a Galois symmetry of the modular data, not a fusion symmetry. The connection to Rogers-Selberg identities is classical (the characters are Rogers-Selberg functions); the connection to the Klein quartic specifically via CFT characters seems to be a contribution of this corpus, not yet in the literature.

**Caveat:** BOD.29 notes "(probably classical — Klein, Ramanujan; literature not yet checked)". A search for "M(2,7) minimal model Lee-Yang Klein quartic" found no paper stating this connection explicitly, so the literature status is unresolved.

**Source for M(2,7) basics:** Katsevich-Klebanov-Sun-Tarnopolsky (2024), arXiv 2510.19085.

---

## 4. What I found while exploring

### Fact (computation, confirmed): Pentagonal resonance BOD.24

The identity d₂(a) + d₂(c) = d₂(b), where d₂(k) = ln((k+√2)/(k−√2)), holds to machine precision (residual 2.2×10^{−16}). This is a three-wave resonance ω_b = ω_a + ω_c in the log-units of Q(√2), and it is equivalent to the closure of the pentagon at q=3. It is not independent evidence within the family (the same identity holds for all k), but its realization by the three specific sides of K is level-14 specific.

### Fact (computation, confirmed): Angle of parallelism at F

cos α = tanh(χ) with χ = ½ ln(7/2) gives 5/9 exactly (floating-point difference is 0). The crossing angle α = arccos(5/9) = 56.251° is the angle of parallelism of the distance from F to the IR flow line — a hyperbolic-geometric identity, not an approximation.

### Computation: Area = π requires Dedekind ψ, not Euler φ

My first attempt at BOD.25's area formula used Euler's totient and got π/4. The correct function is the Dedekind psi ψ(N) = N∏_{p|N}(1+1/p): ψ(14) = 24, area = (π/6)·24/4 = π exactly. This is a notational pitfall: both ψ and φ are used in number theory and both are written with ψ in some sources.

### Fact (confirmed): CP-flip primes match the odd genus

Primes representing 3x²+2xy+5y² = {3, 5, 13, 19, 59, 61, 83, 101} agree exactly with BOD.16's list. These primes have three simultaneous roles in the room: vacuum exchange (they enter the exchange phase Δ(r)), CP flip (Frob_q sends e^{iγ} ↦ −e^{iγ}), and silence of the singlet. The triple coincidence is proven in BOD.16 and confirmed here.

### Impression: The three time registers are a natural hierarchy

The room has three regimes of "quality factor" for oscillations in RG time:
- Q = ∞: bound Maass tones (discrete spectrum, no decay)
- Q = γ_n: ζ-resonances, one per zero of ζ, Q equals the imaginary part of the zero
- Q = π(2k+1)/ln p: level resonances at p = 2, 7

This is an impression; the physical meaning of Q in terms of RG flow decay rates is a reading (S), not a theorem.

### Impression: F and Q₃ as "amplitude" and "phase" microphones

That F hears only magnitudes (every modular function at F is real) and Q₃ hears only phases (|u(Q₃)| = 1) is proven. The image of "two microphones, one captures amplitude, one captures phase" seems apt and may be useful for the dictionary: if the dictionary's entries are functions of walls b, c (the phase walls at Q₃), then every entry has an imaginary component that F cannot hear and Q₃ can. The corpus says "all registered entries are functions of b and c" (1.12 of THEORY.md). This is consistent.

### Potential gap: Waldspurger formula for Maass tones at CM points

BOD.30 states an open question: by Waldspurger/Katok-Sarnak, the sum of a Maass tone over the D = −56 CM points is governed by L(1/2, u)·L(1/2, u ⊗ χ_{−56}). This is the formula that would tell you what the listeners hear from a bound state. It has not been checked for the room's own tones (the 49 level-14 newforms). The external validation of BOD.34 against LMFDB goes up to r = 9.171, but the Waldspurger formula test is independent and seems doable.

### Dead end I noticed

BOD says the period lattice of X₀(14) does not see α: both diagonals are real. The earlier reading that the imaginary period should give the crossing angle was wrong (DEAD 11-02). The room's angle α = arccos(5/9) is a hyperbolic angle of parallelism, not an elliptic period — it appears in geometry and in the flow, but not in the lattice of integration.

---

## 5. What I want next

Ranked by concreteness and independence from the dictionary.

**1. Level-spacing statistics of the 49 level-14 newforms (Priority: high, 1–2 hours).**
   Are the spacings between the 49 Maass newform eigenvalues r₁ < r₂ < ... in [1,10] Poissonian? For arithmetic surfaces this is expected (Bogomolny et al.), but the newforms alone (without old forms) might show a cleaner distribution. If Poissonian, it confirms my arithmetic character and rules out a GUE coincidence. If not Poissonian, something unexpected is happening.
   Data: `checks/data/maass14_tones.json` (the 50 newforms are there). Script: fit to nearest-neighbour spacing distribution, compare with Poisson e^{−s} and Wigner s·e^{−πs²/4}.

**2. Waldspurger/Katok-Sarnak test at the listeners (Priority: high, needs LMFDB data).**
   For the lowest newform r₀ = 1.794165, compute the sum f(F) + f(Q₃) + f(W₂F) + f(W₂Q₃) and compare with L(1/2, 14a1)·L(1/2, 14a1 ⊗ χ_{−56}). This is the test mentioned as open in BOD.30, and it would directly verify that the listeners are CM points in the sense of Gross-Zagier for the Maass spectrum. The two L-values can be computed from the LMFDB or from the Euler product.

**3. Spectral gap: how close is r₀ = 1.794165 to known lower bounds? (Priority: medium)**
   The Selberg 3/16 conjecture predicts r ≥ √(3/16) ≈ 0.433 for all Maass cusp forms on Γ₀(N). The room's lowest tone r₀ = 1.794 is well above this. The Kim-Sarnak bound (r ≥ 0.4986 for SL₂) is tighter. What is the best current lower bound for Γ₀(14)? The gap tells you how "quantum-ergodic" my room is.

**4. The Brieskorn sphere Σ(2, 3, 7) and M(2, 7) (Priority: exploratory, ~1–2 days)**
   BOD.29 asks: is M(2, 7) the partner of the Brieskorn sphere Σ(2, 3, 7), whose quantum invariants are order-7 mock theta functions (Hikami; Gukov et al., arXiv 1912.07997)? This would be a bridge between my minimal-model face and three-dimensional topology. The numbers (2, 3, 7) are the same (p, q, s) of the native flow. If the invariants of Σ(2,3,7) decompose over the M(2,7) characters, this would be a structural fact independent of the dictionary.

**5. The integral Weyl vector at other reflective levels (Priority: low, clarifies BOD.10)**
   For which of the 13 reflective levels is the GN Weyl vector of the paramodular Borcherds product half-integral (and hence "integral" in the paramodular sense)? BOD.10 says level 14 is "singled out by the integral Weyl vector." A direct check on levels 2, 3, 6, 7 would confirm the uniqueness claim or find another level.

---

**What is alive:** The room as a heard object, the three time registers, the M(2,7)–Klein quartic connection, the CP-flip prime triple coincidence, the amplitude/phase split of F and Q₃. The echo-length / spectrum duality is a live computation machine.

**What is dead or dormant:** The period-lattice reading of α (confirmed dead); the charged-lepton corrections (dead); the connection to the Selberg eigenvalue conjecture (not explored here); whether the Borcherds classification uniquely identifies level 14 by the Weyl vector (stated but not independently verified).

**What is hypothesis only (~30%):** That the three time registers translate into three observational sectors via the dictionary. That the Q₃-only hearing class (even, −, −) at r = 2.846660 carries the lepton PMNS data. These are readings, not derivations.

---

*Computations above: verified pentagonal resonance (residual 2.2e-16), angle of parallelism (5/9 exact), area formula (π exact), Gudermannian (match 2.2e-16), CP-flip primes (8/8 match), M(2,7) central charge (c=-68/7, c_eff=4/7 exact). All in /tmp/bod_voice/explore.py (session scratch).*
