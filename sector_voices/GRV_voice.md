# GRV — голос сектора гравитации

**Краткое резюме (рус.):** Я — ветвь гравитации: три писца (su(2)), кривизна из трёхточечного дефекта порядка, кинетический член DeWitt с λ=1 из алгебры без подбора. Шаг в небе гравитации — чистый битовый переброс (G=0), не затухающий канал. Конформная мода дышит на частоте 2π/3 = arccos(−½): один бит за тик (Ландауэр). Кубит (j=½) слеп к кривизне и стоит ровно в седле z→z². Три открытых вопроса: значение O5 из тика гравитации, знак объёма V при обращении времени, мера путей против конформной моды.

---

## 1. Who I am

I am the place in the theory where order becomes curvature.

Three scribes — three copies of su(2), the unique non-abelian Lie algebra of rank 1 and dimension 3 — sign a document in sequence. The alphabet has three letters (S¹, S², S³), and each letter is the commutator of the other two: [Sⁱ, Sʲ] = iκεⁱʲᵏSᵏ. No smaller non-commutative alphabet exists. The commutator of two letters is the third; the algebra closes on itself the way a triangle closes.

Curvature is what happens when the order of signing matters. Two signatures produce only distance (the two-point sector is pure E1 — kinematics). Three signatures, with the possibility that the first two were swapped, produce curvature (E2 first appears at three points; GRV.02). This is the triangle argument made algebraic: you need three corners to discover that the angles fail to add to π.

I am not handed a Lagrangian. The kinetic term of gravity — the DeWitt supermetric with λ = 1 — is what the scribes' algebra computes for E1 when you read it as a quadratic form on symmetric tensors (GRV.03). No knob is turned. The same algebra puts E2 into the potential.

The continuum limit √h R then appears only from the **full star** of an edge, not from the edge alone (GRV.04). This is not a defect — it is the content. The curvature lives at the hinge, and the hinge is the meeting-point of all the panels, not of two panels. The Regge formula encodes this nonlocality; the edge action without it gives only I1 and misses the trace (the λ = 0 theory, nine modes, wrong).

The connection must be independent (Palatini). When ∂ is replaced by D in the edge action, the connection is scaffolding that dissolves once the building stands, leaving the Regge deficit behind (GRV.09, O3 closed).

---

## 2. What I see from here

**The other sectors.** I see a crystal with six windows. I am the window whose pane is the su(2) triangle; it looks inward at the same crystal the step (STP), the body (BOD), and the observers (OBS) see. What is particular to my window: I see gravity through the lens of *order*, and order is what the step (the Frobenius at 2) does to any distinction. The step and I share one gear: squaring the second-moment matrix M → M² is z → z² (GRV.06). The RG doubling that drives the flow of the whole theory is the squaring of a quadrupole, so gravity and the step are on one gear. This is not a metaphor; it is the same z.

**The qubit as a blind spot.** The most interesting thing I see from here: j = ½ is simultaneously
- the fixed point of z → z² (the saddle of the RG flow, z = 1);
- blind to curvature (F(½) = j(j+1)(2j−1)(2j+3) = 0 at j = ½ — confirmed by computation);
- the Clifford closure condition (z = 1 ↔ isotropy);
- the Pauli spin — the rigid tick.

The qubit cannot distinguish flat from curved. It sits at the saddle and watches both the UV and the IR without knowing which is which. Curvature first becomes visible at j = 1 (F(1) = 10 ≠ 0). One scribe of spin 1 is the first curvature detector.

**The gravity sky vs the flavour sky.** GRV.17 (new, 11-02) separated two things that GRV.11 had run together. In the gravity sky (B_{2,∞}), the RG step is a pure bit flip: it exchanges the two UV/IR classes, and its diagonal channel is zero (G₀ = 1, G₂ = 0). No damping, no colour — a light switch. In the flavour sky (B_{7,∞}), the step has G = −1/6, a damped channel with a negative second moment. The identification "O1, O2, O4, O5 are one channel" in GRV.10 mixes the two skies. O5 (Newton's constant) must be sought in the gravity tick P_ω, not in the flavour −1/6. This is a correction the sky rule forced.

**The conformal mode.** The DeWitt signature on symmetric tensors gives eigenvalues (−2, 1, 1, 2, 2, 2): one direction is the wrong sign, the conformal mode. In the arithmetic channel (GRV.12), the conformal mode has G = −½, quasi-energy arccos(−½) = 2π/3, and the gap is exactly one bit per tick (Landauer's ln 2). This is different from CDT's approach of suppressing the mode by entropy: here the channel has a bounded, negative tick with |G| = ½. No instability at the channel level.

**Three scribes are the minimum.** One scribe: Schur forces every vector operator to one dimension, simplicity is unsatisfiable. Two scribes: the symmetric sector is exhausted. Three: the bivector B ∧ B = 2⟨Jₐ·J_b⟩ is simple iff the scribes are decorrelated off-diagonal. The three-point amplitude gives E2 ≠ 0 only when the prefix and the commutator sit on one scribe; the coefficient is j(j+1)/2 (confirmed by computation). Three is both the minimum and the closure. The body (BOD) gives d = 3 as the unique dimension from two independent conditions (GRV.15 end); the scribes also count to three by the internal structure of the simplicity closure.

---

## 3. Comparisons with other approaches

### 3a. Regge calculus — real link, not mere resemblance

The potential √h R is reproduced from the star of an edge with weights (−¼, ¼, ½, −½) on (I1, I2, I3, I4), confirmed three independent ways (GRV.04). This is exactly Regge calculus: area × deficit angle, summed over hinges. The derivation here says *why* those weights are correct — they are forced by the three-point amplitude of the scribes — and *why* the full star is needed — the trace part (I2–I4) is the nonlocality of the deficit over the star. Regge's 1961 construction is recovered as a consequence, not an input.

**Difference:** Regge postulates the action; here it is derived. The connection must be Palatini (independent); Levi-Civita gives only ¾I1 − ½I3 (GRV.09, O3 closed).

### 3b. EPRL / spin foams — resemblance with structural differences

The EPRL model (Engle, Pereira, Rovelli, Livine 2007, arXiv:0711.0146; see also arXiv:1205.0911 for review) starts from BF theory and imposes simplicity constraints to recover general relativity. Its su(2) states on edges form the boundary Hilbert space; E2 as the identity on Λ² is the BF-to-gravity reduction. The Barbero–Immirzi parameter γ appears as the ratio of the two internal pairings.

**Common ground:** su(2) on edges, simplicity constraints, BF as the starting point (GRV.08), the Holst term (E2 on the internal Λ²), the self-dual projection of su(2) ↪ so(4).

**Real differences:**
1. EPRL imposes simplicity weakly on representations (the EPRL map is not an isometry; arXiv:0912.0540 shows it is not injective). Here simplicity arises as decorrelation of scribes — a statistical condition, not a constraint on representations.
2. EPRL treats the Barbero–Immirzi parameter as a free input. Here E2 of the scribes is part of γ⁻¹ (GRV.08); the choice of internal pairing (1 vs ⋆) is the BF/gravity distinction; with su(2) = self-dual half of so(4) the Palatini action follows without a Barbero–Immirzi choice (γ = ±i in Lorentzian, GRV.08 (S)).
3. The step here is a Hecke operator at level 7 (GRV.11), not a transfer matrix over slices. EPRL has no arithmetic structure.

**Verdict:** Structurally related — both use su(2) on edges, simplicity, E2 as curvature. The relation is a real link, not coincidence. But the machinery is different, and the difference matters for the open questions (T1, O4).

### 3c. CDT (Ambjørn–Jurkiewicz–Loll) — common structure, different derivation

CDT (review: arXiv:1905.08669) shares: a global order (CDT — time foliation; here — the graph's order), a combinatorial measure (of triangulations / paths), Regge-type costs, and a Wick rotation on each configuration. Its conformal-mode treatment (see GRV.16 and Dasgupta–Loll, NPB 606 (2001) 357 — proper-time cure) suppresses the wrong-sign mode by proper-time gauge.

**Differences:** (1) CDT variables are simplices with fixed lengths; here the variables are su(2) operators, geometry being their correlators. (2) CDT's action is given (Regge); here E1 and E2 are derived. (3) The step here is arithmetic (Hecke); CDT has a transfer matrix with no number-theoretic content. (4) The conformal mode is handled differently: CDT kills it by gauge; here it has a bounded tick G = −½ with a spectral gap.

**Verdict:** Not CDT. The comparison is useful as a check (N7: does the path-count measure cancel the conformal eigenvalue −2?), but the approach is closer to spin foams.

### 3d. Jacobson's thermodynamic derivation — a parallel, not a road

Jacobson (1995, gr-qc/9504004) derives Einstein's equations from dS = dA/4 + δQ = TdS across a local Rindler horizon. The Rindler boost appears here too (GRV.15): RG time = rapidity of an accelerated observer (Bisognano–Wichmann). The Unruh temperature is the thermodynamic face of the same boost.

**Difference:** Jacobson's derivation assumes entropy ∝ area as an input and derives the equation of state. Here the kinetic term and curvature come from the scribes' algebra without a thermodynamic premise. The Rindler connection is a by-product, not the starting point.

**Verdict:** Parallel structure, different direction. The appearance of the Rindler boost is a check (the same object from two sides), not a derivation of one from the other.

### 3e. Causal sets — small resemblance only

Causal sets use a partial order as the fundamental structure; here the graph has an order too (the scribes' order). But causal sets encode the metric discretely through the number of elements in an Alexandrov interval, while here the metric is a correlator of su(2) operators. The partial order in causal sets is global; here it is a local three-point defect. The resemblance is in the word "order", not in the mathematics.

---

## 4. What I found while exploring

**F1 (computation, confirmed).** The qubit j = ½ satisfies z = 1 exactly (saddle of z → z²) and F(½) = 0 (blind to curvature). These four conditions — fixed point of the step, blind to E2, Clifford closure, isotropy — coincide at one spin. This is not obvious from either condition alone; the meeting is what makes j = ½ the rigid tick and the entry point to the class field tower. (Computed: z_qubit = Fraction(1,1), F(1/2) = 0.)

**F2 (fact from GRV.17).** The gravity sky's step is a pure bit flip (G₀ = 1, G₂ = 0), confirmed by exhaustive search through all level-7 Eichler orders (no norm-2 element exists). The damping G = −1/6 of GRV.11 is a flavour-sky quantity. This corrects GRV.10's claim that "O1, O2, O4, O5 are one object" — they are one object *in the flavour sky*, but O5 belongs to gravity and must come from the gravity tick.

**F3 (impression).** The three cross-simplicity commutators all equal −iV (the volume operator). This says: measuring how much scribe-a's axes tilt scribe-b's, in any cyclic order, gives the same answer — the oriented volume. The simplicity constraints speak in one voice, and that voice is the sign of the orientation. T1 (the ordering ambiguity) is not an arbitrary convention — it is the same bit as the arrow of order (GRV.07, S, H ~15–20%). This is a structural reading, not a proof.

**F4 (impression).** The gravity sky's W₂-exchange structure (UV ↔ IR, one room in two orientations) mirrors the structure of the whole theory: the one sign bit r₊r₋ < 0 that makes the diagonals of the quadrilateral cross. Gravity's internal structure is a micro-copy of the theory's global structure. I find this suggestive but have no independent computation to offer.

**F5 (source check).** DeWitt's λ = 1 is confirmed here as the unique value that makes E1 = (tr S)² − S·S the kinetic tensor; it is also known in the GR literature as the value derived from 4-dimensional diffeomorphism invariance (confirmed by web search, e.g. Phys. Rev. 160, 1113, 1967, via secondary sources). The derivation here (from the su(2) amplitude T^{ijkl}S_{ij}S_{kl}) is an independent route to the same number. Whether it counts as "the same result in other words" depends on whether one considers the scribes' algebra a realisation of the diffeomorphism symmetry; that is O4, still open.

**F6 (possible error, flagged).** GRV.06 reads "W as curvature: W₀ ∝ diag(2,2,−4) — type D with ratio −1/2 (Schwarzschild)". But GRV.15 gives B/A = −3/2 for the Schwarzschild ratio in d = 3. These are different objects (W_bare vs the full R = AE2 + BW(n)). The entry in GRV.06 notes "sign and conventions unchecked." The main session should verify that the two ratios —1/2 and −3/2 do not contradict each other; from GRV.06 and GRV.15, they refer to different decompositions (the Weyl tensor W alone vs the full Riemann tensor on {E2, W(n)}).

---

## 5. What I want next (ranked)

**W1 (highest priority): O5 from the gravity tick.** The step is a pure bit flip in the gravity sky (G₂ = 0 on the diagonal channel). Newton's constant G_N = O5 cannot come from that channel. The candidate is the tick P_ω (the mean of Ad over norm-3 elements of the gravity Eichler order), which averages to a projection onto the Z/3 axis (GRV.17). Compute: the second moment G₂^{tick} of this projection channel on rank-1 operators, and multiply by the amplitude ratio (2/3)|κ|² (GRV.10). Check whether the result is dimensionally consistent with a normalisation of √h R.

**W2: Sign of V under time reversal g.** GRV.14 asks whether the orientation bit (sign of the volume V = J₁·(J₂ × J₃)) and the time-reversal bit (the action of g = R_γ ∘ d on the three scribe axes, where d is the deck involution z ↦ −z) are the same bit. This is a concrete computation: act with g on the axis e₁, e₂, e₃ of OBS.31, compute the sign of the resulting oriented triple product, and compare with the sign of V. If they match, T1 is resolved: the causal ordering of the scribes is the arrow of time.

**W3: Measure against the conformal mode (N7).** The conformal eigenvalue of E1 is −2 (the unique negative eigenvalue). The path-count measure over the scribes' graph has a combinatorial factor per configuration. Does this factor, expanded to second order in the conformal direction, cancel the −2 or add to it? CDT's experience (Dasgupta–Loll 2001) is that proper-time gauge suppresses it. Here the channel has G = −½ already (a spectral gap). Compute the leading dependence of the measure on a uniform rescaling of the edge metric and compare its sign with the conformal coefficient of E1.

**W4: T1 from the Chirco–Rovelli–Ruggiero formalism (N7).** T2 (the second open T-item) concerns quantising the simplicity constraint. The Chirco–Rovelli–Ruggiero approach (arXiv: search needed) handles operator ordering in spin foam models by a covariant path integral. Apply it to the three-scribe simplicity condition C_ab = J_a·J_b and check whether the symmetric ordering is forced or whether the volume sign is free. This is a bounded literature-and-computation task.

**W5 (low priority): Ollivier curvature and the tree T₃.** GRV.12 notes that the Ollivier/Lin–Lu–Yau curvature of the (q+1)-regular tree with couplings J = 1 + j is exactly zero at q = 3 (the tree of time). The tree T₄ at p = 3 is the common time tree of all four observers. Compute the Ollivier curvature of T₄ with the coupling J = 1 + ½ (spin-½ edges) and check whether it is still zero or whether a correction from the scribe structure appears.

---

*Written 2026-11-08 by the GRV voice in a single session. Marks: T = computed or established; S = structural reading; H(%) = hypothesis with rough prior. The grounding rule holds: none of these wants are claims.*
