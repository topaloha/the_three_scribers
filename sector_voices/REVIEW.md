# The sector voices, reviewed (11-08)

Six agents (Sonnet 4.6, web access, no edits to the theory) each took on one sector and wrote freely: `STP_voice.md`, `LNS_voice.md`, `BOD_voice.md`, `OBS_voice.md`, `FLV_voice.md`, `GRV_voice.md`. The voices are kept as written. This file records what the main session took from them, what it declined, and why. The rule was the usual one: an idea enters the theory only as a computed quantity, and an image stays an image.

## What entered the theory

| from | what | where | status |
|---|---|---|---|
| OBS | The type switch of embeddings and the phase flip e^{iγ} ↦ −e^{iγ} are the same condition, (ℓ/7) = −1: both are the genus character χ₋₇∘N of K. | OBS.31, note of 11-08 | T: a proof for the phase flip, a computed check (`checks/obs31_p3_action.py`) for the type switch |
| LNS | "N_gen = 1 + p = 3" is not an output. #X(F_q) = q + 1 at every prime q ≢ ±1 (mod 7), so 3 = #P¹(F₂) restates p = 2. | LNS.13, note of 11-08 | T (point counts; LNS.06 corrected) |
| OBS, FLV | Both asked for a single rule that produces the three PMNS angles from the Q₃ wall distances. First the weight of the reading was measured: with a grammar frozen in advance, six random walls hit all three windows 22% of the time. | NEXT N14; `checks/n1_q3_null.py` | T as a null: the Q₃ reading carries no weight unless a principle fixes the functions in advance |

*(11-09)* The Q₃ principle search was closed as posed (NEXT N14). The wall distances from Q₃ are {1, p, q²/4, s/p, s, ps}, so a principle there is the dictionary's grammar in (p, s) under another name. The Opus agent sent to search for one stalled twice and produced nothing.

## Directions recorded (NEXT N14)

- Ш(J₃) by explicit 2-descent: Z/4 or (Z/2)² (STP).
- Katok–Sarnak at the listeners for the room's own Maass tones (BOD). Corrected: the L-functions are those of the Maass form u, not of 14a1.
- Σ(2, 3, 7) and M(2, 7): literature first (BOD).
- Brandt matrices of B_{2,∞} at L = 10–12 (OBS).
- O5 from the gravity tick, and the sign of V under time reversal once the action is defined (GRV).

## Declined, with reasons

- **Level-spacing statistics of the 49 Maass newforms (BOD's first wish).** Pooled over eight symmetry classes, any spectrum looks Poisson, and a single class has about six levels. The test cannot discriminate.
- **Enumerating angle functions until the dictionary appears (FLV N4, OBS item 2).** That is a look-elsewhere machine: the null above shows that such a grammar covers the data a fifth of the time by chance. A principle has to come first.
- **The Cabibbo angle from Q₃ (FLV N5).** It already died under its preregistered rule (DEAD, FLV.16).
- **QLC as a precursor.** θ₁₂ + θ_C = 46.75°, a different relation from the theory's 2γ − θ₁₂ = 90°. The FLV voice is right to keep them apart.

## Checked and found already in the theory (no change)

- **STP:** the forgotten bit as the CP information (STP.28); homogeneity, i.e. the ten faces are one number (STP.29); and the quark–lepton difference |Ш| = 1 vs 4 (STP.36).
- **BOD:**
  - the pentagonal resonance and the area π (BOD.24–25);
  - the CP-flip primes as the odd genus (BOD.16);
  - F as the amplitude listener and Q₃ as the phase listener (BOD.31);
  - the three Q-registers (BOD.31, BOD.34). This is a good image, kept as S.
- **FLV:** the Gudermannian form of the dictionary (FLV.17); TM1 at +2.3σ now and 6.2σ in six years (FLV.14); the α tension (FLV.05).
- **GRV:** the qubit as the confluence of four conditions (GRV.06–07); and the gravity sky as a pure bit flip (GRV.17). The voice's flag on GRV.06 against GRV.15 is not a contradiction. The ratio −1/2 is the Petrov type-D eigenvalue ratio of the Weyl tensor, diag(2, 2, −4); −3/2 is B/A in R = A·E2 + B·W(n).

## Small errors in the voices (left as written)

- **STP:** writes T(z₀) = ln 27 − 2iγ. From e^{−T(z₀)} = 27e^{2iγ} the real part is −ln 27.
- **STP:** its first factorisation of q² − p − s was corrected on the page; the final (4k − 1)(k − 2) is right.
- **BOD:** compares the Katok–Sarnak sum with L-values of 14a1. They should be those of the Maass form itself.

## What the voices are good for

They read the theory from inside each sector and agree on where it stands. The arithmetic core holds, and the dictionary is still a phrasebook without a grammar. FLV and OBS converge independently on the same open problem: one principle for the three angle functions at Q₃. The 22% null sharpens that problem; it does not solve it. Three voices (STP, FLV, OBS) also say the same thing about weight: the faces of γ are one number, and the evidence lies in the inputs and in the registered predictions, not in the number of faces.

---

# The circuit (11-09; `circuit_ru.md`, the user's text, kept as written)

One voice walks the six sectors in the order of birth, STP → LNS → BOD → OBS → FLV → GRV → STP, enters each from inside, and ends with four findings that only the full loop shows and a seven-item working program. The main session took the program item by item. The rule is the same as above: a reading enters only as a computed quantity.

## The working program

| # | item | status |
|---|---|---|
| 1 | Confluence of bits, edge STP ↔ GRV: the sign of the scribes' volume V under the flow's time reversal g | **Done (T), GRV.14.** g reverses the product of two bits, V and the sheet (√−14), and for an observer who keeps the sky it reverses V. The circuit's "first edge" (the step's forgotten d is the sign of V) is false: the step forgets the holomorphic d, which keeps V. Its H 40% "the arrow of time is the top of the class-field tower" is false: the top is t² = [t, σ], which is W₂ on the listeners. Both in DEAD 11-09. |
| 2 | Three computations of the Body | The LMFDB tones: done 11-09 (BOD.34). Waldspurger at the listeners: the genus channel was done earlier on 11-09; **the quartic channel is done now (T, numerical, preregistered df6b3489cd7271e8; BOD.31)**: \|P_χ\|²·cosh(πr)/L(½, u_K ⊗ χ) = √\|D\|/8 = √14/4 for every heard pair. Level statistics: declined (see above). |
| 3 | The eigenfunction of the class (odd, −, −) at Q₃ as the carrier of Δ = γ − π/2 | **Dead (DEAD 11-09).** The period heard there is P₄ = 2i·u(z₃): its phase is exactly 90° (χ₄(𝔭₃) = i), and its modulus is the quartic L-value. |
| 4 | The CPT operator on the Ising chain | **Partly done (T), NEXT N4.** At h = 0, d is the staggered spin flip: T(−K) = σ_x T(K), and (σ_x T)² = T² is F∘d = F. The time reversal g maps the whole disc \|tanh K\| < 1 into Re z < −5/4, so it is not an operation on the chain, and the CP tick d∘g is not one either. KW∘g has tr²/det = 25/36: infinite order, like KW∘f (STP.31). |
| 5 | "The clocks know K": the Berry exponent along the ladder | Already in LNS.09: on every rung −k is a non-residue mod 4k − 1, because k = 4⁻¹ is a square. The T₁-equivariant structure stays a direction. |
| 6 | The three Π-functions from Q₃ | Closed as posed on 11-09 (NEXT N14). |
| 7 | The F-zero theorem | A direction (NEXT N14). It has no number yet. |

Added after the program, the same day: the bound tones along the closed geodesics of the three boosts (BOD.32, preregistered 8418d93b097c8339). Along the native flow's geodesic they hear only the trivial channel, so the two-sky meeting of BOD.32 belongs to the weight-2 tone alone.

## The four findings of the full loop

1. **"The loop carries one motion."** A reading (S), with no number.
2. **"The relay of blindness."** Partly formalised by OBS.34. Each sector sees exactly one character of the genus group, and the six sectors pair up on three characters: STP and GRV on χ₋₅₆, OBS and FLV on χ₈, LNS and BOD on χ₋₇.
3. **"The ring of bits: one binary carried around."** Corrected by OBS.34 (DEAD 11-09, strong form). There are three characters, two of them independent, and the UV/IR bit is the commutator [t, σ], not a third choice. What survives is the weak form: no sector holds a selector for its bit, because both independent bits are choices of embedding (the complex place and the place over 7).
4. **"The empty centre" (F-zero theorem).** A direction.

## One reading made exact

The BOD section reads the pair (F, Q₃) as a quadrature detector, with I = L′(0, χ₄) = −ln u(F) and the gain equation 2 cosh I = exp L′(0, χ₂). With OBS.34 it has a precise form. The tick t carries the real contrast u(F) at the amplitude listener F to the unimodular value e^{iθ} at the phase listener Q₃. The two pairs are √2-conjugate: u + 1/u = ε, while e^{iθ} + e^{−iθ} = −1/ε. Hence 4·cosh I·cos θ = −1, with θ = 101.95° (4θ ≡ 47.81°, the corner Q₃ of BOD.31). This is one line from OBS.30 and carries no weight of its own.

## Wishes in the sector entries outside the program

- **STP (2): a Hamiltonian H(w) whose coherent-state equation is the flow.** No such Hamiltonian exists.
  - The multipliers are real: −1, +1, +1, −1 at z = 0, 1, −7/2, ∞. So the flow is not Hamiltonian (area-preserving).
  - On the round sphere it is not a gradient flow either, because the condition ∂_z(ρf) ∈ R fails.
  - It is the boost d(log h)/dt = 1, lifted through the double cover h(z) = (z − 1)(2z + 7)/z. The cover is branched at z = ±i√14/2, with branch values 5 ± 2√−14 = 9e^{±iα}. This is STP.03–04 as written.
  - The "physical system" hole stays where N2 puts it.
- **OBS (1): fill OBS.31's empty cells with a frozen selection rule.** Not taken, because no rule was proposed that fixes the cells before looking.
- **LNS (2): a question where 3 comes out without being put in.** Not posed precisely enough to compute.

## Small notes on the text (left as written)

- BOD: "my 138 tones" includes old forms. The listener tests use the 50 newforms.
- GRV: "the qubit j = ½ is both the fixed point of the step and blind to curvature" is GRV.06–07 as written there.
