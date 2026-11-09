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
