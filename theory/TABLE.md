# TABLE: the theory on one page (2026-11-18)

One object, the room of level 14 (BOD.03): a right-angled hyperbolic pentagon of area π. Everything below is read off it.
T = computed in `checks/bod36_room_in_pencil.py` (17 checks); S = reading; H = hypothesis with %. The dead material of this session is in `DEAD.md` (11-18). Full blocks: BOD.36, FLV.19.

## 1. The drawing (T)

In the strip 0 ≤ Re τ ≤ 1/2 draw three semicircles:
- a: centre 0, radius √14/14;
- b: centre 2/7, radius √2/14;
- c: centre 1/2, radius √7/14.

Each is centred at a cusp of X₀(14) (0, 2/7 ~ 1/7, 1/2; widths 14, 2, 7), with radius √width/14. The room is the region above them. Its corners are F = i/√14, P₇ = (1 + i/√7)/4, Q₃ = (1 + F)/3, R = (1 + i/√7)/2 (the mirror images of BOD.03's), all right angles, plus the cusp ∞. The corner fields alternate: K, Q(√−7), K, Q(√−7).

The line that carries the rest: cosh b : cosh c : cosh a = 2 : 3 : 4, each over √2.

Each wall is the axis of an element of the step's coset w₂Γ₀(14) (det 2) with trace 2m: [[6, −1], [14, −2]] (b, m = 2), [[10, −3], [14, −4]] (c, m = 3), [[4, 1], [14, 4]] (a, m = 4). As flows (det, half-trace, disc/4) these are (2, 2, 2) ~ Bolza, (2, 3, 7), (2, 4, 14), with s/p = 1, 7/2, 7. The room is made of three flows of one family, and the theory's flow is the middle wall. (The cosh values and the half-turn products were already in BOD.03 and preprint B, Prop. 6.2; the reading is new.)

## 2. The table: the step row (2, m, m² − 2)

| m | 0 | 1 | 2 | 3 | 4 | 5 |
|---|---|---|---|---|---|---|
| law mod 7 | forbidden | forbidden | allowed | allowed | allowed | allowed |
| d = m² − 2 | −2 | −1 | 2 | 7 | 14 | 23 |
| in the room | half-turn, Q(√−2): absent | quarter turn, Q(i): absent (the clock) | wall b | wall c | wall a (F on it) | diagonal F–R |
| flow | — | — | (2, 2, 2) ~ Bolza | (2, 3, 7) | (2, 4, 14) | (2, 5, 23) |
| cosh = m/√2 | 0 | 1/√2 | √2 | 3/√2 | 2√2 | 5/√2 |
| multiplier (m² − 1) + m√d | −1 | i | 3 + 2√2 | 8 + 3√7 | 15 + 4√14 | 24 + 5√23 |
| θ = gd, cos²θ = 2/m² | — | i·b | 45° | γ = 61.874° | arg τ₇ = 69.295° | 73.570° |
| φ = 2θ − 90°, sin φ = 1 − 4/m² | — | — | 0 | θ₁₂ = 33.749° | 48.590° | 57.140° |

Laws (T):
- Balmer. sin φ_m = (m² − 4)/m² is Balmer's B/λ of 1885. The room has the lines m = 2, 3, 4, and m = 3 is θ₁₂.
- Period 7. w₂Γ₀(14) has an element of trace 2m iff m² − 2 is a square mod 7, i.e. m ≡ ±2, ±3 (mod 7). The forbidden residues 0, ±1 are the elliptic slots (a half-turn in Q(√−2), a quarter turn in Q(i)), empty because 7 is inert in both. The first period m = 2, 3, 4, 5 is the room itself: three walls and the diagonal F–R. The two imaginary square classes that never enter the room, −1 and −2, are exactly the empty slots.
- Selection. p + 2, s + 2, ps + 2 are consecutive squares iff (q − 3)(q − 1)(q + 1)² = 0: only (2, 3, 7). Along p = 2, q² = p + s, the level has the form n² − 2 exactly for q = cosh(2kb) = 3, 17, 99, 577, …, and then s = sinh((2k + 1)b)·sinh((2k − 1)b) is prime only for k = 1, because sinh b = 1.
- One wall holds the room. cosh c = 3/√2 alone gives m = 3 = q; the neighbours m = 2, 4 give p = 2, s = 7, N = 14.
- The zero. At m = 1 the length is iπ/4 (e^{2w} = i), and gd(iπ/4) = i·b while gd(b) = π/4: length and angle trade places. (S) The clock |T̂| = 1 of STP.38 is this empty column seen from outside; its unit i has order 4, the order of Cl(K).

## 3. Who reads which wall

| sector \ wall | b (m = 2) | c (m = 3) | a (m = 4) |
|---|---|---|---|
| PMNS angles | θ₂₃ = θ_b = 45° (D5) | θ₁₂ = φ_c (D1); δ = θ_c + 180° (D3) | sin θ₁₃ = sin θ₁₂·Im F (D4) |
| CKM angles | β = θ_b/2 = 22.5° (D6) | γ = θ_c (D2) | — |
| charged-lepton masses | Koide amplitude √2 = cosh b | Brannen phase ≈ sech² c = 2/9 (a shadow by A.1) | — |
| neutrino masses | m₃/m₂ = e^{2b} (rule M, H) | (m₂/m₁ = e^{2c}?, H ~3%) | — |

(S) One element gives three numbers: an argument (an angle), a multiplier (a mass-ratio candidate) and a level sech² = 2/m². Physics reads walls b and c. Wall a carries the observer F, and what is read from it is the observer's height Im F = 1/√14.
Empty cells: wall a in CKM and in masses; quark masses (no scale-free reading yet); the slot m = 5.

## 4. Two forks (H; FLV.19, frozen with hashes)

- D5b (~10%), hash 71b2f0f91954faf9. The three lepton angles are the solar angles φ of the room's three flows: θ₁₃⁰ = φ_b = 0 (NEXT N3b), θ₁₂ = φ_c, θ₂₃ = φ_a = arcsin(3/4) = 48.590°, sin²θ₂₃ = 9/16. A fork against D5 (45°), not a replacement. Not blind: the NuFIT 6.0 octant solutions are recalled near 43.3° and 48.5°. It breaks μτ reflection (FLV.12), so it pairs with δ = γ + π, while D5 pairs with 270°.
- M (~12%), hash 272637179785124e. m₃/m₂ = e^{2b} = (1 + √2)², the multiplier of the step-coset translation along wall b (eigenvalues 2 ± √2). With m₁ = 0, Δm²₃₁/Δm²₂₁ = 17 + 12√2 = 33.971 (the multiplier in Γ₀(14), length 4b). Why the square: a multiplier is a ratio of eigenvalues; 1 + √2 is an eigenvalue (of the glide [[5, −1], [14, −3]], det −1), and odd powers of 1 + √2 are multipliers of nothing. Data: 2.517×10⁻³/7.42×10⁻⁵ = 33.92 (−0.15%); with Δm²₂₁ = 7.49×10⁻⁵, 33.60 (−1.1%); today's 1σ ≈ 3%. D5 + M read one wall (b) twice: angle and multiplier.

## 5. Masses (S)

Angles are arguments; masses are multipliers or levels of the same elements; the zero is the empty column m = 1 (a rotation, length 0). Missing: the rule that says which pair of states a wall connects, the "Bohr model" of this Balmer table. Candidate bridge: the Selberg trace formula of the room, with the step row m = 2, 3, 4, 5, 9, … on the length side and the Maass tones of BOD.34 on the other.

## 6. Next

PROMPTS P21 (data for D5, D5b, M), P22 (nulls), P23 (the Koide phase as an angle of wall c), P24 (the trace formula as the rule that pairs walls with states), P25 (the same row at the other reflective levels).
