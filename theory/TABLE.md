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

- D5b (~10%), hash 71b2f0f91954faf9. The three lepton angles are the solar angles φ of the room's three flows: θ₁₃⁰ = φ_b = 0 (NEXT N3b), θ₁₂ = φ_c, θ₂₃ = φ_a = arcsin(3/4) = 48.590°, sin²θ₂₃ = 9/16. A fork against D5 (45°), not a replacement. Not blind: the NuFIT 6.0 octant solutions are recalled near 43.3° and 48.5°. It breaks μτ reflection (FLV.12), so it pairs with δ = γ + π, while D5 pairs with 270°. [12-11: both pairings are superseded: the object's θ₂₃ = arctan(tanh a), sin²θ₂₃ = 7/15, and its δ is room 33's, FLV.22.]
- M (~12%), hash 272637179785124e. m₃/m₂ = e^{2b} = (1 + √2)², the multiplier of the step-coset translation along wall b (eigenvalues 2 ± √2). With m₁ = 0, Δm²₃₁/Δm²₂₁ = 17 + 12√2 = 33.971 (the multiplier in Γ₀(14), length 4b). Why the square: a multiplier is a ratio of eigenvalues; 1 + √2 is an eigenvalue (of the glide [[5, −1], [14, −3]], det −1), and odd powers of 1 + √2 are multipliers of nothing. Data: 2.517×10⁻³/7.42×10⁻⁵ = 33.92 (−0.15%); with Δm²₂₁ = 7.49×10⁻⁵, 33.60 (−1.1%); today's 1σ ≈ 3%. D5 + M read one wall (b) twice: angle and multiplier.

## 5. Masses (S)

Angles are arguments; masses are multipliers or levels of the same elements; the zero is the empty column m = 1 (a rotation, length 0). Missing: the rule that says which pair of states a wall connects, the "Bohr model" of this Balmer table. Candidate bridge: the Selberg trace formula of the room, with the step row m = 2, 3, 4, 5, 9, … on the length side and the Maass tones of BOD.34 on the other.

## 6. Why 2, 3, 4: the Bohr condition (T; BOD.37)

- Quantization. A corner is a half-turn whose type is the product of its two walls' types. w₂ has no fixed points (7 is inert in Q(i) and Q(√−2)), so no corner has type 2. This puts the step's wall b between a and c, makes the corners alternate K, Q(√−7), K, Q(√−7), and puts every wall translation into the step coset (type 14·7 ≡ 2). Its trace is even: √2·cosh(wall) = m ∈ Z.
- Width = trace. The wall facing a cusp of width Q carries a translation with m² = Q + 2: widths 2, 7, 14 ⟷ m = 2, 3, 4.
- Closure. The translations along a and c multiply to the parabolic of the cusp: cosh b·sinh a·sinh c = 1 + cosh a·cosh c, i.e. m_b²(m_a² − 2)(m_c² − 2) = 2(m_am_c + 2)². An integer m_c needs 2(m_b² − 2) to be a square, so the middle wall is a Q(√2)-wall; for m_b = 2 the closure is (m_a − 2)(m_c − 2) = 2.
- Two roots, nothing else (searched to 1500). {3, 4}: the room; its fields Q(√(m² − 2)) = Q(√14), Q(√2), Q(√7) give back the level 14 and (p, q, s) = (2, 3, 7). {0, 1}: the clock, rotations by π and π/2, fields Q(√−2), Q(i), the subfields of Q(ζ₈) together with Q(√2). m ↦ 4 − m exchanges the roots and fixes the step wall. In the Pell ladder √2(1 + √2)^{2k} = n + q√2 these are k = 0 and k = 1; k = 2 (24, 17) does not close.
- Only the cusp quantizes. With a corner of angle θ in place of the cusp the right side 1 becomes cos θ, and the discriminant 16(m_a² − 2)(m_a² − 4 + 2cos²θ) is a square for every m_a only at θ = 0; a right angle gives no integer room.
- Bohr's reading (S). Orbits = walls; quantum number m; levels P_m = sech²(wall) = 2/m² (Rydberg constant 2 = det of the step); lines sin φ = 2(P_n − P_m), the Balmer series ending on the step wall. P_m is the survival probability sech²(ℓ/2) of an SU(1,1) coherent state of index ½ under one translation (ℓ = 2·wall). The step wall is a fair coin (P = ½, 45°).

## 7. The central object and where things live (S)

The central object is the step's wall b, sinh b = 1 (a fair coin, gd(b) = 45°, multiplier (1 + √2)²), with the demand that the loop around the room close at the cusp. The rest follows: the closure gives the walls 3 and 4, their fields give the level 14, and the level gives K, the corners, the tick and the angles.

The seven quadratic fields of ⟨−1, 2, 7⟩ form the Fano plane P²(F₂): 7 points, 3 on a line, and through each point 3 lines with 2 further points each. Through the step's point Q(√2) pass three lines:
- the clock {2, −1, −2}, the subfields of Q(ζ₈): the closure root {0, 1}; rotations; absent from the room because 7 is inert there;
- the walls {2, 7, 14}: the root {3, 4}; boosts; the multipliers;
- the corners {2, −7, −14} = G: the corners' CM fields and the tick ϖ = √2 + √−7; the angles.

These are the three conjugacy types of PSL₂(R): elliptic (corners, angles), hyperbolic (walls, multipliers), parabolic (the cusp, the closure). Corners compose into walls, and walls compose into the cusp.

## 8. Where matter goes, and whether it closes (T with the corpus; S)

- On the boundary circle P¹(R) the four zeros of β alternate, UV, IR, UV, IR: the cross-ratio (0, ∞; r₊, r₋) = −7/2 is negative. The sign bit says the poles lie on a ring, every other one, not at left and right.
- In the room all four are one cusp: sources and sinks are one point, and the loop around it is the parabolic τ ↦ τ + 1.
- What drains into the cusp comes back: the scattering coefficient φ⁺(s) = ξ(2s − 1)/ξ(2s)·∏_{p = 2, 7}(1 + p^{1−s})/(1 + p^s) has modulus 1 on Re s = ½. Only its delay carries information: peaks at t = γ_n/2 (the zeros of ζ) and at (2k + 1)π/ln p for the wall primes.
- Bound tones (the Maass forms of BOD.34) stay in the room; the continuous spectrum drains through the cusp and returns delayed.
- The closure has two roots and the Pell ladder stops there: there is no third closed state.

## 9. A language of loops (S)

- Letters: the five mirrors r₀ (Re τ = 0, type 1), r_a (14), r_b (2), r_c (7), r₄ (Re τ = ½, type 1).
- Grammar: adjacent letters commute (right angles). Two adjacent letters make a corner (elliptic: an angle); two corners at the ends of a wall make a translation (hyperbolic: a multiplier); the whole boundary r₀r₄ is the cusp (parabolic: the closure). Types multiply modulo squares, and a corner of type 2 does not exist.
- Meaning: the half-trace of the closed word. Below 1 in absolute value it is an angle (cos), above 1 a multiplier (cosh), equal to 1 a closure. In Russian the word already exists: след means both trace and footprint.
- Quantization and truth: half-traces in the step coset are integers; a sentence is complete when its loop closes.
- Transmission: the Selberg trace formula is the dolphin's code. The tones (the Maass spectrum) stand on one side and the loops (the lengths 2·wall, the step row) on the other; sending the tones transmits the loops.

## 10. The grid and the cartographer (T; S; BOD.38)

- The grid of space is the tessellation of H by the room. A line is a wall (a mirror of type 1, 14, 2 or 7); a node is a corner (K or Q(√−7)); an end is a cusp. Type-1 lines go cusp – node – cusp; the others are endless chains of nodes along which the step translates.
- Growth: 1, 5, 16, 48, 144, … = 16·3^{n−2} tiles at distance n, the series (1 + t)²/(1 − 3t). The grid grows by 3, like the tick's tree.
- Method: draw one room, name its five mirrors, give every tile its reduced word. The kaleidoscope is transmitted by one tile and five rules.
- Transmission across windows (S). A window is one tile: discrete and of fixed size. Smoothness is not sent; it is reconstructed. Send what is invariant (the room) once, with addresses; sample the rest at a constant step in log-age (a step of ln 3 matches the growth of the grid), merging three records of one level into one of the next. If the history varies slowly in ln(age), constant log-steps lose nothing (the sampling theorem in the variable ln t).

## 11. The formula of the body (T; S; BOD.39)

- Seen from inside the sphere, the body P obeys one identity: its tones (BOD.12) and its light (BOD.16) on one side, its volume, loops, corners and drains on the other. Time is the variable of the test function; the beginning of time is the volume term.
- In H³ the kernels are elementary and a click stays a click: heat (4πt)^{−3/2}(ρ/sinh ρ)e^{−t−ρ²/(4t)}, tone sin(rρ)/(r sinh ρ), wave f(t − ρ)/sinh ρ.
- Loops have time and angle, L = ℓ + iθ. The room's loops t_m = arccosh(m² − 1) start in imaginary time (iπ, iπ/2: the clock) and pass zero at the cusp (m² = 2). Each wall loop also has a screw root of length 2·wall + iπ; for wall c it is T_{√−14}S in PSL₂(O_K).
- The tick's harmonic is the weight-1 form θ = ½(θ_{x²+14y²} − θ_{2x²+7y²}): a_p = 2cos(πk_p/2) reads the position of p on the tick, and its projective image is the project's V₄.
- Three ears: the room hears ζ (Re r = γ/2), the body ζ_G (Re r = γ), the four-cusp cover also L(θ)².

## 12. Next

PROMPTS P21 (data for D5, D5b, M), P22 (nulls), P23 (the Koide phase as an angle of wall c), P24 (the trace formula), P25 (the same closure at the other reflective levels), P26 (rooms whose fifth vertex is a corner), P27 (the clock root as an observer), P28 (the tick in the grid), P29 (the ternary memory), P30 (the formula of the body in numbers), P31 (the angles of the loops of P).
