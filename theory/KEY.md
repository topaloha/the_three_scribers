# KEY — the key data in one place

A reference sheet, so that sessions do not have to grep for constants. Everything here is computed (T) unless it is marked. The checks that compute it are listed at the end. Created 2026-12-01; extend it by addition when a new constant becomes central.

## 0. Conventions

- Labels: T = computed or proved, S = structural reading, H = hypothesis with a rough %.
- Kronecker normalization. For a genus character χ of D = d₁d₂ (d₁ > 0 > d₂, w_D = 2): Σ_A χ(A) log(y_A^{1/4}|η(τ_A)|) = −h(d₁)h(d₂)/w(d₂) · log ε_{d₁}. This is the "quantum" of BOD.50/51. OBS.36 quotes the derivative of the genus L-function, which is twice this: L′(0) = 2h(d₁)h(d₂)/w(d₂) · log ε_{d₁} (so L₃ rings on 2a/3, while the per-class quantum is a/3).
- Bloch–Wigner D(z) = Im Li₂(z) + arg(1 − z) log|z|; Cl₂(θ) = D(e^{iθ}); Lobachevsky Λ(θ) = ½Cl₂(2θ).

## 1. The flow and the triple

- β(r) = −r(pr − q)(sr + q)/(psr² + q²), (p, q, s) = (2, 3, 7). Fixed points r₊ = q/p = 3/2, r₋ = −q/s = −3/7; branch point z₀² = r₊r₋ = −q²/(ps) = −9/14.
- Wall flows (2, m, m² − 2): m = 2, 3, 4 give the walls b, c, a, with cosh 2ℓ_m = m² − 1 = 3, 8, 15. Foci F_m = i/√(2s): i/2 (F₄), i/√14 (F), i/√28 (F₂₈).
- At m = 3: P(r) = 14r² − 15r − 9.

## 2. Walls, units, angles

- b = arsinh 1 = log(1 + √2) = 0.881373587019543; e^b = 1 + √2 = ε₈.
- c = arsinh √(7/2) = 1.384329691656787; e^{2c} = 8 + 3√7 = ε₂₈; e^c = (3 + √7)/√2.
- a = arsinh √7 = 1.700042207056670; e^{2a} = 15 + 4√14 = ε₅₆; e^a = √8 + √7.
- The walls are the regulators of the three quadratic subfields Q(√2), Q(√7), Q(√14) of L₊ = Q(√2, √7), each of class number 1: b = log ε₈, 2c = log ε₂₈, 2a = log ε₅₆.
- Chain variable z_x = tanh(x/2). Closure: z_a·z_c = z_b = √2 − 1 = e^{−b} (⟺ a* + c* = b). Kramers–Wannier: x* = log coth(x/2), sinh x·sinh x* = 1; b = b* (self-dual).
- Angles: γ = arctan √(7/2) = gd c = 61.87449°; gd a = arctan √7 = 69.29519°; gd b = 45°.
- e^{2iγ} = (2 + √−14)/(2 − √−14) = −(5 − 2√−14)/9.
- Λ(γ) = ½Cl₂(2γ) = 0.320041443913868, the Ising free energy at the CP angle. Λ(π/2 − γ) = 0.506519826485392.
- Flavour (the object, FLV.22, restored 12-11): sin θ₁₂ = (s − p)/(s + p) = 5/9 = 1 − 2 sech²c; θ₂₃ = arctan(tanh a) = ½ gd(2a) = 43.0887°, sin²θ₂₃ = 7/15; tan²θ₁₃ = 25/1109; δ_PMNS from room 33: tan²δ = 11/3, sin²δ = 11/14 (branch open); CKM: γ = gd c, 2β = gd b.

## 3. Fields, ideals, points

- K = Q(√−14), d_K = −56, Cl(K) = Z/4 = ⟨[𝔭₃]⟩. Reduced forms: [1, 0, 14], [2, 0, 7], [3, ±2, 5].
- (2) = 𝔭₂², (7) = 𝔭₇², (3) = 𝔭₃𝔭₃′; (√−14) = 𝔭₂𝔭₇; [𝔭₂] = [𝔭₇] = [𝔭₃]².
- Elements:
  - w = 2 + √−14 = 𝔭₂𝔭₃², norm 18. This is the tick element, with arg w = γ.
  - α = 5 + 2√−14 = 𝔭₃⁴ (norm 81), with w² = −2ᾱ.
  - 7 + √−14 (norm 63, arg = π/2 − γ).
  - 1 + √−14 (norm 15 = cosh 2a).
- Genus field G = Q(√2, √−7). Hilbert class field H = Q[t]/(t⁸ + 4t⁶ + t⁴ − 6t² + 4): dihedral of order 8 over Q, disc 2¹²·7⁴, h(H) = 1 (certified). Two primes each over 2 and 7, with e = f = 2.
- Points:
  - observer F = i/√14 (D = −56);
  - flavour corner P₇ = (1 + i/√7)/4 (Q(√−7)), with d(F, P₇) = a;
  - third landmark L₃ = i√(3/14) (D = −168).

## 4. The curve E = X₀(14) = 14a1

- [1, 0, 1, 4, −6], j = 9938375/21952, Δ = −2⁶·7³, Tamagawa c₂ = 2, c₇ = 3, modular degree 1.
- a_p for p = 2, 3, 5, 7, 11, 13: −1, −2, 0, 1, 0, −4. E is nonsplit multiplicative at 2 and split multiplicative at 7.
- E(Q) = Z/6 = ⟨P⟩: P = (9, 23), 2P = T₃ = (2, 2), 3P = (1, −1) (the 2-torsion point), 4P = (2, −5), 5P = (9, −33). E[3] = ⟨T₃⟩ ⊕ μ₃.
- Periods: Ω⁺ = ω₁ = 1.981341956066883, ω₂ = 0.990670978033442 − 1.325491239682487i.
- L-values:
  - L(E, 1) = 0.330223659344481;
  - L(E⁽⁻⁵⁶⁾, 1) = 0.708504869723161;
  - L(E⁽⁸⁾, 1) = 2.101530499476467;
  - L(E⁽⁻⁷⁾, 1) = 1.001977195769877;
  - L(E/H, 1) = 2.184397292082662065, isogeny invariant.
- Over H: E(H)_tors = Z/12 × Z/2. The observer point φ(F) has order 12, and 2φ(F) = φ(0) has order 6.
- The tones count the branch points of the room's three Atkin–Lehner quotients: 0 for w₂ (the egg, genus 1), 4 for w₇ (the flavour corners, halves of 2P), 4 for w₁₄ (the observer's orbit, the halves of 5P = φ(0)); measured from the odd tones 0.0025, 3.99995, 3.99665 (BOD.74).
- The bit is the door: the full codec of X₀(14) carries Selberg's term −g(0)·ln 2 at each of its four cusps (fitted −4.0000778); the Atkin–Lehner channels carry none. The old gap's s₀ and ln 2 are the two factors of this term, g(0) = s₀ at σ² = 3 (BOD.75).
- The parity channel: the vertical mirrors s₀ (from F) and s₄ (from R) reach the door with regularized lengths ½ ln 14 and ½ ln 28, whose difference is the room's own ½ ln 2; each mirror end adds ⅛∫g(u)tanh(|u|/4)du, whose bracket ψ(1 + ir) − ψ(½ + ir) is the door's bit in duplication form (BOD.76).
- The keys (BOD.77). P_k has a real oval only for k > 8 (the massive triangular Laplacian); the class 14a sits at k = 7, 1, −8, −8/7; the room is a metal (Fermi line E = 2√2); the KOS slope at zero field is (1, 1). The observer's halves mod p: 4 at x² + 14y², 0 at 2x² + 7y² (the Rédei symbol [8, −7, p]). Weber: log g_n = (2/h(D))Σ h(d₁)h(d₂)/w(d₂)·log ε_{d₁} over the channels whose odd member is inert at 2; b is heard in g_{2m} ⟺ m ≡ 3 (mod 8); 12 log g₄₆₂ = 3 log ε₂₁ + 3 log ε₄₂ + 3 log ε₇₇ + log ε₁₅₄; g₁₄² + g₁₄⁻² = e^b.
- The note (BOD.78).
  - Arm law: ord[𝔭_ℓ] = 4v for m = ℓ^v with R = 2(m² − 2) squarefree (12/12). It is false for composite m (m = 15 gives 32).
  - The ladder: (2 + √−R)² = 2(4 − q² + 2√−R), and [𝔭₂] = [𝔪]² on every rung.
  - H₋₅₆ breaks the Frobenius type exactly at the index primes 11, …, 53; Weber's u never does.
  - [2, 0, 7] acts on b's channel u₂ by +1.
  - G₃₃ = ε₃^{1/4}ε₁₁^{1/12}.
  - The simple-ratio CKM triangle exists (cos γ = 31/99) and fails on β (+3.1σ).
- The core (BOD.79). P is the halving quartic of φ(0) = (9, −33), with L/Ω = 1/6. The arm [m, 4, 2m] has order 4 in Pic(Z[√−2(m² − 2)]) for every odd m ≤ 401; at m = 45 the primes have order 36 there. j(flow) = 1728 against j(P) = 432/7. ζ₁₆ ∉ Q(E[8]).
- The Fricke observer (BOD.80).
  - T = ½φ(0), and |Cl/S| ≤ 4. S = 1 at 14, 33, 46, 17, 139; S = ⟨[𝔭₂]⟩ at 94, 158, 62; |S| = 8 at 446, with the arm inside.
  - x(φ(F)) = 4 + 4√2, 1 + √2, √2 − 1, 1 + 2√2 at q = 5, 7, 9, 15, that is x(φ(0)) ± √b with b = 32, 2, 2, 8.
  - The law: H ⊂ Q(E[2^{k+1}]) ⟺ G ⊂ Q(E[2^{k+1}]) and S ∩ Cl² = 1 (188/188 below 500).
  - Room 33: the arc (11, 1, 1) is not a mirror, and cos² = 1/3 at both of its ends.
- The second pointers (BOD.81). Room 14: w₇ pins its fixed points to P + E[2] (R ↦ P = (9, 23), the D = −28 point ↦ 4P, P₇ ↦ P + e over Q(√−7)), no class group. Room 33: the cusps 1/3, 1/11, 0 ↦ (0, 0), (−4, 2), (11/4, −11/8) = E[2]; w₁₁ pins its fixed points to ½(0, 0) over Q(√−11); Cl(−44) = Z/3 silent; E(Q(i, √−3, √−11))_tors = (Z/4)².

## 5. The isogeny class over H (the ghost map)

| curve | a-invariants | role | hexagon k | T(Q) | T(H) | Ш_an(H) | ghosts over H |
|---|---|---|---|---|---|---|---|
| 14a1 | [1,0,1,4,−6] | the room X₀(14) | 7 (gapless) | 6 | 24 | 1 | none at 2, 3 (T without BSD) |
| 14a4 | [1,0,1,−1,0] | E″, E″/⟨(0,0)⟩ = 14a1 | 1 (gapless) | 6 | 24 | 1 | — |
| 14a2 | [1,0,1,−36,−70] | egg E/⟨3P⟩ = X₀(14)/w₂ | −8/7 (μ² = 1/7) | 6 | 12 | 4 | Ш[2] = (Z/2)², coin = [3 + √2] = [2 ∓ √−14] one class; born at H |
| 14a6 | [1,0,1,−11,12] | E″/⟨2-torsion⟩ | −8 (μ² = 7) | 6 | 12 | 4 | not descended |
| 14a3 | [1,0,1,−171,−874] | E/⟨2P⟩ | — | 2 | 8 | 9 | Ш[3] = ⟨[1 + √2], [3 + √2]⟩ mod cubes; born in Q(√2) |
| 14a5 | [1,0,1,−2731,−55146] | E/⟨P⟩ | — | 2 | 4 | 36 | Ш = (Z/2)² × (Z/3)², coin in both; 3-part born in Q(√2), 2-part at H |

- Hexagon dictionary: P_k = (1 + x)(1 + y)(x + y) − kxy. The honeycomb Bloch matrix [[μ, f], [f̄, −μ]], f = 1 + x + y, gives k = E² − μ² − 1; P_k is gapless iff −1 ≤ k ≤ 8.
- Proven over H for the room: rank E(H) = 0, Ш(E/H)[2^∞] = Ш(E/H)[3^∞] = 0. Open: Ш(E/H)[p] for p ≥ 5 (Ш_an = 1).
- The room hears the coin at 7. 1 + √2 is a local cube at the places over 2 and not at those over 7.

## 6. The Weber table of the walls (Kronecker limit formula)

- A genus character (d₁, d₂) of D = d₁d₂ hears the wall of d₁ (8 → b, 28 → c, 56 → a) with quantum h(d₁)h(d₂)/w(d₂) · log ε_{d₁}.
- Each D hears at most one wall. Its 2-adic prime discriminant picks the wall: 8 → b, −4 → c, −8 → a.
- The finest quantum of every wall is log ε/6, heard through Q(√−3).

| n | D | field | wall, quantum | single-point identity |
|---|---|---|---|---|
| pq = 6 | −24 | Q(√−6) | b/6 | f₁(√−6)⁶ = 4 + 2√2 = 2√2·e^b |
| ps = 14 | −56 | K (the room) | b/2 | \|η(i√14)η(i√(7/2))/η((1 + i√14)/3)²\| = 2^{1/4}e^{−b/2}/√3 |
| qs = 21 | −84 | Q(√−21) | c/3 | f(√−21)·f(√(−7/3)) = √2·e^{c/3} |
| pqs = 42 | −168 | Q(√−42) | a/3 | \|η(τ)η(6τ)/(η(2τ)η(3τ))\| = e^{−a/3} at τ = i√(7/6) |

- More level-42 units at −168: √2·e^{a/3} = |η(τ)η(7τ)/(η(2τ)η(14τ))| at τ = i√(3/14) = L₃; √3·e^{a/3} = |η(τ)η(7τ)/(η(3τ)η(21τ))| at τ = i√(2/21).
- The triple point Q(√−462) (D = −1848 = 8·(−231)) hears only b, with quantum 6b = h(−231)/2·b.
- The triple point as one class (BOD.61): Cl(Q(√−462)) = the eight ambiguous classes [Q, 0, 462/Q]; [𝔭₂𝔭₇] = [𝔭₃𝔭₁₁] = [14x² + 33y²], so 14a and 33a have the same genus root numbers (++−−++−−). The quark room vanishes to order 2 in the b-channel (8, −231) (E₁₄^(−231) of rank 2), the lepton room in (21, −88).
- Listeners with |D| ≤ 200: −24 (b/6), −56 (b/2), −84 (c/3), −88 (b/2), −120 (b), −152 (b/2), −168 (a/3), −184 (3b/2).

## 6a. Gross points of 14a1/K (BOD.52)

- Root numbers: ε₂(E_K ⊗ χ) = χ(𝔭₂), ε₇ = −χ(𝔭₇). B_{7,∞} with Eichler level 2 for χ(σ²) = 1, B_{2,∞} with Eichler level 7 for χ(σ²) = −1.
- B_{7,∞}: maximal order Z⟨1, i, (1 + j)/2, (i + k)/2⟩ (i² = −1, j² = −7). Eichler level 2: two classes, weights (1, 2), Gross points (1, 2, 1, 2).
- B_{2,∞}: Hurwitz order. Eichler level 7: two classes, weights (3, 3), Gross points (1, 1, 2, 2).
- Gross sums (trivial, quartic, genus, quartic′): on B_{7,∞}, −2, 0, 6, 0; on B_{2,∞}, 0, 6(1 + i), 0, 6(1 − i).
- L(E/K, χ, 1) = (Ω⁺Ω⁻/(4√56))·|P_χ|²/⟨v, v⟩. L(E/K, 1) = 0.2339651, L(E/K, χ_genus, 1) = L(E/K, χ_quartic, 1) = 9·L(E/K, 1), L(E/H, 1) = 3⁶L(E/K, 1)⁴.
- The 2-ghosts of the egg and of E/⟨P⟩: [1 + √2] = [f₁(√−14)²/√2] and [π], π⁴ + π² + 2 = 0.
- The observer unit u(F) = √2/f₁(√−14)² (u + 1/u = 1 + √2, −log u(F) = L′(0, χ₄) = 0.6329743192): [u(F)] = [1 + √2] exactly in H*/H*². The half-marks φ(F) + E[2] are visible Kummer classes. Neither is [π].

## 6b. Ghost fields and the ray class group of conductor 𝔭₇ (BOD.53)

- u-model of 14a1: y² = u(u² + 13u + 128), u = 4(x − 1); 2-torsion u = 0, e₁,₂ = (−13 ± 7√−7)/2; δ(R) = [u(R)], δ((0,0)) = [128]. E(H)_tors = Z/12 × Z/2; visible image δ(E(H)) has rank 2 and contains [−1], [√2].
- Ghosts: [1 + √2] = [u(F)] and [π], π² = z = (−1 + √−7)/2 (norm 2). Both fixed by Gal(H/Q) modulo visible. The π-torsor has its point over H(√π) = H(z^{1/4}).
- Wall field H(√7) = H(i) = H(√−2) = H(√14): E_tors = Z/12 × Z/2, analytic rank 2 from P_c (u = 64/9, from (448/9, 21952/27) on y² = x(x² + 91x + 6272)) and P_a (u = 3200/9, from (44800/9, 9658880/27) on y² = x(x² + 182x + 25088)); both ψ-images; ghosts survive.
- Half of (e₁, 0): x-field H((−7)^{1/4}) ([e₁] = [−1], e₁(e₁ − e₂) ≡ √−7), full field degree 32 over Q, E_tors = Z/12 × Z/4; ghosts survive.
- Flavour corner: φ(P₇) = (−(3 + √−7)/2, 2 − √−7), order 6 in E(Q(√−7)) = Z/6 × Z/2, u = −2(5 + √−7), δ = [(1 + √−7)/2] = [−π̄²]; [π²], [−2] ∉ δ(E(Q(√−7))).
- Cl_{𝔭₇}(K) = Z/12; ray class field M = H(2cos 2π/7), Gal(M/Q) = D₄ × Z/3; classes of (1), (2), (3) = 0, 4, 8 (Rogers–Selberg η_{7,1}, η_{7,2}, η_{7,3} at F).
- L′(0, χ) = −2 Σ_𝔠 χ(𝔠) log|g(1; 𝔭₇𝔠^{−1})| for primitive χ of conductor 𝔭₇; Σ log|g| = log 7; quartic block = log u(F) (Euler factor 2); genus block 0 (b silent); λ-blocks: L′(0, λ)L(0, λχ₋₅₆), L(0, λχ₋₇)L′(0, λχ₈); quartic ⊗ λ: L′(0, ρ⊗λ) = 2.0818661128 ± 3.0181461373i (k = 1, 5 of Z/12).
- log|η_{7,a}(F)| = −0.4663536772, 0.1842692708, 0.4520747841 (a = 1, 2, 3); Σ = ¼ log 7 + ½ log u(F).
- Silence rule: genus block (d₁, d₂) at ramified 𝔭 | d₂ is silent iff χ_{d₁}(p) = 1. At 𝔭₇: b, c, a all silent. b silent at every conductor supported on {2, 7}.
- L(E⊗ρ, 1) = L(E⊗χ₂₈⊗ρ, 1) = 2.1056856366902993882 (conductors 43904, 351232; at s = 2: 1.35241, 1.06562). Ratio over curves: 1 (14a1, 56b), 2 (49a), 0 (21a, 56a). Over 266 classes R ∈ {1/2, 1, 2} in 67 of 74 nonzero cases, also 1/18, 9, 3/2, 1/3, 3/4; not local (BOD.54).

## 6c. The Cassels–Tate plane and the two generating points (BOD.54)

- Ш(egg/H)[2^∞] = Ш(egg/H)[φ̂] = ker(φ̂_*) = {0, [1 + √2], [π], [π(1 + √2)]}, unconditional; Cassels–Tate pairs any two distinct nonzero classes to ½.
- E(H) = ⟨φ(F), φ(P₇)⟩ = Z/12 × Z/2; 6φ(F) = 3P = (1, −1); 2φ(P₇) rational 3-torsion; 3φ(P₇) = (e_i, 0).
- Gross weights: B_{7,∞} level 2: (1, 2), mass 3/2; B_{2,∞} level 7: (3, 3), mass 2/3. Mass numerators 3, 2 = |E(Q)[3]|, |E(Q)[2]|. L(E/K, genus, 1)/L(E/K, 1) = ((1 + 2)/(1 − 2))² = 9 = L(E⊗ρ, 1)/L(E/K, 1).
- Brandt cusp vector angles: cos² = 1/3 (B_{7,∞}), 1/2 (B_{2,∞}).
- Δ > 0 in 14a: 14a2 (egg), 14a6, 14a5. Atkin–Lehner signs: 14 (w₂, w₇) = (+1, −1); 20 (w₄, w₅) = (−1, +1); 36 (w₄, w₉) = (−1, +1). Translation quotients: 14a2, [0,1,0,−1,0], [0,0,0,−15,22], all Δ > 0.
- H(√π)/K not Galois; conductor of H(√π)/H = 𝔓⁵𝔓′² over 2 (norm 2¹⁴); disc H(√π) = 2³⁸7⁸.
- Cl(Q(√−33)) = (Z/2)² (the lepton room) against Cl(Q(√−14)) = Z/4.

## 6d. Kernels, the special value, the band (BOD.55)

- U₂ = a₂ = −1 on 14a; U₂ − 1 = −2 = −φφ̂; on Ш(egg/H): ker(U₂ − 1) = ker[2] = ker φ̂ (the plane); on E′(H) = Z/6 × Z/2: E′(H)[2] order 4.
- L(E,1)/Ω⁺ = 1/6; G = a₂L(E,1)/Ω⁺ = −1/6; G₂ = 2G(1+G)/(1−G)³ = −60/343. Twists L/Ω: −7: 1, 8: 3, −8: 1, −4: 1, −56: 2, 28: 0, 56: 0.
- (M_P/m_p)² = 1.693150·10³⁸ (CODATA 2022); 2^127/(M_P/m_p)² = 1.0048793 (217σ of G).
- DOS of A = x + 1/x + y + 1/y + x/y + y/x at A₀ = k − 2: Ω_re(C_k)/(4π²) for 0 < k < 8; Ω(7) = Ω⁺(14a1).
- Coin partners: 2-part π = √z, z = (−1 + √−7)/2 (2 = zz̄); 3-part 3 + √2 (7 = (3+√2)(3−√2)), on E/⟨2P⟩.
- Lehmer pair √2 ± √−7: u₁…u₁₀ = 1, 1, −1, −10, −71, 19, 791, 620, −2159, −7739.
- RS complex blocks at F: phases −75.290°, −57.881°, +55.403°; cubic orbit sum −163.531°.

## 6e. The hexagon pencil as the Γ₁(6) family (BOD.56)

- P_k = (1 + x)(1 + y)(x + y) − kxy: model [2 − k, −3, −2, 3, −1], Δ = k³(k + 1)²(k − 8); I₃ (0), I₂ (−1), I₁ (8), I₆ (∞).
- Monodromy (base 3 + 2.5i): M₋₁ = [7, 18; −2, −5], M₀ = [7, 12; −3, −5], M₈ = [1, 0; −1, 1], product [1, −6; 0, 1]; conjugate of Γ₁(6).
- k(τ) = 8η(2τ)⁹η(3τ)³/(η(τ)⁹η(6τ)³), j(E_{k(τ)}) = j(τ); k(∞, 1/2, 1/3, 0) = 8, 0, −1, ∞; k(τ)k(W₂τ) = −8.
- Band (Re τ = 1/2): Ω_re = (π/√3)·η(τ)⁶η(6τ)/(η(2τ)³η(3τ)²); DOS = Ω_re/(4π²).
- Egg local data: c₂ = 1 (I₃), c₇ = 6 (I₆); X₀(14): c₂ = 2 (I₆), c₇ = 3 (I₃).
- τ_room = 1/2 + 0.66898661062711717300 i (= Ω_im/Ω_re), q_room = −0.0149451739705875; τ_egg = W₂τ_room = 0.3138533147175207 + 0.0781912297724739 i.
- E₃ = Σ_N (Σ_{d|N} ψ(d)(N/d)²) qᴺ = f·Dk/72 (ψ = χ₋₃ on odd d).
- Free energy: m(P₇) = 6L′(14a1, 0) = (21/π²)L(14a1, 2) = 1.364887338074106647; L′(14a1, 0) = 0.2274812230123511079; L(14a1, 2) = 0.6414713370879686799.
- Zero hour m(P₈) = 5L′(χ₋₃, −1) = 1.6153297360972525705; echoes at the room −0.2504423980231459. m(P₁) = L′(E,0), m(P₋₈) = 10L′(E,0).

## 6f. The complex free energy and the charge (BOD.58)

- F(τ) = 5Cl₂(π/3)/π − iπ + (6√3/π)[Ẽ − 2πiτ·DẼ], Ẽ = Σ E₃,N qᴺ/N², DẼ = Σ E₃,N qᴺ/N; Re F = m(P_k), Im F = −πN(k).
- F′(k) = −(i√3/6)τf(τ) = −(i/2π)τΩ_re; Im τ = m′(k)/(2πρ(k)); F(τ + 1) − F(τ) = 2πi(1 − N(τ)).
- F(τ_room) = 1.364887338074106647 − 2.990818228063496028 i; N(7) = 0.95200700977129791206309963056; N(1) = 0.47600350488564895603154981528 = N(7)/2.
- τ₁ = (τ₇ + 1)/3, t₁ = 0.22299553687570572433; rational marked 3-isogeny pairs (k′, k) = (s³, s(s² + 2s + 4)/(s² − s + 1)).
- Cusps: N(−1, 0, 8) = 0, 1/4, 1; m(P₋₁, P₀, P₈) = 2, 0, 5 × L′(χ₋₃, −1) = 0.3230659472194505141.
- Π c_p(E₁, E₇, E₋₈, E₋₈/₇) = 2, 6, 2, 6 against r = 1, 6, 10, —. σ = r/6: 1/6, 1, 5/3; egg σ = 0.5708710362300623.
- D-coordinates /(2πL′): 14a4 (−5/18, 1/9); 14a6 (8/9, 7/9); 14a1 (−0.6189856706922291, −0.3810143293077709); 14a2 (0.0949283534611457, 0.4759426827689166).
- Level set: m(P_k*) = 6L′ at k* = −2.51301847088562511175 (the only zero of F − 6L′); L(E_k, 1) = 0 at k = 2/3, 7/3, 13/2.

## 6g. The complex regulator, the observer, the qubit (BOD.59)

- Real types: 14a1, 14a4: Δ < 0, rhombic, 2-division field Q(√−7); 14a2, 14a6: Δ > 0, rectangular, 2-division field Q(√2).
- Observer: φ(F) = ω₁/12; x⁴ − 36x³ − 18x² − 116x + 233 = 0; field x⁴ − 2x³ + x² − 2x + 1 ⊂ H (disc −2⁶·7); 2φ(F) = 5P = (9, −33); Heegner classes reached: 1, σ, σ³.
- D-coordinates /(2πL′): D(φ(F)) = 0.5524151025050440443; orbit sum 1/4 + ε/2; ε = 0.11898567069222914587; room ½ ± ε; egg −½ + 5ε, 4ε.
- Circle part at the room: Θ(1/12) = 0.0071584798119234, Θ(7/12) = −0.0073520217505178; Θ(1/6) + Θ(1/3) = (π/6)(1 − 2Ψ).
- Theta-null Bloch vectors: room (0.6709, 0.6709, 0.3159); egg on the equator; observer (0.99994, 0, 0.0112).

## 6h. The boundary at 7 and the theta refinement (BOD.60)

- 7-adic components (P..5P): room I₃ 2/3, 1/3, 0, 2/3, 1/3; egg I₆ 5/6, 2/3, 1/2, 1/3, 1/6; 14a4 I₁ 0; 14a6 I₂ 1/2, 0, ….
- B₃(x) = x³ − (3/2)x² + (1/2)x: B₃(1/6) = 5/108, B₃(1/3) = 1/27, B₃(1/2) = 0, B₃(2/3) = −1/27, B₃(5/6) = −5/108.
- D/(2πL′) = I + κB₃(a₇)ε: room κ = 27, I = −½, −½ (P = (9, 23)); egg κ = −108, I = −½, 0 (P = (−4, 5)); ε = 0.1189856706922291458687238134800663808.
- Cubic twist of conductor 98: L(E⊗χ, 2) = 1.2118280972806678576 + 0.0790865268548753128 i, L(E⊗χ, 1) = 1.2944888240090061360 + 0.0821484998761315794 i, root number 0.9919779164085226517 + 0.1264112865127400185 i.
- Classes of Ш(egg/H)[2] born in: coin Q(√2); π Q[t]/(t⁴ − t³ + t + 1) (over Q(√−7)); coin·π only H.

## 7. The Z/4 family

- Orders Z[√−N] with Pic ≅ Z/4: N = 14, 17, 20, 32, 34, 36, 39, 46, 49, 52, 55, 63, 64, 73, 82, 97, 100, 142, 148, 193. The list is complete, and the largest is 193.
- Maximal orders: 14, 17, 34, 46, 73, 82, 97, 142, 193.
- Observers of order 12: N = 14, 20, 36 (the genus-one X₀(N) with torsion Z/6). All three are closed with Ш_an = 1; only 14 is maximal.

## 8. Volumes and the Bloch group of K

- ζ_K(2) = 1.917214575866412.
- V = 56^{3/2}ζ_K(2)/(4π²) = 20.351340750073476 (the Bianchi volume). V₇ = 7^{3/2}ζ_{Q(√−7)}(2)/(4π²) = 0.888914927816353.
- S = {2, 3, 7}: the S-unit equation has 19 classes, 6 non-real, odd wedges of rank 3, and every relation has D = 0. The pqs-part of B(K) is torsion.
- S = {2, 3, 5} and S = {2, 3, 7, 13}: the D-values of the relations generate 6V·Z. The shortest relation found for {2, 3, 5} has 31 members.
- Λ(γ) = ½D(w/w̄). It has no linear relation with V (PSLQ, 10⁸, 120 digits).

## 9. Checks

- `checks/bod49_family_descent.py` (+ `bod49_lib.gp`): the family up to 200 from newforms; full 2-descent over H; the egg's ghosts.
- `checks/bod50_descent3_wall_a.py` (+ `bod50_lib.gp`): the 3-descents over H; the 3-ghosts in Q(√2); the finite family; level-42 CM units; d(F, P₇) = a; PSLQ; the Bloch group of K.
- `checks/bod51_weber_ghosts.py` (+ `bod51_lib.gp`): the Weber table of the walls; the ghosts of E/⟨P⟩ and of the egg.
- `checks/bod52_gross_rs.py`: Gross points on both definite algebras; Rogers–Selberg mod 7 at CM points; the two 2-ghosts.
- `checks/bod53_ghost_fields_ray7.py`: the ghosts over H(√7) and the flavour-half fields; φ(P₇); Rogers–Selberg over Cl_{𝔭₇} = Z/12; Q(√−21) at 𝔭₇; the equal central values and their null test.
- `checks/bod54_cassels_tate_harnack.py`: the Cassels–Tate plane; E(H) from two points; real topology and Atkin–Lehner signs at 14, 20, 36; the field of the second ghost; the 9 from Gross weights; Brandt angles; the ρ⊗λ lattice test; R not local.
- `checks/bod55_kernels_dos_lehmer.py`: kernels on the egg; G, G₂ from the special value; DOS = period on the band; Lehmer numbers; the two splittings; the Planck ratio.
- `checks/bod56_monodromy_level6.py`: the hexagon pencil as Beauville's Γ₁(6) family; monodromy matrices; Hauptmodul; the band period as a weight-1 form.
- `checks/bod57_room_egg_free_energy.py`: room and egg on X₀(6); W₂; E₃ = f·Dk/72; the free energy 6L′(14a1, 0).
- `checks/bod58_complex_free_energy_charge.py`: the complex free energy F = m − iπN; F′ = period ω₂; Tamagawa test; N(7) = 2N(1) on the 3-isogeny; zeros and the level set.
- `checks/bod59_regulator_observer_qubit.py`: real types and 2-division fields; the observer φ(F) = ω₁/12; ε where 3 | c₇; the F₂² plane and its refinements; the torus qubit.
- `checks/bod60_theta_refinement_boundary7.py`: the B₃ boundary law at 7 and on the pencil; ε against twisted L-values; the theta refinement of Cassels–Tate and the fields of origin of the Ш classes.
