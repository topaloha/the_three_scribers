# Couplings of the three tones of the Bianchi kaleidoscope are central L-values of the Fano field
 
Note, 2026-10-11. Labels: T — computed or proved; S — structural reading; H — hypothesis.
 
## 1. Setting
 
P is the fundamental domain of B̂i(14) = O⁺(L), L = U ⊕ ⟨−1⟩ ⊕ ⟨−14⟩, a Coxeter polyhedron with nine walls. It has two cusps, ∞ and p = 1/3 − i√14/3 (the class [𝔭₃]). Its volume is
 
  vol P = vol(PSL₂(O_K))/8 = 56^{3/2}·ζ(2)·L(2, χ₋₅₆)/(32π²) = 2.543918, where K = Q(√−14).
 
The three tones are the CM Maass forms of the quadratic extensions L_a = K(i), L_b = K(√2), L_c = K(√7) of K. They are the three quadratic subfields of the biquadratic extension M = Q(i, √2, √7) over K, and M is the Fano field of the corpus. The unramified characters are χ_x((α)) = (|σ₂α|/|σ₁α|)^{i r_x} with r_x = π/ℓ_x. The lengths ℓ_x are logarithms of units of M⁺ = Q(√2, √7):
 
  e^a = 2√2 + √7,  e^b = 1 + √2,  e^c = (3 + √7)/√2,  Reg M⁺ = 4abc.
 
- b has level 1 and is invariant under all nine walls (a singlet).
- a and c have level 𝔭₂² and span triplets Y_a, Y_c of O_h = S₄ × Z₂ = B̂i(14) mod 4.
## 2. Method (T)
 
The cubic overlaps I_xyz = ∫_P b·(x·y) dμ, with dμ = dx dy dt/t³, are computed by:
- isoparametric second-order tetrahedra (Gauss-6 rule) on P minus a small cap at p;
- the Fourier series at the cusp p (344 modes, accuracy 10⁻⁷) wherever τ ≥ 1;
- the exact cap integral in the p-chart.
Controls:
- vol P agrees with the formula above to 10⁻⁶;
- ⟨Y_a, Y_c⟩ = 3·10⁻⁶ (exact value 0);
- ⟨b, 1⟩ = 10⁻⁷ (exact value 0).
The L-functions are those of Hecke characters of M, computed with PARI gchar. Each identification is checked against the theta coefficients and against the lift through the norm, to 38 digits.
 
## 3. Results
 
Normalised couplings g_xyz = √vol·I_xyz/(‖b‖‖x‖‖y‖):
 
| triple | g | Λ(½, b×x×y) |
|---|---|---|
| b b b | 0.75386 | Λ(½, AI χ_b³)·Λ(½, π_b)³ = 4.66119·10⁻⁶ · 0.693281³ |
| b c c | 0.46574 | Λ_M(½, χ_bχ_c²)·Λ_M(½, χ_b) = 0.0178866 · 0.0407617 |
| b a a | 0.24440 | Λ_M(½, χ_bχ_a²)·Λ_M(½, χ_b) = 0.0418290 · 0.0407617 |
| b a c | −0.016766 | Λ_M(½, Ψ)·Λ_M(½, Ψ̄) = (−0.00165936)² |
 
Here Ψ = χ_aχ_bχ_c on M. Its parameters at the four complex places of M are the four combinations ½(±r_a ± r_b ± r_c) with sign product −1; Ψ̄ carries the other four. All root numbers are +1. The adjoint values are
 
  Λ(1, Ad x) = Λ_K(1, ω_{L_x/K})·Λ_{L_x}(1, χ_x/χ_x^σ), equal to 2.512804, 0.862281, 0.0122940 for a, c, b,
 
with L(1, ω_{L_x/K}) = (π/√14)·{a/2, b, c}.
 
Theorem-level check (T): with global norms, all four couplings satisfy
 
  |I|²/∏‖φᵢ‖² = (2/√|d_K|)·Λ(½, π₁×π₂×π₃)/∏Λ(1, Ad πᵢ).
 
The deviations are 4·10⁻⁶ (bbb), 5·10⁻⁶ (baa), 1·10⁻⁵ (bcc) and 2·10⁻⁵ (bac). The local factor at 𝔭₂ equals 1.
 
Norms (T). On our component the norms follow Rankin–Selberg: ‖Y_a‖²/‖Y_c‖² = L(1, Ad a)Γ_a/(L(1, Ad c)Γ_c) with Γ = πr/(1 − e^{−2πr}), giving 0.7753524 against 0.7753502. The singlet obeys ‖b‖²/‖Y_a‖² = ½·(the same expression for b and a).
 
Components (T, two independent checks). π_b ⊗ ξ ≅ π_b, where ξ is the genus character. Hence b vanishes on the second component of the adelic quotient, and the integral over P is the global trilinear form. The tones a and c are not ξ-dihedral and carry exactly half of their norm on the second component.
 
## 4. Two arithmetic facts found on the way (T)
 
Class field of M. Cl(M) = Z/2. The Hilbert class field is H_M = M·H_K = M(√(2√2 + √7)) = M(e^{a/2}), given by x¹⁶ − 7x¹² + 16x⁸ − 7x⁴ + 1. It has Galois group C₂ × D₄ over Q. Neither e^{b/2} nor e^{c/2} lies in H_M.
 
Adjoint of a half-tone. The half-harmonics F_a, F_c (ray characters of conductor 𝔓₂² and frequency r/4; the sextets of the corpus) satisfy
 
  Ad π_{F_x} = ω_{L_x/K} ⊕ π_x^{(t)},
 
where π_x^{(t)} is the integer tone twisted by a class character; on our component it is the same function. So F ⊗ F̃ = 1 ⊕ ω ⊕ (integer tone of the same field).
 
## 5. Reading
 
- (S) The map P has no free coupling constants. Every cubic coupling equals (2/√|d_K|) times a central L-value of the Fano field, divided by the adjoint values. The adjoint values play the role of normalisations and the central values the role of interactions.
- (S) The mixing of the two triplet sectors through the singlet is suppressed: ε = g_bac/√(g_baa g_bcc) = −0.0497. The cause is arithmetic, not symmetry. The central value of the character in which all three tones enter at once is small, |L_M(½, Ψ)| = 0.175, against 1.66, 4.28 and 16.3 for the diagonal ones. This is the precise form of the "resonance of three sectors": one character of M seen through three quadratic windows.
- (S) b, the tone of the genus field, lives only in our component. a and c are shared equally with the antipodal component.
- (S) An integer tone is the "meson" of its half-tone (frequencies add: π/a = 2·π/(2a)).
- (T) Linear formula. For the three lines through K the coupling is linear in the central value, sign included:
  g(b, a_j, c_m) = √(vol·8/√56)·Λ_M(½, χ_bχ_a^jχ_c^m)/√(Λ(1, Ad b)Λ(1, Ad a_j)Λ(1, Ad c_m)).
  This was checked by quadrature on the third harmonics a₃, c₃. The values g(b, a₃, c) = −0.002135, g(b, a, c₃) = +0.000977 and g(b, a₃, c₃) = +0.005710 agree in modulus with the L-values, and their signs agree with the signs of Λ_M (4 of 4 triples). The seesaw reading: the quadric N(x_a) = N(x_b) = N(x_c) is parametrised by M^×, so the trilinear form is a Hecke integral of Ψ.
## 6. Light, the Frobenius dictionary and matter–light coupling (added 2026-10-17)
 
Frobenius dictionary (T). Each tone field is K with the Frobenius of one type of elliptic curve over F₂ adjoined (|π|² = 2):
 
  L_b = K(τ₇) (a = ±1, ordinary), L_a = K(1 + i) (a = ±2, supersingular), L_c = K(√−2) (a = 0, supersingular).
 
In each L_x the ideal 𝔭₂O_{L_x} is principal (PARI; a generator of norm 4). K is the only imaginary quadratic subfield of M that is not a Frobenius field over F₂; there [𝔭₂] is the class of order 2.
 
Light as the zeroth rung (T). The singlet ladder is b_k = AI_{L_b/K}(χ_b^k). At k = 0, AI(1) = 1 ⊞ η is the Eisenstein series, so the scattering determinant of the two cusps is det S(r) = Λ_{L_b}(ir)/Λ_{L_b}(1 + ir), with ζ_{L_b} = ζ·L(χ₋₇)L(χ₈)L(χ₋₅₆). The zeroth rungs 1 ⊞ ω_a and 1 ⊞ ω_c are ramified at 𝔭₂ and do not live on P. The central character of x_k is ω_x^{k+1}, and ω_aω_bω_c = 1. Hence only odd k live on P, and a triple (b_k, a_j, c_m) is admissible iff k ≡ j ≡ m (mod 2). A resonant triple of the singlet ladder (k ± m ± n = 0) is never admissible.
 
Time delay and exchange phase (T). The Wigner time delays of the two channels are exact sums of width-½ Lorentzians over the zeros: τ₊(r) = Σ 1/(¼ + (r − γ)²) − 2/(1 + r²) over the zeros of ζ and L(χ₋₅₆), and τ₋(r) = Σ 1/(¼ + (r − γ)²) over the zeros of L(χ₋₇) and L(χ₈). The check up to r = 47 has residual 2·10⁻⁴. The exchange phase is a pure prime sum, Δ(r) = 8 Σ_q Σ_{k odd} sin(k r ln q)/(k q^k), over q = 3x² + 2xy + 5y². These are exactly the primes with Frob_q: γ ↦ γ + π, the primes on which b is silent, and the primes with #X₀(14)(F_q) ≡ 6 (mod 12).
 
Matter–light coupling (T, Rankin–Selberg unfolding over the two cusps; L-function identities checked to 10⁻³⁷). The cusp of class 𝔞 has the torus lattice 𝔞⁻²: x² + 14y² at ∞ and 2x² + 7y² at p. With w = ½ + ir/2 and a common zero-free factor C(r):
 
  ⟨|b|², E⁽⁺⁾(·, ir)⟩ = C(r)·ζ_G(w)L_G(w, χ_b²)/ζ_K(1 + ir),
  ⟨|b|², E⁽⁻⁾(·, ir)⟩ = C(r)·L_G(w, ψ)L_G(w, χ_b²ψ)/L_K(1 + ir, η).
 
Here G = L_b, and ψ is the class character of G, with L_G(s, ψ) = L_K(s, χ₄)L_K(s, χ̄₄) = ζ_H/ζ_G and H = K(√(2√2 − 1)) the Hilbert class field. The exchange sign on a prime of the principal genus is Cox's criterion: q = x² + 14y² ⟺ (x² + 1)² ≡ 8 (mod q) is solvable. The dark lines are at r = 2γ: for (+), γ runs over the zeros of ζ_G and L_G(χ_b²); for (−), over the zeros of L_K(χ₄) and L_G(χ_b²ψ). For the triplets, a ⊗ η ≠ a, and channel (+) is the sum of two products, ζ_K L_K(ω_a)L_{L_a}(χ_a²) + L_K(η)L_K(ω_c)L_{L_a}(χ_a²η′). All four characters of Gal(M/K) enter.
 
(S) Free light distinguishes primes only by genus. Light coupled to the singlet's density in the exchange channel measures the imbalance between the two cusp tori, which is the upper bit of Cl(K) = Z/4. Over M, ψ becomes the class character of M(e^{a/2}), the half-tone of a.
 
## 7. Which mirror reads which tone (added 2026-10-18)
 
Periods of the tones over the faces of P. Each face is a fundamental domain of its plane stabilizer.
 
Wall actions on the triplets (T). The wall reflections act on the triplets Y_a, Y_c (and on Y_{a₃}, Y_{c₃}) through O_h, order 48:
- R, K, r₈, r₉ act as 1; Fr′ as diag(1, 1, −1); Re as diag(1, −1, 1);
- c swaps components 1 ↔ 3;
- Fr and b act as the two 3×3 matrices of picture 2Ω.118.
Readers (T). Invariant directions exist only for two faces:
- R, the (2, 3, ∞) triangle at the cusp ∞: u_R = (√2, −1, 0)/√3, a 3-fold axis of the cube;
- r₉, the (2, 4, ∞) triangle at the cusp p: u_p = e₂, a 4-fold axis.
K (the RG plane), Re, b, c, r₈, Fr and Fr′ do not read the triplets. Every face reads the singlet. Moreover |⟨u_R, u_p⟩|² = 1/3.
 
Exact periods (T). Unfolding against the Eisenstein series of the face gives the residue at s = 1 of Σ_n w(n)λ_x(nO_K)n^{−s}, and
 
  Σ_n w(n)λ_x(nO_K)n^{−s} = L(s, Sym² x₀)L(s, χ_{F⁻})/ζ(2s).
 
Here x₀ is the dihedral descent to Q from the real field F⁺ = Q(√2), Q(√14), Q(√7) (for b, a, c), and F⁻ = Q(√−7), Q(i), Q(√−2) is the imaginary quadratic subfield of L_x other than K — the Frobenius field of the tone. The weight w is 1 for b; for the triplets w(n) is 2 for even n and 1 for odd n. The local factors at 2 and 7 agree with the generic ones.
 
With the s27 normalization (e^{πr/2}K_{ir}, λ(1) = 1), for the ladder x_k:
 
  ∫_R ⟨u_R, Y_{x_k}⟩ = c_x·L_{F⁺}(1, ψ_x^{2k})/(1 + e^{−πr_{x,k}}), with c_b = √2, c_a = √(7/6), c_c = √(7/3).
 
Equivalently, the period is proportional to L_{F⁺}(1, ψ^{2k})·L(1, χ_{F⁻})/ζ(2), with L(1, χ_{F⁻}) = π/√7, π/4, π/(2√2). Checked against PARI gchar to 10⁻⁵–10⁻⁶ for k = 1 and to 10⁻⁸ for k = 3.
 
The other faces relate to R by simple factors:
- ∫_K b = √(7/2)·λ_b(𝔭₇)·∫_R b, with λ_b(𝔭₇) = ±0.5020594.
- ∫_{r₉} b = √2·∫_R b.
- ∫_{r₉}⟨u_p, Y_x⟩ = ±√(3/2)·∫_R⟨u_R, Y_x⟩, with sign + for a, a₃ and − for c, c₃. The relative sign is η(𝔭₃) = ω_a(𝔭₃)/ω_c(𝔭₃) = −1.
Reading:
- (S) The real plane reads every tone through the class number of its Frobenius field over F₂.
- (S) The RG plane is blind to flavour.
- (S) The two cusp readers hold the Z₃ (Koide) axis and the Z₄ (μ–τ) axis of the flavour cube. Their overlap 1/3 is the tribimaximal |U_{e2}|². The readers differ by the genus sign between a and c.
- (S) Real periods give axes and signs only — no phase, and no deviation from 1/3.
## 8. Files
 
- Scratchpad s30: mesh_ho.py, triple4.py, triple5.py (quadrature), pfits.pkl (series at p).
- Scratchpad s31: h1.gp–h3.gp, ad1.gp, bbb.gp, r2.gp–r4.gp (PARI).
- Scratchpad s32: hcf*.gp (class field).
- Scratchpad s40: scat.gp, ana.py, ana2.py (light sector), bit.gp (Frobenius fields), dark.gp, dark2.gp (matter–light coupling), gw.gp (rigidity table).
- Scratchpad s43: faceper.py (face inteіgrals), tripact.py, r9act.py, faceinv.py (wall actions, readers), lpsi.gp, lpsia.gp, lpsi3.gp (Hecke L-values over F⁺), r9per.py, harm3.py, harm3per.py (cusp p, third harmonics).
- Picture entries 2Ω.97–2Ω.109; flavour note, Propositions 42–43.



