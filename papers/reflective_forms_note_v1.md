# Reflective Borcherds products of the kaleidoscope K and of the body P
 
Note, 2026-10-17. Labels: T — computed or proved; S — structural reading; H — hypothesis. Companion to picture entries 2Ω.112–2Ω.116.
 
## 1. Setting
 
The face K is the 2D kaleidoscope of the lattice L₂ = U ⊕ ⟨−14⟩, with q(x) = x₀x₁ − 14x₂², even form 2q. Its group is O⁺(L₂) ⊃ Γ₀(14)⁺. The Vinberg chamber is a pentagon with walls
 
  R = (0, 0, −1), Fr = (1, −1, 0), Re = (0, 14, 1), b = (7, 7, 2), c = (2, 6, 1),
 
with even norms −28, −2, −28, −14, −4 and divisors 28, 1, 14, 7, 2. The interior is B(ρ, e) ≥ 0. The vertices are CM points. Their discriminants alternate:
 
| vertex | vector | τ | D |
|---|---|---|---|
| F = R∩Fr | (1, 1, 0) | i/√14 | −56 |
| P₇ = Fr∩b | (4, 4, 1) | ∓1/4 + i√7/28 | −7 |
| Q₃ = b∩c | (3, 5, 1) | ∓1/3 + i√14/42 | −56 |
| R-vertex = c∩Re | (2, 8, 1) | ∓1/2 + i/(2√7) | −7 |
| ∞ = Re∩R | (0, 1, 0) | cusp | — |
 
The body P is the 3D kaleidoscope of L₃ = U ⊕ ⟨−1⟩ ⊕ ⟨−14⟩ (B̂i(14), nine walls); K is its wall (0, 0, −1, 0).
 
Automorphic lift of the two chambers:
- 2D: M₂ = U ⊕ U ⊕ ⟨−28⟩ — the paramodular group K(14) with all Atkin–Lehner involutions, Jacobi forms of index 14.
- 3D: M₃ = 2U ⊕ ⟨−2⟩ ⊕ ⟨−28⟩ — Hermitian modular forms of degree 2 over Q(√−14), Jacobi forms of lattice index A₁ ⊕ A₁(14).
## 2. Weyl vectors (T)
 
- Gritsenko–Nikulin condition: (ρ, β_i) = −(β_i, β_i)/2 with β_i = λ_iα_i and an integral scaled Cartan matrix 2(β_i, β_j)/(β_i, β_i).
- A complete search over all such scalings (spanning tree of the Coxeter graph, pruning by consistency) gives:
  - K: the unique solution λ = (1, 1, 1, 1, 2) (root c doubled), ρ = (2, 3, ½), q(ρ) = 5/2, τ_ρ = (−1 + i√(5/7))/4 (CM by Q(√−35)).
  - P: no solution.
- Among the 2D kaleidoscopes U ⊕ ⟨−N⟩, an integral Weyl vector exists exactly for N ∈ {1, 2, 3, 5, 6, 10, 14}.
## 3. Reflective forms on K (T)
 
Root classes. A primitive λ ∈ M^∨ of class (D, l mod 2N), with D = −2Nλ², is a reflective root iff D | 2·gcd(l, 2N). For N = 14 the root classes are the walls:
 
  R ↔ (1, ±1) ∪ (1, ±13), Re ↔ (4, ±2), b ↔ (8, ±8), c ↔ (28, 14), Fr ↔ (56, 0).
 
Pole bound. In a reflective form, the primitive class with the largest D in the principal part has multiplicity c(D, l) ≠ 0, so it must be a root class. Hence D ≤ 56 and the poles are at most q⁻¹. It is therefore enough to compute in
 
  J^!_{0,14} = Δ⁻¹J^weak_{12,14}, which has dimension 39, 42 polar classes and rank 39.
 
Realizable principal parts:
 
  c(1,1) = c(1,13),
  c(1,1) − 2c(4,2) − 4c(8,8) + 14c(28,14) = 0,
  c(1,1) + 2c(8,8) = 14c(56,0),
  weight k = c(0,0)/2 = (2c(1,1) + 5c(4,2) + 12c(8,8))/7.
 
The two middle relations are exactly the Weyl-vector conditions; there is no other obstruction. The three cusp forms of weight 5/2 account for the AL symmetry and the two Weyl conditions.
 
Multiplicities in terms of the Weyl vector ρ = (x₀, x₁, x₂):
 
  m_R = c(1,1) + c(4,2) = 14(6x₂ − x₀), m_Re = c(4,2) = 14(x₀ − 2x₂),
  m_b = 7(x₀ + x₁ − 8x₂), m_c = 2(3x₀ + x₁ − 14x₂), m_Fr = x₁ − x₀,
  k = 14x₀ + 12x₁ − 84x₂.
 
- Every rational ρ with integral multiplicities is the Weyl vector of a meromorphic Borcherds product.
- The product is holomorphic iff ρ lies in the chamber and x₀ ≤ 6x₂. Equivalently, the wall R is replaced by the line m_R = 0, running from ∞ to (6, 6, 1) on the Fricke wall (CM −308).
Extremal holomorphic forms. ϑ = ϑ₁(τ, z) and ϑ₂ = ϑ₁(τ, 2z); the last column is the first Fourier–Jacobi coefficient at ∞.
 
| Weyl vector at | form | m (R, Re, b, c, Fr) | first FJ coefficient |
|---|---|---|---|
| ∞ | Φ₁₂ | (0, 0, 7, 2, 1) | η²⁴ = Δ |
| P₇ | Φ₅ | (7, 7, 0, 1, 0) | η³ϑ₂⁷ |
| Q₃ | Φ₉ | (21, 7, 0, 0, 1) | η⁻³ϑ¹⁴ϑ₂⁷ |
| R-vertex | Φ₂₀ | (28, 0, 7, 0, 3) | η¹²ϑ²⁸ |
| (6, 6, 1) | Φ₁₈ | (0, 14, 7, 5, 0) | η³⁶(ϑ₂/ϑ)¹⁴ |
 
- Minimal weight: Φ₄ with m = (2, 4, 1, 1, 0) and first coefficient η⁶ϑ₂⁴/ϑ². Its Weyl vector lies on the Fricke wall, and Φ₄⁷ ∝ Φ₁₈Φ₅².
- The Gritsenko–Nikulin Weyl vector is realized: ρ = (2, 3, ½) = ρ(∞) + 2ρ(P₇) ⟺ Φ₂₂ = Φ₁₂Φ₅². Its divisor is 14H₁ + 14H₄ + 7H₈ + 4H₂₈ + H₅₆.
- The simple roots split as β_i = m_iα_i: each GN root becomes a simple root α_i of the product with multiplicity m_i = (14, 14, 7, 4, 1).
- No realizable principal part has all m_i ∈ {0, ±1}. So the Lorentzian Kac–Moody algebra of K, including any super version, has no automorphic correction.
Φ₅ is a Saito–Kurokawa (Gritsenko) lift:
- Φ₅ = Grit(η³ϑ₂⁷): the 2nd and 3rd Fourier–Jacobi coefficients of the product equal ψ|V₂ and ψ|V₃ (486 coefficients); a full proof would follow the theta-block route of Gritsenko–Poor–Yuen.
- ψ is a Hecke eigenform corresponding to f₈ = 14.8.a.b: a₂ = 8, a₃ = −66, a₅ = −400, a₇ = −343, a₁₁ = 40, a₁₃ = −4452; w₂ = −1, w₇ = +1, ε = −1.
- L(Φ₅, s, spin) = ζ(s − 3)ζ(s − 4)L(f₈, s). This is the level-14 analogue of Δ₅ = Grit(η⁹ϑ).
## 4. Landscape over N (T)
 
All reflections, holomorphic forms, N ≤ 50, N = 49 not computed. Validated on Δ₅, Δ₃₀, Δ₃₅ (N = 1), Δ₂ (2), Δ₁ (3), Δ_{1/2} (4) and Wang's weight-½ form (36).
 
- Reflective forms exist for N = 1–18, 20–22, 24–26, 28, 30, 33, 34, 36, 39, 42, 45.
- They do not exist for N = 19, 23, 27, 29, 31, 32, 35, 37, 38, 40, 41, 43, 44, 46–48, 50.
- Simple zeros occur only for N = 1, 2, 3, 4, 8, 9, 12, 16, 36.
- Integral Weyl vector with an automorphic correction: N = 1, 2, 3 only. For N = 5, 6, 10, 14 the Weyl vector exists but there is no correction.
Existence of reflective forms does not single out 14. Only the integral Weyl vector does, and 14 is the largest N with one.
 
## 5. The body P: Hermitian forms over Q(√−14) (T)
 
Construction. A Taylor expansion in z₁ gives J^weak_{k, L⊕A₁} = φ_{0,1}(z₁)J^weak_{k,L} ⊕ φ_{−2,1}(z₁)J^weak_{k+2,L}. Hence
 
  J^!_{0, A₁⊕A₁(14)} = Δ⁻¹[φ_{0,1}J^weak_{12,14} ⊕ φ_{−2,1}J^weak_{14,14}], with dimension 80, 87 polar classes and rank 80.
 
Root classes (δ, l₁ mod 2, l₂ mod 28) are exactly the nine walls of P:
- R: (1/56, 0, 1) and (1/56, 0, 13);
- Re: (1/14, 0, 2);
- b: (1/7, 0, 8);
- c: (1/2, 0, 14);
- Fr and Fr′: (1, 0, 0) — Fr is the unit hemisphere, Fr′ is Re z = ½;
- K: (1/4, 1, 0);
- r₈ = (4, 4, 2, −1): (1/8, 1, 7);
- r₉ = (14, 28, 7, −5): (1/28, 1, 10).
Halving pairs: 2R ∈ Re, 2K ∈ Fr, 2r₈ ∈ c, 2r₉ ∈ b.
 
The realizable space is 3-dimensional, with free parameters (m_Fr, m_R, m_Re):
 
  m_b = (14m_Fr − m_R + m_Re)/2, m_c = (28m_Fr − 3m_R + 5m_Re)/14   (the same as on K),
  m_K = (−42m_Fr + m_R + 3m_Re)/14, m₈ = (140m_Fr − 5m_R − m_Re)/14, m₉ = 35m_Fr − 2m_R + 2m_Re,
  k₃ = (210m_Fr − 9m_R + 15m_Re)/14.
 
Identically k₂ = k₃ + m_K. This is the quasi-pullback rule to the face K, obtained from two independent computations (index 14 and lattice index A₁ ⊕ A₁(14)).
 
Consequences:
- Restriction (quasi-pullback) from the body to the face is a bijection of the realizable spaces: every reflective form of P is a lift of a reflective form of K.
- The Weyl vectors of P are ρ₃ = (x₀, x₁, x₀ − x₁/2, −x₂), lying over ρ₂ = (x₀, x₁, x₂).
- All of them lie on the hemisphere Π: |z + 1|² + t² = 3. Π bisects the dihedral angle π/3 at the order-3 edge Fr ∩ Fr′ (the Koide axis). The only vertices of P on Π are the two ends of that edge: ρ = e^{iπ/3} and v₆ (Q = 21).
- The extra multiplicities are m_K = 5x₀ − 3x₁, m₈ = 10x₁ − 6x₀ − 28x₂ and m₉ = 21x₀ + 35x₁ − 224x₂.
- The holomorphic cone of P has four rays, of weights 9, 30, 33 and 165.
- Minimal weight 9: Ψ₉ with m = (Fr 1, R 21, Re 7, r₈ 2, r₉ 7). Its restriction to K is Φ₉.
- Lift of the GN vacuum: Ψ₂₁ with m = (Fr 1, R 14, Re 14, b 7, c 4, K 1, r₈ 4, r₉ 35) and ρ₃ = (2, 3, ½, −½), Q = 9/4. In H³ this is z = (1 − √−14)/4, t = ¾. Its quasi-pullback is Φ₂₂, and sinh² d(ρ₃, wall_i) = N(β_i)/9.
- Φ₄, Φ₅, Φ₁₂, Φ₁₈ and Φ₂₀ do not lift holomorphically. P has no form with simple zeros.
## 6. Reading
 
- (S) The chamber K is a space of vacua. A point ρ is a vacuum, Φ_ρ is a partition function with zeros exactly on the walls, and the multiplicities are degeneracies on the walls.
- (S) The integral vacuum is cusp + 2·P₇. The cusp is light — an isotropic Weyl vector — with partition function 1/Δ, the count of 24 transverse light-cone oscillators. P₇ is the Q(√−7) point.
- (S) The body P carries no automorphic data beyond its face K. The bulk only adds multiplicities on K, r₈, r₉, and they are fixed linearly by the face (holography in the literal sense). The bulk vacua lie on the bisector of the Koide axis.
- Dead ends:
  - q35 is not the 3D image of ρ: ch d(q35, ρ) = 3√14/5.
  - CHL₁₄ as a dyon algebra: the product with Weyl vector ρ has weight 22, but frame shape 1·2·7·14 gives weight 0, and there is no denominator.
  - "Holomorphic forms fill the whole chamber" is false: the corner F is cut off.
## 7. Files
 
Scratchpad s42:
- Weyl vectors: weylN.py, run2d3d.py.
- Index-14 forms: jac.py, refl14.py, reflN.gp, reflN2.gp, scan2.py, simple_all.py, n14detail.py.
- Lifts: gritcheck.py, sk.py, f8.gp.
- Hermitian (body P): reflH.gp, scanH.py, anaH.py, cone3d.py, verts3d.py.
- Checks: q35.py.
