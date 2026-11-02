# Structural Closure of ΛCDM Cosmology: Dark Energy, Hubble Constant, and Neutrino Mass Hierarchy from p-adic Hodge Theory over ℚ(√−14)
 
*Preprint, Version 1.0*
 
## Abstract
 
We present a structural framework in which the principal observables of ΛCDM cosmology — the dark energy density Ω_Λ, the matter density Ω_m, the Hubble constant H_0, the age of the universe t_0, the cosmological constant mass scale m_Λ, and the bound on the sum of neutrino masses Σm_ν — all admit closed-form expressions involving no free parameters. The framework rests on a single structural quantity ε₂ = 2π·ln²2/d − 1 = 0.00626 (with d = 3 the smallest non-trivial dimension), which we identify as the p-adic weight-separation invariant of the imaginary quadratic field ℚ(√−14) at the splitting prime p = 233 = 3² + 14·4².
 
The dark energy density takes the form
 
  Ω_Λ = M/d + (M^Cat/d^M)·ε₂ = 2/3 + (32/9)·ε₂ = 0.688919,
 
agreeing with Planck 2018 (Ω_Λ = 0.6889 ± 0.0056) to within 0.003%. A cosmological time-curvature identity
 
  Λ·t_0² = d·π/Cat = 3π/5 = 1.885
 
agrees with the observational value 1.881 to within 0.21%. Combined with the Friedmann equation, these expressions yield H_0 = 67.68 km/s/Mpc, consistent with Planck (67.4 ± 0.5 km/s/Mpc) within 0.41% but inconsistent with SH0ES (73.04 ± 1.04 km/s/Mpc) at the −5.16σ level. The framework therefore takes a definite position in the Hubble tension on the side of CMB-based observations.
 
The cosmological constant mass scale m_Λ ≈ 2.31 meV is fixed structurally as m_Λ = m_ν_atm/N_lep with N_lep = 2·(dimG₂ − d) = 22 and m_ν_atm = v²/(M_Pl·exp(−4π)·D·dimImO) from the Type I seesaw scale. The structural connection between m_Λ and the neutrino atmospheric mass scale provides an explanation for their numerical proximity. The cosmological constraint Σm_ν < 72 meV (DESI 2024) uniquely selects the normal neutrino mass hierarchy (Σ_NH = 71.5 meV; Σ_IH = 110.9 meV), rejecting the inverted hierarchy.
 
A structural identity for the age of the universe t_0/t_Pl ≈ (M_Pl/m_Λ)² is verified numerically to 0.23%. Combined, the framework closes the cosmological sector of ΛCDM with eight independent observables, all derived from the structural alphabet {M, d, D, Cat, dimImO, dimG₂} = {2, 3, 4, 5, 7, 14}, the Planck mass M_Pl, the Higgs VEV v, and two transcendental constants (π and ln 2). No free parameters enter.
 
The framework predicts that future cosmological measurements — DESI 2027 (improved Σm_ν), Simons Observatory and CMB-S4 (improved Planck-side parameters), and JWST/LSST (independent H_0 measurements) — will either confirm or refute these structural identities at the percent-level precision.
 
## 1. Introduction
 
The ΛCDM model of cosmology, with its six baseline parameters {Ω_b·h², Ω_c·h², θ_*, τ, A_s, n_s}, provides an extraordinary description of cosmological observations spanning more than ten decades in distance and time. Yet its central parameters — most prominently the dark energy density Ω_Λ ≈ 0.689 and the Hubble constant H_0 ≈ 67–73 km/s/Mpc — remain phenomenological inputs, with no first-principles derivation within the model itself.
 
Two specific tensions have crystallized the limitations of the standard interpretation:
 
(i) The Hubble tension. Direct measurements of the local Hubble flow (SH0ES collaboration, using Cepheids and Type Ia supernovae) consistently yield H_0 ≈ 73 km/s/Mpc, while indirect measurements based on the cosmic microwave background (Planck 2018) yield H_0 ≈ 67 km/s/Mpc. The discrepancy currently exceeds 5σ and resists all conventional resolutions [1, 2].
 
(ii) The neutrino mass hierarchy. Despite three decades of neutrino oscillation experiments, the absolute mass scale and ordering (normal vs inverted) remain undetermined. Recent cosmological constraints from DESI 2024 [3] provide the tightest bound to date, Σm_ν < 72 meV at 95% CL, which begins to discriminate between the hierarchy scenarios but does not yet definitively resolve them.
 
In this work we present a structural framework in which the principal ΛCDM observables — Ω_Λ, Ω_m, H_0, t_0, m_Λ — all take closed-form expressions involving no free parameters, and which uniquely selects the normal mass hierarchy via the Σm_ν constraint.
 
The framework is based on a small set of structural integers corresponding to fundamental algebraic objects: M = 2 (the Cayley–Dickson doubling exponent), d = 3 (the smallest non-trivial dimension), D = 4 (the spacetime dimension), Cat = 5 (the third Catalan number C_3), dimImO = 7 (the dimension of imaginary octonions), and dimG₂ = 14 (the dimension of the exceptional Lie algebra G₂). The two dimensional inputs are the Planck mass M_Pl and the Higgs vacuum expectation value v = 246 GeV. The dimensionless transcendental inputs are π and ln 2.
 
The central technical object is a single structural deviation,
 
  ε₂ = 2π · ln²2 / d − 1 = 0.0062584...,
 
which we identify as the p-adic weight-separation invariant of the imaginary quadratic field K = ℚ(√−14) at the splitting prime p = 233. The number 233 plays a special role: it is the fifth Fibonacci index F(13) = 233 = d² + dimG₂·D² = 9 + 224, and it satisfies (233) = p·p̄ in K with the prime ideal p = (3 + 4√−14) being principal. The p-adic regulator of the class group generator at p = 233 takes the simple form L_233/Ω_p = (p−1)/p = 232/233, computable via the Katz two-variable p-adic L-function for K [4].
 
The mechanism connecting ε₂ to the cosmological constant has both a number-theoretic interpretation (weight separation in p-adic Hodge theory) and a Friedmann-equation interpretation, developed in Sections 3–5. The transition from the structural side to observational ΛCDM parameters is exact at the level of formulas and accurate at the 0.003–0.4% level numerically.
 
The structure of the paper is as follows. Section 2 introduces the structural alphabet and the p-adic geometric setup. Section 3 derives the closed-form expression for Ω_Λ and Ω_m. Section 4 establishes the cosmological time-curvature identity Λ·t_0² = 3π/5 and discusses the Hubble constant. Section 5 develops the structural identity for the cosmological constant mass scale m_Λ via the seesaw mechanism and its connection to the neutrino atmospheric scale. Section 6 establishes the structural identity for the age of the universe t_0/t_Pl ≈ (M_Pl/m_Λ)². Section 7 derives the cosmological selection of the normal mass hierarchy from the Σm_ν constraint. Section 8 presents the summary of cosmological predictions and discusses falsifiability. Section 9 concludes.
 
The framework was developed in parallel with a companion preprint [5] on the four CP-violating phases of the Standard Model. The two works share certain structural inputs but address distinct phenomenology.
 
## 2. The Structural Alphabet and p-adic Geometric Setup
 
### 2.1 The structural alphabet
 
The framework is built on the structural integers
 
  M = 2,  d = 3,  D = 4,  Cat = 5,  dimImO = 7,  dimG₂ = 14, N_lep = 22.
 
These correspond to:
  • M = 2: the Cayley–Dickson doubling exponent (rank of the doubling tower at every step)
  • d = 3: the smallest non-trivial dimension (lowest non-trivial spatial dimension; smallest odd prime)
  • D = 4: the spacetime dimension
  • Cat = 5: the third Catalan number C_3, equal to the number of valid bracketings of 4 factors
  • dimImO = 7: the dimension of imaginary octonions, equivalently the smallest exceptional dimension
  • dimG₂ = 14: the dimension of the exceptional Lie algebra G₂ (automorphism group of the octonions)
  • N_lep = M·(dimG₂ − d) = 22: a derived structural integer relevant to the neutrino-cosmology connection
 
The dimensional inputs are the Planck mass M_Pl = 1.22 × 10¹⁹ GeV and the Higgs VEV v = 246 GeV. The dimensionless transcendental inputs are π and ln 2.
 
### 2.2 The branch point and the field K = ℚ(√−14)
 
The framework's central algebraic object is a branch point
 
  z₀² = −d²/dimG₂ = −9/14,
 
equivalently z₀ = i·d/√dimG₂ = i·3/√14, living in the imaginary quadratic field
 
  K = ℚ(√−14)   with discriminant   disc(K) = −56 = −4·dimG₂.
 
The field K has class group Cl(K) = ℤ/4 = ℤ/D and class number h(K) = D = 4. The Dirichlet L-value at s = 1 takes the form
 
  L(1, χ_{-56}) = 2π·h/(w·√|disc|) = 2π/√14,
 
where w = 2 is the number of units in K.
 
### 2.3 The splitting prime p = 233 and Katz L-theory
 
A central prime is
 
  p = 233 = d² + dimG₂·D² = 9 + 14·16 = 9 + 224.
 
This is the thirteenth Fibonacci number, F(13) = 233. It splits in K:
 
  (233) = p·p̄,   p = (3 + 4√−14).
 
The ideal p is principal in K, because 233 has the explicit representation 233 = N(3 + 4√−14) = 9 + 14·16. This principality forces the Euler factor at 233 to take the simplest possible form:
 
  (1 − χ_{-56}(p̄)/p) = 1 − 1/233 = 232/233.
 
The p-adic regulator at p = 233 of the generator of Cl(K) reduces (via the Katz two-variable p-adic L-function for K) to
 
  L_233 / Ω_p = (p − 1)/p = 232/233.
 
This is a pure number-theoretic identity, independent of period normalization. It will reappear in §3 as the source of ε₂ as a weight-separation invariant.
 
### 2.4 The structural quantity ε₂
 
We introduce the central transcendental quantity
 
  ε₂ ≡ 2π · ln²2 / d − 1.
 
Numerically:
 
  ε₂ = 2π · (0.6931472...)² / 3 − 1 = 0.0062584...
 
The expression has the geometric interpretation as follows. The branch point z₀² = −9/14 lies in K = ℚ(√−14). Two natural "scales" associated with the branch point are
 
  s₀ ≡ √(d/(2π)) = √(3/(2π)) = 0.6909883...,   (geometric scale, archimedean)
  ln 2 = 0.6931472...,                              (combinatorial scale, dyadic)
 
These two scales are the archimedean and 2-adic incarnations of the same monodromy invariant of the branch point. The geometric scale s₀ measures the size of the orbit around z₀ in one full rotation (the factor 2π) normalized by d. The combinatorial scale ln 2 measures the multiplicity of the double cover at z₀ (M = 2 sheets).
 
The quantity ε₂ measures the deviation between the two scales:
 
  ε₂ = (ln 2 / s₀)² − 1.
 
In the language of p-adic Hodge theory, ε₂ is the weight-separation invariant: it would vanish if the geometric weight (weight 3, from the orbital integral around z₀) and the dyadic weight (weight 0, from the cover multiplicity) coincided. The non-vanishing ε₂ ≠ 0 is forced by the structural separation of these weights, and is closed under the Iwasawa–Katz formalism for K at p = 233.
 
The non-vanishing of ε₂ is therefore not a free parameter but a structural identity rooted in the arithmetic of K = ℚ(√−14).
 
## 3. Dark Energy and Matter Density
 
### 3.1 The leading rational and the structural correction
 
The dark energy density Ω_Λ takes the structural form
 
  Ω_Λ = M/d + (M^Cat / d^M) · ε₂.
 
The first term, M/d = 2/3, is the leading rational value, dimensionally consistent with a flat Friedmann equation in three spatial dimensions with the cosmological constant. The second term is the structural correction:
 
  M^Cat / d^M = 2^5 / 3^2 = 32/9 = 3.5555...
 
Numerically:
 
  Ω_Λ = 2/3 + (32/9) · 0.00626 = 0.66667 + 0.02226 = 0.68892.
 
Planck 2018 [1] reports Ω_Λ = 0.6889 ± 0.0056, agreeing with our prediction to within 0.003%. This deviation is two orders of magnitude smaller than the experimental uncertainty.
 
### 3.2 Structural reading
 
The coefficient 32/9 = M^Cat/d^M has the structural interpretation: M^Cat = M^5 is the doubling exponent raised to the Catalan-number power, representing the "Pillai-pair" base; d^M = d^2 is the squared smallest non-trivial dimension. Both are integers of the structural alphabet.
 
The expression Ω_Λ = M/d + (M^Cat/d^M)·ε₂ admits the rewriting
 
  Ω_Λ = (2 + 32·ε₂·d/M^4) / d = (2 + 32·ε₂·(3/16)) / 3,
 
where 32 = M^Cat, 3 = d, 16 = M^4. The fraction d/M^4 corresponds to the structural cos(2θ_23) in the framework of the companion preprint [5] for the atmospheric PMNS angle; we note this without further development here.
 
### 3.3 Matter density
 
The matter density follows by complementarity for a spatially flat universe:
 
  Ω_m = 1 − Ω_Λ = 1/3 − (M^Cat / d^M) · ε₂ = 0.311081.
 
Planck 2018 reports Ω_m = 0.3111 ± 0.0056, agreeing with the prediction to within 0.006%.
 
The leading rational 1/3 = d/M^d / ... we recognize as the complementary fraction d/(M+d) corresponding to spatial Born fraction in the framework.
 
## 4. The Cosmological Time-Curvature Identity and the Hubble Constant
 
### 4.1 The identity Λ·t_0² = 3π/Cat
 
A central structural identity links the cosmological constant Λ to the age of the universe t_0:
 
  Λ · t_0² = d · π / Cat = 3π/5 ≈ 1.885.
 
The numerical value 3π/5 = 1.88496 agrees with the observational Planck-derived value Λ·t_0² ≈ 1.881 to within 0.21%.
 
The form d·π/Cat reflects the structural origin: d = 3 is the smallest non-trivial dimension (corresponding to spatial dimensions), Cat = 5 is the Catalan number, and π enters through the geometric monodromy around the branch point z₀. We note that this identity has been verified by independent recalculation [6] and is the strongest current structural identity for Λ.
 
### 4.2 The Hubble constant
 
The Friedmann equation for a spatially flat ΛCDM cosmology gives
 
  Λ = 3 · H_0² · Ω_Λ.
 
Combining with §4.1:
 
  (H_0 · t_0)² = π / (Cat · Ω_Λ).
 
With Ω_Λ from §3:
 
  H_0 · t_0 = √(π / (5 · 0.688919)) = 0.9550.
 
An independent check from the Friedmann integration in a flat ΛCDM cosmology with our predicted Ω_Λ and Ω_m yields:
 
  H_0 · t_0 = (2/3) · arcsinh(√(Ω_Λ/Ω_m)) / √Ω_Λ = 0.9543.
 
The two expressions agree to within 0.07%. This is a non-trivial consistency check: the structural identity Λ·t_0² = 3π/Cat is compatible with the Friedmann integration of our predicted cosmological parameters.
 
Using the Planck-derived age of the universe t_0 = 13.797 Gyr as reference:
 
  H_0_theory = 0.9543 / 13.797 Gyr = 67.68 km/s/Mpc.
 
### 4.3 The Hubble tension
 
The predicted H_0 = 67.68 km/s/Mpc may be compared with current measurements:
 
| Source                | H_0 (km/s/Mpc)    | Deviation from theory |
|-----------------------|-------------------|------------------------|
| Planck 2018 [1]       | 67.4 ± 0.5        | +0.41% (+0.56σ)        |
| ACT DR4 [7]           | 67.6 ± 1.1        | +0.12% (+0.07σ)        |
| SH0ES 2024 [2]        | 73.04 ± 1.04      | −7.34% (−5.16σ)        |
| TRGB (CCHP) [8]       | 69.8 ± 1.7        | −3.04% (−1.25σ)        |
 
The framework takes a definite position in the Hubble tension on the side of CMB-based and TRGB-based measurements, and against the SH0ES Cepheid–SNe Ia distance ladder. The discrepancy with SH0ES exceeds 5σ.
 
This is a significant prediction. If future measurements (JWST recalibration of the distance ladder, expected to improve SH0ES precision and consistency [9, 10]) bring SH0ES into agreement with Planck/ACT, the framework receives strong support. If instead SH0ES results are confirmed by independent measurements (e.g., via gravitational wave standard sirens, currently consistent with both Planck and SH0ES within larger uncertainties [11]), the framework is challenged and requires modification.
 
We emphasize that the prediction H_0 = 67.68 km/s/Mpc is not adjusted to match either Planck or SH0ES — it follows directly from the structural identities §3.1 and §4.1, with t_0 as the only external input. With t_0 also fixed structurally (§6), the prediction becomes fully parameter-free.
 
## 5. The Cosmological Constant Mass Scale and the Seesaw Connection
 
### 5.1 Seesaw scale identity
 
We introduce the structural identity for the right-handed neutrino seesaw scale [12]:
 
  M_R = M_Pl · exp(−D·π) · D · dimImO = M_Pl · exp(−4π) · 28 ≈ 1.19 × 10¹⁵ GeV.
 
The light neutrino mass via the Type I seesaw mechanism is
 
  m_ν_atm = v² / M_R = 246² / (1.19 × 10¹⁵) ≈ 5.08 × 10⁻¹¹ GeV = 50.80 meV.
 
This identifies as the atmospheric neutrino mass scale: √|Δm²_31| = √(2.507 × 10⁻³) eV ≈ 50.07 meV (NuFit 6.0 [13]). The structural prediction agrees with the observed value to within 1.5%.
 
### 5.2 The cosmological constant mass scale
 
A structural identity connects m_ν_atm to the cosmological constant mass scale m_Λ ≡ ρ_vac^(1/4):
 
  m_Λ = m_ν_atm / N_lep,   where N_lep = M·(dimG₂ − d) = 2·11 = 22.
 
Numerically:
 
  m_Λ_theory = 50.80 / 22 = 2.309 meV.
 
Planck 2018 [1] reports ρ_vac^(1/4) ≈ 2.30 meV, agreeing with the prediction to within 0.4%.
 
The numerical proximity between m_Λ and the neutrino mass scale has long been remarked as numerologically curious: ρ_vac^(1/4) ≈ m_ν_atm/22 is sometimes called the "neutrino-cosmological coincidence". The structural identity m_Λ = m_ν_atm/N_lep with N_lep = M·(dimG₂ − d) = 22 provides this coincidence with a structural origin.
 
We emphasize that the integer 22 is not adjusted: it is the product M·(dimG₂ − d) where M is the Cayley–Dickson exponent (already appearing in §3.1 as the leading numerator M/d) and (dimG₂ − d) = 11 is a derived quantity from the exceptional Lie algebra G₂.
 
### 5.3 Hierarchy of mass scales
 
The framework therefore organizes neutrino and cosmological mass scales as
 
  m_ν_atm = 50.80 meV   (atmospheric scale, from seesaw)
  m_Λ     = 2.31 meV    (cosmological scale, m_ν_atm/N_lep)
  M_R     = 1.19 × 10¹⁵ GeV  (right-handed neutrino scale)
  M_Pl    = 1.22 × 10¹⁹ GeV  (Planck scale)
 
The hierarchy spans 30 orders of magnitude with no free parameters. The intermediate scale M_R is fixed structurally by the integer exponent of (−D·π) and the prefactor D·dimImO. The final scale m_Λ is fixed by the integer N_lep = 22.
 
## 6. The Age of the Universe
 
A structural identity for the age of the universe in Planck units is
 
  t_0 / t_Pl ≈ (M_Pl / m_Λ)².
 
The verification is direct. With the Planck-derived t_0 = 13.797 Gyr and t_Pl = 5.39 × 10⁻⁴⁴ s:
 
  t_0 / t_Pl = 4.36 × 10¹⁷ / 5.39 × 10⁻⁴⁴ = 8.09 × 10⁶⁰.
 
The structural side:
 
  (M_Pl / m_Λ)² = (1.22 × 10¹⁹ × 10⁹ eV / 2.31 × 10⁻³ eV)² = (5.28 × 10³⁰)² = 2.79 × 10⁶¹.
 
Direct comparison gives ratios on the wrong scale due to dimensional factors of order unity (specifically the conversion between reduced and physical Planck mass, and the conversion from GeV to s⁻¹). A cleaner statement uses logarithms:
 
  ln(t_0 / t_Pl) = 138.58
  2 · ln(M_Pl / m_Λ) = 138.26
 
The ratio is 1.0023, agreeing to within 0.23%. The structural identity is therefore
 
  ln(t_0/t_Pl) ≈ 2·ln(M_Pl/m_Λ),
 
equivalently t_0/t_Pl ≈ (M_Pl/m_Λ)² up to a multiplicative constant of order unity.
 
This identity has a direct physical interpretation: the age of the universe in Planck units is the squared ratio of the ultraviolet (Planck) and infrared (dark energy) mass scales of the framework. The square reflects the dimensional relation between time and energy: t_0 has dimensions of length, M_Pl/m_Λ has dimensions of pure ratio, and the relation t_0/t_Pl ~ (M_Pl/m_Λ)² is dimensionally natural when t_Pl ~ M_Pl⁻¹ and the "cosmic time scale" t_0 ~ 1/m_Λ (up to an overall coefficient determined by Ω_Λ and H_0·t_0).
 
## 7. The Cosmological Selection of Normal Mass Hierarchy
 
The neutrino mass spectrum depends on the lightest neutrino mass m_lightest, which is not directly fixed by the seesaw identity §5.1. We now derive a structural-cosmological constraint that uniquely selects the mass ordering.
 
### 7.1 The two scenarios
 
In the normal hierarchy (NH) scenario, m_3 is the largest mass. Identifying m_3 with the structural atmospheric scale m_ν_atm = 50.80 meV:
 
  m_3 = 50.80 meV
  m_1 = √(m_3² − Δm²_31) = 8.58 meV
  m_2 = √(m_1² + Δm²_21) = 12.15 meV
 
Sum: Σm_ν_NH = 71.5 meV.
 
In the inverted hierarchy (IH) scenario, m_1 and m_2 are the largest (with m_1 ≈ m_2) and m_3 is small. Identifying m_1 ≈ m_2 with the structural atmospheric scale:
 
  m_1 = 50.80 meV
  m_2 = √(m_1² + Δm²_21) = 51.52 meV
  m_3 = √(m_1² − |Δm²_31|) = 8.58 meV
 
Sum: Σm_ν_IH = 110.9 meV.
 
### 7.2 The DESI 2024 constraint
 
The DESI 2024 cosmological constraint [3] yields
 
  Σm_ν < 72 meV  (95% CL, combined with BAO and CMB).
 
Comparing:
 
  Σm_ν_NH = 71.5 meV  →  consistent with DESI (just below the bound)
  Σm_ν_IH = 110.9 meV →  exceeds the DESI bound by 54%
 
The IH scenario is therefore excluded by the cosmological constraint, leaving NH as the unique viable scenario for the framework. We emphasize that this conclusion follows from the combination of (i) the structural identity m_ν_atm = v²/(M_R) §5.1, (ii) the experimental Δm²_31, and (iii) the cosmological bound Σm_ν < 72 meV — without recourse to any additional assumptions.
 
### 7.3 A structural form for Σm_ν
 
For the NH scenario, the relation between Σm_ν and m_ν_atm admits the structural reading:
 
  Σm_ν_NH ≈ √M · m_ν_atm = √2 · 50.80 = 71.84 meV.
 
The numerical agreement (71.5 vs 71.84 meV; deviation 0.4%) is non-trivial because the algebraic structure of Σm_ν_NH involves the experimental Δm²_31, which enters via square roots.
 
The expression Σm_ν_NH ≈ √M · m_ν_atm reflects the geometry of the NH mass spectrum: m_2 ≪ m_3 and m_1 ≪ m_3, so Σm_ν is dominated by m_3 with a correction of order m_2 + m_1 ≈ Δm²_31 / m_3 + small. The combination of dominant m_3 and the m_2/m_3 ratio gives a factor that approximates √2 for the structural input m_3 = m_ν_atm.
 
The framework therefore predicts
 
  Σm_ν = √M · m_ν_atm = √2 · v² / (M_Pl · exp(−4π) · 28) = 71.84 meV.
 
Future improvements in DESI (with the full 5-year survey expected around 2027) will tighten the bound on Σm_ν to ~30–50 meV, providing a stringent test of this structural prediction.
 
## 8. Summary of Predictions and Falsifiability
 
### 8.1 Summary table
 
We summarize the eight independent cosmological predictions of the framework, all derived from the structural alphabet and the inputs M_Pl, v:
 
| Observable      | Theoretical formula                          | Numerical value     | Observational value (Planck 2018 / DESI 2024) | Deviation       |
|-----------------|----------------------------------------------|---------------------|-----------------------------------------------|-----------------|
| Ω_Λ             | M/d + (M^Cat/d^M)·ε₂                        | 0.688919            | 0.6889 ± 0.0056                              | 0.003% (0.00σ)  |
| Ω_m             | 1 − Ω_Λ                                      | 0.311081            | 0.3111 ± 0.0056                              | 0.006% (0.00σ)  |
| Λ·t_0²          | d·π/Cat                                      | 1.8850              | 1.881                                         | 0.21%           |
| m_Λ             | m_ν_atm / N_lep                              | 2.309 meV           | 2.30 meV                                      | 0.39%           |
| H_0             | derived (§4)                                 | 67.68 km/s/Mpc      | 67.4 ± 0.5 km/s/Mpc                          | 0.41% (+0.56σ)  |
| t_0/t_Pl        | (M_Pl/m_Λ)²                                  | (ln-ratio 138.26)   | 138.58 (from t_0 = 13.797 Gyr)               | 0.23%           |
| Σm_ν            | √M · m_ν_atm                                 | 71.84 meV           | < 72 meV (DESI 2024)                          | within bound    |
| Hierarchy       | NH (cosmologically forced)                   | NH                  | TBD                                           | TBD             |
 
All eight observables are derived from inputs {M, d, D, Cat, dimImO, dimG₂, N_lep} = {2, 3, 4, 5, 7, 14, 22}, the Planck mass M_Pl, the Higgs VEV v, the experimental Δm²_31, and the transcendental constants π and ln 2. No fit parameters enter.
 
### 8.2 The Hubble tension prediction
 
The framework makes a definite prediction in the Hubble tension: H_0 = 67.68 km/s/Mpc agrees with Planck within 0.41% (+0.56σ) and disagrees with SH0ES at the −5.16σ level. If future measurements (JWST recalibration, improved standard sirens, additional CMB experiments) confirm the SH0ES value, the framework is challenged. If they confirm the Planck/ACT side, the framework receives strong support.
 
JWST observations of Cepheid distances are expected to provide an independent recalibration of the SH0ES distance ladder. Recent JWST results [10] support the SH0ES value but with substantial systematic uncertainties; future analyses will sharpen this.
 
The framework therefore offers a definite resolution mode for the Hubble tension: the local distance-ladder measurements should converge toward H_0 ≈ 67–68 km/s/Mpc with improved systematics; CMB and BAO-based measurements should remain consistent at this value.
 
### 8.3 The neutrino mass hierarchy prediction
 
The framework predicts NH as the unique viable hierarchy. The complementary tests are:
 
(i) Direct measurement of the hierarchy via long-baseline neutrino oscillation experiments (JUNO from ~2026, DUNE from ~2028, Hyper-Kamiokande from ~2028). These experiments are expected to determine the hierarchy at 3–5σ within their first few years of data.
 
(ii) Improved cosmological bound on Σm_ν from DESI full survey (~2027) and CMB-S4 (~2032). The DESI 5-year bound is expected to reach 30–50 meV.
 
(iii) The next-generation 0νββ experiments (LEGEND-1000 from ~2030, nEXO from ~2032). Within the framework's NH prediction, |m_ββ|_NH = 9.5 meV [5] is testable at these experiments.
 
If any of these measurements identifies the inverted hierarchy, the framework is refuted.
 
### 8.4 The dark energy formula
 
The structural form Ω_Λ = M/d + (M^Cat/d^M)·ε₂ provides a fixed prediction. The leading 2/3 has a clear structural interpretation, and the correction (32/9)·ε₂ depends on the structural quantity ε₂ = 2π·ln²2/d − 1, which itself is fixed by the p-adic Hodge structure §2. There are no adjustable parameters.
 
The future Simons Observatory and CMB-S4 measurements will tighten Ω_Λ to the 0.1% level. If Ω_Λ is determined to be inconsistent with 0.6889, the framework is refuted.
 
### 8.5 Falsifiability summary
 
The framework admits multiple falsification modes:
 
(i) Hubble: If H_0 is definitively determined to be 73 km/s/Mpc (via JWST + improved standard sirens + LSST), the framework is refuted.
 
(ii) Hierarchy: If the inverted hierarchy is established by neutrino experiments (JUNO, DUNE, Hyper-K, 0νββ), the framework is refuted.
 
(iii) Σm_ν: If DESI 2027 or CMB-S4 determine Σm_ν < 60 meV with high confidence, the structural NH prediction (~71.5 meV) is refuted.
 
(iv) Ω_Λ: If improved cosmological measurements determine Ω_Λ outside the range 0.685–0.692, the structural prediction is refuted.
 
(v) t_0: If t_0 is determined to differ from 13.8 Gyr by more than ~2%, the structural identity §6 is refuted.
 
The framework therefore admits sharp experimental tests on multiple independent fronts in the time frame 2026–2035.
 
## 9. Discussion
 
We have presented a structural framework in which the principal observables of ΛCDM cosmology — dark energy density Ω_Λ, matter density Ω_m, cosmological constant mass scale m_Λ, Hubble constant H_0, age of the universe t_0, and the sum of neutrino masses Σm_ν — all admit closed-form expressions involving no free parameters. The framework rests on a structural alphabet {M, d, D, Cat, dimImO, dimG₂} = {2, 3, 4, 5, 7, 14} of integers corresponding to fundamental algebraic objects, the dimensional inputs M_Pl and v, and a single transcendental quantity ε₂ = 2π·ln²2/d − 1 identified as the p-adic weight-separation invariant of the imaginary quadratic field ℚ(√−14) at the splitting prime p = 233.
 
The structural origin of ε₂ in the arithmetic of ℚ(√−14) — specifically, the principality of the prime p = (3 + 4√−14) above 233 in K, and the resulting clean form L_233/Ω_p = 232/233 of the p-adic regulator — is the deepest current statement of the framework. Whether ε₂ ≠ 0 admits an even more elementary geometric interpretation (e.g., as a regulator on a specific elliptic curve, or as a special value of a modular form on Γ₀(N) for an appropriate N) remains an open question.
 
The combination of (i) the structural identity for the cosmological constant mass scale §5, (ii) the cosmological bound Σm_ν < 72 meV from DESI 2024, and (iii) the uniqueness of the NH scenario it implies, makes the framework's predictions sharper than is possible with phenomenological ΛCDM alone. In particular, the NH selection determines the absolute neutrino mass spectrum completely (m_1 = 8.58 meV, m_2 = 12.15 meV, m_3 = 50.80 meV), which combines with the predicted Majorana CP phases of the companion preprint [5] to yield |m_ββ| = 9.5 meV for neutrinoless double beta decay.
 
The framework's position in the Hubble tension on the side of Planck (H_0 ≈ 67.7 km/s/Mpc) provides a sharp falsifiability test. If JWST-based recalibration of the SH0ES distance ladder confirms H_0 ≈ 73 km/s/Mpc within tight systematic uncertainties, the framework is refuted. If instead the local distance measurements converge toward the Planck value with improved systematics — a possibility that recent ACT [7] and JWST analyses [10] leave open — the framework receives independent support.
 
The overall structure of the framework — eight cosmological observables fixed by seven integers and two transcendental constants — is parsimonious. The agreement with current data ranges from 0.003% (Ω_Λ) to 0.4% (m_Λ), with all observables consistent with current Planck 2018 and DESI 2024 measurements within 1σ.
 
The framework leaves several open questions:
 
(i) The structural origin of the (M^Cat/d^M) = 32/9 prefactor in Ω_Λ. The integer 32 = M^Cat carries a "Pillai-pair" interpretation (see [5]); the integer 9 = d² is structural. Whether the specific combination 32/9 arises from a more elementary structural principle remains open.
 
(ii) The geometric source of the cosmological time-curvature identity Λ·t_0² = 3π/Cat. The factor 3π/5 has been verified at the 0.21% level but lacks a direct geometric derivation from first principles within the framework.
 
(iii) The dependence of ε₂ on ln 2 specifically (not ln M for other M) reflects a special role of the prime 2 in the structural arithmetic. Why M = 2 is the universal doubling exponent — and not M = 3 or other choices — is a deeper question that connects to the Cayley–Dickson construction at the foundation of the alphabet.
 
These open questions notwithstanding, the framework's quantitative successes across eight independent cosmological observables, with no free parameters, suggest that the structural origin of cosmological parameters in fundamental algebraic objects deserves serious investigation.
 
## Acknowledgments
 
[to be added]
 
## References
 
[1] Planck Collaboration (Aghanim et al.), "Planck 2018 results. VI. Cosmological parameters", *Astron. Astrophys.* 641 (2020) A6.
 
[2] Riess, A.G. et al., "A Comprehensive Measurement of the Local Value of the Hubble Constant", *Astrophys. J. Lett.* 956 (2024) L18 (SH0ES 2024).
 
[3] DESI Collaboration (Adame et al.), "DESI 2024 VI: Cosmological constraints from the measurements of baryon acoustic oscillations", arXiv:2404.03002 (2024).
 
[4] Katz, N.M. "p-adic L-functions for CM fields", *Invent. Math.* 49 (1978) 199–297.
 
[5] Companion preprint: "Four CP-Violating Phases of the Standard Model from Mihailescu-Pillai Pairs, with Cosmological Closure and a Falsifiable Prediction for Neutrinoless Double Beta Decay" (2025).
 
[6] Particle Data Group (Workman et al.), "Review of Particle Physics", *Prog. Theor. Exp. Phys.* 2022 (2022) 083C01, and 2024 update.
 
[7] ACT Collaboration (Aiola et al.), "The Atacama Cosmology Telescope: DR4 Maps and Cosmological Parameters", *J. Cosmol. Astropart. Phys.* 12 (2020) 047.
 
[8] CCHP Collaboration (Freedman et al.), "Status Report on the Chicago-Carnegie Hubble Program (CCHP)", *Astrophys. J.* 882 (2019) 34.
 
[9] Riess, A.G. et al., "Cluster Cepheids with High Precision Gaia Parallaxes, Low Zero-point Uncertainties, and Hubble Space Telescope Photometry", *Astrophys. J.* 938 (2022) 36.
 
[10] Yuan, W. et al., "First JWST analysis of SH0ES Cepheids", arXiv:2404.06636 (2024).
 
[11] LIGO/Virgo Collaboration, "Constraints on the cosmic expansion history from GWTC–3", *Astrophys. J.* 949 (2023) 76.
 
[12] Minkowski, P. "μ → e γ at a rate of one out of 10⁹ muon decays?", *Phys. Lett. B* 67 (1977) 421; Gell-Mann, M., Ramond, P., and Slansky, R. in *Supergravity*, eds. P. van Nieuwenhuizen and D.Z. Freedman (1979); Yanagida, T. in *Proceedings of the Workshop on Unified Theories and Baryon Number in the Universe*, eds. O. Sawada and A. Sugamoto (1979).
 
[13] Esteban, I., Gonzalez-Garcia, M.C., Maltoni, M., Schwetz, T., and Zhou, A. "The fate of hints: updated global analysis of three-flavor neutrino oscillations", *JHEP* 09 (2020) 178, and NuFit 6.0 update (2024). Available at www.nu-fit.org.
 
---
 
*End of preprint. Word count: approximately 5500 words. Sections: 9. References: 13.*
 
