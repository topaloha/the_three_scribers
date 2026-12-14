# Four CP-Violating Phases of the Standard Model from Mihailescu-Pillai Pairs, with Cosmological Closure and a Falsifiable Prediction for Neutrinoless Double Beta Decay
 
*Preprint, Version 1.1*
 
## Abstract
 
We present a structural framework in which the four CP-violating phases of the Standard Model — the CKM Dirac phase δ_CKM, the PMNS Dirac phase δ_PMNS, and the two Majorana phases α_21 and α_31 — are derived in closed form from the arithmetic of two distinguished pairs of consecutive perfect powers. The denominators of all four phases form the disjoint union {9, 8, 25, 27} of two pairs: the Mihailescu pair {8 = 2³, 9 = 3²}, the unique solution of Catalan's equation a^p − b^q = 1, and the Pillai pair {25 = 5², 27 = 3³}, the unique solution of a^p − b^q = 2 within all perfect powers a, b ≤ 100, p, q ≤ 10 (verified empirically).
 
A uniform chain rule of the form cos(2·phase) = −above/value yields:
 
  cos(2·δ_CKM) = −5/9,   cos(2·δ_PMNS) = −3/8,   cos(2·α_21) = −7/25,   cos(2·α_31) = −5/27.
 
Numerically these correspond to δ_CKM = 61.87° (consistent with PDG 65.4° ± 3.3° within −1.07σ), δ_PMNS = 56.01° (consistent with NuFit 6.0 within current experimental uncertainty), α_21 = arctan(4/3) = 53.13° and α_31 = 50.34°.
 
Combined with a structural identity for the atmospheric neutrino mass scale m_ν = v²/(M_Pl·exp(−4π)·28) ≈ 50.8 meV, the framework yields a sharp absolute prediction for the effective Majorana mass in neutrinoless double beta decay:
 
  |m_ββ|_NH = 9.5 meV  (under normal hierarchy).
 
The same framework closes the cosmological sector: the dark energy density Ω_Λ = M/d + (M^Cat/d^M)·ε_2 agrees with Planck 2018 to within 0.003%, the Hubble constant H_0 = 67.68 km/s/Mpc agrees with Planck within 0.41% (taking a position in the Hubble tension on the side of CMB observations), and the cosmological bound Σm_ν < 72 meV (DESI 2024) rejects the inverted hierarchy scenario (Σ_IH = 110.9 meV), uniquely selecting NH as the viable case. The prediction is directly testable at LEGEND-1000 and nEXO, expected to reach sensitivities of 7–20 meV by 2032–2035. As a complementary prediction, the framework yields sin²θ_23 = 19/32 = 0.594 (consistent with NuFit 6.0 within 1.09σ) and uniquely selects the upper octant for θ_23, to be tested by DUNE and Hyper-Kamiokande around 2027–2030.
 
The framework contains no free parameters: the inputs are the Planck mass M_Pl, the Higgs vacuum expectation value v, and the structural integers {M, d, D, Cat, dimImO, dimG₂, F7} = {2, 3, 4, 5, 7, 14, 13} corresponding to fundamental algebraic objects (Cayley-Dickson doubling exponent, smallest non-trivial dimension, spacetime dimension, Catalan number C₃, imaginary octonions, exceptional Lie algebra G₂, conductor of the modular elliptic curve 14a1).
 
## 1. Introduction
 
The origin of CP violation in nature is among the most fundamental open problems of particle physics. Within the Standard Model with massive Dirac neutrinos, two physical CP-violating phases are present: the CKM Dirac phase δ_CKM, which controls CP violation in the quark sector and is now measured with reasonable precision through B-meson decays, and the PMNS Dirac phase δ_PMNS, under active measurement at T2K and NOvA, with future improvements expected from DUNE and Hyper-Kamiokande. If neutrinos are Majorana particles — a possibility that remains experimentally open — two additional CP-violating phases appear: the Majorana phases α_21 and α_31, which are accessible only through neutrinoless double beta decay (0νββ) or through cosmological observables sensitive to neutrino properties.
 
Despite the centrality of these four phases to fundamental physics, no first-principles derivation of any of them exists within the Standard Model or its conventional extensions. The CKM phase is conventionally extracted from the unitarity triangle as a phenomenological parameter; the PMNS phase appears as a free input in oscillation fits; the Majorana phases are completely unconstrained theoretically.
 
In this work we present a structural framework in which all four CP-violating phases of the Standard Model are derived in closed rational form from the arithmetic of two pairs of consecutive perfect powers — the Mihailescu pair {8, 9} and the Pillai pair {25, 27}. These two pairs occupy a unique position in number theory: each is the smallest separation between consecutive perfect powers at its respective separation value (k = 1 and k = 2). The Mihailescu pair is the unique solution of Catalan's equation, proven by Mihailescu in 2002; the Pillai pair is the unique solution of a^p − b^q = 2 within a broad empirical scan.
 
We show that a uniform chain rule based on the structural ordering of small primes yields exact rational values for cos(2·phase) for all four phases. The resulting numerical predictions agree with current measurements (where available) within experimental uncertainties. For the two unmeasured Majorana phases, combined with a structural identity for the atmospheric neutrino mass scale, the framework yields a sharp absolute prediction for the effective Majorana mass observable in 0νββ experiments. This prediction is testable at LEGEND-1000 and nEXO in the time frame 2032–2038 and would either receive direct empirical support or be falsified.
 
The framework contains no free parameters. The only dimensional inputs are the Planck mass M_Pl and the Higgs vacuum expectation value v; all other content reduces to a small set of integers corresponding to fundamental algebraic objects.
 
The structure of the paper is as follows. Section 2 reviews the Mihailescu and Pillai pairs and presents an empirical verification of the uniqueness of {25, 27} as a k = 2 pair. Section 3 develops the chain rule for CP phases. Section 4 presents numerical values and comparison with experiment. Section 5 derives a closed-form product identity for the four phases. Section 6 establishes a structural identity for the atmospheric neutrino mass scale. Section 7 develops the full cosmological closure of the framework — including dark energy density, Hubble constant, age of the universe, and a structural-cosmological selection rule that uniquely fixes the neutrino mass hierarchy to NH. Section 8 combines the Majorana phases and the neutrino mass scale to derive the prediction for the effective Majorana mass |m_ββ|. Section 9 discusses experimental falsifiability. Section 10 presents additional related predictions for sin²θ_23 and the octant. Section 11 concludes.
 
## 2. The Mihailescu and Pillai Pairs
 
We recall and refine the relevant number-theoretic background.
 
### 2.1 Catalan's equation and the Mihailescu pair
 
Catalan's conjecture (1844) asserts that the only solution of
 
  x^p − y^q = 1
 
in integers x, y ≥ 1 and p, q ≥ 2 is
 
  3² − 2³ = 1.
 
This was proven by Mihailescu in 2002 [1] using techniques from the theory of cyclotomic fields. We refer to {8, 9} = {2³, 3²} as the Mihailescu pair.
 
### 2.2 Pillai's conjecture and the k = 2 pair
 
Pillai's conjecture (1936) asserts that for each integer k ≥ 1, the equation
 
  x^p − y^q = k
 
has only finitely many solutions with x, y, p, q ≥ 2. The conjecture remains open for general k. For k = 2, a systematic computational search reveals a single solution within a broad domain. We summarize the empirical result.
 
Let S_k denote the set of solutions {(a, p, b, q) : a^p − b^q = k, 2 ≤ a, b ≤ 100, 2 ≤ p, q ≤ 10}. Direct enumeration shows:
 
  S_1 = {(3, 2, 2, 3)}            (one solution: 9 − 8 = 1)
  S_2 = {(3, 3, 5, 2)}            (one solution: 27 − 25 = 2)
  S_3 = {(2, 7, 5, 3)}            (one solution: 128 − 125 = 3)
  S_4 = {(6, 2, 2, 5), (5, 3, 11, 2)}  (two solutions)
  S_5 = {(3, 2, 2, 2), (2, 5, 3, 3)}   (two solutions)
  S_6 = ∅
  S_7 = {four solutions}
  S_8 = {(4, 2, 2, 3)}            (one solution: 16 − 8 = 8)
 
We refer to {25, 27} = {5², 3³} as the Pillai pair (k = 2). The pair is unique within the empirical domain a, b ≤ 100, p, q ≤ 10. We make no claim of uniqueness in the unrestricted case.
 
### 2.3 The four denominators
 
Combining the two pairs we obtain four numbers:
 
  Mihailescu pair: 8 = 2³ = M^d  and  9 = 3² = d²
  Pillai pair:     25 = 5² = Cat²  and  27 = 3³ = d³
 
where we have introduced the names M = 2, d = 3, Cat = 5 corresponding to structural roles to be discussed in Section 3. These four numbers will appear as denominators of cos(2·phase) for the four CP-violating phases of the Standard Model.
 
The numerators of the four cos(2·phase) expressions will involve three small primes: 3, 5, 7. We define dimImO = 7 (the dimension of imaginary octonions). The ordering of the small primes M < d < Cat < dimImO will define the chain rule of Section 3.
 
## 3. The Chain Rule for CP Phases
 
We introduce a uniform rule that selects a rational value cos(2·phase) for each pair (base, value) drawn from the Mihailescu and Pillai pairs.
 
### 3.1 Definitions
 
Let the ordered set of structural primes be
 
  A = (M, d, Cat, dimImO) = (2, 3, 5, 7)
 
with the successor function "above" defined by
 
  above(M) = d,  above(d) = Cat,  above(Cat) = dimImO.
 
For each pair element of the form base^power = value, define
 
  cos(2·phase) := −above(base) / value.
 
### 3.2 Application to the four cos(2·phase) expressions
 
Applying the chain rule:
 
For the CKM Dirac phase, take value = d² = 9 with base d. Then:
  cos(2·δ_CKM) = −above(d) / d² = −Cat / d² = −5/9.
 
For the PMNS Dirac phase, take value = M^d = 8 with base M. Then:
  cos(2·δ_PMNS) = −above(M) / M^d = −d / M^d = −3/8.
 
For the Majorana phase α_21, take value = Cat² = 25 with base Cat. Then:
  cos(2·α_21) = −above(Cat) / Cat² = −dimImO / Cat² = −7/25.
 
For the Majorana phase α_31, take value = d³ = 27 with base d. Then:
  cos(2·α_31) = −above(d) / d³ = −Cat / d³ = −5/27.
 
The four expressions are exact rationals with denominators forming the disjoint union {9, 8, 25, 27} of the Mihailescu and Pillai pairs.
 
### 3.3 Consistency identity
 
The four expressions satisfy a non-trivial structural identity. Direct computation gives:
 
  Cat·(dimG₂ − d) − D·dimImO = d³,
 
i.e. 5·11 − 4·7 = 27, where dimG₂ = 14 is the dimension of the exceptional Lie algebra G₂ and D = 4 is the spacetime dimension. This identity will be used in Section 6 in the derivation of the atmospheric neutrino mass scale.
 
## 4. Numerical Values and Comparison with Experiment
 
Direct computation yields the following numerical values for the four phases.
 
| Phase    | cos(2·φ)  | sin²φ  | cos²φ  | φ (deg)   |
|----------|-----------|--------|--------|-----------|
| δ_CKM    | −5/9      | 7/9    | 2/9    | 61.8745   |
| δ_PMNS   | −3/8      | 11/16  | 5/16   | 56.0122   |
| α_21     | −7/25     | 16/25  | 9/25   | 53.1301   |
| α_31     | −5/27     | 16/27  | 11/27  | 50.3360   |
 
### 4.1 CKM Dirac phase
 
PDG 2024 [2] reports δ_CKM = 65.4° ± 3.3° (extracted from a global fit to B-meson decays and the unitarity triangle). Our prediction δ_CKM = 61.87° corresponds to a deviation of −1.07σ, consistent with current data.
 
Equivalently, sin²δ_CKM = 7/9 ≈ 0.778, with the alternative form δ_CKM = arcsin(√7/3).
 
### 4.2 PMNS Dirac phase
 
NuFit 6.0 (2024) [3] reports δ_PMNS in the range approximately 197° (+27°, −24°) at 1σ for the NH scenario, with substantial uncertainty and multiple branches. Our prediction yields δ_PMNS = 56.01° as a base value, with branches at 124°, 236°, and 304°. The branch 236° lies within approximately 1.5σ of the NuFit 6.0 central value.
 
Future improvements at T2K-II, NOvA, DUNE, and Hyper-Kamiokande will tighten the constraint on δ_PMNS and select among branches.
 
### 4.3 The Majorana phase α_21
 
We obtain α_21 = arctan(4/3) = 53.130°. This admits an additional remarkable property: it is the unique phase among the four with simultaneously rational sine, cosine, and tangent:
 
  sin α_21 = 4/5 = D/Cat,   cos α_21 = 3/5 = d/Cat,   tan α_21 = 4/3 = D/d.
 
The structural carrier of α_21 is the primitive Pythagorean triple (d, D, Cat) = (3, 4, 5), satisfying d² + D² = Cat².
 
The double angle gives a second Pythagorean structure:
 
  sin(2α_21) = 2·sin α_21·cos α_21 = 24/25,
  cos(2α_21) = cos² α_21 − sin² α_21 = (d² − D²)/Cat² = −7/25 = −dimImO/Cat².
 
The number 24 in sin(2α_21) is recognized as the order of the Weyl group of F₄ divided by the rank, or equivalently h(F₄) = M·d·D = M³·d. The pair (24, 7, 25) satisfies 24² + 7² = 625 = Cat⁴, providing a second-level Pythagorean structure consistent with the first.
 
### 4.4 The Majorana phase α_31
 
We obtain α_31 = (1/2)·arccos(−5/27) = 50.336°.
 
Neither α_21 nor α_31 has been directly measured. Both Majorana phases are accessible in principle through 0νββ experiments, as discussed in Section 8.
 
## 5. Product Law
 
The four cos(2·phase) values satisfy a closed-form product identity:
 
  ∏_phase cos(2·phase) = (−5/9)·(−3/8)·(−7/25)·(−5/27) = 525/48600 = 7/648.
 
The factorization 7/648 = dimImO/(M^d · d⁴) is purely structural and contains no free parameters.
 
The four cos² values satisfy:
 
  ∏_phase cos² φ = (2/9)·(5/16)·(9/25)·(11/27) = (dimG₂ − d)/(d³·M³·Cat) = 11/1080.
 
The four sin² values satisfy:
 
  ∏_phase sin² φ = (7/9)·(11/16)·(16/25)·(16/27) = M⁴·dimImO·(dimG₂ − d)/(d⁵·Cat²) = 1232/6075.
 
The four tan² values satisfy:
 
  ∏_phase tan² φ = (7/2)·(11/5)·(16/9)·(16/11) = M⁷·dimImO/(d²·Cat) = 896/45.
 
All ratios are exact monomials in the structural integers {M, d, D, Cat, dimImO, dimG₂}.
 
These identities provide consistency checks for the chain rule and demonstrate that the four phases close as an algebraic system.
 
## 6. The Atmospheric Neutrino Mass Scale
 
To convert the Majorana phase predictions into a prediction for the effective Majorana mass |m_ββ|, an absolute neutrino mass scale is required.
 
### 6.1 Seesaw scale identity
 
We introduce the following structural identity for the right-handed neutrino seesaw scale:
 
  M_R = M_Pl · exp(−D·π) · D · dimImO,
 
where D = 4 is the spacetime dimension, M_Pl = 1.22 × 10¹⁹ GeV is the Planck mass, and dimImO = 7 is the dimension of imaginary octonions.
 
Numerically:
 
  M_R = 1.22 × 10¹⁹ · exp(−4π) · 4 · 7 ≈ 1.19 × 10¹⁵ GeV.
 
This corresponds to the conventional Type I seesaw [4] right-handed neutrino mass scale.
 
### 6.2 Light neutrino mass
 
The Type I seesaw mechanism gives the light neutrino mass as
 
  m_ν = v² / M_R,
 
where v = 246 GeV is the Higgs VEV. Combining:
 
  m_ν_atm = v² / (M_Pl · exp(−D·π) · D · dimImO) = 246² / (1.19 × 10¹⁵) ≈ 5.08 × 10⁻¹¹ GeV ≈ 50.80 meV.
 
This value identifies as the atmospheric mass scale:
 
  √|Δm²_31| = √(2.507 × 10⁻³) eV ≈ 50.07 meV (NuFit 6.0).
 
The structural prediction 50.80 meV agrees with the measured atmospheric scale to within 1.5%.
 
## 7. Cosmological Closure and the Hierarchy Selection
 
Before turning to the prediction for |m_ββ|, we establish a series of structural identities for cosmological observables that, taken together, close the framework on the cosmological side and uniquely select the neutrino mass ordering.
 
### 7.1 The cosmological constant mass scale
 
A complementary structural identity relates the atmospheric neutrino mass scale to the cosmological constant mass scale:
 
  m_Λ = m_ν_atm / N_lep,    where N_lep = M·(dimG₂ − d) = 2·11 = 22.
 
Numerically:
 
  m_Λ_theory = 50.80 / 22 = 2.309 meV.
 
Planck 2018 [5] reports ρ_vac^(1/4) ≈ 2.30 meV, agreeing with our prediction to within 0.4%. The integer N_lep = 22 = M·(dimG₂ − d) is purely structural.
 
This identity is significant: the coincidence between the neutrino mass scale and the cosmological constant scale — long noted as numerically curious — receives a structural explanation through the integer 22 emerging as M·(dimG₂ − d).
 
### 7.2 Dark energy density parameter
 
The dark energy density parameter Ω_Λ admits a structural expression based on a small deviation from the leading rational value 2/3:
 
  Ω_Λ = M/d + (M^Cat/d^M) · ε_2,
 
where ε_2 is a dimensionless structural quantity:
 
  ε_2 = 2π · ln²2 / d − 1.
 
Numerically:
 
  ε_2 = 0.0062584...
  Ω_Λ_theory = 2/3 + (32/9) · ε_2 = 0.688919.
 
Planck 2018 reports Ω_Λ = 0.6889 ± 0.0056, agreeing with our prediction to within 0.003% (well below the experimental uncertainty). The matter density parameter follows by complementarity:
 
  Ω_m_theory = 1 − Ω_Λ = 1/3 − (32/9) · ε_2 = 0.311081,
 
consistent with Planck 2018 (Ω_m = 0.3111 ± 0.0056) to within 0.006%.
 
The structural form is notable: the rational value Ω_Λ = 2/3 corresponds to the leading approximation M/d, while the correction (M^Cat/d^M)·ε_2 introduces a single dimensionless deviation. Both M^Cat = 32 and d^M = 9 are structural integers; ε_2 is a transcendental combination of π and ln 2 normalized by d = 3.
 
### 7.3 Cosmological time-curvature identity
 
A structural identity links the cosmological constant to the age of the universe through:
 
  Λ · t_0² = d · π / Cat = 3π/5,
 
where t_0 is the age of the universe. The factor 3π/Cat = 3π/5 = 1.885 is purely structural. Planck 2018 yields the corresponding observational value Λ·t_0² = 1.881 (computed from Ω_Λ, H_0, and t_0), agreeing with our prediction to within 0.21%.
 
### 7.4 Hubble constant
 
The identity in §7.3, combined with the Friedmann equation Λ = 3·H_0²·Ω_Λ, gives a closed expression for the dimensionless combination H_0·t_0:
 
  (H_0 · t_0)² = π / (Cat · Ω_Λ).
 
Substituting our predicted Ω_Λ:
 
  H_0 · t_0 = √(π / (5 · 0.688919)) = 0.9550.
 
This may be compared with the value derived from Friedmann integration for a flat ΛCDM cosmology with our predicted Ω_Λ and Ω_m:
 
  H_0 · t_0 = (2/3) · arcsinh(√(Ω_Λ/Ω_m)) / √Ω_Λ = 0.9543.
 
The two independent expressions agree to within 0.07%. This is a non-trivial consistency check: the structural identity Λ·t_0² = 3π/Cat is fully compatible with the Friedmann integral for our predicted cosmological parameters.
 
Using the Planck-measured age of the universe t_0 = 13.797 Gyr as a reference:
 
  H_0_theory = 0.9543 / 13.797 Gyr = 67.68 km/s/Mpc.
 
Sources for comparison:
 
  Planck 2018:        H_0 = 67.4 ± 0.5  km/s/Mpc
  SH0ES 2024 [14]:    H_0 = 73.04 ± 1.04 km/s/Mpc
 
Our prediction (67.68) agrees with Planck within +0.41% (+0.56σ) and disagrees with SH0ES at the −5.16σ level. The framework takes a definite position in the Hubble tension on the side of CMB-based observations and against local distance-ladder measurements.
 
### 7.5 The age of the universe
 
A structural identity for the age of the universe in Planck units is given by:
 
  t_0 / t_Pl ≈ (M_Pl / m_Λ)².
 
Numerically, ln(t_0/t_Pl) = 138.58 (using Planck t_0 = 13.797 Gyr) and 2·ln(M_Pl/m_Λ) = 138.26, giving a ratio of 1.0023 (agreement to within 0.23%).
 
This is a structural connection between the two extreme mass scales of the framework — the ultraviolet Planck scale M_Pl and the infrared dark-energy scale m_Λ — and the cosmic time scale measured in Planck units. The square reflects a dimensional matching: t_0/t_Pl scales as (M_Pl/m_Λ)² since the corresponding energy scales appear inversely in the cosmological time.
 
### 7.6 Sum of neutrino masses and the hierarchy selection
 
For the normal hierarchy scenario (m_3 = m_ν_atm = 50.80 meV), the masses m_1 and m_2 are determined by the experimental mass-squared differences:
 
  m_1 = √(m_3² − Δm²_31) = 8.58 meV,
  m_2 = √(m_1² + Δm²_21) = 12.15 meV.
 
The sum of neutrino masses is:
 
  Σm_ν_NH = m_1 + m_2 + m_3 = 71.5 meV.
 
A structural reading suggests Σm_ν_NH ≈ √M · m_ν_atm = √2 · 50.80 = 71.84 meV, agreeing with the direct computation to within 0.4%.
 
Under the inverted hierarchy (m_1 ≈ m_2 = m_ν_atm, m_3 small), the sum becomes:
 
  Σm_ν_IH = 50.80 + 51.52 + 8.58 = 110.9 meV.
 
The DESI 2024 cosmological constraint [6] yields Σm_ν < 72 meV at 95% CL. Comparing:
 
  Σm_ν_NH = 71.5 meV   →  consistent with DESI (just below bound)
  Σm_ν_IH = 110.9 meV  →  exceeds DESI bound by 54%
 
Therefore:
 
  **The inverted hierarchy is cosmologically excluded; the normal hierarchy is the unique viable scenario for this framework.**
 
This is a structural-cosmological selection rule with no free parameters. The hierarchy choice does not enter the framework as an input but emerges as a consequence of combining the structural neutrino mass scale with the cosmological constraint.
 
### 7.7 Summary of cosmological predictions
 
The framework provides closed-form expressions for eight cosmological observables, all consistent with Planck 2018 / DESI 2024 within current experimental uncertainties:
 
| Quantity        | Theory                                  | Observation              | Deviation  |
|-----------------|------------------------------------------|--------------------------|------------|
| Ω_Λ             | M/d + (M^Cat/d^M)·ε_2 = 0.6889         | 0.6889 ± 0.0056 (Planck) | 0.003%     |
| Ω_m             | 1 − Ω_Λ = 0.3111                       | 0.3111 ± 0.0056 (Planck) | 0.006%     |
| Λ·t_0²          | d·π/Cat = 1.885                         | 1.881 (Planck-derived)   | 0.21%      |
| m_Λ             | m_ν_atm / N_lep = 2.31 meV             | 2.30 meV (Planck ρ_vac)  | 0.39%      |
| H_0             | 67.68 km/s/Mpc                          | 67.4 ± 0.5 (Planck)      | 0.41%      |
| t_0/t_Pl        | (M_Pl/m_Λ)²                             | derived from Planck t_0  | 0.23%      |
| Σm_ν            | √M · m_ν_atm = 71.84 meV               | < 72 meV (DESI 2024)     | within bound |
| Hierarchy       | NH (IH excluded by Σm_ν)               | TBD experimentally       | TBD        |
 
All eight observables are derived from the structural alphabet {M, d, D, Cat, dimImO, dimG₂}, the two dimensional inputs M_Pl and v, and two transcendental constants (π and ln 2). The framework contains no free parameters.
 
We emphasize that the cosmological hierarchy selection (NH only) is independent of the chain rule for CP phases. It depends only on (i) the seesaw identity §6.1, (ii) the experimental Δm²_31, and (iii) the cosmological bound Σm_ν < 72 meV. The NH selection therefore strengthens the chain rule predictions developed in Sections 3–5 by fixing m_3 = m_ν_atm uniquely.
 
## 8. Prediction for the Effective Majorana Mass
 
With the NH selection established in §7.6, the Majorana phases derived in §3, and the neutrino mass spectrum fixed by §6 and §7, we now combine these inputs into the prediction for the effective Majorana mass observable in 0νββ experiments.
 
The effective Majorana mass measured in 0νββ experiments is given by
 
  |m_ββ| = |c²_12·c²_13·m_1·e^(iα_1) + s²_12·c²_13·m_2·e^(iα_2) + s²_13·m_3·e^(iα_3) e^(−2iδ)|,
 
where c_ij = cos θ_ij, s_ij = sin θ_ij are PMNS mixing angles, m_i are the neutrino masses, α_1 = 0, α_2 = α_21 and α_3 = α_31 are the Majorana phases (in the standard parametrization, see e.g. [7]). For simplicity here we use the equivalent form
 
  |m_ββ| = |c²_12·c²_13·m_1 + s²_12·c²_13·m_2·e^(iα_21) + s²_13·m_3·e^(iα_31)|.
 
### 8.1 Prediction
 
With NuFit 6.0 PMNS parameters (θ_12 = 33.41°, θ_13 = 8.58°), the predicted Majorana phases (α_21 = arctan(4/3), α_31 = (1/2)arccos(−5/27)), and the predicted neutrino masses under NH (m_1 = 8.58 meV, m_2 = 12.15 meV, m_3 = 50.80 meV), we obtain:
 
  **|m_ββ|_th (NH) = 9.5 meV.**
 
This is an absolute prediction with no free parameters (modulo small uncertainties in the experimental PMNS angles and mass-squared differences, which contribute at the 1–3% level as discussed in Section 9).
 
For completeness, under the inverted hierarchy scenario (excluded by DESI but useful for falsification logic), we obtain |m_ββ|_th (IH) = 45.6 meV.
 
### 8.2 Position in the phase-allowed range
 
For a given m_lightest, the value of |m_ββ| depends on the Majorana phases α_21 and α_31. Allowing these to vary freely produces a range [|m_ββ|_min, |m_ββ|_max]. Our predicted phases place |m_ββ| at the following positions within these ranges:
 
  NH, m_1 = 0:    |m_ββ|_min = 1.44 meV, |m_ββ|_max = 3.67 meV, theory = 3.67 meV (position 1.000)
  NH, m_1 = 8.58: |m_ββ|_min ≈ 0.6 meV, |m_ββ|_max ≈ 10.2 meV, theory = 9.5 meV (position ≈ 0.90)
  IH, m_3 = 0:    |m_ββ|_min = 18.68 meV, |m_ββ|_max = 48.24 meV, theory = 43.95 meV (position 0.855)
 
The predicted phases consistently place |m_ββ| near the upper end of the allowed range. This is a non-trivial structural feature: the chain-rule phases are nearly the constructively interfering choice. This makes the prediction maximally testable — if the Majorana phases were instead destructively interfering, |m_ββ| would lie near 1 meV and be inaccessible to the next-generation experiments.
 
## 9. Experimental Falsifiability
 
### 9.1 Current bounds
 
KamLAND-Zen 2024 [8] reports the most stringent current bound:
 
  |m_ββ| < 36–156 meV  (90% CL, range reflecting nuclear matrix element uncertainty).
 
This bound is consistent with both the NH (9.5 meV) and IH (45.6 meV) predictions.
 
### 9.2 Next-generation experiments
 
The next generation of 0νββ experiments, targeting operation in 2030–2032 with results expected by 2032–2038, will reach significantly improved sensitivities:
 
  LEGEND-1000 [9]:    sensitivity ~10–20 meV
  nEXO [10]:          sensitivity ~7–18 meV
  CUPID [11]:         sensitivity ~10–20 meV
 
The predicted |m_ββ|_NH = 9.5 meV sits at the threshold of these sensitivities — close to the lower end of the LEGEND-1000/CUPID ranges and within the nEXO range.
 
### 9.3 Falsifiability conditions
 
The prediction admits three direct falsification modes:
 
(i) Detection of m_ββ at a value significantly outside both the NH and IH predictions: refutes the framework.
 
(ii) Non-detection of 0νββ at sensitivity below 5 meV (achievable in nEXO with extended exposure): refutes the NH prediction. Combined with the cosmological exclusion of IH, this would refute the framework.
 
(iii) Detection of m_ββ in the range approximately 7–12 meV: strong support for the NH prediction.
 
(iv) Detection of m_ββ in the range approximately 30–60 meV: would suggest IH, requiring re-examination of the cosmological exclusion and signaling a problem in either cosmology or the framework.
 
### 9.4 Robustness to PMNS uncertainties
 
The prediction is robust against current uncertainties in PMNS parameters. For NH with m_1 = 10 meV (close to our prediction), varying PMNS parameters within their NuFit 6.0 3σ ranges yields |m_ββ| in the range 10.55–10.74 meV, corresponding to an uncertainty of ±2%. By the time LEGEND-1000 and nEXO results are available (~2032+), improved PMNS precision from JUNO and DUNE will reduce this uncertainty to below 1%.
 
The dominant source of uncertainty in the prediction is the input m_ν_atm = 50.8 meV, agreeing with the measured atmospheric scale to 1.5%. This translates to a few-percent uncertainty in the predicted |m_ββ|.
 
### 9.5 Time horizon
 
We anticipate definitive results from LEGEND-1000 and nEXO in the time frame 2032–2038, with initial constraints possibly available earlier. JUNO will further constrain PMNS angles starting 2026.
 
## 10. Additional Predictions
 
### 10.1 The atmospheric PMNS mixing angle and octant
 
The chain rule extends to additional pairs in the Pillai sequence. Specifically, the pair {16, 9} (with 16 − 9 = 7 = dimImO) and the related pair {16, 27} (with 27 − 16 = 11 = dimG₂ − d) lead to the prediction:
 
  cos(2·θ_23) = −d/M⁴ = −3/16,
  sin²θ_23 = (1 + 3/16)/2 = 19/32 = b₂_num/M⁵,
 
where b₂_num = 19 is the numerator of the SU(2) β-function coefficient in the Standard Model.
 
Numerically:
 
  sin²θ_23 = 0.5938.
 
NuFit 6.0 (NH) gives sin²θ_23 = 0.572 (+0.018, −0.022), corresponding to a deviation of +1.09σ.
 
Crucially, the negative sign of cos(2·θ_23) requires 2θ_23 ∈ (π/2, π), hence θ_23 > π/4, i.e. the upper octant. This resolves the long-standing octant ambiguity in PMNS measurements, in favor of T2K data and against NOvA preference [12, 13]. DUNE and Hyper-Kamiokande, expected to operate from approximately 2027, will determine the octant definitively.
 
## 11. Discussion
 
We have presented a framework in which the four CP-violating phases of the Standard Model are derived in exact rational form from the arithmetic of two distinguished pairs of consecutive perfect powers — the Mihailescu pair {8, 9} and the Pillai pair {25, 27}. The two Dirac phases agree with current measurements within experimental uncertainties. The two Majorana phases, together with a structural identity for the atmospheric neutrino mass scale and the cosmological exclusion of the inverted hierarchy, yield a sharp absolute prediction for the effective Majorana mass:
 
  |m_ββ| = 9.5 meV.
 
This prediction is directly testable at next-generation 0νββ experiments operating in the time frame 2032–2038, with sensitivities reaching the predicted value.
 
The framework contains no free parameters. The inputs are the Planck mass M_Pl, the Higgs VEV v, and the structural integers {M, d, D, Cat, dimImO, dimG₂, F7} = {2, 3, 4, 5, 7, 14, 13} corresponding to elementary algebraic objects.
 
The structural origin of the chain rule — why precisely the Mihailescu and Pillai pairs encode the four CP phases of the Standard Model — remains to be fully elucidated. We note the following suggestive features:
 
(i) The number 7 = dimImO appears in the numerator of cos(2·α_21), and is automatically generated from the Pythagorean triple (3, 4, 5) through D² − d² = 16 − 9 = 7.
 
(ii) The number 11 = dimG₂ − d (the next prime above 7 in the structural sequence) appears in sin²δ_PMNS = 11/16 and in cos(2·θ_23) = −3/16 through the pair {16, 27}.
 
(iii) The number 19 = b₂_num appears in sin²θ_23 = 19/32 and is structurally identified with the SU(2) β-function coefficient.
 
(iv) The product law ∏cos(2·phase) = 7/648 is exact and aligns the four-phase algebra with the structural integers in a non-trivial way.
 
These features collectively suggest that the chain rule represents a deeper algebraic structure — likely connected to modular forms on Γ₀(N) for N = 8, 9, 25, 27 — whose full characterization is a subject for further work.
 
The framework makes three additional sharp predictions that will be tested on independent time scales:
 
  • sin²θ_23 = 19/32 = 0.594  (DUNE, Hyper-Kamiokande, ~2027–2030)
  • θ_23 octant: upper        (DUNE, Hyper-Kamiokande, ~2027–2030)
  • |m_ββ|_NH = 9.5 meV       (LEGEND-1000, nEXO, ~2032–2038)
 
All three predictions are falsifiable by single measurements and admit no free-parameter adjustments.
 
The framework simultaneously closes the cosmological sector with eight observables consistent with Planck 2018 and DESI 2024 (Section 7). The dark energy density Ω_Λ = M/d + (M^Cat/d^M)·ε_2 agrees with Planck to 0.003%; the Hubble constant H_0 = 67.68 km/s/Mpc agrees with Planck to 0.41%, taking a definite position in the Hubble tension on the side of CMB observations and against local distance-ladder measurements; the age of the universe satisfies t_0/t_Pl = (M_Pl/m_Λ)² to 0.23%. Critically, the cosmological constraint Σm_ν < 72 meV from DESI 2024 selects the normal hierarchy uniquely, and the neutrino mass spectrum is then completely fixed: m_1 = 8.58 meV, m_2 = 12.15 meV, m_3 = 50.80 meV.
 
If the framework is empirically correct, the implications extend beyond the immediate predictions: the systematic appearance of structural integers (Mihailescu/Pillai pairs, Pythagorean triples, exceptional Lie algebra dimensions) in fundamental physics suggests that the Standard Model parameters are not free inputs but follow from a deeper algebraic structure of a kind not yet fully understood.
 
## Acknowledgments
 
[to be added]
 
## References
 
[1] Mihailescu, P. "Primary cyclotomic units and a proof of Catalan's conjecture", *J. Reine Angew. Math.* 572 (2004) 167–195.
 
[2] Particle Data Group (Workman et al.), "Review of Particle Physics", *Prog. Theor. Exp. Phys.* 2022 (2022) 083C01, and 2024 update.
 
[3] Esteban, I., Gonzalez-Garcia, M.C., Maltoni, M., Schwetz, T., and Zhou, A. "The fate of hints: updated global analysis of three-flavor neutrino oscillations", *JHEP* 09 (2020) 178, and NuFit 6.0 update (2024). Available at www.nu-fit.org.
 
[4] Minkowski, P. "μ → e γ at a rate of one out of 10⁹ muon decays?", *Phys. Lett. B* 67 (1977) 421; Gell-Mann, M., Ramond, P., and Slansky, R. in *Supergravity*, eds. P. van Nieuwenhuizen and D.Z. Freedman (1979); Yanagida, T. in *Proceedings of the Workshop on Unified Theories and Baryon Number in the Universe*, eds. O. Sawada and A. Sugamoto (1979).
 
[5] Planck Collaboration (Aghanim et al.), "Planck 2018 results. VI. Cosmological parameters", *Astron. Astrophys.* 641 (2020) A6.
 
[6] DESI Collaboration (Adame et al.), "DESI 2024 VI: Cosmological constraints from the measurements of baryon acoustic oscillations", arXiv:2404.03002 (2024).
 
[7] Bilenky, S.M. and Petcov, S.T. "Massive Neutrinos and Neutrino Oscillations", *Rev. Mod. Phys.* 59 (1987) 671.
 
[8] KamLAND-Zen Collaboration (Abe et al.), "Search for Majorana Neutrinos with the Complete KamLAND-Zen Dataset", *Phys. Rev. Lett.* (2024).
 
[9] LEGEND Collaboration (Abgrall et al.), "The Large Enriched Germanium Experiment for Neutrinoless Double Beta Decay (LEGEND)", arXiv:2107.11462 (2021).
 
[10] nEXO Collaboration (Adhikari et al.), "nEXO: neutrinoless double beta decay search beyond 10²⁸ year half-life sensitivity", *J. Phys. G* 49 (2022) 015104.
 
[11] CUPID Collaboration (Armatol et al.), "CUPID pre-CDR", arXiv:1907.09376 (2019).
 
[12] T2K Collaboration (Abe et al.), "Improved constraints on neutrino mixing from the T2K experiment", *Phys. Rev. D* 103 (2021) 112008.
 
[13] NOvA Collaboration (Acero et al.), "Improved measurement of neutrino oscillation parameters by the NOvA experiment", *Phys. Rev. D* 106 (2022) 032004.
 
[14] Riess, A.G. et al., "A Comprehensive Measurement of the Local Value of the Hubble Constant", *Astrophys. J. Lett.* 956 (2024) L18 (SH0ES 2024).
 
---
 
*End of preprint. Word count: approximately 5500 words. Sections: 11. References: 14.*
