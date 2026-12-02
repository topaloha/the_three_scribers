# K₂ boundary at a multiplicative prime; refinements of the Cassels–Tate pairing (checked 2026-12-02 for BOD.60)

Outside facts, gathered after the computation (raw copies in `literature/raw/k2_boundary/` and `literature/raw/cassels_tate_refinement/`, not versioned). Our own comparison is in BOD.60.

## Boundary of torsion-divisor symbols

- Schappacher–Scholl, "The boundary of the Eisenstein symbol", Math. Ann. 290 (1991), Prop. 3.2: for a split multiplicative fibre (Néron N-gon), ∂(Σ_j {f_j, g_j}) = ±(1/3N) Σ_{v ∈ Z/N} d(v) B₃(⟨v/N⟩) Φ, with d the component-degree function of the diamond divisor and Φ a generator of K′₁(fibre) ⊗ Q ≅ Q. The sign depends on the orientation of the polygon.
- Same paper, §3.4–3.5: K′₁ ⊗ Q = 0 unless the reduction is split multiplicative; for 1-gons and 2-gons the boundary of torsion symbols always vanishes (B₃(1 − x) = −B₃(x)).
- Goncharov–Levin, "Zagier's conjecture on L(E, 2)", Invent. Math. 132 (1998), eq. (4): the integrality condition Σ_ν d(P; ν) B₃(ν/(eN)) = 0, over an extension where the divisor is rational.
- Deninger–Scholl (Astérisque 209, 1992): the extra (non-integral) elements predicted by the rank formula have no general construction. No source identifies their regulators with L-values of twists.
- Brunault (arXiv:1504.08127, §5): an explicit case where a symbol fails to be integral at the generic fibre; the correction adds log 7 terms. This is a different phenomenon (tame symbols at points), not the special-fibre boundary.

## Quadratic refinements and the Cassels–Tate pairing

- Poonen–Stoll (Ann. of Math. 150, 1999): CT alternating for elliptic curves (Cassels 1962); the obstruction class c vanishes because O_E is a rational theta characteristic.
- Zarhin (1974) / Poonen–Rains (JAMS 25, 2012, Cor. 4.6, Thm 4.13): the theta-group quadratic form q on H¹(k, E[2]); Sel₂ is an intersection of two maximal isotropic subspaces, so q vanishes on Sel₂.
- Poonen–Rains (arXiv:1104.2105, Prop. 3.11): x ∪ x = 0 on H¹(E[2]) for elliptic curves.
- Morgan–Smith (arXiv:2103.08530, Remark 1.8): a Galois-invariant quadratic form on E[2] refining the Weil pairing makes the pairing alternating (recovers Cassels).
- No source in the survey constructs a canonical quadratic refinement of CT on Ш[2] itself.
- Explicit CT formula (Fisher–Schaefer–Stoll, "The yoga of the Cassels–Tate pairing", LMS JCM 13 (2010), Thm 5.2): ⟨a, a′⟩ = Π_v (f(P_v), M)_{A_v}, with f_j on the 2-covering, div f_j = 2D_j, and M the étale-algebra representative of a′.
