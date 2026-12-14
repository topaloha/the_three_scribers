# Full 2-descent for the STP.36 quark and lepton curves

Worker report, 2026-11-09. Scripts: `reports/two_descent/`. Logs: `reports/two_descent/logs/`. PARI 2.17.2 through cypari2, with a 2 GB PARI stack and `OMP_NUM_THREADS=1`. Run times: main script < 1 s, Q suite about 3 s, quadratic suite about 6 s. Nothing in `theory/`, `checks/` or `papers/` was touched, and nothing was committed.

## Verdict

| curve | field | dim_F2 Sel_2(E/K) | frozen prediction | from E(K)[2] | from known points | not explained |
|---|---|---|---|---|---|---|
| quark E1 = E0^(3-sqrt2) | Q(sqrt 2) | **3** | 3 | 2 | 1 (the point Q) | 0 |
| lepton E0^(110(14+sqrt42)) | Q(sqrt 42) | **4** | 4 | 2 | none known | 2 |

**Both frozen predictions match.**

- **Quark (T, unconditional).** Sel_2 = <delta(T1), delta(T2), delta(Q)>. So rank E1(K) = 1 and Sha(E1/K)[2] = 0.
  - delta(Q) is not in delta(E[2]), so the index [E1(K) : <Q> + E(K)_tors] is odd.
  - Together with the repository's BSD output (|Sha| · index^-2 = 1), |Sha| = index^2 is odd.
- **Lepton (T).** rank E(K) + dim Sha(E/K)[2] = 2.
  - Rank 0 follows from the repository's L(E/K,1) = 2.68 ≠ 0. This uses Zhang's theorem (Ann. of Math. 2001) for modular curves over totally real fields; modularity over real quadratic fields is Freitas–Le Hung–Siksek (2015). Zhang's discrete-series hypothesis holds because E has multiplicative reduction (I2) at 𝔭3 and at 𝔭11'. These attributions are from memory and were not re-checked; ask webresearcher to confirm them.
  - With rank 0: **Sha(E/K)[2] ≅ (Z/2)^2**. With |Sha|_an = 4 and the alternating Cassels–Tate pairing, this means Sha ≅ (Z/2)^2 under BSD, exactly as frozen.
- **2-parity.** (−1)^(dim Sel_2 − 2) equals the root number for both curves: −1 for the quark, +1 for the lepton.

## Method (`two_descent_lib.py`)

Model: y^2 = (x − e1)(x − e2)(x − e3), with e_i integral in K. Kummer map: P ↦ (x − e1, x − e2) in (K*/K*^2)^2, with the usual modification at (e1, 0) and (e2, 0).

1. **S.** The primes dividing 2(e1−e2)(e1−e3)(e2−e3). This contains every prime above 2 and every bad prime; extra good primes are harmless.
2. **K(S,2).** {x in K*/K*^2 : v_q(x) even for q not in S}. Basis:
   - the torsion unit, the fundamental units, and the S-unit generators from `bnfsunit`;
   - one element per even cyclic factor of the S-class group Cl_S. For such a factor with generator g of order d, the element is x with (x) = g^d · (S-ideal), found with `bnfisprincipal` and `matsolvemod`.

   Checks: dim = r1 + r2 + |S| + dim Cl_S[2]; every generator has even valuation outside S; the localisation map is injective, with auxiliary primes added when Cl_S has even order. `bnfcertify` = 1 for both fields, so K(S,2) is unconditional (not GRH-dependent).
3. **Local square classes.** K_v*/K_v*^2 = F_2^(n_v) via x ↦ (v(x) mod 2, class of the unit part in (O/𝔭^k)*/squares).
   - k = 1 for odd p. k = 2e+1 for p = 2, because a unit is a square iff it is a square mod 4𝔭.
   - The class is read off `ideallog` on `idealstar(𝔭^k)`, after clearing denominators by a rational square and removing the 𝔭-part with an anti-uniformiser from `idealappr`.
   - n_v = 2 (odd), 2 + [K_v:Q_2] (dyadic), 1 (real).
   - Validated at every place of every run against PARI's independent `nfislocalpower`: square ⇔ zero vector; equal vectors ⇔ the product is a local square, tested on pairs of each kind; and additivity.
4. **Local images W_v.** Spanned by the 2-torsion images plus images of random points of E(K_v). A random x in K is kept when f(x) is an exact local square; the samples are x = b + ϖ^j r spread over all v-adic scales near O and near the e_i. Sampling stops when dim W_v reaches its theoretical value: 2 + [K_v:Q_2] at dyadic v, 2 at odd v, 1 at real v.
   - Every vector in W_v comes from an actual local point, so W_v ⊆ image. Since the dimensions agree, **W_v is the exact local image**: a covering (d1, d2) has a K_v-point iff loc_v(d1, d2) ∈ W_v.
   - This replaces a pair-by-pair local solubility test of the quartics with a complete, equivalent test.
   - Each W_v is checked to be isotropic for the local Tate pairing <(a1,a2),(b1,b2)> = (a1,b2)_v (a2,b1)_v, using `nfhilbert` and real signs.
5. **Sel_2.** The pairs (d1, d2) in K(S,2)^2 with loc_v(d1, d2) ∈ W_v at every finite v in S and every real v. This is F_2 linear algebra, computed twice:
   - (A) with the discrete-log coordinates;
   - (B) with Hilbert symbols only, using W_v = W_v^⊥ (W_v is maximal isotropic).

   The two always agree (asserted).
6. **Known points.** Global points are mapped into Sel_2 by a global discrete log in the K(S,2) basis, with an exact check that the quotient is a square in K (`nfroots`).

## Sanity tests

**Over Q** (`sanity_Q.py`, K = Q as the degree-1 field `y`; compared with PARI's independent `ellrank`, where dim Sel_2 = C = r2 + T + s):

- **Curves.** 218 descents (217 distinct curves; n = 113 is run twice) on curves with full rational 2-torsion:
  - 80 congruent-number curves x^3 − n^2 x, n ≤ 130 squarefree;
  - 120 random x(x−a)(x−b) with |a|, |b| ≤ 80, plus 3 larger ones;
  - 15 curves with C ≥ 5, from |a|, |b| ≤ 3000.
- **Result.** **218/218 agree.**
- **Coverage.** Dimension counts: 2 (72), 3 (111), 4 (20), 5 (14), 6 (1).
  - Sha[2] ≠ 0 at rank 0: n = 17, 73, 82, 89, 97, 113 and x(x−79)(x−6). The case n = 113 is the PARI-manual example with Sha ≅ (Z/4)^2.
  - Rank 1 with Sha[2] = (Z/2)^2: 7 curves. Ranks 3 and 4: 8 curves.
- **Points.** Every point found by `ellrank` lands in our Sel_2.

**Over quadratic fields** (`sanity_quadratic.py`). The eight fields cover the dyadic prime ramified, inert and split; real and imaginary fields; class numbers 1, 2 and 4; and Cl_S[2] ≠ 0, which forces the class-group element of K(S,2) (exercised on Q(sqrt34) and Q(sqrt−14)). **Failures: 0.**

| field | base changes: known points of E(Q), E^D(Q) in Sel_2 / 2-parity / dim−2 = rk E(Q)+rk E^D(Q) | curves with a constructed point P: P in Sel_2 / 2-parity vs ellrootno(E/K) / model invariance |
|---|---|---|
| Q(sqrt2) | 20/20 · 20/20 · 19/20 | 6/6 · 6/6 · 6/6 |
| Q(sqrt42) | 20/20 · 20/20 · **7/20** | 6/6 · 6/6 · 6/6 |
| Q(sqrt3), Q(sqrt5), Q(sqrt17) | 36/36 · 36/36 · 34/36 | 18/18 · 18/18 · 18/18 |
| Q(sqrt34), Q(sqrt−1), Q(sqrt−14) | 36/36 · 36/36 · 28/36 | 18/18 · 18/18 · 18/18 |

**BSD over K**, on the two target fields: 27 base changes with analytic rank ≤ 1.

- L(E/K,1) = L(E,1) L(E^D,1) and ellbsd over K.
- For rank 1, the point is 2-saturated in E(K), including cases with E(K)_tors = Z/4 × Z/2.
- Result: **v_2(|Sha(E/K)|_an) = dim Sel_2 − 2 − rank exactly in 27/27** (16/16 over Q(sqrt2), 11/11 over Q(sqrt42)).
- The values of |Sha(E/K)|_an were 1, 4 and 16. Over Q(sqrt42) they were 4 (×5), 16 (×4) and 1 (×2).

This is the strongest validation of the dyadic, ramified local machinery on the lepton's own field.

## Quark: data (`logs/quark_lepton_selmer.log`)

**Curve.**
- Minimal model y^2 = x^3 + (270√2 − 495)x + (1566√2 − 2430), identical to `ellminimalmodel(E0^(3−√2))`.
- 2-torsion x-coordinates: 15 − 12√2, −18 + 6√2, 3 + 6√2.
- Conductor norm 2^7·3^4·7^3. Bad primes:

| prime | Kodaira type | conductor exponent | Tamagawa number |
|---|---|---|---|
| (√2) | III* | 7 | 2 |
| (3) | I0* | 2 | 4 |
| (1+2√2) | I2* | 2 | 4 |
| (2√2−1) | I2 | 1 | 2 |

- Tamagawa product 64. E(K)_tors = (Z/2)^2. Root number −1.

**Descent.**
- S = {(√2), (3), (1+2√2), (2√2−1)} and 2 real places.
- K(S,2) has dimension 6 = 2 + 4 + 0, with basis −1, 1+√2, −√2, 3, 1+2√2, 2√2−1.
- Local dimensions dim W_v = dim K_v*/K_v*^2: 4, 2, 2, 2 at the finite places and 1, 1 at the real places. W at (√2) needed random 2-adic points (295 samples, 11 local points, in the final run).
- Sel_2 basis:
  - delta(T1) = (−6−5√2, 3)
  - delta(T2) = (−3, 7)
  - delta(Q) = (−3, 1)
- Unexplained classes: 0.

**Model invariance.** dim 3 on three models:
- the minimal model;
- y^2 = x^3 − 180d^2 x − 432d^3 with d = 3 − √2, roots permuted;
- E0^(α) with α = 42(9 + 3√2), after checking that α/(3 − √2) ∈ K*^2.

## Lepton: data

**Curve.**
- K = Q(√42), Cl = Z/2 with 𝔭2 = (2, √42) non-principal.
- Model y^2 = x(x − e2)(x − e3) with e2 = 2α(14+√42) = 52360 + 6160√42 and e3 = 33880.
- Conductor norm 2^6·3·5^4·11^3. Times d_K^2 = 168^2 this gives the 2^12 3^3 5^4 7^2 11^3 quoted for J_3, so the two agree.
- Bad primes:

| prime | Kodaira type | conductor exponent | Tamagawa number |
|---|---|---|---|
| 𝔭2 = (2, √42) | I2* | 6 | 4 |
| 𝔭3 = (3, √42) | **I2** | 1 | 2 |
| (5) | I0* | 2 | 4 |
| 𝔭11 = (11, √42−3) | I2* | 2 | 4 |
| 𝔭11' = (11, √42+3) | **I2** | 1 | 2 |

- Tamagawa product 256. E(K)_tors = (Z/2)^2. Root number +1.

**Descent.**
- S = {𝔭2, 𝔭3, (5), 𝔭7, 𝔭11, 𝔭11'} and 2 real places.
- Cl_S = 0 because S contains 𝔭2. So the class group of K contributes nothing, and K(S,2) = O_S*/O_S*^2 has dimension 8 = 2 + 6 + 0.
- Basis: −1, ε^−1 = 13 − 2√42, 2, √42 − 6, 5, −√42 − 7, −√42 − 8, 8 − √42.
- Local dimensions dim W_v = dim K_v*/K_v*^2: 4 at 𝔭2, 2 at the five odd primes, 1 at each real place.
- Sel_2 basis:
  - delta(T1) = (286 − 44√42, −220) and delta(T2) = (220, 28√42 − 180);
  - **(d1, d2) = (1, 5)** and **(1, −ε)**, with ε = 13 + 2√42.

  These two extra classes are the everywhere locally soluble 2-coverings x = z1^2, x − e2 = d2 z2^2, x − e3 = d2 z3^2 with d2 ∈ {5, −ε, −5ε}.
- Both extra classes have d1 = 1. So they lie in the kernel of Sel_2(E) → Sel^φ̂(E'), i.e. they come from the φ-Selmer group of the 2-isogeny φ with kernel <(0,0)> (T, structural reading of the exact sequence).

**Model invariance.** dim 4 on three models:
- the model above;
- roots permuted and translated by 7 − 3√42;
- the twist representative α(1+√42)^2, where S grows to 7 primes.

## Anomalies and notes

1. **Target computations: no anomaly.** The dimension is model-independent, parity is consistent, all known points lie in Sel_2, and both Selmer computations agree everywhere.
2. **Bugs found and fixed in my own code during development.** All logs were regenerated after the fixes, and none changes a target number.
   - (a) The descent reseeded Python's global `random`, so the test loops repeated curves. It now has a private RNG.
   - (b) In cypari2, `pari.type(x) == 't_COL'` is always False, because the right-hand side is parsed as a GP variable. Replaced by `x.type()`. This affected only the Cl_S[2] branch, which is unused for the targets because Cl_S = 0 there, plus one harmless fallback.
   - (c) `matsolvemod`'s zero solution `[0]~` compares equal to 0.

   Lesson for the repository, in the spirit of DEAD §0: never compare cypari2 type strings or vectors with Python literals.
3. **Q(√42) produces 2-torsion in Sha easily (S).** Among 20 small base changes from Q to Q(√42), 13 have dim Sel_2 − 2 > rank; over Q(√2) only 1 of 20 does.
   - BSD confirms this: 9 of the 11 rank ≤ 1 cases over Q(√42) have |Sha(E/K)| ∈ {4, 16}, while Sha(E/Q) and Sha(E^42/Q) are trivial.
   - So |Sha| = 4 for the lepton is **not distinctive on this field by itself**. Any reading of Sha(J_3) = 4 as a signal needs a null model of twists E0^(β) over Q(√42).
   - Caveat: the test curves are base changes with small coefficients, while the lepton is a twist by α ∈ K \ Q·K*^2.
4. 𝔭7 is in S for the lepton model only because 7 | e2 − e3. E has good reduction there, and its local condition (the unramified one) is computed correctly.
5. The S-unit generators that `bnfsunit` returns vary between runs (PARI's internal random state). The dimensions were identical in all four runs.
6. **No external implementation over K.** The Magma online calculator refused access (HTTP 401, then connection reset), so there was no cross-check with Magma's TwoSelmerGroup. The independent references used are PARI's `ellrank` (over Q) and PARI's L-functions plus ellbsd (over K).

## Files

- `reports/two_descent/two_descent_lib.py`: the descent (field and places, K(S,2), local discrete logs, local images, Selmer group computed two ways).
- `reports/two_descent/quark_lepton_selmer.py`: the two target curves, three models each, and the verdict. Run with `OMP_NUM_THREADS=1 python3 reports/two_descent/quark_lepton_selmer.py`.
- `reports/two_descent/sanity_Q.py` and `reports/two_descent/sanity_quadratic.py`: the validations.
- `reports/two_descent/logs/*.log`: outputs of the final runs.

## Next moves (suggestions)

- **Lepton rank 0 without analytic input.** Compute the Cassels–Tate pairing on Sel_2/delta(E[2]), or do a second φ-descent; the two classes live in Sel^φ. A nondegenerate pairing would prove rank 0 and Sha[2] = (Z/2)^2 without Zhang.
- **Null model for the "Sha = 4" reading.** Run this descent on a family of twists E0^(β) over Q(√42) with β of the same grammar, and record how often dim Sel_2 = 4.
