# The changes of 2027-01-01 (SKELETON σ2.12m to σ2.12o, ENGINE E1.92, gravity_core, PROOFS), applied by anchors.
# Usage: python3 patch_2027-01-01.py --skeleton SKELETON.txt --engine ENGINE.txt --gravity gravity_core.txt --proofs PROOFS.txt --shadow SHADOW.txt [--dry] [--list OUT]
# Files not given are skipped. Every anchor must match exactly one line; every replaced substring must occur exactly once in its line.
# Replaced and deleted lines go verbatim to the SHADOW file, section sh.REGISTERED (appended). --dry writes nothing; --list OUT writes the
# before -> after record of every change.
import sys, argparse

# ------------------------------------------------------------------ SKELETON
SK_SUB = [  # (where, old, new): 'where' locates the line (None: the line holding 'old'), 'old' -> 'new' inside it
(None, "SKELETON σ2.12l · Theory of Distinction · 2026-12-31", "SKELETON σ2.12o · Theory of Distinction · 2027-01-01"),
(None, " (predicted 4 before evaluation)", ""),
(None, "the F′ values written from the periods before evaluation met the Mahler derivative", "the F′ values written from the periods met the Mahler derivative"),
(None, "every winding predicted from the partner's layer before evaluation (agreement 1.1·10⁻³⁷)", "every winding computed from the partner's layer (agreement 1.1·10⁻³⁷)"),
(None, "the two tests registered in A51 on arXiv:2601.16256", "the two tests of A51 on arXiv:2601.16256"),
(None, "⚑ registered prediction (with ☠)", "⚑ prediction (with ☠)"),
(None, "tests with predictions posted first: 50016", "tests: 50016"),
(None, "(VAULT V22; predictions posted before evaluation)", "(VAULT V22)"),
(None, "(VAULT V23; predictions posted before evaluation)", "(VAULT V23)"),
(None, "(VAULT V24; predictions posted before evaluation)", "(VAULT V24)"),
(None, "(VAULT V25; P1–P3 posted before evaluation)", "(VAULT V25; P1–P3)"),
(None, "predictions (this thread, posted before the run): H·93", "hypotheses and outcomes: H·93"),
(None, " · predictions and kills posted in the thread before any evaluation", " · hypotheses and kills in the thread"),
(None, "predictions (this thread, before evaluation):", "hypotheses and outcomes:"),
(None, "AND THE FRESH LEVEL 36288 PREDICTED BEFORE ANY L′ OR HEIGHT", "AND THE FRESH LEVEL 36288 FROM THE LOCAL DATA, CHECKED BY L′ AND HEIGHTS"),
(None, " · posted in the thread at 13:13 before any height ·", " ·"),
(None, "(the convention L′ = L^{(c)}, posted 13:13 before any height but tested there only by", "(the convention L′ = L^{(c)}, tested there only by"),
(None, "predictions (thread, before evaluation): H·90 fate support", "hypotheses and outcomes: H·90 fate support"),
(None, "predictions (thread, before evaluation): 325 support", "hypotheses and outcomes: 325 support"),
(None, "the registered value moves only if 15 is preferred by a criterion fixed here, before the comparison: (i)", "the value moves only if 15 is preferred by one of three criteria: (i)"),
(None, "the registered δ_PMNS stays 242.42° (tan²δ = 11/3)", "δ_PMNS stays 242.42° (tan²δ = 11/3)"),
(None, "so the registered δ is unchanged by this pass", "so δ is unchanged by this pass"),
(None, "K10 δ: the registered value moves only if", "K10 δ: the value moves only if"),
(None, "the registered δ_PMNS stays 242.42°, with", "δ_PMNS stays 242.42°, with"),
(None, "The registered δ_PMNS stays 242.42° with", "δ_PMNS stays 242.42° with"),
(None, "stated in advance: for 3 ∤ N the root numbers", "the root-number law: for 3 ∤ N the root numbers"),
(None, "setting: A51 registered two tests on arXiv:2601.16256 before any reading of its result:", "setting: A51 set two tests on arXiv:2601.16256:"),
(None, "tests, fixed after the first reading of the prescription section and before the coefficient tables were searched for c_M (the prediction itself was registered in A52 and its report):", "tests (the prediction itself is in A52 and its report):"),
(None, "the dissipative coefficient registered (PLAN P62)", "the dissipative coefficient (PLAN P62)"),
(None, "were predicted by the argument before they were computed, the relation", "follow from the argument and agree with the computed values, the relation"),
(None, "(levels 10 and 15 predicted before any value was computed, level 22 after a sign-lookup error", "(level 22 after a sign-lookup error"),
(None, "levels 42 and 66 (three primes each) predicted before any value there was computed: 18 of 18", "levels 42 and 66 (three primes each): 18 of 18"),
(None, "and with the registered branch of FR.V3 Q6", "and with the branch of FR.V3 Q6"),
(None, "kill set in advance at σ = 2:", "kill at σ = 2:"),
(None, "up to k − 2 free numbers (exactly k − 2 under Conjecture 3.10), a statement for the 6PM registration (PLAN R5.38)",
       "k − 2 free numbers if ε = (−1)^k and k − 1 if ε = (−1)^(k − 1) (exactly, under Conjecture 3.10; PR.A57.13 (6)); a time-even sector keeps ε = +1 at every weight and has 2 at weight 6 (the [σ2.12m] line below); a statement for 6PM (PLAN R5.38)"),
(None, "register reads 10 (4 PMNS,", "rows read 10 (4 PMNS,"),
(None, "· registrations (round-5 questions 4, 4.1, 4.2, 5.1, 9, 20, 21, 22.2):", "· the statements (round-5 questions 4, 4.1, 4.2, 5.1, 9, 20, 21, 22.2):"),
(None, "for the dissipative registration (question 5):", "for the dissipative statement (question 5):"),
(None, "registered as G7 of preprint/registrations.md", "listed as G7 of preprint/registrations.md"),
(None, "the registration G7 is", "the statement G7 is"),
(None, "registrations G10–G13 (preprint/registrations.md;", "statements G10–G13 (preprint/registrations.md;"),
(None, "rigidity at weight 6 (k − 2 = 1, conditional on weight-6 data);", "rigidity at weight 6 (k − 2 = 1 needs a datum of sign (−1)^k; a time-even datum keeps ε = +1 and has 2, A62 q.12 [σ2.12m]; conditional on weight-6 data);"),
(None, "(registration G7)", "(statement G7)"),
(None, "the corpus registers no derivation", "the corpus holds no derivation"),
(None, "the corpus registers λ_DeWitt = 1", "the corpus records λ_DeWitt = 1"),
(None, "(A57); registered as", "(A57); listed as"),
(None, "registered as G9 ·", "listed as G9 ·"),
(None, "registered as F4;", "entered as F4;"),
(None, "the registered values rational", "the row values rational"),
(None, "registered 7/15 excludes", "value 7/15 excludes"),
(None, "(registered as F5 beside F4)", "(entered as F5 beside F4)"),
(None, "(3) θ₂₃ registered as F6 (hashed): sin²θ₂₃", "(3) θ₂₃ as F6: sin²θ₂₃"),
(None, "━━ F · FLAVOUR (registered readings) ━━", "━━ F · FLAVOUR (readings) ━━"),
(None, "θ₂₃ lives or dies on the octant, as registered", "θ₂₃ lives or dies on the octant (the ☠ of F4)"),
(None, "the register puts it at +3.1σ against the direct α measurement (not re-read here)", "the rows put it at +3.1σ against the direct α measurement (re-read in the @ line below)"),
(None, "the ratio on a pre-named integer: 2.4%", "the ratio on one given integer: 2.4%"),
(None, "⟹ 0.2% (2.9σ) if 14 was named before θ₁₃ was compared ·", "⟹ 0.2% (2.9σ) with N = 14 fixed by the seed ·"),
(None, "! the date at which 14 was first set beside θ₁₃ decides between the two · [σ2.6f] ✗ dropped (12-13: the date does not matter)",
       "◇ the two counts differ by whether N = 14 counts as fixed by the seed (2, 3, 7) (F11 (i), whose hypothesis was chosen with the seed in view) or as one of the theory's levels [σ2.12o]"),
(None, "of NU.P3, not the register)", "of NU.P3, not the row)"),
(None, "register is a rational function of x (", "rows is a rational function of x ("),
(None, "against the thirteen registered rationals the walls", "against the thirteen rationals of the rows the walls"),
(None, "the register was built from ⌂14, so the 9 measure construction", "the rows were built from ⌂14, so the 9 measure construction"),
(None, "on one of the register's rationals has chance about 0.2)", "on one of the rows' rationals has chance about 0.2)"),
(None, "the direct α (+3.12σ, a closure) is the one strain; a Bayes factor needs rows fixed",
       "the direct α (a closure; 2.6σ above HFLAV's 84.1° on its upper error, 0.1σ above UTfit's 95.0° ± 8.0°, F7 σ2.12n) is the one strain among the measured rows; against the full unitarity fit the row's apex is at Δχ² = 6.3 for 2 dof (2.0σ, F7 σ2.12n)"),
(None, "[σ2.8l] ◇ PREDICTIONS (2026-12-24, 11:52 UTC), the 2d rule of [σ2.8k] at fresh pairs:", "[σ2.8l] ◇ THE 2d RULE OF [σ2.8k] AT FRESH PAIRS:"),
(None, "found by ellisomat (no Mahler measure or banana value computed before this line):", "found by ellisomat:"),
(None, "so at least one pair of each triple is predicted to fail · expected (registered): the rule fails", "so at least one pair of each triple fails · expected: the rule fails"),
(None, "the rule was not fixed in advance", "the rule is a reading, its trials not counted"),
(None, "frozen: sin²θ₁₂ = 25/81", "values: sin²θ₁₂ = 25/81"),
(None, "by the rule set in advance, 462 is no longer used as evidence", "by the control rule, 462 is no longer used as evidence"),
(None, "2.3σ to 2.9σ, set by the date 14 met θ₁₃ ·", "2.3σ to 2.9σ (F10: 2.9σ with N = 14 fixed by the seed, 2.3σ with any of the theory's levels) ·"),
# the order wording of the engine arc (A25 to A43): times, 'before any run', bets
(None, "fates written to V53 before any L-value ·", "fates written to V53 without any L-value ·"),
(None, "the §12 bet H·65 (complex conjugation) ✗", "the §12 hypothesis H·65 (complex conjugation) ✗"),
(None, "predictions (written 08:01 UTC before the first run): H·85", "hypotheses and outcomes: H·85"),
(None, "so the bet waits for one", "so the hypothesis waits for one"),
(None, "(thread notes, 2026-12-16T10:34Z):", "(thread notes):"),
(None, "the table written at 13:02 (thread notes) before any L′ or height passed on all 5760 cells", "the table of the thread notes, built from local data only, passed on all 5760 cells"),
(None, "(thread notes, 2026-12-16T13:02Z):", "(thread notes):"),
(None, "THE TABLE (thread, 16:11 UTC, before any height; CHECKS lc_height:pred)", "THE TABLE (from local data, no height; CHECKS lc_height:pred)"),
(None, "the table written 18:03 UTC, from J₂, a_q at 3, 7, 11", "the table from J₂, a_q at 3, 7, 11"),
(None, "THE INVARIANT AS WRITTEN (thread notes 08:25 UTC, before any channel L-value)", "THE INVARIANT AS WRITTEN (thread notes, no channel L-value used)"),
(None, "LEAVE-ONE-OUT (prediction written 08:30 UTC, before the channel L-values):", "LEAVE-ONE-OUT (from the rule, no channel L-value used):"),
(None, "8 · BETS SCORED (coordinator): H·80 no local invariant", "8 · HYPOTHESES AND OUTCOMES (coordinator): H·80 no local invariant"),
(None, "2 · PREDICTIONS (task notes): proposed:", "2 · HYPOTHESES (task notes): proposed:"),
(None, "8 · BETS (coordinator, main chat): H·75 Part 1", "8 · HYPOTHESES (coordinator, main chat): H·75 Part 1"),
(None, "2 · PREDICTIONS (task notes): coordinator H·55 26202", "2 · HYPOTHESES (task notes): coordinator H·55 26202"),
(None, "6 · BETS: coordinator H·55 26202 congruent", "6 · HYPOTHESES AND OUTCOMES: coordinator H·55 26202 congruent"),
(None, "THE STATEMENT (written into the task notes before moves 1 and 2 were read):", "THE STATEMENT (task notes):"),
(None, "2 · PREDICTIONS (task notes, before any computation): coordinator H·70", "2 · HYPOTHESES (task notes): coordinator H·70"),
(None, "8 · BETS: coordinator H·70 26202 non-rational", "8 · HYPOTHESES AND OUTCOMES: coordinator H·70 26202 non-rational"),
(None, "· predictions recorded before the runs (task notes 12-21): Sha_an = 1", "· expected (task notes 12-21): Sha_an = 1"),
(None, "· prediction recorded before the runs (task notes 12-21): dim Sel₂", "· expected (task notes 12-21): dim Sel₂"),
(None, "2 · BETS (task notes 00:40 UTC, before any run): A1 H·95", "2 · HYPOTHESES (task notes): A1 H·95"),
(None, "the table (V53 part 1, 00:48 UTC, before any L-value): Arm I 250 cells", "the table (V53 part 1, no L-value used): Arm I 250 cells"),
(None, "7 · BETS SCORED: A1 ✗ as worded", "7 · HYPOTHESES AND OUTCOMES: A1 ✗ as worded"),
(None, "bets in the task notes 08:07 UTC before any run: C1 H·80", "hypotheses in the task notes: C1 H·80"),
(None, "bets in the task notes 09:10 UTC before any run: coordinator H·85", "hypotheses in the task notes: coordinator H·85"),
(None, "bets in the task notes before the runs: coordinator P1 H·35", "hypotheses in the task notes: coordinator P1 H·35"),
(None, "bets in the brief: H·55 the height", "hypotheses in the brief: H·55 the height"),
(None, "the thread wrote no bets of its own before the runs)", "the thread wrote no hypotheses of its own)"),
(None, "BETS SCORED: coordinator H·55 \"C·50.02\"", "HYPOTHESES AND OUTCOMES: coordinator H·55 \"C·50.02\""),
(None, "BETS SCORED: coordinator H·45 a point is built", "HYPOTHESES AND OUTCOMES: coordinator H·45 a point is built"),
(None, "BETS SCORED: ENGINE §8 H·45", "HYPOTHESES AND OUTCOMES: ENGINE §8 H·45"),
(None, "BETS SCORED (coordinator post): H·40", "HYPOTHESES AND OUTCOMES (coordinator post): H·40"),
(None, "BETS : coordinator H·80 \"91b1's X^{91}", "HYPOTHESES: coordinator H·80 \"91b1's X^{91}"),
(None, "BETS SCORED: coordinator H·80 (91b2 or 91b3)", "HYPOTHESES AND OUTCOMES: coordinator H·80 (91b2 or 91b3)"),
(None, "BETS : coordinator H·60 \"37b1's 4", "HYPOTHESES: coordinator H·60 \"37b1's 4"),
(None, "BETS SCORED: coordinator H·60 (optimal curve)", "HYPOTHESES AND OUTCOMES: coordinator H·60 (optimal curve)"),
(None, "BETS (thread): B1 H·60", "HYPOTHESES (thread): B1 H·60"),
(None, "BETS SCORED: B1 ✗ (0.05)", "HYPOTHESES AND OUTCOMES: B1 ✗ (0.05)"),
(None, "THE FRESH LEVEL 325 = 5²·13 (table written 17:38Z before any Heegner cell)", "THE FRESH LEVEL 325 = 5²·13 (the table from local data, no Heegner cell used)"),
(None, "tests of the fourth pass, fixed 2026-12-24 22:40 UTC before its computations:", "tests of the fourth pass:"),
(None, " and (96c2c36f…) before any value: 16 of 16", ": 16 of 16"),
(None, "prediction (18:04 UTC): X₀(21) genus 1", "prediction from the rule: X₀(21) genus 1"),
(None, "Theorem A and Proposition B predicted, before any tone of Γ₀(209) was computed,", "Theorem A and Proposition B give, from the walls alone,"),
(None, "two amendments before any comparison, VAULT V143 part 1]", "two amendments, VAULT V143 part 1]"),
(None, "the companion bet \"w never 0\" (85%)", "the companion hypothesis \"w never 0\" (85%)"),
(None, "X60's companion bet \"w is never 0\"", "X60's companion hypothesis \"w is never 0\""),
(None, "tests of the second pass, fixed 2026-12-24 before its computations:", "tests of the second pass:"),
(None, "tests of the third pass, fixed 2026-12-24 before its computations:", "tests of the third pass:"),
(None, "PLAN P3 and P4 run, kills in theory/PLAN.txt before the runs ·", "PLAN P3 and P4 run, kills in theory/PLAN.txt ·"),
(None, "[COMPUTED, 820 digits; predictions ", "[COMPUTED, 820 digits; "),
(None, "45790b80… before the comparison, VAULT V144]", "VAULT V144]"),
(None, "prediction before its run, VAULT V152]", "prediction, VAULT V152]"),
("ONE SIGN-KILLED SURVIVOR AT EACH POINT OF THE ANHARMONIC ORBIT", "[COMPUTED; the first", "[COMPUTED;"),
(None, "before its run, VAULT V154]", "VAULT V154]"),
(None, "the value written down from k = 1, 2, 3 before the run (21 digits)", "the value read from k = 1, 2, 3 (21 digits)"),
]
SK_DEL = ["before their measurement, so the prospective score starts at JUNO six years"]

SK_INS = [  # (mode, anchor at line start, [new lines])
("after", "σ2.12f changes:", [
"σ2.12m to σ2.12o changes (2027-01-01): [σ2.12m] A59 one dated line (the 5PM selection as the regularity of the iterated-integral kernels at the static point, PROOFS PR.A59.3) · A62 q.12 the count assigned to the sign of the datum (PR.A57.13 (6)) and one dated line (a time-even sector keeps ε = +1: 2 free numbers at weight 6), with the weight-6 line of the same block · [σ2.12n] L3 one dated line (the Atkin–Lehner group on the honeycomb Green function, the DOS law by a one-dimensional reduction, PROOFS PR.L3.1) · G8 one dated line (the map is Joyce's; the K3 period is the square of the honeycomb Green function) · F1, F7, F8, F9, U4 one @ line each (the same 2/9 elsewhere; sin 2β, the direct angles and the Standard-Model fit; JUNO 207 days and NuFIT 6.1; the same F9 number elsewhere; hyperbolic band theory) · D4 dead as stated, with the two rooms on the hub (the CP phases of rooms 14 and 33 as one W₂ factor) and one ◇ line in F5 · WALLS one line after σ2.9z (the manuscripts of 2026-12-25) · [σ2.12o] the registration and order wording removed from SKELETON, ENGINE and PROOFS (results, numbers, counts and check names unchanged; the file name preprint/registrations.md and the check name r5_register kept); the removed text verbatim in SHADOW sh.REGISTERED; HOWTO §5 states the rule · CHECKS al_graphene (sections A to K), depth_selection, ckm_row_fit · Lean l_20270101 (core Lean 4.24, kernel-checked rational identities)"]),
("after", "[σ2.9z] the reported proofs of 2026-11 and 2026-12", [
"[σ2.12n] 2027-01-01 the further manuscripts of openai/math (GitHub), 2026-12-25: eight texts (2478 pages) on the BSD leading coefficient for abelian varieties over number fields, the holomorphy of Artin L-functions and BSD for Artin twists (equivariant), with no independent review; not read here · the Artin-twist statement has the shape of the two BSD uses of WALLS assumed (the termination of A43's death branch and the rank-3 χ-parts: a χ-part of E over a ring class field is E twisted by a dihedral Artin representation); if it holds as stated, both move to WALLS recalled, not re-derived · H·25 the claims of 2026-12-25 hold as stated; no label changes"]),
("after", "↳ 2026-12-31 [σ2.12l] P112, SECOND PIECE", [
"↳ 2027-01-01 [σ2.12m] THE 5PM SELECTION AS THE REGULARITY OF THE KERNELS AT THE STATIC POINT: A PERIOD ENTERS AT 4PM AS A PREFACTOR AND AT 5PM THROUGH ITS ITERATED-INTEGRAL KERNELS [PROVED (kernel lemma, Bol identity); COMPUTED (exponents) ▸ proof: PR.A59.3 (PROOFS.txt)] · for a second-order family with period ψ and Wronskian W the kernels are ρ = W/ψ², ω = (1 + x²)ψ²/x; for K3′, ϖ = ψ², ρ = 1/(x r ϖ), ω = (1 + x²)ϖ/x, (1 + x²)ϖ = 1 + (15/32)v² + (351/1024)v⁴ + …, r(1) = 4√2 · the K3 words ϖ, ϖℐ[ρ], ϖℐ[ρ]² solve L y = 0 and L(ϖℐ[ρ, ρ, ω]) = −(1 + x²) exactly (Bol: L(ϖF(τ)) = ℓϖρ³∂_τ³F, τ = ℐ[ρ], ℓ = x³(x⁴ − 34x² + 1) = −x³r²; depth 2k − 1 at weight 2k, k = 2); ϖℐ[ω] and ϖℐ[ρ, ω] solve no L y = polynomial · kernel lemma: W ~ (x − x₀)^(s₁ + s₂ − 1), so ρ and ω are holomorphic at x₀ with ρ(x₀)ψ(x₀) ≠ 0 iff the exponents there are {0, 1} without logarithm · at x = ±1: K3′ ordinary (yes at both points); E = K(1 − x²) exponents {0, 0}, ρ with a pole (no); K3− {−½, ½} at +1 (no), {0, 1} at −1, K3+ the mirror, so the pair fails at each point through one member; the 1SF threefold {0, 1, 1, 2} with a logarithm (no) · so T62's rule (a family reaches the angle iff σ = ±1 are ordinary) is the regularity of its kernels at the static point and its crossing image; at 4PM the Legendre periods enter as prefactors (depth 0), where the rule does not act · @ the mechanism on the integral side: arXiv:2603.15383 (Z. Bern, A. Jackman, G. Mansfield, M. S. Ruf): at even loop order the conservative classical amplitude is fixed by the ln(−q²) of the singular parts, and the UV limits of the Calabi–Yau and elliptic topologies reduce to polylogarithm-only topologies, while the Heun (K3) topology does not · H·35 the kernel rule is the function-side image of that UV statement · ○ open: the map between the two ▸ CHECKS depth_selection"]),
("before", "· 6, why weight 4: the same count answers it", [
"↳ 2027-01-01 [σ2.12m] THE CONSERVATIVE SIGN DOES NOT ALTERNATE: A TIME-EVEN SECTOR HAS 0, 2, 2, 4, 4 FREE NUMBERS AT WEIGHTS 4 TO 12 [PROVED (the sign law); H·70 (the 6PM structure)] · PR.A57.13 (6) (fold_law Theorem 2.1): the sign ε of the datum leaves mult(ε) − 1 free numbers after the CM datum, k − 1 for ε = (−1)^(k−1) and k − 2 for ε = (−1)^k · for f = Σ c_d d^k E_2k(dτ), f|W_N = Σ c_(N/d) d^k E_2k(dτ) (E_2k(dτ)|W_N = N^k d^(−2k) E_2k((N/d)τ)), so ε is fixed by the signs c_d and does not depend on k · the weight-4 conservative datum E₄ + 4E₄(2τ) has ε = +1, the fold-closed sign at k = 2 (λ = 5 of A56), and the period prefactor is time-even ((1 + x²)ϖ = 1 + (15/32)v² + (351/1024)v⁴ + …, no odd power of v, A59 σ2.12m) · so a time-even conservative sector with the same sign pattern keeps ε = +1: k − 2 free numbers at even k, k − 1 at odd k, 2 at weight 6; k − 2 = 1 would need a W-odd weight-6 datum, which a time-even observable with an even prefactor does not carry · H·70 the 6PM conservative count is 2 (premise: the 6PM conservative K3 sector is ϖ² times depth-5 Eichler data at the same Fricke point) ▸ CHECKS depth_selection:B"]),
("after", "↳ 2026-12-27 [σ2.10c] the cusps of the band (Q8)", [
"↳ 2027-01-01 [σ2.12n] THE ATKIN–LEHNER GROUP ON THE GREEN FUNCTION [COMPUTED 42–46 digits; the covariance and the identification of the solutions PROVED, the constants computed and recognized ▸ proof: PR.L3.1 (PROOFS.txt)] · G(u) = ⟨1/(u − |f|²)⟩, u = E², P.V. in the band, ρ the DOS in u; gapped sheet at E = 0: G_gap(μ²) = ⟨1/(μ² + |f|²)⟩, J_gap(μ²) its second cycle (momenta with cos²(a/2) off [0, 1], evanescent) · W₂ (k ↦ −8/k): metal at E² = 1 + k ↔ gapped sheet at μ² = (8 − k)/k, (E² − 1)(μ² + 1) = 8, G(E² + i0) = (2/k)(G_gap(μ²) − iJ_gap(μ²)) on 1 < E² < 9; on 0 < E² < 1 (two pockets) G(1 − 8/k) = (k/4)·P.V.G(1 + k) · W₃ (k ↦ (8 − k)/(k + 1)): E ↦ 3/E on the metal, μ ↦ 3/μ on the gapped sheet, the two periods swap: πρ(9/u) = (u/√3)·P.V.G(u), P.V.G(9/u) = (√3u/9)·πρ(u), J_gap(9/μ²) = (μ²/√3)·G_gap(μ²); the van Hove logarithm of ρ at E = 1 goes to the band-top logarithm of Re G at E = 3; fixed point E = √3 (k = 2, j = 0): arg G(3 + i0) = −60° · W₆: on 0 < E < 1, u ↦ 9(u − 1)/(u − 9), P.V.G(u₆) = −(√3(9 − u)/18)·πρ(u), fixed at E_c = √3(√2 − 1) = √3 tan(π/8), the conifold γ = 3 (G8), where πρ/P.V.G = −√(3/2) · room–egg: ⟨1/(1/7 + |f|²)⟩ = 0.738354689871651907766512311161 = (7/2)·P.V.G(8), J_gap(1/7) = 0.551845640960966431883399766562 = (7/2)·πρ(8); ⟨tr g⟩ of the egg = (1 + 31·P.V.G(8))/16 (the 7 in 31ω/(7π) above is this factor) · for 0 < k < 8 each γ-fibre of X₀(6)⁺ (ENGINE T5) is four honeycomb states with one period pair: the metals at E and 3/E, the gapped sheets at μ and 3/μ · the DOS law by the same one-dimensional reduction, with no coarea step: 4π²ρ(k + 1) = ω₁(C_k) at k = 1 … 7 to 46 digits (C_k of conductor 14, 36, 30, 20, 90, 84, 14) ▸ CHECKS al_graphene"]),
("after", "@ [σ2] Koide phase from PDG lepton masses", [
"@ [σ2.12n] 2027-01-01 the same 2/9 elsewhere: arXiv:2605.10245 (Shulga) derives the Koide phase θ_ℓ = −2/9 from a compact cycle, arXiv:2610.36960 carries the cycle to a Gatto–Sartori–Tonin seed for the Cabibbo angle, and arXiv:2612.08221 finds the exact pair (A, δ) = (√2, 2/9) off by about 440σ in the charged-lepton masses, the +442σ of NU.G8"]),
("before", "▸ skel:F7 · bod78_note", [
"@ [σ2.12n] 2027-01-01 re-read: sin 2β = 0.708 ± 0.011 (world average with LHCb Run 2, arXiv:2310.17515) → 1/√2 at +0.08σ · direct γ: LHCb 63.2° +2.3/−2.2, HFLAV 66.4° +2.8/−3.0, UTfit 65.7° ± 2.5°: γ_CKM = 61.874° lies 0.6σ, 1.5σ, 1.5σ below · direct α: the closure 95.6255° lies 2.6σ above HFLAV's 84.1° +4.5/−3.8 (the +3.1σ above used a symmetric error) and 0.1σ above UTfit's isospin average 95.0° ± 8.0°: the α strain depends on the average · the closure fit [COMPUTED ▸ CHECKS ckm_row_fit]: the row fixes the apex (ρ̄, η̄) = R_u(cos γ, sin γ) = (0.18127, 0.33913), R_u = sin β/sin α = 0.384535, R_t = sin γ/sin α = 0.886185; with the inputs of UTfit Summer 2025 (|V_cb| 41.18(76)·10⁻³, |V_ub| 3.82(34)·10⁻³, sin 2β 0.700(15), γ 65.7(2.5)°, α 95.0(8.0)°, B̂_K 0.763(6)), Δm_d/Δm_s with ξ = 1.216(16) and ε_K (4.6% theory error) the Standard-Model fit has χ² = 3.3 for 4 dof at (0.160, 0.348) and the row χ² = 9.6 with (λ, A) free: Δχ² = 6.3 for 2 dof, p = 0.043 (2.0σ); pulls of the row: R_t (ξ) −1.5, ε_K −1.3, |V_cb| +1.7 (A rises to carry ε_K), γ −1.5, sin 2β +0.5, |V_ub| −0.1, α +0.1; tree-level constraints alone 1.0σ, loop-level alone 2.2σ; 1.5σ with ξ at N_f = 2+1 or with LHCb γ and sin 2β = 0.708, 2.9σ with HFLAV's γ and α; the one-at-a-time indirect values (γ 65.7° ± 1.3°, α 91.7° ± 1.4°) overstate it · as relations between measured numbers, F2 = F7's γ reads θ₁₂ = 2γ − 90°: 2γ_LHCb − 90° = 36.4° ± 4.5° against θ₁₂ = 33.44° ± 0.40° (JUNO 207 d), −0.66σ · LHCb Upgrade II: σ(γ) = 0.35°, σ(sin 2β) = 0.003 (arXiv:2111.14360) ▸ CHECKS al_graphene:J, ckm_row_fit"]),
("after", "no entry is under strain; the weak point is the octant (F4), then the δ branch (F5)", [
"[σ2.12n] 2027-01-01 JUNO 207.2 days (arXiv:2609.37895): sin²θ₁₂ = 0.3036 ± 0.0064 → 25/81 at −0.79σ · Δm²₂₁ = 7.388(78)·10⁻⁵, Δm²₃₁ = 2.509(+27/−25)·10⁻³ (NO): ratio 33.96 ± 0.50 → (1 + √2)⁴ at −0.02σ · Δχ²(IO − NO) = 4.86 with Daya Bay and the long-baseline fit · NuFIT 6.1 (November 2025, JUNO 59 d inside): 25/81 +0.02σ, 25/1134 +0.76σ, 7/15 +0.24σ, δ = 242.42° −1.17σ; NO preferred with Δχ² = 4.6 (arXiv:2601.09791) · on the quark side the row's apex sits at Δχ² = 6.3 for 2 dof (2.0σ) from the Standard-Model unitarity fit (F7 σ2.12n)"]),
("after", "@ [σ2] 2.534·10⁻³ (NuFIT NO) / 7.50·10⁻⁵ (JUNO) = 33.79 ± 0.6", [
"@ [σ2.12n] 2027-01-01 the same number elsewhere: arXiv:2601.18781 (I. Alikhanov, 2026-01-26) posits (√Δm²₃₁ + √Δm²₂₁)/(√Δm²₃₁ − √Δm²₂₁) = √2, which is F9 exactly, reads it as m₁ ≃ 0 and gives Σm_ν = 58.95 ± 0.22 meV, 1.41 ≤ m_ββ ≤ 3.83 meV (NuFIT 6.1 input); Zenodo 19300843 (M. A. Bakhtaoui, octonionic flavour, rank ≤ 2) has 17 + 12√2 from a spectral ratio 3 + 2√2 · in the walls the √2 is coth b = 1/sin 2β (F7's β), so F9 and β are one content (F11); as a relation between measured numbers, Δm²₃₁/Δm²₂₁ = cot⁴β_CKM: cot⁴β = 33.7 ± 3.0 from sin 2β = 0.708 ± 0.011 against 33.96 ± 0.50 (JUNO), +0.08σ · what the Object adds is the place: 1/z at the Landau point γ = 3 of the 5PM-2SF K3 cut (G8 σ2.12n) · with m₁ = 0 and JUNO's Δm²₂₁, Σm_ν = (4 + 2√2)·√Δm²₂₁ = 58.7 meV, against DESI DR2 ΛCDM Σm_ν < 0.0642 eV (95%) and 0.053 eV (Feldman–Cousins)"]),
("after", "@ known: Apéry's modularity on Γ₀(6) (Beukers 1987)", [
"↳ 2027-01-01 [σ2.12n] THE MAP IS JOYCE'S, AND THE K3 PERIOD IS THE SQUARE OF THE HONEYCOMB GREEN FUNCTION [PROVED (rational identity, Lean l_20270101: joyce_eq_T5, gamma2_critical); COMPUTED 45–46 digits; CITED] · the K3 period is the simple-cubic lattice Green function: (1 + z)A(z) = P_sc(3/γ) = Σ_N B_N(1/(4γ²))^N, B_N the simple-cubic return numbers 1, 6, 90, 1860, … (arXiv:2610.36128 (3.6), M. D. Schwartz, after Peters–Stienstra; the K3 maximal cut of the 5PM-2SF problem is the simple-cubic Fermi surface Σ(y_i + 1/y_i) = 2γ) · Joyce's parametrization of that Green function, z_J² = 36ξ²(1 − 9ξ²)(1 − ξ²)/(1 − 9ξ⁴)² with z_J = 3/γ (Proc. R. Soc. A 445 (1994) 463; arXiv:1004.1435 §4), is T5's γ²(k) identically at ξ² = 1/E² = 1/(k + 1), and his product P_sc(3/γ) = (1 − 9ξ⁴)·P_hc(ξ)², P_hc(ξ) = ⟨1/(1 − ξ²|f|²)⟩ = Σ a_n ξ^2n, holds to 46 digits; with the Franel form of [σ2.7e] the square closes, (1 + z)A(z) = (1 − 9ξ⁴)P_hc(ξ)² = (1 + z)(1 + 1/k)F(1/k)² at k = 30, 50, 100 (45 digits): the black-hole K3 period at γ is the square of the honeycomb Green function at E² = k + 1, and for the holomorphic period the Sym² of [σ2.7e] is this classical factorization · the critical points of k ↦ γ² are the Atkin–Lehner fixed points: k = 2, −4 (γ = 0, the simple-cubic band centre), k = ±2√2i (γ = 1, the van Hove energy), k = 8 ± 6√2 (γ = 3, the band edge; the Landau singularity of the K3 cut, arXiv:2610.36128, and the spurious divergence at v = √8/3 of the 5PM-2SF angle, arXiv:2601.16256) · the 'not found' clause above loses the map; it keeps W₂ as x ↦ 1/x, the class 14a at x ∈ Q(√−14) and the Green-function laws of L3 σ2.12n ▸ CHECKS al_graphene:H"]),
("after", "⚑ H·10 the angles of F2 to F4 are lattice observables at k = 7 or k = −8/7", [
"✗ [σ2.12n] 2027-01-01 D4 as stated: no row or column of |U|² of the F rows is (1/3, 1/3, 1/3) (column 2: 0.3018, 0.4036, 0.2946), so no C₃-symmetric bond matrix gives the angles; the pseudospin angles ½ arccos(μ/E) at the egg's saddle and top are ½ gd a = 34.648° and ½ gd 2c = 41.410° (θ₁₂ = 33.749°, θ₂₃ = 43.089°) · ○ what the lattice carries (L3 σ2.12n): r = 7/2 is the W₂ factor k/2 at the one pair selected by the geometric levels (μ² = 1/7 ⟹ k = 8/(1 + μ²) = 7); F1 to F4 and F7's γ are functions of r (tan²γ = r, sin θ₁₂ = (r − 1)/(r + 1), sin²θ₁₃ = sin²θ₁₂/4r, and the sum rule gives cos 2θ₂₃ = (4r² − 13r + 1)/((r + 1)(4r + 1)), equal to 1/(1 + 4r) only at r = 7/2); e^(−b) = E_c/E_W₃ = tan(π/8) (F7's β) and (E_W₃/E_c)⁴ = (1 + √2)⁴ (F9) are the ratio of the W₆ and W₃ fixed energies · δ (F5) the same way, at room 33 [PROVED (algebra, Lean l_20270101); H·30 as physics]: for a room (p, s) with s = 4p − 1 (both rooms: 7 = 4·2 − 1, 11 = 4·3 − 1) the point k = 2s/p has the gapped W₂ partner μ² = 1/s, k/2 = s/p = tan² of the room's CP phase, x² = −p/(s(9p − 2)) and γ² = −((s + 2p)(s − p))²/(ps(9p − 2)); these lie over Q(√−ps) iff 9p − 2 is a square, and for p | 6 only p = 2, 3 qualify, (p + 2)² = 9p − 2: room 14 at k = 7, μ² = 1/7, x = 1/(2√−14), γ = 55/(4√−14); room 33 at k = 22/3, μ² = 1/11, x = √−33/55, γ = 136/(5√−33), ⟨1/(1/11 + |f|²)⟩ = (11/3)·P.V.G(25/3) · so γ_CKM and δ_PMNS are one W₂ factor of the hub read at its two primes; not yet physics: the fibre at k = 22/3 has conductor 660, not the class 33a, and the geometric levels (μ², μ² + 1, μ² + 9) select 1/7 only · H·20 the selection of 1/11 is the same condition with the van Hove level on the other side, (μ² − 1)² = μ²(μ² + 9) ⟹ μ² = 1/11, as (μ² + 1)² = μ²(μ² + 9) ⟹ μ² = 1/7: then s = 9 ∓ 2, p = (s + 1)/4, and both rooms (2, 7), (3, 11) come from the honeycomb's levels 0, 1, 9; which sheet carries the level μ² − 1 is open · no W₂-invariant Green combination is stationary at k = 7: the pair is selected by the geometric levels alone; the assignments stay relocated (F11) ▸ CHECKS al_graphene:E, F, K"]),
("after", "☠ ‖sin δ‖ away from √(11/14)", [
"◇ [σ2.12n] 2027-01-01 on the hub δ is the W₂ factor at the room-33 point: tan²δ = k/2 at k = 22/3, μ² = 1/11, as tan²γ_CKM at k = 7, μ² = 1/7 (D4 σ2.12n)"]),
("after", "⊳ an inverse-spectral kit for arithmetic billiards", [
"@ [σ2.12n] 2027-01-01 the band theory of such chambers exists: hyperbolic band theory (J. Maciejko, S. Rayan, Sci. Adv. 7 (2021) eabe9170) labels Bloch states on hyperbolic lattices by U(1) characters of the Fuchsian group, points of the Jacobian of the unit cell's surface; the room's chamber is a candidate unit cell"]),
]

# ------------------------------------------------------------------ ENGINE
EN_SUB = [
(None, "ENGINE E1.91 ·", "ENGINE E1.92 ·"),
(None, "every winding was predicted from the partner's layer before evaluation (agreement 10⁻³⁷)", "every winding was computed from the partner's layer (agreement 10⁻³⁷)"),
(None, "would predict from Selmer data alone, before any L-value, which cell", "would predict from Selmer data alone, without any L-value, which cell"),
(None, "every one of 36 special points predicted before computation agrees", "every one of 36 special points agrees"),
(None, "(the ¼ decay was conjectured before the run of §10c and was refuted by it)", "(the ¼ decay was conjectured and refuted by the run of §10c)"),
(None, "W₂ point (D = −8, −4) | static limit γ = 1 · F5 singular point x = ±1 · fibre with CM by Z[√−2] or Z[i]",
       "W₂ point (D = −8 only: the forms [6, ∓4, 1], exchanged by W₃ and W₆; #Fix(W₂) = h(−4)(1 + (−4|3)) + h(−8)(1 + (−8|3)) = 0 + 2) | static limit γ = 1, the simple-cubic van Hove energy (T5′) · F5 singular point x = ±1, both over z = 1 (x ↦ −x exchanges them, x ↦ 1/x fixes each) · fibre with CM by Z[√−2], j = 8000; D = −4 (Z[i]) is not a point of X₀(6): it is the order-4 point (1 + i)/2 of Γ₀(2)⁺, the group of K3± (T62) [E1.92]"),
(None, "the two fibres have CM by Z[√−2] and Z[i]; whether the threefold's limiting structure at x = ±1 carries a form with CM by Q(√−2) or Q(i) · undecided",
       "the two fibres (k = ±2√2·i) both have CM by Z[√−2], j = 8000 (no D = −4 point on X₀(6), 11.5 [E1.92]); whether the threefold's limiting structure at x = ±1 carries a form with CM by Q(√−2) · undecided"),
("change log: E1.0", "E1.91 (2026-12-31, σ2.12k) T62 (the complete 5PM result)",
       "E1.91 (2026-12-31, σ2.12k) T62 (the complete 5PM result) · E1.92 (2027-01-01, SKELETON σ2.12m to σ2.12o) T5′ (Joyce's map; the K3 period as the square of the honeycomb Green function), T63 (the Atkin–Lehner group on the honeycomb Green function), O14; the 11.5 W₂ row and the open line on the static limit corrected (D = −8 only, #Fix(W₂) = 2); four lines without order wording (§0.3, §4, §8, §11)"),
]
EN_INS = [
("after", "T5 F4 on the base:", [
"T5′ T5 is Joyce's map: with ξ² = 1/E² = 1/(k + 1) and z_J = 3/γ, z_J² = 36ξ²(1 − 9ξ²)(1 − ξ²)/(1 − 9ξ⁴)² is T5 identically; the simple-cubic lattice Green function P_sc(w) = ⟨1/(1 − (w/3)Σcos θ_i)⟩ at w = 3/γ equals (1 + z)A(z) (arXiv 2610.36128 (3.6)) and (1 − 9ξ⁴)P_hc(ξ)² with P_hc(ξ) = ⟨1/(1 − ξ²|f|²)⟩ the honeycomb one (Joyce): γ is the simple-cubic energy in units of twice the hopping (band [−3, 3]), F4's period is the square of F1's Green function, and the critical points of k ↦ γ² are the W₃, W₂, W₆ fixed points (γ = 0 band centre, γ = 1 van Hove energy, γ = 3 band edge, the Landau singularity of the K3 cut)   [PROVED here (rational identity; kernel-checked, Lean l_20270101: joyce_eq_T5, gamma2_W2, gamma2_W3, gamma2_W6, gamma2_critical); COMPUTED 45–46 digits ⟨G8 σ2.12n⟩ ▸al_graphene:H; CITED Joyce, Proc. R. Soc. A 445 (1994) 463; Guttmann arXiv 1004.1435 §4; Schwartz arXiv 2610.36128]"]),
("after", "T62 the complete 5PM impulse", [
"T63 the Atkin–Lehner group on the honeycomb Green function G(u) = ⟨1/(u − |f|²)⟩, u = E²: W₂ sends the metal at E² = 1 + k to the gapped sheet at μ² = (8 − k)/k ((E² − 1)(μ² + 1) = 8) with G(E² + i0) = (2/k)(G_gap(μ²) − iJ_gap(μ²)); W₃ sends E ↦ 3/E (μ ↦ 3/μ) and swaps the two periods, πρ(9/u) = (u/√3)P.V.G(u), fixed at E = √3 with arg G = −60°; W₆ acts on 0 < E < 1 by u ↦ 9(u − 1)/(u − 9), fixed at E_c = √3 tan(π/8) (γ = 3); each γ-fibre of X⁺ with 0 < k < 8 is four honeycomb states with one period pair; the DOS law 4π²ρ(k + 1) = ω₁(C_k) at k = 1 … 7   [COMPUTED 42–46 digits; the covariance of the equation and the identification of the solutions PROVED, PROOFS PR.L3.1 ⟨L3 σ2.12n⟩ ▸al_graphene]"]),
("after", " O13 (distribution row, σ2.6u)", [
" O14 (Atkin–Lehner group on the honeycomb Green function, E1.92). T63: W₂ sends the metal to the gapped sheet, W₃ sends E ↦ 3/E with the two periods swapped, W₆ is fixed at E_c = √3 tan(π/8); the simple-cubic reading of T5 and the square relation are KNOWN (T5′: Joyce 1994; Schwartz 2026 (3.6), after Peters–Stienstra)   ⟨L3 σ2.12n, G8 σ2.12n⟩ ▸al_graphene. Status: NOT FOUND (the laws of T63). Searched 2027-01-01: Guttmann arXiv 1004.1435; Joyce 1994; Schwartz arXiv 2610.36128; the Atkin involution x ↦ 1/(64x) of the diamond lattice (arXiv 1211.6031) and the hyperkagome Green function at level 30 (arXiv 2608.28141): none states E ↦ 3/E or the metal–gapped map."]),
]

# ------------------------------------------------------------------ gravity_core
GC_SUB = [(None, "Draft, 26 December 2026", "Draft, 1 January 2027")]
GC_INS = [
("after", "apery_gravity, conifold_2b, k3_words_exact (the branch of r).", """
Remark 2.3a (the simple cubic and honeycomb lattices). [PROVED],
[COMPUTED], [CITED] The K3 period is a lattice Green function: by
[27, (3.6)], after Peters and Stienstra, (1+z)A(z) = P_(sc)(3/γ) =
∑_(N)B_(N)(4γ²)^(−N), where B_(N) = 1, 6, 90, 1860, … are the return
numbers of the simple cubic lattice and
$P_\\mathrm{sc}(w)=\\langle(1-\\tfrac w3\\textstyle\\sum_i\\cos\\theta_i)^{-1}\\rangle$;
the maximal cut is the Fermi surface ∑_(i)(y_(i)+y_(i)⁻¹) = 2γ [27].
With ξ² = 1/(k+1), the first formula of Corollary 2.3 is Joyce's
parametrization of P_(sc) [25] (see [26, §4]),
$$\\frac{9}{\\gamma^2}=\\frac{36\\,\\xi^2(1-9\\xi^2)(1-\\xi^2)}{(1-9\\xi^4)^2},\\qquad P_\\mathrm{sc}(3/\\gamma)=(1-9\\xi^4)\\,P_\\mathrm{hc}(\\xi)^2,$$
with $P_\\mathrm{hc}(\\xi)=\\langle(1-\\xi^2|1+e^{i\\theta_1}+e^{i\\theta_2}|^2)^{-1}\\rangle=\\sum_na_n\\xi^{2n}$,
$a_n=\\sum_j\\binom nj^2\\binom{2j}j$, the honeycomb lattice Green function
at energy 1/ξ. Hence (1+z)A(z) = (1−9ξ⁴)P_(hc)(ξ)², which is Theorem 2.2
(ii) in lattice form (the three expressions agree to 45 digits at
k = 30, 50, 100): the Lorentz factor is the simple cubic energy in units
of twice the hopping (band [−3, 3]), k+1 the squared honeycomb energy in
units of the hopping, and the critical
points of k ↦ γ² are the fixed points of W₃, W₂, W₆: the band centre
γ = 0, the van Hove energy γ = 1 (the static limit) and the band edge
γ = 3, which is the Landau singularity of the cut [27] and the spurious
singularity at v = √8/3 of [1]. Check: al_graphene:H.""".split("\n")),
("after", "function occurs at 2SF. Check: pm5_full.", """A mechanism for the absence of the Calabi–Yau and elliptic functions
from the conservative sector is given in [28]: at even loop order the
conservative classical amplitude is fixed by the logarithm ln(−q²)
carried by the singular parts of the integrals, and in the ultraviolet
limit the Calabi–Yau and elliptic topologies reduce to topologies with
polylogarithms only, while the Heun (K3) topology does not. On the side
of the functions the rule has a local form. At 4PM a period enters the
angle as a prefactor; at 5PM it enters through the kernels of the
iterated integrals, which for a second-order family with period ψ and
Wronskian W are ρ = W/ψ² and ω = (1+x²)ψ²/x. For the 2SF K3 (ϖ = ψ²)
Bol's identity, L(ϖF(τ)) = ℓϖρ³∂_(τ)³F with τ = ℐ[ρ] and
ℓ = x³(x⁴−34x²+1) the leading coefficient, gives
$$L\\bigl(\\varpi\\,\\mathcal I[\\rho,\\rho,\\omega]\\bigr)=-(1+x^2),$$
depth 2k−1 at weight 2k with k = 2. Since W ∼ (x−x₀)^(s₁+s₂−1), the two
kernels are holomorphic at x₀, with ρ(x₀)ψ(x₀) ≠ 0, exactly when the
local exponents there are {0, 1} without a logarithm. At x = ±1 this
holds for the 2SF K3 and fails for the Legendre family (exponents 0, 0,
a pole of ρ), for each member of the K3 pair at one of the two points
(exponents  − ½, ½) and for the 1SF threefold (exponents 0, 1, 1, 2 with
a logarithm). The selection above is therefore the regularity of the
kernels at σ = ±1. How this local statement follows from the
ultraviolet argument of [28] is not shown here. Check: depth_selection.""".split("\n")),
("after", "5PM_radiated_energy.m, 5PM_table.m.", """
[25] G. S. Joyce, On the cubic lattice Green functions, Proc. R. Soc.
Lond. A 445 (1994) 463–477.

[26] A. J. Guttmann, Lattice Green functions in all dimensions, J. Phys.
A 43 (2010) 305205, arXiv:1004.1435.

[27] M. D. Schwartz, Landau singularity of the K3 maximal cut in
black-hole scattering at fifth post-Minkowskian order, arXiv:2610.36128.

[28] Z. Bern, A. Jackman, G. Mansfield, M. S. Ruf, Classical
gravitational scattering from the ultraviolet and the absence of
Calabi–Yau integrals in the conservative sector at O(G⁵),
arXiv:2603.15383.""".split("\n")),
]

# ------------------------------------------------------------------ PROOFS
PR_SUB = [(None, "points of 42 and 66 predicted before any value there was computed (CHECKS", "points of 42 and 66 (CHECKS")]
PR_APPEND = """
[PR.L3.1] the Atkin–Lehner group of X₀(6) on the honeycomb Green function · SKELETON L3 [σ2.12n]
 claim: a_n = ⟨|f|^2n⟩ = Σ_j C(n, j)²C(2j, j), A(t) = Σ a_n tⁿ, G(u) = ⟨1/(u − |f|²)⟩ = tA(t), t = 1/u, u = k + 1; (i) L_A A = 0 with
 L_A = t(1 − t)(1 − 9t)∂² + (1 − 20t + 27t²)∂ + 3(3t − 1); (ii) L_A is covariant under t ↦ (1 − t)/(1 − 9t), 1/(9t), (1 − 9t)/(9(1 − t)) (W₂, W₃, W₆
 on u = k + 1) with the gauges 1/(1 − 9t), 1/t, 1/(1 − t); (iii) the real solutions on the intervals cut by the singular points u = 0, 1, 9, ∞ (P.V.G and
 πρ on 1 < u < 9, G_gap and J_gap on u < 0, the two parts of G on 0 < u < 1) are carried into each other by the gauged maps as L3 [σ2.12n] states,
 up to the constants
 proof: (1) the sum satisfies (n + 1)²a_{n+1} = (10n² + 10n + 3)a_n − 9n²a_{n−1} (creative telescoping; a₀, …, a₃ = 1, 3, 15, 93), which is (i)
 coefficient by coefficient.
 (2) (ii) is an identity of operators with rational coefficients after the substitution and the gauge (exact, ▸ CHECKS al_graphene:D2).
 (3) the exponents of L_A are {0, 0} at t = 0, 1, 1/9 and {1, 1} at t = ∞ ({0, 0} for G = tA at u = 0): at each singular point one solution, up to a
 factor, is holomorphic and every other one carries a logarithm.
 (4) on 1 < u < 9, πρ is finite at u = 9 (the density ends with a step) and logarithmic at u = 1 (van Hove), while P.V.G is finite at u = 1 and
 logarithmic at u = 9; so πρ and P.V.G are the solutions holomorphic at u = 9 and at u = 1. The gauged W₃ exchanges u = 1 and u = 9 and keeps
 (1, 9), with a gauge holomorphic and nonzero there, so it sends each of the two to a multiple of the other. W₂ exchanges u = ∞ with u = 1 and
 u = 0 with u = 9 and sends (1, 9) to u < 0: P.V.G goes to the solution holomorphic at u = ∞ (G_gap, ≈ 1/μ²) and πρ to the one holomorphic at
 u = 0 (J_gap; G_gap is logarithmic there, from the Dirac points); it sends 0 < u < 1 to u > 9, where G is real. W₆ keeps 1 < t < ∞
 (0 < u < 1) and is fixed at u = 9 − 6√2; the same reading gives its law.
 (5) the gauged W₃ squared is multiplication by 9, which fixes the product of its two constants; one ratio per law remains, computed to 42–46
 digits and recognized (2/k, k/4, √3, √3/18 as stated) ∎
 status: (i), (ii) PROVED; (iii) PROVED up to one constant per law, the constants COMPUTED (▸ CHECKS al_graphene:A, B, C) and recognized as
 algebraic numbers, not derived

[PR.A59.3] the kernels of a period family at a point, and Bol's identity for the K3 words · SKELETON A59 [σ2.12m]
 claim: (a) at a point x₀ ≠ 0 of y″ + py′ + qy = 0 with exponents s₁, s₂, the kernels ρ = W/ψ² and ω = (1 + x²)ψ²/x of a solution ψ
 (W the Wronskian) are holomorphic at x₀ with ρ(x₀)ψ(x₀) ≠ 0 iff {s₁, s₂} = {0, 1} and no logarithm occurs; (b) if L is of third order with
 leading coefficient ℓ and kills ϖ, ϖτ, ϖτ² (ϖ = ψ², τ = ψ₂/ψ, τ′ = ρ), then L(ϖF(τ)) = ℓϖρ³F‴(τ) for every F; for K3′ (ℓ = x³(x⁴ − 34x² + 1),
 ρ = 1/(x r ϖ), ω = (1 + x²)ϖ/x, r² = −1 + 34x² − x⁴) L(ϖℐ[ρ, ρ, ω]) = −(1 + x²)
 proof: (1) Abel: W = c·exp(−∫p); p = p₋₁/(x − x₀) + … and the indicial equation s² + (p₋₁ − 1)s + q₋₂ = 0 give s₁ + s₂ = 1 − p₋₁, so
 W = (x − x₀)^{s₁+s₂−1}u(x) with u holomorphic and u(x₀) ≠ 0.
 (2) ⇐: with {0, 1} and no logarithm every solution is holomorphic, a solution of exponent 0 has ψ(x₀) ≠ 0, and W(x₀) ≠ 0; so ρ and ω are
 holomorphic and ρ(x₀) ≠ 0.
 (3) ⇒: a holomorphic ψ with ψ(x₀) ≠ 0 is a log-free solution of exponent 0, so 0 is an exponent; ρ(x₀) finite and nonzero forces
 s₁ + s₂ = 1, so the other exponent is 1; a logarithm would sit in the exponent-0 solutions (the exponents differ by 1), against ψ holomorphic.
 At x = ±1: {0, 0} has a logarithm (W has a pole); {−½, ½} has no holomorphic solution nonzero at x₀; a fourth-order family with exponents
 0, 1, 1, 2 and a logarithm has the logarithm in every kernel built from its solutions.
 (4) (b): in the variable τ, L(ϖ·) is a third-order operator that kills 1, τ, τ², hence a(x)∂_τ³; the top x-derivative gives a = ℓϖ(τ′)³ = ℓϖρ³ (Bol).
 (5) with ∂_τ = ρ⁻¹∂_x and ℐ[a, b, …]′ = a·ℐ[b, …]: ∂_τℐ[ρ, ρ, ω] = ℐ[ρ, ω], ∂_τ²ℐ[ρ, ρ, ω] = ℐ[ω], ∂_τ³ℐ[ρ, ρ, ω] = ω/ρ; so
 L(ϖℐ[ρ, ρ, ω]) = ℓϖρ²ω = x³(x⁴ − 34x² + 1)·(1 + x²)/(x³r²) = −(1 + x²) ∎
 status: PROVED (for K3′ the three solutions ϖ, ϖτ, ϖτ² are Theorem 2.2 of preprint/gravity_core and ▸ CHECKS depth_selection:A to 10⁻⁴³); the
 exponents of the families at x = ±1 are COMPUTED (depth_selection:C)""".split("\n")

SHADOW_HEAD = ["", "━━ sh.REGISTERED · the registration and order wording removed 2027-01-01 (SKELETON σ2.12o, ENGINE E1.92, PROOFS); each line as it stood, with file and line number; the corrections of the same day (A62 q.12, ENGINE 11.5 and the static-limit line, F10, F11) are kept here too ━━"]

def apply(name, path, subs, dels, ins, append, shadow, log, dry):
    L = open(path, encoding="utf-8").read().split("\n")
    orig = list(L)
    for where, old, new in subs:
        key = where if where else old
        hits = [i for i, l in enumerate(L) if key in l]
        assert len(hits) == 1, (name, "line hits for", key[:60], len(hits))
        i = hits[0]; assert L[i].count(old) == 1, (name, "substring count", old[:60])
        shadow.append("%s %d: %s" % (name, i + 1, L[i]))
        a = L[i].find(old); ctx0 = L[i][max(0, a - 90):a]; ctx1 = L[i][a + len(old):a + len(old) + 60]
        L[i] = L[i].replace(old, new)
        log.append("%s line %d  REPLACE\n  before: …%s[%s]%s…\n  after:  …%s[%s]%s…" % (name, i + 1, ctx0, old, ctx1, ctx0, new, ctx1))
    for d in dels:
        hits = [i for i, l in enumerate(L) if l == d]
        assert len(hits) == 1, (name, "delete", d[:60], len(hits))
        shadow.append("%s %d: %s" % (name, hits[0] + 1, L[hits[0]])); log.append("%s line %d  DELETE\n  before: %s" % (name, hits[0] + 1, d)); del L[hits[0]]
    for mode, anchor, new in ins:
        hits = [i for i, l in enumerate(L) if l.startswith(anchor)]
        assert len(hits) == 1, (name, "anchor", anchor[:60], len(hits))
        assert new[-1] not in L or new[-1] == "", (name, "already inserted", new[-1][:60])
        at = hits[0] + 1 if mode == "after" else hits[0]
        L[at:at] = new
        log.append("%s %s line %d (%s…)  INSERT %d line(s)\n%s" % (name, mode, hits[0] + 1, anchor[:50], len(new), "\n".join("  + " + x for x in new)))
    if append:
        if L and L[-1] == "": L = L[:-1]
        assert append[-1] not in L, (name, "already appended")
        L += append + [""]
        log.append("%s END  APPEND %d line(s)\n%s" % (name, len(append), "\n".join("  + " + x for x in append)))
    if not dry: open(path, "w", encoding="utf-8").write("\n".join(L))
    return len(orig), len(L)

ap = argparse.ArgumentParser()
for f in ("skeleton", "engine", "gravity", "proofs", "shadow", "list"): ap.add_argument("--" + f)
ap.add_argument("--dry", action="store_true")
a = ap.parse_args()
shadow, log = list(SHADOW_HEAD), []
plan = [("SKELETON", a.skeleton, SK_SUB, SK_DEL, SK_INS, None), ("ENGINE", a.engine, EN_SUB, [], EN_INS, None),
        ("gravity_core", a.gravity, GC_SUB, [], GC_INS, None), ("PROOFS", a.proofs, PR_SUB, [], [], PR_APPEND)]
if any(p for _, p, s, d, _, _ in plan if p and (s or d)) and not a.shadow and not a.dry:
    sys.exit("give --shadow SHADOW.txt: replaced lines are kept there")
for name, path, subs, dels, ins, app_ in plan:
    if not path: print("skip", name); continue
    n0, n1 = apply(name, path, subs, dels, ins, app_, shadow, log, a.dry)
    print("%-12s %d -> %d lines, %d replacements, %d deletions, %d insertions%s" % (name, n0, n1, len(subs), len(dels), len(ins), ", 1 append" if app_ else ""))
if a.shadow and not a.dry:
    with open(a.shadow, "a", encoding="utf-8") as fh: fh.write("\n".join(shadow) + "\n")
    print("SHADOW: %d lines appended to %s" % (len(shadow), a.shadow))
if a.list:
    open(a.list, "w", encoding="utf-8").write("\n\n".join(log) + "\n"); print("change record:", a.list)
print("dry run, nothing written" if a.dry else "done")
