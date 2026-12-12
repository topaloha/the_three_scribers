# MAP — where everything is and where it came from

Theory of Distinction · **v12, 2026-11-02** · replaces `pure_map` v11 (kept at `archive/pure_v11_ru/pure_map.txt`). English.

---

## 0. IDs

- **v10 numbers → v11 IDs:** the table in `archive/pure_v11_ru/pure_map.txt` §0. It is unchanged, because IDs are stable.
- **v11 → v12:** every v11 ID keeps its meaning and number. New IDs are in §1. Additions inside old blocks are marked *(v12, …)* in the domain files: STP.04 (closed Lucas form; R_γ²(0) = r*) and STP.10 (robustness of the Catalan route).
- **Labels of the corpus** that the domain files cite: series codes such as GNS, LAD, LN, FLW, BST, OM, Z, F2, SI, AS, EPI, W, D, Y; picture entries 2Ω.NNN and 2x.NN (`archive/claude_sep_nov/rg_squaring_picture_v37(7).txt`); part3 iterations "part3 it.NN" (`archive/chats/04_…_part3.txt`). Where each series lives: `archive/pure_v11_ru/pure_map.txt` §1–2.

---

## 1. New blocks of v12 and their sources

| ID | title | source |
|---|---|---|
| STP.28 | Full symmetry of the flow; angular and phase-locking (Adler) forms | part3 it.54 T3, it.75–77; identities g = R_γ(−r), R_γ = d∘g and the Adler form by hand in v12 |
| STP.29 | Exact solution, homogeneity, Julia circle, two tori | part3 it.65 T7, it.66 T9, it.72 T1–T4, it.80 |
| STP.30 | Genus 1: generators over dynamical points, 2-descent, clock curve, BSD | part3 it.79–80 |
| STP.31 | Two self-dualities of the Ising chain | picture 2Ω.125 |
| LNS.15 | The ladder from the clocks (anisotropic torus, Weil representation, Im𝕆) | part3 it.75–79; Gurevich–Hadani–Sochen arXiv:0808.3281, 0808.1417 |
| LNS.16 | Three rung phases on three arithmetic levels | part3 it.74 |
| BOD.23 | Flows are hyperbolic elements | part3 it.56–59 |
| BOD.24 | The resonance identity of the three sides | part3 it.59–61 |
| BOD.25 | The native flow; why P(r) | part3 it.60–64 (proof file s63/proof_cover63.txt — not in the repository) |
| BOD.26 | CM structure of the vertices; the camera's data | part3 it.54–55, it.64 |
| BOD.27 | The view from F: cusps as arrows, aberration, the IR billiard | picture 2Ω.132a–b; part3 it.54–55 |
| BOD.28 | The tick family at the Atkin–Lehner centres; Gray code; corners and genera | part3 it.54–55b |
| BOD.29 | The CFT of the Klein quartic is M(2, 7) | picture 2Ω.129–2Ω.130 |
| BOD.30 | Rhythm, notes and echo | picture 2Ω.126–2Ω.128, 2Ω.132c |
| OBS.30 | The class field tower of K is angle halving | part3 it.66–71 (GNS.01–02 and picture 2k.20–21 already had Galois, capitulation and u + 1/u = 1 + √2; new: H = K(u(τ_F)), the half-angle formula, the tower law) |
| OBS.31 | Embedding types, the gauge bit, vision and hearing | `wide view v1` §3–4 (2026-11-01, picture 2Ω.133); part3 it.54 preamble |
| OBS.32 | Sector addresses of the fixed points (a label) | part3, first message |
| OBS.33 | Packaging identities at F | part3 it.54–55 |
| FLV.14 | The registry of forks with A.0 steps and future precision | part3 it.55b–60; picture 2Ω.132e |
| FLV.15 | The level-7 modular model with the dictionary vacuum; two foci | picture 2Ω.131, 2Ω.132ж; plan v11 2l (25), (27) |
| FLV.16 | Quarks as embedding type II; the Cabibbo cell (H) | wide view H1; part3 it.54–55b |
| STP.32 | The lemniscate clock; basins on the curve and on the torus | part3 it.81 §1–2, it.82 §3–4, it.83 §4, it.84 (Weyl test) |
| STP.33 | Néron components are the special points; local heights; descent; the three rungs | part3 it.81 §3–4 |
| STP.34 | The genus-5 cover of the six special points and the X₀(2) family | part3 it.81 §5, it.82 §1–2, it.83 §2 |
| STP.35 | CM members, the Schwarzschild Jacobian, the Z[i]-locus, the level-4 curve, the conductor law | part3 it.83 §1, §3; it.84; it.85 |
| STP.36 | Frobenius by V₄ class; the quartic character of the CP phase (partial) | part3 it.85 (transcript ends during the blind test) |

`THEORY.md` §1 (the one-quadrilateral synthesis) is new in v12. It rests on the blocks above and on BOD.01, BOD.05, OBS.14 and OBS.26.

---

## 2. Integration ledger: where part3, the picture and the wide view went

The chat "04 Iterative approach to problem solving", part 3, is now `archive/chats/04_Итеративный_подход_к_решению_задач_part3.txt`. It covers iterations 54–85, up to 2026-11-01. Iterations 81–85 arrived as a later update of the file on `main` and were merged into this branch; iteration 85 ends mid-run.

| source | went to |
|---|---|
| it.54 (preamble, T1–T5) | STP.28 (T3), BOD.26–28, OBS.31, OBS.33, FLV.16; DEAD §1 OBS (eleven entries), FLV (Q₃ walls) |
| it.55, 55b | BOD.26–28, FLV.14; DEAD §1 FLV (θ₂₃ = 7/16, empty forks), OBS (Majorana, tick slot t = 14) |
| it.56–59 | BOD.23; DEAD §1 BOD (Hecke/2-isogeny link, foci with D = −16 … −32, fourth tick, tan²γ = D/8, Hecke angles) |
| it.59–61 | BOD.24; DEAD §1 BOD (PSLQ, Stark units, (3, √14, 11)) |
| it.60–64 | BOD.25; DEAD §1 BOD (s | 14, mirrors, resonance as evidence, Ω-diagonals, chamber-side axis, area πw²/4, tail for composite s, d/e sectors) |
| it.62–63 | DEAD §1 STP (monodromy ≠ c-translation; ε₂ grammar), BOD (N(c) pattern) |
| it.64–68 | the frozen audit of 54 corpus claims → DEAD §0, §2 (errata); OBS.30 (start) |
| it.65 | STP.04 (closed Lucas form, shift law), STP.29 (T7); errata (+3/7, d = 3, ε₂, 233, r₄ω_j, digits, mod-56) |
| it.66–71 | OBS.30; DEAD §1 OBS (unit-sum selector, Q(√−95) sector, "t unit ⟺ …", N(ε) = −1, H′ sign) |
| it.72–73 | STP.10 (v12 addition), STP.29 (homogeneity); DEAD §1 STP (Catalan as new, dynamical selection of q), OBS (lepton twin (5, 4, 11), 55 = F₁₀) |
| it.74 | LNS.16; DEAD §1 LNS (priors) |
| it.75–78 | STP.28 (it.75–77), LNS.15; DEAD §1 LNS (split torus, Fourier normalization) |
| it.76 | errata (mir0 "Aut = V₄") |
| it.79–80 | STP.29 (Julia circle, two tori), STP.30; DEAD §1 STP (endomorphism lift, G₂ role, G₁ as new, Joukowski source of p, |Ш| = 2) |
| it.81 (prereg sha 129f5574…, P1–P7 all held) | STP.32 (clock, basins), STP.33 (components, heights, descent, rungs), STP.34 (genus-5 cover); DEAD §1 STP (ranks, near-misses), MTH (PSLQ basis of it.79–80) |
| it.82 (prereg 69fcc26d…) | STP.34 (splitting law, X₀(2) family, Fricke = p ↔ s), STP.32 (torus basins, E′ clock); DEAD (k = 2 non-split, α_C ≈ ¼, E± and E″ claims) |
| it.83 (prereg d9292851…) | STP.35 (Schwarzschild Jacobian, CM members, quark L-function), STP.34 (X₀(2) line), STP.32 (Julia length, measures); DEAD (priors, w = −1, no stop at k ≤ 3) |
| it.84 (prereg 3cf93ecd…, 12/14 held) | STP.35 (Z[i]-locus, level law, level-4 curve, conductor law, CM double structure, geometry), STP.32 (Weyl test); DEAD (Z[i]-locus generalizations, area measure) |
| it.85 (incomplete; prereg of the sign law b6534d4b…) | STP.36 (Frobenius forms, sign law, blind test 3/8), STP.35 (conductor law to k = 512); DEAD (P4), MTH (PARI pitfalls) |
| picture 2Ω.125 | STP.31; DEAD (F as an RG fixed point with c = ½) |
| picture 2Ω.126–128, 2Ω.132c | BOD.30 |
| picture 2Ω.129–130 | BOD.29 |
| picture 2Ω.131, 2Ω.132ж | FLV.15; DEAD (τ = F as the level-7 vacuum) |
| picture 2Ω.132a–b | BOD.27 |
| picture 2Ω.132e | FLV.14 |
| wide view v1 (2Ω.133) | OBS.31, FLV.16, `THEORY.md` §1.3, §1.6, §1.7; DEAD §1 FLV (wide-view dead items) |
| plan v11 2k–2m | `NEXT.md` (open items kept, done items dropped); the YouTube document of 2k → §8 below |

Rediscoveries in part3 were labelled in place and not counted as new: Catalan = F0.1/AS.01–03; the Weil bridge = cm_flows v2 §3; θ₁₂ = arg Res = cm_flows (2.7); Galois and capitulation = GNS.01–02; the 233 correction (already in pure_dead); 2k.20–21; four_CP v3 §2.3.

---

## 3. Repository layout (v12) and the moves

```
README.md                     entry
theory/                       THEORY (master), six domain files, DEAD, MAP, NEXT — English, v12
checks/                       scripts (python3): pure_theory_checks.py (v11), v12_identities.py, beast_checks_v1.py, sigma_lab_v1.py, zerkalo_v1.py
papers/                       English preprints and notes
archive/pure_v11_ru/          the Russian v11 pure set (pure_*.txt)
archive/claude_sep_nov/       the September–November working layer (blocks, notes, picture journal, plan, radar, maps)
archive/root_may_jul/         the May–July layer (former files_2/)
archive/skeletons/            skeletons of April–May (former older_skeletons/)
archive/chats/                chat transcripts (part3)
```

All moves were made with `git mv` (history is kept; nothing was deleted or edited in the archive). Rules:
- `claude/X` → `archive/claude_sep_nov/X`, except the cases below;
- `claude/pure X.txt` → `archive/pure_v11_ru/pure_X.txt`;
- `files_2/X` → `archive/root_may_jul/X`, `older_skeletons/X` → `archive/skeletons/X`;
- `04_Итеративный_подход_к_решению_задач_part3.txt` → `archive/chats/`.

Exceptions (renamed into active folders):

| old path | new path |
|---|---|
| `claude/rg step squaring paper outline v6.txt` | `papers/rg_step_squaring_outline_v6.md` |
| `claude/cm flows structural preprint v2.txt` | `papers/cm_flows_structural_preprint_v2.md` |
| `claude/four CP phases preprint v3.txt` | `papers/four_CP_phases_preprint_v3.md` |
| `claude/flavour kaleidoscope note v3.txt` | `papers/flavour_kaleidoscope_note_v3.md` |
| `claude/reflective forms note v1.txt` | `papers/reflective_forms_note_v1.md` |
| `claude/three tones couplings note v1.txt` | `papers/three_tones_couplings_note_v1.md` |
| `files_2/taylor towers preprint v1_1.md` | `papers/taylor_towers_preprint_v1_1.md` |
| `claude/pure theory checks.txt` | `checks/pure_theory_checks.py` |
| `claude/beast checks v1.txt` | `checks/beast_checks_v1.py` |
| `claude/sigma lab v1.txt` | `checks/sigma_lab_v1.py` |
| `claude/zerkalo v1.py` | `checks/zerkalo_v1.py` |

**Duplicates and superseded files:**
- The v11 Russian set `pure_*` is superseded by `theory/`.
- The orientation texts `theory core v7`, `theory map v1`, `vision dna v1`, `wide view v1`, `beast note v5` and `corpus map ladder v1` are superseded by `THEORY.md` §0–2. Their living content is in the IDs.
- `next sessions plan v11` is superseded by `NEXT.md`.
- `four CP phases preprint v1_1`, `cosmology preprint v1` and `cp phases cosmology merged v2-1` are superseded by `papers/four_CP_phases_preprint_v3.md`; their cosmology is dead (DEAD §3 FLV).
- The old-layer files of May–July are history. Their living content was carried into the IDs in v11 (`pure_map` §2b lists them).
- `archive/root_may_jul/skeleton v88.txt` is empty (0 bytes). The GRV blocks that cite skeleton v88 rely on copies from earlier sessions; the full skeleton text is not in this repository.

**Errata to papers:** `papers/cm_flows_structural_preprint_v2.md` carries a v12 erratum line at the top (§4.4: the bare e^{iδ/2} ∉ H is true, but √(3ε)·e^{iδ/2} ∈ H — the pattern does not stop, OBS.30). The other papers were checked against the DEAD §2 list and need no erratum.

---

## 4. The old layer: status of the project-description formulas

The project description on claude.ai summarizes the May–June layer (beginning_*, symmetry_first*, gappp*, hyper_core_v6). The status of each formula against the core:

- "The only generative act is the loop around z₀; z₀ is forced by r₊r₋ < 0" — **alive**. It is the loop around the exceptional point of A(w) (STP.03); z₀² = r₊r₋ < 0 ⟺ fσ is the antipodal map, with no real points (STP.03). "Time is an angle" in exact form: Im T(z₀) = −2γ (STP.04). In v12 the same sign is the interlacing of the two distinctions (`THEORY.md` §1.3).
- "c ln(r − z₀) is the only generator of the transcendental layer" — **alive**: β = −(r − w*) + c/(r − z₀) + c̄/(r + z₀), V = ½(r − w*)² − 2Re[c ln(r − z₀)], ∫_{r₋}^{r₊}β dr = ½(r₊² − r₋²) + 2|z₀|²(χ − (π/2) sinh χ) (STP.04).
- "π is the cost of mixing two sheets and is born from the sign of r₊r₋" — **alive** in the form: π/2 is the right angle of the triangle (r₋, z₀, r₊), and ln((r₊ − z₀)/(r₋ − z₀)) = χ + iπ/2 (STP.04). In v12: the chamber of one cusp and four right angles has area exactly π (BOD.25). The sum arctan(√14/2) + arctan(√14/7) = π/2 is a tautology (tan·tan = 1).
- "Why P(r) = 14r² − 15r − 9" — **closed**, by the uniqueness of β from the step and three zeros (STP.02) and the ladder rung k = 2 (LNS.03). v12 adds the native reflective flow (BOD.25).
- ε₂ + 1 = π ln²M/(2d) — **wrong** (the factor h = 4 is missing): ε₂ = hπ ln²M/(2d) − 1 = 2π ln²2/3 − 1 = 0.00625843928. As an object ε₂ is empty (DEAD).
- d = 3 "the only integer between 2π ln²2 = 3.019 and 7 ln²2 = 3.363" — **wrong**: there is no integer between them; 3 = ⌊2π ln²2⌋. The correct form is d² − 2^d = 1 (Mihailescu, STP.10).
- ln 2 = "the measure of the 2-isogeny E(τ₂) → E(τ₁₄)" — **dead**; ln 2 = h_top = the tick (STP.01).
- 233 "twice": ω_j² = 387/233 belongs to the removed j₀ layer; "233 | N(j(i√14))" is false (DEAD §2). **Alive:** 233 = N(3 + 4√−14) = N(x(EP)) (BOD.20); 233 splits completely in H.
- "The Hurwitz wall: time goes on, space stopped (T = 8, angle 4π)" — S: STP.19 (directions frozen, bits added); Cayley–Dickson = periods of the step (STP.17). Deriving Hurwitz from "binary and new" is not a proof.
- "The Minkowski metric from u² − w² = −4z₀²" — only the sign carries content (BOD.06).
- The towers r_n = 2/π^{n−1}, R_k = k|z₀|/2, T(k) = 2 log_π(r₁/r_n), r_n = 2/dim_n^{log₂π}, l_min = 2l_P "in five descriptions", 1/r₂ = π/2 = arg z₀ — **definitional** (dim_n = 2^{n−1}; l_min = q/r₊ = p).
- V₄ = {id, f, σ, fσ} "on the log-modulus over Q(√14)", ε₂ = ‖Id − fσ‖ — **dead** (‖Id − fσ‖ = ln(ps/q²), not ε₂). The V₄ that lives: Gal(Q(√2, √−7)/Q) (OBS.21, OBS.30); the Klein group of the flow (STP.03); in v12 the full symmetry {1, f, g, fg} with time reversal g (STP.28); {1, f, σ, fσ} on the sphere with fσ antipodal (STP.03).
- Step 4: "the regulator of Q(√−14) through ln 2, ln 7" — an imaginary field has regulator 1; the right object is Reg Q(√14) = ln(15 + 4√14) = 2 ln(√7 + √8) (BOD.05).
- Step 5: "one CM point over Q(√−14)" — the point is τ₇, with CM field Q(√−7) (STP.08, BOD.19). (The CM point of K is F; BOD.26.)
- N_min = πr_h² = 14.934, 1/r₄ = π³/2 = 15.503, dim G₂ = 14 — a cluster without mechanism (the j₀ layer).
- r₄ω_j ≈ 1/12 "within 0.015–0.03%" — actually −0.24% (r₄/ω_j ≈ 1/20: +0.10%; r₄|z₀|² ≈ 1/24: −0.48%).
- l_min = t_min, the tower crossing at n ≈ 1.86, l_sync = 3/√14·l_P, "z₀ is the point of synchronization" — **definitional** (the crossing of two chosen towers). |z₀| = q/√(ps) is the dimensionless scale of the branch point; its link to l_P needs the normalization O5 (GRV, open). In v12 "synchronization" has an exact form: the lattice theta of x² + 14y² is self-dual at τ = F (BOD.30) — at F, not at z₀ = 3F.
- s₀ = √(d/(2π)) — the corpus has two different s₀ (√(3/(2π)) and ln 2/ln π), both outside the core.

---

## 5. Checks: what exists and what is owed

**Exists (run on 2026-11-02 in this repository):**
- `checks/pure_theory_checks.py` (v11, sections by ID): **245 checks, 0 failed** with cypari2 2.2.4 (pip wheel). Without PARI: 207 run, 0 failed, PARI blocks skipped. Requirements: `pip install sympy mpmath numpy scipy cypari2`.
- `checks/v12_identities.py` (new): 42 checks, all passing. Besides the items below it covers STP.32 (the lemniscate clock on E₁₄ to 30 digits) and STP.34 (m = f∘g, and the X₀(2) j-identities: Φ₂ = 0, Fricke = p ↔ s, w = 1 ↦ 8000, j_B = j_fg(−w²)). It covers:
  - STP.28: the symmetry group, T vs CP, R_γ = d∘g, the angular and Adler forms;
  - STP.29: the exact solution, homogeneity, the Julia circle;
  - STP.30: G₁ over r*, the 2-descent, E₁₄(F_s) ≅ T₁ ⟺ s inert;
  - LNS.15: the closure |T₁| = 8;
  - BOD.27–28: the crossing at F, cos α = 5/9, the Gray code;
  - OBS.30: u(F), u + 1/u = 1 + √2, e^{iγ/2} to 45 digits.
- `checks/beast_checks_v1.py` (BST series), `checks/sigma_lab_v1.py`, `checks/zerkalo_v1.py` (σ lab, mirror).

**Added on 11-15 (for the preprints):**
- `checks/paper_rational_flows_extra.py` (7 checks, about a minute): the algebraic steps of STP.36's proof; the three Frobenius shapes on 593 primes; the Bolza member against S₂^new(64, χ₈) on 429 primes; the rank-one point on (3 − √2)y² = x(x² − 36x + 252), P = (9(3 + √2)/14, −45(52 + 15√2)/196); the corrected level formula on 133 values of u.
- `checks/paper_quadrilateral_extra.py` (5 checks, about a minute): BOD.23's distance form on 7 triples; the Frobenius triple with q² = p + s only at Q = 2 (all prime powers ≤ 10⁵ and the Pell scan |a| < 10⁶); the arrows of the cusps; the bisectors at F; the native families against the reflective list.
- `checks/paper_dictionary_registry.py` (10 checks, instant): the pulls of FLV.05, the γ-free relation, the unitarity triangle, J, and the fixed-dictionary null on the 638 members p + s = q², q ≤ 12 (only (2, 3, 7); θ₁₂ and θ₁₃ alone leave it and its mirror).
- The scripts cited by the four preprints were rerun on 11-15 with cypari2 from pip: 0 failures. Exceptions: `stp36_lepton_L.py` was not rerun (it needs 12 GB), and `bod31_quartic_channel.py`, `bod32_maass_geodesics.py` were run with `--summary` on the saved runs of 11-09.

**Ported on 11-02:**
- `checks/stp36_half_angle_twist.py`: the sign law, now a theorem; it replaces the blind test.
- `checks/stp35_zi_locus_quartic.py`: Frobenius of J_u and the cyclic quartic twist.
- `checks/obs31_table.py`: embeddings into B_{7,∞} and the Hurwitz order, and the body pairings.
- `checks/obs31_x14.py`: the X¹⁴ cells.
- `checks/stp34_cover_factors.py`: the five factors of the cover.
- `checks/stp28_deck_is_ir_mirror.py`: the deck of the step as the IR mirror.
- `checks/flv14_packages.py`: the three 13-block packages.
- `checks/owed_ports_v1.py` (10 checks): OBS.30 (bnrclassfield H = K(u(F)) = G(√(εϖ)), Cl(G) = Z/2, h(H) = 1) and STP.30 (E₁₄ rank 2, G₁, G₂ saturated, BSD |Ш| = 1 with L″(1) halved).
- `checks/bod25_halfturns.py` (12 checks): the half-turn structure of Γ₀(14)⁺ at the pentagon's vertices, H_F·H_P7·H_Q3·H_R = translation, the six pairwise products as (det, half-trace, disc/4), only Q₃·R native.
- `checks/bod31_room_heard.py` (40 checks, 11-02): BOD.31 and the FLV.17 premises: the quarter-wave Fresnel factors, the half-disk with its amplitude and phase walls, X₀(14) = 14a1 branched at the D = −56 listeners, the Kronecker identities at F, cosh d(F, Q₃) = 4, the native flow on c, and the dead period test.
- `checks/bod31_tone_channels.py` (7 checks, ~1 min, 11-02): the channel values L(14a/K ⊗ χ, 1) = 1 : 9 : 9 with both abelian cross-checks, and the dead family law at level 46 (9 : 1 : 5).
- `checks/bod31_gross_points.py` (6 checks, ~1 min, 11-02): the Gross points of D = −56 in the flavour and gravity orders. The flavour class alternates along the 𝔭₃-cycle and the gravity class is constant on consecutive pairs; unit indices are (2, 1) and (3, 3).
- `checks/bod31_cp_tone.py` (9 checks, 11-02): the CP tone (weight-3 CM forms of level 56) in four gauges, the exact ratios at s = 2, the Q(√−7) root number (τ̄₇/√2)⁶, and the dead family law at level 184.
- `checks/bod31_maass_listeners.py` (7 checks, ~2 min, 11-09; preregistered, hash 2425c49dfee6195b): BOD.31, the 50 level-14 Maass newforms (R < 10) at the four listeners. Who is heard where follows from the parity and the Atkin–Lehner signs: 18 heard, 32 silent, zeros below 10⁻⁸, no accidental zero. The genus ratios (P₂/P₀)² of the six (+, +, +) tones are printed.
- `checks/bod31_waldspurger_L.py` (5 asserted + 1 reported, ~40 s, 11-09; worker, rerun by the main session): BOD.31, the Waldspurger test. Coefficients up to n = 2100 come from Fourier inversion. The four L-functions per tone pass lfuncheckfeq (conductors 14, 98, 448 and 3136, root numbers +1). The frozen ratio (local factor 1) holds for all six tones to 2·10⁻⁵.
- `checks/bod31_quartic_channel.py` (4 checks, about 15 minutes for all 18 heard tones with `OMP_NUM_THREADS=1`; `--summary FILE` re-reads a saved run; 11-09, preregistered df6b3489cd7271e8): BOD.31, the quartic channel and the absolute constant. The coefficients reach n = 6000 by band inversion at two heights. The degree-4 L(½, u_K ⊗ χ) has conductor 43904, and in the genus channels it equals the degree-2 products. |P_χ|²·cosh(πr)/L = √14/4 for all 24 heard pairs, to 1.3·10⁻⁶ under the frozen accuracy rule.
- `checks/bod32_maass_geodesics.py` (8 checks, about 5 minutes; `--summary checks/data/bod32_maass_geodesics_run.json` re-reads the saved run; 11-09, preregistered 8418d93b097c8339): BOD.32, the bound tones along the closed geodesics of discriminants 8, 28 and 56. Only the six (+, +, +) tones are heard, and the other 44 are silent to 10⁻⁹. I_D² = C_D·|Γ(¼ + ir/2)|⁴·L(½, u)L(½, u ⊗ χ_D), with C_D constant to 8·10⁻⁷ and equal to √D·2^{−μ(14,D)}/(4π).
- `checks/dead_kerr_polarization.py` (5 checks, seconds, 11-09): DEAD §1 GRV and §0, case eight. The Killing–Yano screen frame {Y·k, *Y·k} is parallel along spherical photon orbits of Kerr, so the polarization holonomy is 0 for every orbit and every initial vector. The other session's 35.52° is reproduced from its three coding errors, and the same contour gives 0 once they are removed.
- `checks/obs34_bit_group.py` (11 checks, seconds, 11-09): OBS.34 and GRV.14. (a) On the scribe space sl₂(R), sign(V)·sign(sheet) = sign det M for both extensions ±Ad(M) of the flow's involutions; the sky-keeping time reversal flips V. (b) Gal(H/Q) = D₄ = ⟨t, σ⟩, with [t, σ] = t² = [𝔭₂] = [𝔭₇]; their actions on e^{iγ} and on u(F).
- `checks/bod31_twin_listeners.py` (8 checks, seconds, 11-02): the listeners on X₀(14) (T = 7 ± 4√2) and on X¹⁴ (x² = −τ₇^{±7}). The free quotients X¹⁴/ω₇ = 14a1 and X₀(14)/w₂ = 14a2 are verified by minimal models, along with their 2-torsion fields Q(√−7) and Q(√2), the 2-isogeny between the two configurations, and 13² + 7³ = 2⁹.
- `checks/bod31_cp_weight_law.py 5` (a few minutes, 11-02): the dead weight law of the CP tone. At weight 5 the lepton/quark ratio is 5√2/6 or 21√2/22, not tanh(5 ln ε/2) (DEAD 11-02).
- `checks/n12_door_wave.py` (2 checks, about a minute, 11-03): the CP tone heard at the phase listener. The partial value over the class 𝔭₃ has phase 63.839°, not γ (DEAD 11-03).
- `checks/stp36_quark_E0_bsd.py` (6 checks, seconds, 11-08): the quark's E₀ and the report of part3 it.86–92; check (6) is the bsd_1 transcript (the diagonal pair as a T-translate on the family s = 3p + 1, the Heegner index 1, ε(E₀/Q(√−14)) = −1).
  - The minimal model, N = 8064, c = 2, 2, 2, Z/2, rank 1 with generator (9, 9), ĥ, L′(1), and |Ш|_an = 1 with Ω_E = 2ω₁ (the report's 2 is one component).
  - The x = m identity, y² = m²(s − 3p).
  - The equality of the report's and STP.36's class-(1, 1) signs (415/415).
- `checks/stp36_half_angle_maass.py` (6 checks, about a minute, 11-08): STP.36 refined.
  - On q² = p + s the twist element is 2(q − √p), of norm 4s: G₁'s factorisation of s (STP.30).
  - Quark: α ≡ 3 − √2, and tan²(γ/2) = (3 − √2)/(3 + √2).
  - W = Ind ψ is even dihedral (D₄), with conductor 896 and det χ₅₆: a Maass form of eigenvalue ¼. Traces at 209 split and 218 inert primes.
  - cond J = 2¹³3⁴7³, the functional equation to 2⁻¹⁴⁸, root number −1, L(J, 1) = 0 to order 1.
  - lfungenus2's failure (odd conductor only, functional equation ≈ 2⁻⁶).
- `checks/stp36_jacobian_point.py` (4 checks, a few minutes, 11-08): the point Q of J_{2,3,7}(Q) = E₁(Q(√2)); not divisible by 2, 3, 5, 7; BSD ratio 1, so |Ш| = index².
- `checks/n1_q3_null.py` (2 checks, about 15 s, 11-08): the null model for the Q₃ reading of the dictionary (NEXT N14). Six random walls hit all three PMNS windows in 22% of draws, so the reading has no weight.
- `checks/obs_grv_lns_owed_v1.py` (91 checks, about 20 s, 11-08; written by the worker from the OBS/GRV/LNS audit). It covers the T claims that had no check:
  - OBS: OBS.01, OBS.20, OBS.21, OBS.30 (the family scan 1454/1454, the tower h(H), D₄ and disc 56⁴, Cox's identity to 90 digits) and OBS.31 (the primes over 7 in H);
  - GRV: GRV.10 and GRV.15 (Birkhoff);
  - LNS: LNS.02, LNS.06 (the Molien series, and the Jacobians corrected to isogenies over Q(ζ₇)⁺ and Q(ζ₁₁)⁺), LNS.07, LNS.10 (M₂₄ from the Golay code: the 3A centraliser 1080, the sextet stabiliser 138240, the hexacode), LNS.13 and LNS.14 (μ₄₉∖μ₇ corrected to two orbits of 21).
  - Not ported: OBS.03 (no finite criterion stated), GRV.04 (the discretisation is not defined), the GRV.15 Petrov ranks (the matricisation is not defined), and the OBS.30 9/9 count (the triples are not listed).
- `checks/flv15_level7_w1.py` (validation and the paper's benchmark asserted, about 3.4 minutes, 11-08; the worker): FLV.15. PART 2 reproduces the paper's benchmark (W1, k_L = 3, identity rows, τ = 0.4482 + 0.9514i) and gives χ² at i and F far from data. W1 of arXiv:2004.12662 rebuilt; Y₃, Y₆a, Y₆b, Y₇ covariant under S and T to 10⁻¹⁴. It prints the χ² at F, z₀, i√2, i√7 and i and the grid scan, plus a diagnostic e ↔ μ row swap. The corpus's χ² table is not reproduced (DEAD §0, seventh case). The NuFIT 6.0 inputs (IC24, with SK) were checked against Table 1 of arXiv:2410.05380 on 11-08.
- `checks/stp_owed_v1.py` (90 checks, about a minute, 11-08; written by the worker from the STP audit): the T claims of STP.03, STP.04, STP.06, STP.08, STP.10, STP.21, STP.28–STP.30, STP.32, STP.34–STP.36 that had no check, against the values frozen in the text. It found one ambiguity: the 3-adic tower law v₃(c_k) = −3(k − 1) holds at r₋, while at the mirror point 3/7 it is −3k − 1. Not ported: STP.33, the Sato–Tate moments, the monodromy class of STP.03, the STP.10 grammar count, the STP.11 roads table, and the large-range counts (Weyl test on 2740 points, 429 and 525 primes, the conductor law to k = 512).
- `checks/bod25_cover_geometry.py` (15 checks, about 8 s, 11-08; worker): BOD.25's covering law, geometric half. Ford discs of every Hall type cover P_q exactly 2^{ω(s)+1} − 4 times (q ≤ 301). The Pell step is right multiplication by g_B (436 elements; left multiplication fails). ρ > 1/√2 holds, with the minimum 0.707143 at q = 19601.
- `checks/bod25_cover_arith.py` (3 checks, seconds, 11-08): BOD.25's covering law, arithmetic half. f₀² ~ [2, ±1, (s + 1)/8]; the count #{u : (u² + s)/8 = □} = 2^{ω(s)−1} on 9415 values; the closure polynomial 2w(w − 2)(2w² − 1).
- `checks/obs31_p3_action.py` (4 checks, seconds, 11-08): OBS.31. The class group of Q(√−14) acting on the 8 optimal embeddings of Z[√−14] in the maximal order of B_{7,∞}: 𝔭₃ acts by a 4-cycle alternating types I and II, 𝔭₂ and 𝔭₇ act as its square, and the type switch is the genus character (ℓ/7).
- `checks/bod29_m27_klein.py` (10 checks, a second, 11-08): BOD.29. The M(2, 7) characters on the Klein quartic exactly to q⁸¹; the S-matrix on (x, y, z) at two points (10⁻⁴⁰); at F the degree-12 polynomial of (y/x)⁷ and (z/y)⁷ recomputed by algdep, its field (disc −2¹⁸7⁹, signature (6, 3), h = 1, subfields); the modular data; Verlinde fusion (in the χ basis); the η⁴χ_s expansions; and FLV.15's fixed |U|² column at τ = i.
- `checks/lns15_weil_clocks.py` (5 checks, a second, 11-08): LNS.15. The Weil representation of SL(2, F_s), s = 7…47, in the Schrödinger model, with its constant found rather than assumed (ω(S) = i(2/s)F); ω|T₁ = Reg(T₁) − θ_quad; the even and odd halves W± as Fun_odd(C) and Fun(Q) − θ_quad; the Q₈ character (4k − 1, −1, −(2/s)³); at s = 7, Q₈ acting on 𝕆 by Cayley–Dickson automorphisms with traces (7, −1, −1, −1, −1), and Z/8 ⊂ SU(3) missing only ζ⁴.
- `checks/lns16_rung_phases.py` (6 checks, under a second, 11-08): LNS.16. The ladder law for k ≤ 30 (L_k/K_k unramified ⟺ 5k − 1 is a square; otherwise cond = (c), c = core(5k − 1)·2^j); the lepton rung L = Q(√−33, √42) with cond (28), abelian over Q, hence L ⊂ R_f ⟺ 28 | f (proof; the Chebotarev count 141/141 is reproduced as a consequence); the capitulation (g) = (𝔭₂𝔭₇)²; the quark rung unramified.
- `checks/stp33_neron_heights.py` (52 checks, under a second, 11-08; worker): STP.33. The component groups and their table, local heights to 10⁻⁷⁶, V₄ on E₁₄/±1, the φ-descent with Ш[φ] = Ш[φ̂] = 0, φ̂(−7, 7) = −G₁ − G₂, and the three rungs (conductors, ranks, heights, saturation, |Ш|_an = 1), with 2G₁ = T at p = s.
- `checks/stp36_quark_saturation.py` (1 check, a second, 11-08): STP.36. Q is saturated at every odd prime ℓ ≤ 1000, by a reduction sieve with 167 witnesses.
- `checks/stp36_lepton_L.py` (3 checks, about 5 minutes, 12 GB PARI stack, 11-08): STP.36, the lepton member. The root number is +1 and the functional equation holds to 2⁻⁴³. L(J₃, 1) = 2.6819197048, so the analytic rank is 0. E₁(K)_tors = (Z/2)², and |Ш|_an = 4.
- `checks/stp36_two_descent.py` with `checks/two_descent_lib.py` (3 checks, a second, 11-09; ported from `reports/two_descent/`, Opus agent, report `reports/two_descent.md`): STP.36. This is a full 2-descent over K, run on three models of each curve. Quark, dim Sel₂ = 3, gives rank 1 and Ш[2] = 0. Lepton, dim Sel₂ = 4, gives rank + dim Ш[2] = 2. The 2-parity agrees with the root numbers. The predictions were frozen 11-08. Validation (in `reports/two_descent/`):
  - against PARI's `ellrank` over Q, 218/218 descents agree;
  - over 8 quadratic fields, 0 failures;
  - on the two target fields, the 2-part of BSD's Ш agrees in 27/27 cases.
- `checks/stp36_ladder_conductors.py` (1 check, about a minute, 11-08): cond J_k = d_K² N(f(E₁/K)) by Tate's algorithm over K for k = 2…12; the 2-adic exponents follow the rule by k mod 16; root numbers w = −1 at k = 2, 4, 5, 7, 10.
- `checks/dead_ym_bridges.py` (4 checks, seconds, 11-07): the three proposed bridges to the Yang–Mills mass gap, grounded (DEAD 11-07).
  - The flow β(r) has no marginal zero (β′ = ±1 at 0, ∞, 3/2, −3/7), and its step is the Ising-chain decimation.
  - |G_conf(q)| and Kesten's tree gap are positive for every q ≥ 2.
  - The exceptional points of the Ising transfer matrix are gap-closing points.
- `literature/vigneras.md` (11-03): Vignéras's results against the corpus (used, new, not relevant). `neural_listener/` is a parked side track: do not read unless needed.
- `checks/bod25_area_tail.py` (4 checks, a minute or two, 11-03): owed BOD.25 ports. The Gauss–Bonnet areas of the chambers equal (π/6)ψ(N)/2^{ω(N)}, and the area is exactly π only at 14 among the 13 reflective levels. The tail theorem holds for q = 3, 5, 7, 9 (sinh|B| = 1, cosh|L_c| = q/√2, right angles), and the chamber closes only at q = 3. Both checks use `checks/chambers_lib.py`.
- `checks/n1_reflective_chambers.py` (4 checks, about a minute, 11-03; preregistered): BOD.33. The chambers of all squarefree N ≤ 100, the 13 reflective levels, K(14), K(21), K(6), and the N1 null of the dictionary.
- `checks/n3b_body_frames.py` (5 checks, a few seconds, 11-03; preregistered Q14): BOD.06 rebuilt. Vinberg from F gives exactly the nine walls, and the Gram matrix is Coxeter (right angles except π/3 at Fr ∩ Fr′ and π/4 at Fr′ ∩ c). It also gives the corner Q₃ = b ∩ c ∩ K with its wall distances, the recorded failure of the frozen 3D-frame rule (2 of 9 |U| entries), and the H³ lift of BOD.13's S₄ TBM (axes carried to Klein vertices; θ₁₃ = 0 at Q₃, no valid e-row in 12 pairs).
- `checks/flv01_gamma_free.py` (3 checks, seconds, 11-03): FLV.01's γ-free consequence sin θ₁₃ = ½ tan θ₁₂ (1 − sin θ₁₂), its cap (5√5 − 11)/8 at sin θ₁₂ = 1/φ, and the pull against Daya Bay given JUNO's θ₁₂ (−0.35σ).
- `checks/bod34_room_tones.py` (5 checks, about two minutes, 11-04), with `checks/maass_lib.py` (Hejhal's method on Γ₀(14)⁺) and the data file `checks/data/maass14_tones.json` (137 tones). BOD.34: it re-derives the SL₂(Z) calibration in all four odd classes and the lowest tone of each of the eight classes at two heights with Hecke relations, audits the old-form closure of the table, measures the boundary conditions by reflection, and checks which corner listener hears which class.
- `checks/bod34_lmfdb_validation.py` (2 checks, instant, 11-07), with `checks/data/lmfdb_maass_R10.json` (LMFDB Maass form API, fetched 11-07). It is the external check of BOD.34's table.
  - Levels 1 and 2 are complete: 5 of 5 forms match in R (to the table's rounding), parity and Fricke sign, in both directions.
  - Levels 7 and 14 are still missing, because LMFDB served a reCAPTCHA page to automated requests. The script extends to them unchanged once the data file lists them as complete.
  - *(Later on 11-07.)* Level 7 is complete and level 14 partial (up to R = 9.171), both from the user's browser download. The script now checks partial levels up to their last listed R: 84 of 84 forms match, and nothing on our side is extra.
  - It found the dropped newform r = 9.1709917, which is now reinstated; `bod34_room_tones.py` check (3) counts 50 newforms.
- `checks/bod31_cusp_resonances.py` (5 checks, seconds, 11-04): BOD.31, the cusp resonances of the room in RG time τ = log y. It checks the AL eigenchannels λ± of N_p(s), their poles and Q-factors (π(2k+1)/ln p, 2πk/ln p), the amplitude kept per period (1/p even, 1/√p odd), that the poles are genuine, and Q_n = γ_n for the ζ-resonances.
- `checks/bod32_eisenstein_twin.py` (4 checks, seconds, 11-04; check (4) added 11-07): BOD.32's Eisenstein twin.
  - The winding periods ψ_t = Φ(γ) − Φ(γ_t) are integer homomorphisms.
  - Positive genus channels have twisted winding sums 0, and negative ones have ±12(1 − χ(𝔫_t))h(D₀)h(D₁)/(w₀w₁).
  - Check (4) traces this to Meyer's theorem: S₀ = Σχ(A)Ψ(γ_A) = ±12·L(0, χ), and S_t = χ(𝔫_t)·S₀.
  - It also prints the O(1) ranges of |ψ|/√D (coherent) and |R|/D^{1/4} (incoherent).
- `checks/bod32_class_characters.py` (6 checks, about six minutes, 11-03): BOD.32 for every narrow class character in the seven non-genus D < 700 (orders 1–8 except 7). It builds L(f/K ⊗ ψ, s) from Euler factors and checks the functional equation, the parity split (even ψ ↔ plus symbol, odd ↔ minus), the sky rule with ψ(𝔭_p), and |R_ψ(β)|² = 2^ν √D L(f/K ⊗ ψ, 1).
- `checks/bod32_gkz_constant.py` (4 checks, seconds, 11-03): BOD.32's exact constant. For every genus-only D (optional Dmax, default 200; 700 gives 69 D) it builds the classes (β, genus vector) and checks that their periods agree. Silent and X¹⁴ channels have r_χ(β) = 0, and X₀(14) channels satisfy r_χ(β)²Ω² = 2^ν √D L(f ⊗ χ_{D₀}, 1) L(f ⊗ χ_{D₁}, 1).
- `checks/bod32_real_tori_rule.py` (4 checks, a few minutes, 11-03; preregistered): the sky rule for real tori on X₀(14). It covers the parity part, the necessary direction and the converse (with exact rationals; the int() truncation that faked a failure is fixed), plus a direct integral of f along one D = 57 geodesic (2πi·r = ω₁ − 3ω₂), independent of mseval. Optional argument Dmax (default 200; 700 reproduces the 69 D).
- `checks/n13_geodesic_periods.py` (8 checks, seconds, 11-03; preregistered): BOD.32, the periods of 14a along the closed geodesics of D = 8, 28, 56, the native flow's axis, the vanishing real parts at the rank-1 twists, the exact Gross–Kohnen–Zagier ratio, and the equal loudness of the twists by −4, −7, −8.
- `checks/bod31_class_echoes.py` (7 checks, seconds, 11-03): the theta series of the Eichler classes in both definite avatars. In flavour θ(E₁) − θ(E₂) = 2f₁₄ₐ. In gravity all eight level-7 Eichler orders share one theta series, their two orbits are swapped by 1 + i, and r(n) = 3(σ(n) + aₙ).
- `checks/bod31_overtones.py` (6 checks, a few minutes, 11-02): the sky rule for all 21 channels of the rational level-14 newforms in weights 2–8, the exact overtone ratios (81 : 1 : 43, 7/11, 1/62), and the silent tones.
- `checks/grv17_step_channels.py` (7 checks, 11-02): the step's channel in the flavour orders (−1/6 P_i; P_i in the Eichler order) and in the gravity orders (0 in Hurwitz; no step element in the level-7 Eichler orders; the tick projects onto the Z/3 axis).
- Session 11-16 – 11-18 (each script prints PASS lines):
  - `checks/bod35_period_constant_D7.py` (BOD.35, the period constant at D = −7, −31);
  - `checks/stp37_sign_law_forms.py` (STP.37, the sign law in three forms); `checks/stp38_zero_of_time.py` (STP.38);
  - `checks/obs35_weight2_halfangle.py` (OBS.35, 10 checks); `checks/bod36_room_in_pencil.py` (BOD.36, 17 checks);
  - `checks/bod37_bohr_closure.py` (BOD.37, 15 checks); `checks/bod38_grid.py` (BOD.38, 6 checks);
  - `checks/bod39_body_grid.py` (BOD.39, 4 checks, seconds: the Coxeter matrix of P, its ten vertices, the growth series of the 3D grid against a breadth-first count, growth 5.5068949);
  - `checks/bod39_body_formula.py` (BOD.39, 9 checks, about a minute: H³ kernels, the times and screws of the walls, the weight-1 form of the tick, ζ_H = ζ_G·L(θ)², vol P, the first zeros of the five L-functions).
- Session 11-18 – 11-19 (each script prints ok/PASS lines):
  - `checks/bod40_periodic_table.py` (BOD.40, 5 checks; the frozen-prediction failure is intended); `checks/bod41_ring_and_30.py` (BOD.41–42, 7 checks);
  - `checks/bod43_clocks_of_rooms.py` (BOD.43, 2 checks); `checks/bod44_return_triangles.py` (BOD.44, 8 checks); `checks/bod45_half_angle_all_z4.py` (BOD.45, the scan of all 30 fields with cyclic Z/4);
  - `checks/stp39_flow_response.py` (STP.39, 6 checks); `checks/stp40_phases_at_z0.py` (STP.40, 15 checks, about a minute: the frozen phase atlas at F, the field of an angle, the normal form at F, the chord angles with the mirrors, the three wall flows).
  - `checks/stp41_clock_closures.py` (STP.41, 13 checks, under a minute: continued fractions of the wall angles, the closure prime 6079, the Ramanujan–Nagell exponents as convergent denominators); `checks/flv20_three_foci.py` (FLV.20, 9 checks: the three foci, aberration from F₄, the commuting frames).
  - `checks/flv21_wigner_triangles.py` (FLV.21, 9 checks, about a minute: the frozen Wigner triangles W1, W2, the reported W0, the null of 144 triangles, the rest-frame tests R1–R3 for F₄ in the body).
  - `checks/obs36_observer_resonance.py` (OBS.36, 5 checks, seconds: the cusp seen from the three foci, the inner bell by genus characters and Kronecker, the cusp torus of the body).
- Session 11-29:
  - `checks/bod47_observer_torsion.py` (BOD.47, 11 checks, about a minute: φ(F) of order 12 on 14a1, the cusp images, the halving quartic, the torsion tower, L(E/K, 1), L(E/G, 1), the frozen test at N = 46, the classes of small primes, the channel ratios 1 : 9 : 9, 9 : 1 : 5, 1 : 4 : 1 for 14a1, 46a1, 42a1).
  - `checks/bod48_observer_census.py` (BOD.48, 20 checks, seconds: the census of the 12 genus-one levels (orders, exact fields, 2φ(F) = φ(0)); 14a1 with Ш_an = 1 over Q, K, G, H and the tower identities 9 and 3⁶; 17a1 with χ₂ silent and χ₄/χ₀ = 2; the observer worlds E(L_N); r_ρ factored into torsion, Tamagawa and period over the observer field; 46a1 with Ш = 9 and its Tamagawa 5; 34a1 beyond genus one, observer of order 6, 1 : 9 : 3).
- Session 12-01:
  - `checks/bod49_family_descent.py` with `checks/bod49_lib.gp` (BOD.49, 13 checks, a few minutes: strong Weil curves from newform periods, the Z/4 family census up to 200, the full 2-descent and the 2-isogeny descent of 14a1 over H, Ш_an of X₀(14)/w₂ along the tower, the ghost classes).
  - `checks/bod50_descent3_wall_a.py` with `checks/bod50_lib.gp` (BOD.50, 18 checks, about four minutes: the S-unit equation and Bloch group of K for S = {2,3,7}, {2,3,5}, {2,3,7,11}, {2,3,7,13} with null models Q(√−7), Q(i); the two 3-isogeny descents over H with Tate-curve local images and Cassels' product formula, the 3-Selmer groups of E/⟨2P⟩ over Q(√2), K and H, the finite Z/4 family of orders, the level-42 eta quotients at CM points, d(F, P₇) = a, PSLQ for Λ(γ)).
  - `checks/bod51_weber_ghosts.py` with `checks/bod51_lib.gp` (BOD.51, 9 checks, about five minutes: Kronecker limit formula for the genus characters of the walls at all fundamental D ≥ −1000, the four single-point Weber identities, the 3- and 2-isogeny descents for E/⟨P⟩ and the egg over H).
  - `checks/bod52_gross_rs.py` (BOD.52, 12 checks, about seven minutes: the half-mark points and the unit u(F) against the second ghost; root numbers and the switch of the definite algebra, Eichler orders of level 2 in B_{7,∞} and level 7 in B_{2,∞}, their class sets, the Gross points and sums of Cl(K), the uniform Gross constant, Rogers–Selberg mod 7 at 35 CM points, the two 2-ghosts of the egg and of E/⟨P⟩).
  - `theory/KEY.md`: the key data (flow, walls, units, ideals, fields, the curve, the isogeny class over H, the Weber table, the Z/4 family, volumes), so that sessions do not grep for constants.
- Session 12-02:
  - `checks/bod53_ghost_fields_ray7.py` (BOD.53, 13 checks, about six minutes: torsion and Kummer images over H(√7), H(√d₁), H(√d₂), H(√−3), H(√π) and over the degree-32 field of a half of the flavour 2-torsion; the wall points P_c, P_a, the 2-saturation over H(√7) and the ghosts outside its Kummer image; the L-factorization of E over H(√7) with L(E⊗χ₂₈⊗ρ, 1) = L(E⊗ρ, 1); the Galois action on the ghost plane; φ(P₇) and its Kummer class over Q(√−7); the twelve Siegel–Ramachandra invariants of conductor 𝔭₇ against L′(0, χ) from lfuncreate([bnr, χ]), the heptagon and sextic blocks, the Rogers–Selberg orbit sums at F; Q(√−21) at 𝔭₇; the null test over nine curves).
  - `checks/bod54_cassels_tate_harnack.py` (BOD.54, 10 checks, under half a minute: the unique alternating form on the ghost plane (inputs from BOD.49, BOD.52); E(H) = ⟨φ(F), φ(P₇)⟩; Δ signs of the classes 14a, 20a, 36a, their Atkin–Lehner signs and translation quotients; H(√π)/K not Galois and the conductor of H(√π)/H; the 9 from the Gross weights and the Eichler masses; the Brandt angles; the lattice test for the ρ⊗λ block at 60 and 120 digits; the ratio R for 14a, 11a, 155a, 322, 174). The table of R over 266 classes took 14 minutes and is not part of the check.
  - `checks/bod55_kernels_dos_lehmer.py` (BOD.55, 6 checks, seconds: E′(H)[2] against E′[φ̂] and a₂ = −1 on 14a; G and G₂ from L(E,1)/Ω⁺ and the twists' L/Ω; the density of states of the triangular hopping against the real period of ellfromeqn(P_k) at seven k, four of them non-integer; the Lehmer numbers of √2 + √−7 for m ≤ 20; the two splittings 2 = zz̄, 7 = (3+√2)(3−√2); the Planck ratio against 2^127).
  - `checks/bod56_monodromy_level6.py` (BOD.56, 8 checks, about a minute: the Weierstrass model and fibres of P_k; monodromy by continuation of ellinit periods around −1, 0, 8, ∞; the fixed 6-torsion vector and the images mod 6 and mod 4; the Hauptmodul k(τ) against j, the corpus relation and W₂; the band period as (π/√3)·f(τ); the egg's local data).
  - `checks/bod57_room_egg_free_energy.py` (BOD.57, 8 checks, about two minutes: τ_room and τ_egg on X₀(6) with their j-invariants; k(W₂τ)k(τ) = −8; E₃ = f·Dk/72; the Eichler/echo sum at q_room against 6L′(14a1, 0) and a 3000² torus grid; m(P₁), m(P₋₈), m(P₁₀); the egg polynomial against a lattice of constants).
  - `checks/bod58_complex_free_energy_charge.py` (BOD.58, 18 checks, seconds: E_k and Π c_p at k = 1, 7, −8, −8/7 against r_k from the closed 1D Jensen formula; elliptic dilogarithms of the Beauville points on 14a4, 14a1, 14a6, 14a2; F(τ) against the 1D m and N formulas on and off the band; F′ = −(i√3/6)τf; the T-cocycle; Im τ = m′/(2πρ); the cusps; m ≥ 0 on the real line; zeros of F against root numbers −1; the level set m = 6L′; τ₁ = (τ₇ + 1)/3, N(7) = 2N(1), m(P₇) = 6m(P₁) and twelve rational 3-isogeny pairs; PSLQ on N(1); the charge on the two Beauville points).
  - `checks/bod59_regulator_observer_qubit.py` (BOD.59, 10 checks, seconds: lattice types and 2-division fields of 14a1, 14a4, 14a2, 14a6; H₁± mod 2; the observer φ(F) by the modular parametrization, its field and the Heegner forms of disc −56; elliptic dilogarithms at the halves of 5P and at the Beauville points of four curves; the circle part Θ at the observer; SL(2, F₂) and the quadratic refinements; level-2 theta translations and theta-null Bloch vectors).
  - `checks/bod60_theta_refinement_boundary7.py` (BOD.60, 8 checks, seconds: 7-adic components of the torsion on 14a1, 14a2, 14a4, 14a6; the decomposition D = I + 3N²B₃·ε; the B₃ boundary law on all order-6 points of 24 curves of the pencil and Boyd's identities there; ε against the cubic twist of conductor 98 (s = 1, 2, Rankin–Selberg products), eight quadratic twists and logs; theta-nulls at τ_egg and the odd-theta form; pull-backs along SL(2, F₂); fields of origin of the three Ш classes over all proper subfields of H).
  - `checks/bod61_open_keys.py` (BOD.61, 11 checks, about two minutes: the observer φ(F) and 3φ(F) ∈ E[4] generating H; Q(E[4]) of 14a1 against the splitting field of (x⁴ − 7)(x⁴ + 2x² − 7); the lepton observer of order 4 on 33a1; the mod-12 law below 30000; F⁻(1) = (7/3)F⁺(1) + iπ and the constant charges below the band; Cl(−1848) as eight ambiguous classes; the common genus sign pattern of 14a1 and 33a1; ranks of the b-channel twists)
  - `checks/bod62_charge_homomorphism.py` (BOD.62, 9 checks, about a minute: integral band points of the hexagon pencil among k = a/b, b ≤ 6; N⁻ − (m⁻/m⁺)N⁺ rational at k = 1, 2, 4 and irrational at k = 3, 5, 6, 7; the square family's m(P₂) = L′(E₂₄, 0) against its class partner k = 8√2/3)
  - `checks/bod63_lattice_atlas.py` (BOD.63, 4 checks, about a minute: from the atlas data, 14a as the only class with integral inside-band points in several geometries and the honeycomb as the only lattice with a room; the square lattice's 15a skeleton (k = 1, 16, 5, 16/5) and its k = 3 point (21a); the j-coincidences of the P² and honeycomb pencils). The data come from `checks/bod63_atlas_engine.py` (16 reflexive polygons, about 15 minutes on 2 cores) and `checks/data/bod63_*.json*`.
  - `checks/bod64_flow_class_d4.py` (BOD.64, 7 checks, about two minutes: the K2 prime modes of the CM orbit; the K3 orders of the CP phase; the Galois-set obstruction; the genus listener (w/𝔭)₂; the independence of the quartic symbol; w^{1/4} outside H and Q(E[4]); H(i) = Q(i, (15 + 4√14)^{1/4}) inside Q(E[4]))
  - `checks/bod65_wall_frobenius.py` (BOD.65, 6 checks, about a minute: the four-case Kummer reading of 15 + 4√14 against the CM mode for every prime below 30000 and the K2 primes; the blindness of the plain symbol at p ≡ 3 (mod 4); the universality of the step; Pell against q² = p + s on and off the ladder)
  - `checks/bod66_lepton_cp_phase.py` (BOD.66, seconds: K(√w₃₃) = K(√42); the lepton class field as a genus field without √42; √42 and √2 in the genus field of √−462; (w₃₃/𝔭)₂ = (42/ℓ) at split primes, independent of the lepton class)
  - `checks/bod67_triple_point_cp_channels.py` (BOD.67, seconds: the CP phases' Legendre symbols as genus characters χ₈, χ₁₆₈, χ₂₁ on Cl(−1848); their common kernel {1, room class}; the class numbers of the channel partners)
  - `checks/bod68_e8_observer.py` (BOD.68, 7 checks, about half a minute: the p = 3529 obstructions to ζ₁₆ and cos(γ/2) in Q(E[8]); complex conjugation, Frobenius above 3, translation by (1, −1) and w₁₄ as permutations of the four Fricke halves)
  - `checks/bod69_half_angle_ray_class.py` (BOD.69, seconds: the D₄ closure of cos(γ/2); non-abelian over Q(√−14); cyclic over Q(√14) with conductor 𝔭₂⁴·(3); abelian over Q(√7))
  - `checks/bod70_stark_half_angle.py` (BOD.70, seconds: bnrstark over Q(√14) for the half-angle field, and N((3 + √2)/6) = 7/36)
  - `checks/bod71_d1_mobius.py` (BOD.71, seconds: cross-ratio −1 of the flow quadruple, j = 432/7 of the CM roots, 0/24 Möbius bijections in H, the Galois permutations of the roots)
  - `checks/dead_square_lattice_lepton_egg.py` (DEAD 12-11 retraction of BOD.63's room verdict, 4 checks, seconds: the lepton egg [1, 1, 0, −146, 621], conductor 33, sits on the square lattice at k² = 432/11, outside BOD.63's scan)
  - `checks/flv22_object_pmns.py` (FLV.22, 9 checks, seconds: the object's θ₂₃ relation gives cos 2θ₂₃ = 1/15, sin²θ₂₃ = 7/15, tan θ₂₃ = tanh a = √(7/8), θ₂₃ = ½ gd(2a); θ₁₂ = 2 gd c − 90°; sin²θ₁₃ = 25/1134; room 33's phase tan²δ = 11/3 on four branches; e^{2c₃₃} not integral; |J| = 0.02966)
  - `checks/bod73_room_codec.py` (BOD.73, 9 checks, seconds: the odd tones' signed sums read back the walls b, c, a; W₂(0) = −b g(0), W₂(2b) = +b g(0); frozen 416d3d8b504229f4). BOD.72 is not used: the ladder half-angle computation it was reserved for (frozen files `checks/data/frozen_bod72_pred*.txt`) was withheld as drift (DEAD 12-11, item 8).
  - `checks/bod74_observer.py` (BOD.74, 12 checks, about a minute: φ(F) of order 12 from the q-series, φ(Q₃) − φ(F) = the 2-torsion point x = (−5 + 7√−7)/8, Q₃ = [3, 2, 5], Riemann–Hurwitz 0/4/4, the tones count 0.0025/3.99995/3.99665 corner points, root number +1 at all genus-1 levels; frozen 71e552b196ce7d5a; added 12-11: the exact corner weight ¼∫h sech, [𝔭₂] = [𝔭₃]² = w₂ on the observer's orbit, the ears of the four corners, the glide along each side by channel)
  - `checks/bod75_door_bit.py` (BOD.75, 6 checks, about a minute: no elliptic points, shortest loop 4b, the Atkin–Lehner involutions move every cusp, Φ(½) = −I, the full trace formula of Γ₀(14) balances to 4.3·10⁻⁵ at σ = 2 with the door term, fitted coefficient of g(0)·ln 2 −4.0000778; g(0) = s₀ at σ² = 3; frozen f2ed5595a976614c)
  - `checks/bod76_parity_mirrors.py` (BOD.76, 9 checks, about three minutes: one real component, the four mirror arcs and their regularized lengths ln 14, ln 28, ln 28, ln 14, the vertical mirrors' half-lengths −ln Im F and −ln Im R, the end term ¼∫g tanh(u/4) per end and its spectral form with ψ(1 + ir) − ψ(½ + ir), two glide classes of length 2b, the parity channel balanced to 3.5·10⁻⁸; frozen 06d575ee15440d88 (failed), 66ddbc1fbb08d06f (came true))
  - `checks/bod77_keys.py` (BOD.77, 15 checks, seconds: the pencil identity and palindromy, the band [−1, 8], the ovals (minimum 8 − k on the positive quadrant, one saddle on each other quadrant), the class 14a at k = 7, 1, −8, −8/7, m(P₇) = 6L′ and m(P₋₈) = 10L′ with the egg's m(P₋₈/₇) unrelated, Cox's criterion and its variant, #E(F_p) mod 16 by class, the observer's halves mod p by class, the 4-ranks, Euler's idoneal list to 20000, Weber's channel rule on 15 values of n, b heard in g_{2m} ⟺ m ≡ 3 (mod 8), g₄₆₂ and g₁₈₄₈ as products of quadratic units at 300 digits, g₁₄² + g₁₄⁻² = e^b; frozen 7761a4717ecb52dd, 4c7d8746d8d8adf6, 8e510fc3dd379269)
  - `checks/bod78_note.py` (BOD.78, 14 checks, seconds: the external note of 12-12. Covers the mod-23 test, the cross-room forms [5, 4, 10] and [3, 2, 6], and H₋₅₆ mod 7, 233, 41 with its index primes against Weber's unit. Then the class-algebra row of [2, 0, 7], the arm law for 12 prime powers with the factor degrees of H_D, composite m = 15 and 21, and the squareful m = 45. Then the ladder identity (2 + √−R)² = 2(4 − q² + 2√−R) and [𝔭₂] = [𝔪]², Cl(−199) = Z/9 with H₋₁₉₉ mod 31, 53, 263, and the Pell clocks at 19, 17, 23, 13, 5. Last, the CKM simple-ratio triangle (cos γ = 31/99) against FLV's data, and Weber's rule for odd n with G₃₃ = ε₃^{1/4}ε₁₁^{1/12}; frozen 2b7d160e63c6c7f5, 20ca9f30b3e43460)
  - `checks/bod79_core.py` (BOD.79, 15 checks, seconds: H₋₅₆ two ways and mod 7, 19, 41, 233 with the index primes; P as the halving quartic of φ(0) = (9, −33) from L(14a1, 1); the arm order 4 for all odd m ≤ 401 and 4v for prime powers; the squareful m = 39, 45, 59 with the factor degrees of H_D; j of the flow quadruple and of P, Weber's and Cox's quartics and H₋₅₆; R_γ on Heegner representatives; E[8], ζ₁₆ and cos(γ/2); element orders in GL₂(Z/8); m = 81 mod 16; E₁₀ and Δ(2, 3, 7); the CKM field Q(√10); Q(√−462); the regulator lindep; frozen e6bf40b1d4b18acd)
  - `checks/bod80_observer.py` (BOD.80, 18 checks, about ten seconds: 14, 33, 46, 94 rebuilt from newforms and matched with ellweilcurve; 2φ(i/√N) = φ(0) on ten levels; the kernels S on the ladder and at 17, 62, 139, 334, 446; ε₂ and φ(w₂∞) deciding the bit; the observer's coordinate at q = 5, 7, 9, 15 and b ∈ 2Q*²; F3; Q(E[4]) = H for 33a1 both ways; the census: capacity, the containment law 188/188, the proof's coverage, the collapsed readouts; the lepton room's chamber with cos² = 1/3; frozen d8853a7a50296f3a, cd74d3cf1d032d47, a98a6c46fe6448c0)
  - `checks/observer_census_build.py`, `checks/observer_census.py` (BOD.80: the census of squarefree N < 500. Builder: rational newforms, period lattice from the q-series, HNF column basis, minimal model, strong Weil curve. Analyser: class group, root number, Atkin–Lehner signs, φ(0), the kernel S, local containment tests in Q(E[2]), Q(E[4]), Q(E[2^{k+1}]), S ∩ Cl², the genus field. Data: `checks/data/observer_census.jsonl`, 455 curves; all 299 squarefree levels 11–499 built, 198 of them with a rational newform)
  - `checks/bod81_al_pointers.py` (BOD.81, 10 checks, seconds: the Atkin–Lehner signs and cusp images of 14a1 and 33a1; the w₇-fixed points R, P₇ and the D = −28 point on P + E[2]; the w₁₁-fixed points of discriminants −44 and −11 on ½(0, 0) over Q(√−11); the torsion (Z/4)² of 33a1 over Q(i, √−3, √−11); the Frobenius angle of 14a1 at 3 against the lepton room's corner; frozen 793d83afe87e083c)
  - `checks/skel_core.py` (SKELETON σ1, 50 tagged checks, about a second: every identity the skeleton states, keyed by block ID; among them the step-row selection (m² − 9)(m² − 2) = 0 of D6 and the class-angle reading of θ₂₃ of F6).
  - `checks/skel_run.py` (SKELETON σ1: runs every script the skeleton cites after ▸, once each, and reports which blocks cite it; about 10 minutes).
  - `theory/the_new_Object_2.txt` (the user's Object, "THE BEAST — level 14 (hologram)", added verbatim 12-12; read in full before any work on the Object)
  - `checks/dead_lambda_gamma_bloch.py` (DEAD 12-12: the prime-ideal valuations of e^{2iγ} and 1 − e^{2iγ} in K and their wedge, so [e^{2iγ}] ∉ B(K) ⊗ Q)

- Still owed from the list below: BOD.23–26/28 (the chambers of the 13 reflective levels, the area table and the tail theorem are now done: BOD.33, `checks/bod25_area_tail.py`; covering law ported: `checks/bod25_cover_arith.py`, `checks/bod25_cover_geometry.py`), the STP items listed under `checks/stp_owed_v1.py` (STP.33 is ported: `checks/stp33_neron_heights.py`).

**Owed (computed in part3, scripts not exported).** The part3 scripts s54–s85 and the preregistration files prereg_sNN.txt lived in the scratchpad of the claude.ai chat; they are not in this repository. Blocks resting on them, with the tool needed:
- STP.33–STP.36 (the elliptic layer, PARI throughout):
  - ellpointtoz, elllocalheight and ellglobalred for the components and heights;
  - hyperellcharpoly for the Frobenius of J(abc) and J_u;
  - lfun for L(J, s);
  - mfinit/mfsearch for the levels of f_u;
  - the blind test of the sign law (the 5 remaining triples).
  The clock identity and the X₀(2) j-identities of STP.32 and STP.34 are already in `checks/v12_identities.py`.
- STP.30: BSD and |Ш| = 1 (PARI ellanalyticrank and ellbsd; note that L″(1) needs halving);
- BOD.23–BOD.26 and BOD.28: Ford domains of the 13 reflective levels; arrows and diagonal pairs (PARI, 200 digits); the tail theorem (42 primes plus a proof by circle types; s63/proof_cover63.txt);
- OBS.30: bnrclassfield and the tower law (12/12, 9/9) (PARI);
- OBS.31: done 11-08 (`checks/obs31_table.py`, `checks/obs31_p3_action.py`);
- LNS.15: done 11-08 (`checks/lns15_weil_clocks.py`);
- LNS.16: done 11-08 (`checks/lns16_rung_phases.py`; the count is now a proof);
- BOD.29: done 11-08 (`checks/bod29_m27_klein.py`);
- FLV.15: ported 11-08 (`checks/flv15_level7_w1.py`); the corpus's χ² table is not reproduced; the paper's non-diagonal charged-lepton sector is still to do;
- FLV.14: the registry pulls (data tables).
Porting these into `checks/` is a mechanical task (`NEXT.md` N9).

---

## 6. Calibration of a new session (radar U1–U5, ~15 calls)

- **U1** Hasse over F₂ ⟹ (2, 3, 7).
- **U2** Θ = ∫√(dx₁dx₂)/|x₁ − x₂| over x₁x₂ = W gives 61.8745°; the pencil through i√(7/2) turns by 2γ = 123.749°.
- **U3** x(EP) on X₀(14) are the roots of x⁴ − 36x³ − 18x² − 116x + 233 (mod 3: x⁴ + x + 2); the trace of the CM curves over F₈₁ is ±10; 10/18 = 5/9.
- **U4** The Cauchy formula: for (−7/2, −1) ∪ (0, 1) ∪ (7/2, ∞), |U|² = (1/196)[[81, 90, 25], [25, 90, 81], [90, 16, 90]].
- **U5** In B_{7,∞} the maximal order: H_d ≡ (x + 1)^h (mod 7) for d = −4, −8, −7, −28, −56; embedding numbers 2, 2, 1, 1, 4; elements of norm 3 have traces ±2, ±1.
- Plus: `python3 checks/v12_identities.py` (seconds) and `python3 checks/pure_theory_checks.py` (minutes).

---

## 7. Literature status

- *(11-08, webresearcher.)*
  - BOD.29(a) is a rediscovery: Hikami math-ph/0504082 eq. (6.8), after Klein 1879 and Ibukiyama 2000. Σ(2, 3, 7) ↔ M(2, 7) and the order-7 mock theta functions are classical: Hikami math-ph/0405028 and 0506073; Gukov et al. 1912.07997; Cheng et al. 1809.10148.
  - STP.09, Frobenius as the Ising transfer matrix: not found in the literature. The nearest work is Bostan–Maillard et al. 0911.5466, where RG generators are isogenies.
  - BOD.01, cusps as RG fixed points: the type is known from the quantum Hall RG (Lütken–Ross; Burgess–Dolan–Lütken 1111.4902, 1207.4693); level 14 was not found.
  - *(11-09)* The reflective list of BOD.33 is known: Lakeland's 2012 thesis, cited in arXiv:1908.00199. BOD.10 is consistent with GN math.AG/0010329 Thm 1.1, since our products have multiplicities > 1. The BOD.09 Weyl-vector list was not found. Raw downloads are in literature/raw/reflective_gamma0/.
  - *(11-09)* External Maass data: Seymour-Howell's rigorous newforms (Zenodo 7105773; arXiv:2201.08760) for level 14 with R ∈ (9.171, 10) give 8 forms, all matching ours in R, parity and Fricke. Our ninth, r = 9.354068 (even, w₂ = w₇ = −1), is on LMFDB (label 5411a492acf7560ce8a6f609; API open again on 11-09) and reproduced by our solver; it is missing from Seymour-Howell's archive despite its completeness claim. Level 14 is now complete in `checks/data/lmfdb_maass_R10.json`: 93 forms over levels 1, 2, 7 and 14, all matched.
  - The two ordinary classes over F₂ are LMFDB 1.2.ab and 1.2.b. Raw downloads are in literature/raw/brieskorn237/ and literature/raw/frobenius_ising/.
  - *(11-09, later)* The absolute Waldspurger constant of BOD.31, √|D|/8, is the split-case constant √|D|/2 of Liu–Masri–Young (arXiv:1206.3208, eqs. 3.1–3.3) times Cai–Shu–Tian's 2^{−μ(N,D)} (arXiv:1408.1733, Thm 1.2), with μ = 2. Cai–Shu–Tian state the factor for holomorphic weight 2. No source was found that states it for Maass forms with (N, D) ≠ 1, so the run is evidence for that case. Martin–Whitehouse (IMRN 2009, Thm 1.1) cover the real-quadratic case, the next test (NEXT N14). Raw downloads are in literature/raw/waldspurger/.

As of 2026-09-29…10-20, the following were **not found** in the literature (INSPIRE/arXiv):
- mixing angles as Frobenius angles or as viewing angles of a Heegner point; sin²θ₁₂ = 25/81; γ = arctan√(7/2);
- level 14, Fricke and τ = i/√14 in flavour; β as a field on the boundary of X₀(14);
- the explicit Cauchy matrix of the full modular rotation; boosts of w₂ as the source of phases;
- Γ₀(14)⁺* as a reflection group with uniqueness of 14; the two cusp tori of B̂i(14) twisted by γ;
- the uniqueness of β from the step; Taylor coefficients as harmonics of γ; the three k = 3 selectors as one;
- P₇ reading the cusps by ticks of Frob₂; θ₁₂ as a direct reading of the V₄ pair;
- Frobenius over F₂ as the Ising transfer matrix (p = 2 ⟺ K = K*); CP impossible for a real fermion;
- O3; the channel via Schur; C1 = free W⁺ ⊕ W⁻; a closed phase of a member = supersingularity.
From the beast: the μτ reflection was not found arithmetically (one search), and Shimura curves as p-adic BTZ were not found (one search).

Nearest work:
- Γ₇ patterns (de Adelhart Toorop–Feruglio–Hagedorn 2012);
- flux vacua at CM points (DeWolfe et al. 2005; Furuta et al. 2026);
- RG and the cosmic Galois group (Connes–Marcolli 2004);
- KMS of the step (Kajiwara–Watatani 2005); the EFRS flow (2020);
- Brandt/Eichler with zonal harmonics;
- Gubser et al. 2017 (curvature on trees); Heydeman–Marcolli–Saberi–Stoica 2016 (p-adic BTZ);
- Gutzwiller 1983 (scattering on SL₂(Z)).

**v12 additions:**
- the Weil representation on the anisotropic torus — Gurevich–Hadani–Sochen (LNS.15, a known theorem used);
- the Adler equation (classical; the identification with the RG flow is new);
- M(2, 7) characters as points of the Klein quartic (BOD.29) — probably classical (Klein, Ramanujan); literature not yet checked;
- the level-7 modular flavour model arXiv:2004.12662 (FLV.15);
- A. Popa, *Central values of Rankin L-series over real quadratic fields*, Compositio Math. 142 (2006) 811–866 (BOD.32: it covers the constant-1 case, with D prime to 14; the factor 2^ν for D sharing primes with 14 is observed, not quoted). H. Xue, arXiv:math/0511274, removes the ramification restriction for CM fields only.
- L. Cai, J. Shu, Y. Tian, *Explicit Gross–Zagier and Waldspurger formulae*, Algebra & Number Theory 8 (2014) 2523–2572 (arXiv:1408.1733). Theorem 1.2 has a factor 2^{−μ(N,D)}: the imaginary-quadratic counterpart of BOD.32's 2^ν, if μ counts the primes dividing (N, D). The definition was not read (arxiv.org and msp.org not reachable from the session).
  - *(11-07, read.)* μ(N, D) is the number of primes dividing (N, D).
  - Their Theorem 1.8 holds for any quadratic K/F, real quadratic K included, with factor 2^{−#Σ_D+2}, where Σ_D = {v | (N, D) : ord_v(c) < ord_v(N)}.
  - So BOD.32's 2^ν is its specialisation: a rediscovery of the local factor.
- C. Meyer, *Die Berechnung der Klassenzahl abelscher Körper über quadratischen Zahlkörpern* (1957), and D. Zagier, *A Kronecker limit formula for real quadratic fields*, Math. Ann. 213 (1975) 153–184, §9 (9.6). Also D. Zagier, *Nombres de classes et fractions continues*, Astérisque 24–25 (1975) 81–97, (23), and W. Duke, *The Rademacher symbol*, preprint, Theorem 4.
  - These give ζ(0, B) = Ψ(B)/12 for a narrow class B.
  - BOD.32's Eisenstein twin is this identity summed with a genus character, shifted by 𝔫_t: a rediscovery (`checks/bod32_eisenstein_twin.py` (4)).
  - Read 11-07 through the webresearcher agent. Meyer's book was not read directly.
- KITP Yang–Mills shepherding committee (M. R. Douglas, D. J. Gross (chair), A. Jaffe, I. R. Klebanov, N. Nekrasov):
  - *Proof by OpenAI of the Existence of Quantum Yang–Mills theory — Statement by the shepherding committee* (October 2026), and the second statement of 3 November 2026 (kitp.ucsb.edu).
  - Also Scientific American, *Dueling proofs from OpenAI and Anthropic astound scientists* (2026).
  - What they say: existence is claimed and not yet released (Lean check under way), and the mass gap is explicitly open.
  - Read 11-07 by the webresearcher, for the DEAD entry on the three Yang–Mills bridges. The openai.com page itself returned 403.
- Shimura reciprocity for the η-quotient u(τ) (OBS.30, standard).
The one-quadrilateral synthesis (`THEORY.md` §1) was not searched for; that is a task for the publication step.

---

## 8. Chat sources and external artifacts

- "Theory and calculations" (claude.ai/chat/1150bd60…, 10-12…10-20):
  - a recheck of 67 v10 claims; the beast (in files);
  - the channel G and the layer at 7 (chat only → GRV.10–11);
  - the wide sweep of 10-18 (Klein, g₂, Ramanujan–Nagell, Levi-Civita, F₂₁, Δ(96) → STP.13, 14, 16, 20);
  - four sectors v1 (Prasad, Tunnell–Saito → OBS.15);
  - beast v4 (Hecke table, level 49, Majorana degrees → OBS.03, 06, 11, 17).
  - Scripts: scratchpad gj/*.py (the user's archives scripts_2026-10-18_G_all.zip, scripts_2026-10-18_wide.zip).
- "04 Iterative approach…" (claude.ai/chat/2a8a44ce…): wrote directly into the picture (2Ω.*); part 3 (iterations 54–85, to 11-01) is integrated here (§2).
- Claude Code session 10-25…10-26 (assembly of pure_*): computations in `checks/pure_theory_checks.py`. The spin-1 and period-polynomial working scripts were local (scratchpad s1/*.py) and were not exported.
- Claude Code session 11-02 (this restructure, v12): `checks/v12_identities.py`.
- "01 Video analysis and theory" (c8f6cc76…): series ORB, OM (`archive/claude_sep_nov/orb om blocks.txt`).
- "AI approach for theory exploration" (2b207ab7…, 10-12): the mirror and the σ lab (`unpredictability tower v1`, `checks/sigma_lab_v1.py`).
- **External:**
  - the YouTube series document — Claude Docs "One bit and a room of area π — scripts of the series" (https://claude.ai/artifact/AHVPD1tdaT6GYLFHXLGf3o: the series design, a plan of 12 episodes with a map, scripts 0–2, toys, a glossary, a checklist);
  - the toy "Arithmetic with fingerprints" with an "echo" mode (https://claude.ai/artifact/XBb6jyKJcPjV79UPwRvNH4).
