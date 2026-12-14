# The Three Scribers — the Theory of Distinction

**One binary distinction, one quadrilateral, one angle.**

The squaring map z ↦ z² (Frobenius at 2) is required to be one step of a renormalization-group flow with a saddle and two attractors of opposite sign, and to be a canonical arithmetic lift. These requirements leave a single flow,

  β(r) = −r(2r − 3)(7r + 3)/(14r² + 9),

with (p, q, s) = (2, 3, 7). Its four zeros are the four cusps of the modular curve X₀(14). The UV pair and the IR pair interlace. Their two diagonals cross at the CM point F = i/√14 at the angle α with cos α = 5/9:

```
                    ∞
                    |                 UV distinction: the axis (0, ∞)
                    |                 IR distinction: the half-circle (−1/7, 1/2)
               .----+----.
           .'       F       '.        F = i/√14, the fixed point of the Fricke involution
         /          |         \       crossing angle α, cos α = 5/9 = sin θ₁₂
  ------•-----------•-----------•------  boundary of X₀(14)
      −1/7          0          1/2
```

Everything scale-free about the flow is a function of one angle, γ = arctan√(7/2) = 61.87°. The same γ appears, up to the elementary relations α = 180° − 2γ and θ₁₂ = 2γ − 90°, in several places:
- the crossing angle at F;
- the argument of the Hecke character at the generator of the class group of Q(√−14) (ψ(𝔭₃) = √2 + √−7 = 3e^{iγ});
- the phase of Frobenius at 3;
- the elliptic logarithm of the generator of y² = x³ + 14x, which is a lemniscatic integral of γ;
- the locked phase of the flow written as a phase-locking (Adler) equation;
- the angle whose successive halvings generate the class field tower of Q(√−14).

The flow's symmetries — sheet exchange, time reversal and their product — are the three matchings of the four cusps, that is, the Atkin–Lehner group. Time reversal and the CP tick differ only by the one bit that each squaring step forgets. Four quaternion algebras are the four "observers" of this structure, sharing one time tree at the prime 3.

**Heard from inside** (2026-11-02, `theory/BOD_body.md` BOD.31):
- The four observers are the four Jacquet–Langlands avatars of X₀(14)'s own newform 14a.
- In the coordinate g = u⁴ the room is a half-disk. Three walls return the UV/IR distinction as a magnitude and two return it as a phase.
- The listeners are the four Heegner points of discriminant −56.
- The flavour sky (B_{7,∞}) hears their genus, which is the quark root γ against the lepton root γ + π. The gravity sky (B_{2,∞}) hears their UV/IR orientation.
- The room's tone is heard in the three listener channels in the exact ratio 1 : 9 : 9.
- *(11-03)* Inside each definite sky the two classes are two rooms, and the tone is what separates their echoes. In flavour the two rooms differ (their theta series differ by 2f₁₄ₐ). In gravity they are one room in two orientations, turned by the step's prime 2.
- *(11-03)* Along closed geodesics the room hears real probes. The native flow's orbit has a purely imaginary (σ-odd) period, and that period hears the gravity field Q(i) and the flavour field Q(√−7) together (BOD.32).
- *(11-03)* Of the 13 reflective levels, only N = 14 reproduces the data in the dictionary's side form: χ² 3.54, against ≥ 228 elsewhere (BOD.33, preregistered).

**The bet (a hypothesis).** The observer at F sees the mixing angles and CP phases of the Standard Model:

| quantity | theory | data (2026-11) | pull | decisive test |
|---|---|---|---|---|
| sin²θ₁₂ | 25/81 = 0.30864 | JUNO 207 d: 0.3036 ± 0.0064 | +0.8σ | JUNO 6 yr (vs TM1 at 6.2σ) |
| γ (CKM) | arctan√(7/2) = 61.87° | LHCb 62.8 ± 2.6; HFLAV 66.4 ± 2.8 | −0.4σ; −1.6σ | LHCb upgrades, Belle II |
| δ (PMNS) | γ + 180° = 241.87° | NuFIT 6.0 (with SK) | +1.2σ | DUNE / Hyper-K |
| sin²θ₁₃ | 25/1134 = 0.022046 | Daya Bay 0.02175 ± 0.00063 | +0.5σ | — |
| θ₂₃ | 45° | data sets split on the octant | +1.8σ … −4.1σ | DUNE / Hyper-K |
| α (CKM) | 95.63° | HFLAV 84.1 (+3.7/−3.0) | **+3.1σ** | Belle II (0.6°) |
| Koide (A, δ) | (√2, 2/9) | m_τ = 1776.969 predicted vs 1776.93 ± 0.09 MeV | +0.4σ | m_τ precision |

The lepton phase is the root heard at the phase corner Q₃. The δ fork is three-valued: cos δ = −√2/3 (registered), +√2/3 (the quark-side root) or 0 (pure geometry); see `theory/FLV_flavour.md` FLV.17.

Counted retrospectively, the fixed dictionary reaches at most about 3σ: θ₁₃, γ and Koide were measured before it was written (FLV.06). The one test made after registration, JUNO's 207-day sin²θ₁₂, gave a Bayes factor of 1.4. So the weight is still to come from the registered predictions, not a discovery. The mathematics (T) stands independently of the data. The dictionary (H) will be decided within about ten years. The kill thresholds are listed in `theory/THEORY.md` §4.

---

## Read

1. `theory/THEORY.md` — the master: the one-paragraph theory, the synthesis (§1), the derivation chain, a one-line catalogue of all 148 claims by ID (26 new in v12), numbers and predictions, holes, principles, method, and an honest assessment.
2. The domain files, as needed:
   - `theory/STP_step.md` — the step;
   - `theory/LNS_lens.md` — lenses and the ladder;
   - `theory/BOD_body.md` — the modular body;
   - `theory/OBS_observers.md` — observers and reading;
   - `theory/FLV_flavour.md` — flavour and data;
   - `theory/GRV_gravity.md` — gravity.
3. `theory/DEAD.md` — everything that was tried and failed, and the errata to the corpus.
4. `theory/NEXT.md` — directions (not results) and the next moves.
5. `theory/MAP.md` — sources, the v11 → v12 ledger, old path → new path, owed checks.

Labels throughout: **T** proved or computed with a check · **S** structural reading · **H** hypothesis with an estimate.

## Check

```
pip install sympy mpmath numpy scipy cypari2
python3 checks/v12_identities.py        # 42 checks, under a minute
python3 checks/pure_theory_checks.py    # 245 checks, a few minutes
```

Both pass in full as of 2026-11-02. The 2026-11-02 results have their own scripts: `checks/bod31_*.py`, `checks/grv17_step_channels.py`, `checks/stp3[4-6]_*.py` and others, listed in `theory/MAP.md` §5.

## Layout

```
theory/    the live theory (English, v12)
checks/    reproducible checks (Python)
papers/    preprints and notes (English)
archive/   the full historical corpus, unchanged (mostly Russian); see archive/README.md
```

Author: Diana Yatskova. The theory was developed with Claude (Anthropic) across many sessions. The rule of the project is that computation is the arbiter.
